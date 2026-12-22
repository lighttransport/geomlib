/*
 * geomlib - Anisotropic curvature-adaptive remeshing (see header)
 *
 * Clean-room implementation following the metric-based remeshing framework:
 *   - Build a 2x2 metric tensor per vertex from the normal-curvature tensor:
 *     high principal curvature -> shorter metric length along that direction.
 *   - Measure edge length in the metric by projecting the edge into endpoint
 *     tangent planes and applying a midpoint metric.
 *   - Iteratively split long metric edges in all their triangles at once, then
 *     pull the vertices onto the original surface (BVH).
 *
 * References (papers only): Botsch & Kobbelt, "A Remeshing Approach to
 * Multiresolution Modeling", SGP 2004; Peyre & Cohen, "Surface sampling and
 * anisotropic remeshing with adapted centroidal Voronoi diagrams", 2006.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_anisotropic.h"
#include "geomlib/geomlib_curvature.h"
#include "geomlib/geomlib_bvh.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

geomlib_anisotropic_params geomlib_anisotropic_params_default(float target_length)
{
    geomlib_anisotropic_params p;
    p.target_length = target_length;
    p.curvature_scale = 2.0f;
    p.iterations = 5;
    p.preserve_features = true;
    p.feature_angle = 45.0f;
    return p;
}

/* 2x2 symmetric metric stored as [m00, m01, m11]; length^2 = v^T M v. */
typedef struct { double m00, m01, m11; } metric2;

static double metric_length(metric2 m, double x, double y)
{
    return sqrt(m.m00*x*x + 2.0*m.m01*x*y + m.m11*y*y);
}

/* Local tangent frame from the vertex normal. */
static void tangent_frame(geomlib_vec3 n, geomlib_vec3 *t1, geomlib_vec3 *t2)
{
    geomlib_vec3 ref = geomlib_vec3_create(1,0,0);
    if (fabsf(geomlib_vec3_dot(n, ref)) > 0.9f)
        ref = geomlib_vec3_create(0,1,0);
    *t1 = geomlib_vec3_sub(ref, geomlib_vec3_mul(n, geomlib_vec3_dot(ref, n)));
    if (geomlib_vec3_length(*t1) < 1e-6f) *t1 = geomlib_vec3_create(1,0,0);
    *t1 = geomlib_vec3_normalize(*t1);
    *t2 = geomlib_vec3_cross(n, *t1);
}

typedef struct { uint32_t a, b, triangle; } mesh_edge;

static int compare_edges(const void *pa, const void *pb)
{
    const mesh_edge *x = (const mesh_edge *)pa, *y = (const mesh_edge *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return 0;
}

static geomlib_vec3 face_normal(const geomlib_trimesh *mesh, uint32_t t)
{
    const uint32_t *v = &mesh->indices[(size_t)t*3];
    return geomlib_vec3_cross(
        geomlib_vec3_sub(mesh->vertices[v[1]], mesh->vertices[v[0]]),
        geomlib_vec3_sub(mesh->vertices[v[2]], mesh->vertices[v[0]]));
}

/* Sorted list of the edges whose two faces differ in normal by more than
 * angle_deg. Returns NULL if out of memory. */
static mesh_edge *find_sharp_edges(const geomlib_trimesh *mesh, float angle_deg, size_t *count)
{
    size_t total = mesh->triangle_count*3, i, j, w = 0;
    float cos_limit = cosf(angle_deg*(3.14159265f/180.0f));
    mesh_edge *edges = (mesh_edge *)malloc(total*sizeof(mesh_edge));
    if (!edges) return NULL;
    for (i = 0; i < total; ++i) {
        uint32_t a = mesh->indices[i], b = mesh->indices[i%3 == 2 ? i-2 : i+1];
        edges[i].a = a < b ? a : b;
        edges[i].b = a < b ? b : a;
        edges[i].triangle = (uint32_t)(i/3);
    }
    qsort(edges, total, sizeof(mesh_edge), compare_edges);
    for (i = 0; i < total; i = j) {
        for (j = i+1; j < total && compare_edges(&edges[i], &edges[j]) == 0; ++j) {}
        if (j-i == 2) {
            geomlib_vec3 n0 = face_normal(mesh, edges[i].triangle);
            geomlib_vec3 n1 = face_normal(mesh, edges[i+1].triangle);
            if (geomlib_vec3_length(n0) > 0.0f && geomlib_vec3_length(n1) > 0.0f &&
                geomlib_vec3_dot(geomlib_vec3_normalize(n0),
                                 geomlib_vec3_normalize(n1)) < cos_limit)
                edges[w++] = edges[i];
        }
    }
    *count = w;
    return edges;
}

static bool is_sharp_edge(const mesh_edge *edges, size_t count, uint32_t a, uint32_t b)
{
    mesh_edge key;
    if (!count) return false;
    key.a = a < b ? a : b;
    key.b = a < b ? b : a;
    key.triangle = 0;
    return bsearch(&key, edges, count, sizeof(mesh_edge), compare_edges) != NULL;
}

/* What a vertex needs to measure its edges. */
typedef struct {
    geomlib_vec3 normal, t1, t2;
    metric2 metric;
} vertex_frame;

/* Metric length of the edge (a,b): the mean over the frames of its ends. */
static double edge_metric_length(const geomlib_trimesh *mesh, const vertex_frame *frames,
                                 uint32_t a, uint32_t b)
{
    geomlib_vec3 d = geomlib_vec3_sub(mesh->vertices[b], mesh->vertices[a]);
    const vertex_frame *fa = &frames[a], *fb = &frames[b];
    double la = metric_length(fa->metric, geomlib_vec3_dot(d, fa->t1), geomlib_vec3_dot(d, fa->t2));
    double lb = metric_length(fb->metric, geomlib_vec3_dot(d, fb->t1), geomlib_vec3_dot(d, fb->t2));
    return 0.5*(la+lb);
}

/* An edge to split, and the vertex that goes on it. */
typedef struct {
    double length;
    uint32_t a, b, vertex;
} split_edge;

/* Longest first, then by vertices. */
static int compare_split_length(const void *pa, const void *pb)
{
    const split_edge *x = (const split_edge *)pa, *y = (const split_edge *)pb;
    if (x->length != y->length) return x->length > y->length ? -1 : 1;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    return x->b < y->b ? -1 : x->b > y->b;
}

static int compare_split_vertices(const void *pa, const void *pb)
{
    const split_edge *x = (const split_edge *)pa, *y = (const split_edge *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    return x->b < y->b ? -1 : x->b > y->b;
}

/* The vertex on edge (a,b), or UINT32_MAX if the edge is not split. */
static uint32_t split_vertex(const split_edge *splits, size_t count, uint32_t a, uint32_t b)
{
    split_edge key, *found;
    key.length = 0.0;
    key.a = a < b ? a : b;
    key.b = a < b ? b : a;
    key.vertex = 0;
    found = (split_edge *)bsearch(&key, splits, count, sizeof(split_edge), compare_split_vertices);
    return found ? found->vertex : UINT32_MAX;
}

/* Divide triangle t by the vertices on its edges, keeping its orientation. */
static int divide_triangle(geomlib_trimesh *mesh, size_t t, const split_edge *splits, size_t count)
{
    uint32_t v[3], m[3], out[4][3];
    int marked = 0, first = 0, n, k;
    for (k = 0; k < 3; ++k) v[k] = mesh->indices[t*3+(size_t)k];
    for (k = 0; k < 3; ++k) {
        m[k] = split_vertex(splits, count, v[k], v[(k+1)%3]);
        if (m[k] != UINT32_MAX) marked++;
    }
    if (!marked) return GEOMLIB_MESH_SUCCESS;
    /* Rotate so that the split edges come first. */
    if (marked < 3)
        while (m[first] == UINT32_MAX || m[(first+2)%3] != UINT32_MAX) first++;
    {
        uint32_t a = v[first], b = v[(first+1)%3], c = v[(first+2)%3];
        uint32_t ab = m[first], bc = m[(first+1)%3], ca = m[(first+2)%3];
        if (marked == 1) {
            const uint32_t pieces[2][3] = {{a, ab, c}, {ab, b, c}};
            memcpy(out, pieces, sizeof(pieces));
        } else if (marked == 2) {
            /* Cut the remaining quad a, ab, bc, c along its shorter diagonal. */
            float d0 = geomlib_vec3_length(geomlib_vec3_sub(mesh->vertices[a], mesh->vertices[bc]));
            float d1 = geomlib_vec3_length(geomlib_vec3_sub(mesh->vertices[ab], mesh->vertices[c]));
            const uint32_t by_a[3][3] = {{ab, b, bc}, {a, ab, bc}, {a, bc, c}};
            const uint32_t by_c[3][3] = {{ab, b, bc}, {a, ab, c}, {ab, bc, c}};
            memcpy(out, d0 < d1 ? by_a : by_c, sizeof(by_a));
        } else {
            const uint32_t pieces[4][3] = {{a, ab, ca}, {ab, b, bc}, {ca, bc, c}, {ab, bc, ca}};
            memcpy(out, pieces, sizeof(pieces));
        }
    }
    n = marked+1;
    memcpy(&mesh->indices[t*3], out[0], sizeof(out[0]));
    for (k = 1; k < n; ++k) {
        int rc = geomlib_trimesh_add_triangle(mesh, out[k][0], out[k][1], out[k][2]);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Split every metric-long edge once, in all triangles that use it, so that no
 * gaps open. Near vertex_cap only the longest edges are split. */
static int split_long_edges(geomlib_trimesh *mesh, vertex_frame **frames, const geomlib_bvh *bvh,
                            const mesh_edge *sharp, size_t sharp_count, size_t vertex_cap,
                            size_t *split_count)
{
    size_t total = mesh->triangle_count*3, count = 0, triangles = mesh->triangle_count, i, w;
    split_edge *splits = (split_edge *)malloc(total*sizeof(split_edge));
    vertex_frame *grown;
    int rc = GEOMLIB_MESH_SUCCESS;

    *split_count = 0;
    if (!splits) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < total; ++i) {
        uint32_t u = mesh->indices[i], v = mesh->indices[i%3 == 2 ? i-2 : i+1];
        split_edge e;
        if (u == v) continue;
        e.a = u < v ? u : v;
        e.b = u < v ? v : u;
        e.vertex = 0;
        e.length = edge_metric_length(mesh, *frames, e.a, e.b);
        if (e.length > 1.33 && !is_sharp_edge(sharp, sharp_count, e.a, e.b)) splits[count++] = e;
    }
    qsort(splits, count, sizeof(split_edge), compare_split_length);
    for (i = 0, w = 0; i < count; ++i)
        if (!w || splits[i].a != splits[w-1].a || splits[i].b != splits[w-1].b)
            splits[w++] = splits[i];
    count = w;
    if (mesh->vertex_count >= vertex_cap) count = 0;
    else if (count > vertex_cap - mesh->vertex_count) count = vertex_cap - mesh->vertex_count;
    if (!count) goto done;

    grown = (vertex_frame *)realloc(*frames, (mesh->vertex_count+count)*sizeof(vertex_frame));
    if (!grown) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    *frames = grown;
    for (i = 0; i < count; ++i) {
        uint32_t a = splits[i].a, b = splits[i].b;
        geomlib_vec3 closest, mid = geomlib_vec3_mul(
            geomlib_vec3_add(mesh->vertices[a], mesh->vertices[b]), 0.5f);
        geomlib_vec2 uv = {0.0f, 0.0f};
        float dist;
        vertex_frame *f = &grown[mesh->vertex_count];
        if (geomlib_bvh_closest_point(bvh, mid, &closest, &dist, NULL)) mid = closest;
        if (mesh->texcoords) {
            uv.x = 0.5f*(mesh->texcoords[a].x + mesh->texcoords[b].x);
            uv.y = 0.5f*(mesh->texcoords[a].y + mesh->texcoords[b].y);
        }
        splits[i].vertex = (uint32_t)mesh->vertex_count;
        rc = geomlib_trimesh_add_vertex(mesh, mid, NULL, mesh->texcoords ? &uv : NULL);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        f->normal = geomlib_vec3_normalize(geomlib_vec3_add(grown[a].normal, grown[b].normal));
        tangent_frame(f->normal, &f->t1, &f->t2);
        f->metric = grown[a].metric;
    }
    qsort(splits, count, sizeof(split_edge), compare_split_vertices);
    for (i = 0; i < triangles; ++i) {
        rc = divide_triangle(mesh, i, splits, count);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    *split_count = count;
done:
    free(splits);
    return rc;
}

int geomlib_remesh_anisotropic(geomlib_trimesh *mesh,
                               const geomlib_anisotropic_params *params)
{
    size_t V, T;
    vertex_frame *frames;
    float *k1, *k2;
    geomlib_trimesh original;
    geomlib_bvh bvh;
    mesh_edge *sharp = NULL;
    size_t sharp_count = 0;
    bool keep_sharp;
    float feature_angle;
    int iters, iter;
    int rc = GEOMLIB_MESH_ERROR_INVALID;

    if (!mesh || !mesh->vertices || !mesh->indices || mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    V = mesh->vertex_count;
    T = mesh->triangle_count;
    iters = params ? params->iterations : 5;
    if (iters < 0) iters = 0;
    if (iters > 20) iters = 20;
    keep_sharp = params ? params->preserve_features : true;
    feature_angle = params ? params->feature_angle : 45.0f;
    memset(&original, 0, sizeof(original));
    memset(&bvh, 0, sizeof(bvh));

    geomlib_trimesh_compute_normals(mesh);
    k1 = (float *)calloc(V, sizeof(float));
    k2 = (float *)calloc(V, sizeof(float));
    frames = (vertex_frame *)malloc(V*sizeof(vertex_frame));
    if (!mesh->normals || !k1 || !k2 || !frames) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }

    /* Principal curvatures from the existing curvature module. */
    {
        geomlib_mesh_curvature curv = geomlib_curvature_create(V);
        if (curv.curvatures && geomlib_compute_curvature(mesh, &curv) == GEOMLIB_MESH_SUCCESS) {
            for (size_t i = 0; i < V && i < curv.vertex_count; ++i) {
                k1[i] = curv.curvatures[i].principal_max;
                k2[i] = curv.curvatures[i].principal_min;
            }
        }
        geomlib_curvature_free(&curv);
    }

    /* Build metric tensors: base length divided by (1 + scale*|curvature|). */
    for (size_t i = 0; i < V; ++i) {
        vertex_frame *f = &frames[i];
        double c1 = fabs(k1[i]), c2 = fabs(k2[i]);
        double scale = params ? params->curvature_scale : 2.0f;
        double base = params ? params->target_length : 0.1f;
        double l1 = base / (1.0 + scale*c1*base);
        double l2 = base / (1.0 + scale*c2*base);
        double s1 = 1.0/(l1*l1), s2 = 1.0/(l2*l2);
        f->normal = geomlib_vec3_normalize(mesh->normals[i]);
        tangent_frame(f->normal, &f->t1, &f->t2);
        /* Eigen-decomposition M = R diag(s1,s2) R^T, with R = [t1,t2]. */
        {
            double a = f->t1.x, b = f->t2.x;
            double c = f->t1.y, d = f->t2.y;
            f->metric.m00 = a*a*s1 + b*b*s2;
            f->metric.m01 = a*c*s1 + b*d*s2;
            f->metric.m11 = c*c*s1 + d*d*s2;
        }
    }

    /* Keep a copy of the original surface for projection. */
    rc = geomlib_trimesh_init(&original, V, T);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    memcpy(original.vertices, mesh->vertices, V*sizeof(geomlib_vec3));
    memcpy(original.indices, mesh->indices, T*3*sizeof(uint32_t));
    original.vertex_count = V;
    original.triangle_count = T;
    geomlib_bvh_build(&bvh, &original, GEOMLIB_BVH_QUALITY_MEDIUM);

    /* Sharp edges are never split, so this list stays valid. */
    if (keep_sharp && feature_angle > 0.0f) {
        sharp = find_sharp_edges(&original, feature_angle, &sharp_count);
        if (!sharp) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto cleanup;
        }
    }

    for (iter = 0; iter < iters; ++iter) {
        size_t split_count;
        /* 1. Split metric-long edges; a vertex cap prevents runaway growth. */
        rc = split_long_edges(mesh, &frames, &bvh, sharp, sharp_count, 8*V, &split_count);
        if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
        /* 2. Tangential relaxation toward the original surface. */
        for (size_t i = 0; i < mesh->vertex_count; ++i) {
            geomlib_vec3 closest;
            float dist;
            if (geomlib_bvh_closest_point(&bvh, mesh->vertices[i], &closest, &dist, NULL))
                mesh->vertices[i] = geomlib_vec3_mul(
                    geomlib_vec3_add(mesh->vertices[i], closest), 0.5f);
        }
        if (!split_count) break;
    }

    rc = geomlib_trimesh_compute_normals(mesh);

cleanup:
    geomlib_bvh_free(&bvh);
    geomlib_trimesh_free(&original);
    free(sharp);
    free(frames); free(k1); free(k2);
    return rc;
}
