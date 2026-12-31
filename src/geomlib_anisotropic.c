/*
 * geomlib - Anisotropic curvature-adaptive remeshing (see header)
 *
 * Clean-room implementation following the metric-based remeshing framework:
 *   - Estimate the curvature tensor of every face from the change of the vertex
 *     normals along its edges, and average the tensors at the vertices.
 *   - Build a 3x3 metric tensor per vertex: the higher the curvature along a
 *     principal direction, the shorter the edges wanted along it.
 *   - Measure an edge as the mean of its lengths in the metrics of its ends.
 *   - Split, collapse, flip and smooth in that metric (geomlib_premesh.c). Every
 *     vertex stays on the input surface, where its metric is looked up.
 *
 * References (papers only): Botsch & Kobbelt, "A Remeshing Approach to
 * Multiresolution Modeling", SGP 2004; Peyre & Cohen, "Surface sampling and
 * anisotropic remeshing with adapted centroidal Voronoi diagrams", 2006;
 * Rusinkiewicz, "Estimating Curvatures and Their Derivatives on Triangle
 * Meshes", 3DPVT 2004.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_anisotropic.h"
#include "geomlib/geomlib_metric.h"
#include "geomlib/geomlib_bvh.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib_curvature_internal.h"
#include "geomlib_premesh.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Beyond this the working arrays no longer fit a 32-bit address space. */
#define MAX_TRIANGLES ((size_t)1 << 25)
/* How many times more triangles than needed may exist before collapses. */
#define LIMIT_MARGIN 8.0

geomlib_anisotropic_params geomlib_anisotropic_params_default(float target_length)
{
    geomlib_anisotropic_params p;
    p.target_length = target_length;
    p.curvature_scale = 2.0f;
    p.iterations = 5;
    p.preserve_features = true;
    p.feature_angle = 45.0f;
    p.isotropic = false;
    p.min_length = 0.0f;
    p.max_error = 0.0f;
    return p;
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

static geomlib_vec3 face_normal(const geomlib_trimesh *mesh, size_t t)
{
    const uint32_t *v = &mesh->indices[t*3];
    return geomlib_vec3_cross(
        geomlib_vec3_sub(mesh->vertices[v[1]], mesh->vertices[v[0]]),
        geomlib_vec3_sub(mesh->vertices[v[2]], mesh->vertices[v[0]]));
}

/* One over the length wanted where the surface bends by `curvature`: `base`, divided by
 * (1 + scale*base*curvature). An equilateral triangle on a sphere with edges of length l is
 * off by l*l*curvature/6. Edges may be a third longer than wanted, so ask for half of that
 * error. */
static double wanted_density(const geomlib_anisotropic_params *p, double curvature)
{
    double base = p->target_length, density = (1.0 + (double)p->curvature_scale*curvature*base)/base;
    if (p->max_error > 0.0f) density = fmax(density, sqrt(curvature/(3.0*(double)p->max_error)));
    if (p->min_length > 0.0f) density = fmin(density, 1.0/(double)p->min_length);
    return density;
}

/* Metric in which an edge of the wanted length has length 1, by the curvature along each
 * principal direction, or the larger one of both. */
static geomlib_metric3 vertex_metric(const geomlib_metric3 *curvature, geomlib_vec3 normal,
                                     const geomlib_anisotropic_params *p)
{
    double base = p->target_length;
    geomlib_metric3 out;
    geomlib_vec3 t1, t2, d1, d2;
    double k1, k2, s1, s2;
    memset(&out, 0, sizeof(out));
    normal = geomlib_vec3_normalize(normal);
    if (!(geomlib_vec3_length(normal) > 0.5f)) normal = geomlib_vec3_create(0, 0, 1);
    tangent_frame(normal, &t1, &t2);
    geomlib_principal_axes(curvature, normal, t1, &d1, &d2, &k1, &k2);
    k1 = fabs(k1);
    k2 = fabs(k2);
    if (p->isotropic) k1 = k2 = fmax(k1, k2);
    s1 = wanted_density(p, k1);
    s2 = wanted_density(p, k2);
    geomlib_tensor_add(&out, s1*s1, d1, d1);
    geomlib_tensor_add(&out, s2*s2, d2, d2);
    geomlib_tensor_add(&out, 1.0/(base*base), normal, normal);
    return out;
}

/* The surface to stay on, with a metric at each of its vertices and, as they
 * differ across a sharp edge, a normal at each of its corners. */
typedef struct {
    geomlib_trimesh mesh;
    geomlib_metric3 *metric;
    geomlib_vec3 *normal;
    geomlib_bvh bvh;
} reference_surface;

/* Weights of the corners of triangle t at the point p on it. A triangle without
 * area is its longest edge. */
static void triangle_weights(const geomlib_trimesh *mesh, size_t t, geomlib_vec3 p, double w[3])
{
    const uint32_t *v = &mesh->indices[t*3];
    double e[3][3], q[3], n[3], c[3], length[3], sum = 0.0;
    int i, k, longest = 0;
    q[0] = p.x; q[1] = p.y; q[2] = p.z;
    for (k = 0; k < 3; ++k) {
        geomlib_vec3 a = mesh->vertices[v[k]], b = mesh->vertices[v[(k+1)%3]];
        e[k][0] = (double)b.x - a.x; e[k][1] = (double)b.y - a.y; e[k][2] = (double)b.z - a.z;
        length[k] = e[k][0]*e[k][0] + e[k][1]*e[k][1] + e[k][2]*e[k][2];
        if (length[k] > length[longest]) longest = k;
    }
    for (i = 0; i < 3; ++i)
        n[i] = e[0][(i+1)%3]*e[1][(i+2)%3] - e[0][(i+2)%3]*e[1][(i+1)%3];
    if (n[0]*n[0] + n[1]*n[1] + n[2]*n[2] > 1e-10*length[longest]*length[longest]) {
        for (k = 0; k < 3; ++k) {
            /* The part opposite to corner k+2: between edge k and the point. */
            geomlib_vec3 a = mesh->vertices[v[k]];
            double d[3];
            d[0] = q[0]-a.x; d[1] = q[1]-a.y; d[2] = q[2]-a.z;
            for (i = 0; i < 3; ++i)
                c[i] = e[k][(i+1)%3]*d[(i+2)%3] - e[k][(i+2)%3]*d[(i+1)%3];
            w[(k+2)%3] = fmax(0.0, c[0]*n[0] + c[1]*n[1] + c[2]*n[2]);
            sum += w[(k+2)%3];
        }
        for (k = 0; k < 3; ++k) w[k] /= sum;
    } else {
        geomlib_vec3 a = mesh->vertices[v[longest]];
        double s = (q[0]-a.x)*e[longest][0] + (q[1]-a.y)*e[longest][1] + (q[2]-a.z)*e[longest][2];
        s = length[longest] > 0.0 ? fmax(0.0, fmin(1.0, s/length[longest])) : 0.0;
        w[longest] = 1.0 - s;
        w[(longest+1)%3] = s;
        w[(longest+2)%3] = 0.0;
    }
}

/* Metric and normal vary linearly over each triangle of the reference surface. */
static void project_to_reference(const void *ctx, geomlib_vec3 *p, geomlib_premesh_site *site)
{
    const reference_surface *ref = (const reference_surface *)ctx;
    geomlib_vec3 closest = *p, n = {0, 0, 0};
    uint32_t t = 0;
    double w[3];
    int i, k;
    geomlib_bvh_closest_point(&ref->bvh, *p, &closest, NULL, &t);
    triangle_weights(&ref->mesh, t, closest, w);
    memset(&site->metric, 0, sizeof(site->metric));
    for (k = 0; k < 3; ++k) {
        size_t c = (size_t)t*3 + (size_t)k;
        const geomlib_metric3 *g = &ref->metric[ref->mesh.indices[c]];
        for (i = 0; i < 9; ++i) site->metric.m[i/3][i%3] += w[k]*g->m[i/3][i%3];
        n = geomlib_vec3_add(n, geomlib_vec3_mul(ref->normal[c], (float)w[k]));
    }
    site->normal = geomlib_vec3_normalize(n);
    *p = closest;
}

typedef struct { uint32_t a, b, corner; } corner_edge;

static int compare_edges(const void *pa, const void *pb)
{
    const corner_edge *x = (const corner_edge *)pa, *y = (const corner_edge *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return x->corner < y->corner ? -1 : x->corner > y->corner;
}

static uint32_t find_root(uint32_t *parent, uint32_t c)
{
    while (parent[c] != c) c = parent[c] = parent[parent[c]];
    return c;
}

static void join(uint32_t *parent, uint32_t a, uint32_t b)
{
    a = find_root(parent, a);
    b = find_root(parent, b);
    if (a < b) parent[b] = a; else parent[a] = b;
}

static uint32_t next_corner(uint32_t c) { return c%3 == 2 ? c-2 : c+1; }

/* Mark the corners before a sharp edge, whose face normals differ by more than
 * angle_deg, and join the corners at a vertex that no such edge separates:
 * parent[c] is the first of the group of c. */
static int find_sharp_edges(const geomlib_trimesh *mesh, float angle_deg, uint8_t *sharp,
                            uint32_t *parent)
{
    size_t total = mesh->triangle_count*3, i, j;
    float cos_limit = angle_deg > 0.0f && angle_deg < 180.0f
        ? cosf(angle_deg*(3.14159265f/180.0f)) : -2.0f;
    corner_edge *edges = (corner_edge *)malloc(total*sizeof(corner_edge));
    if (!edges) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < total; ++i) {
        uint32_t a = mesh->indices[i], b = mesh->indices[next_corner((uint32_t)i)];
        edges[i].a = a < b ? a : b;
        edges[i].b = a < b ? b : a;
        edges[i].corner = parent[i] = (uint32_t)i;
        sharp[i] = 0;
    }
    qsort(edges, total, sizeof(corner_edge), compare_edges);
    for (i = 0; i < total; i = j) {
        uint32_t c = edges[i].corner, d, c1, d1;
        geomlib_vec3 n0, n1;
        for (j = i+1; j < total && edges[i].a == edges[j].a && edges[i].b == edges[j].b; ++j) {}
        if (j-i != 2) continue;
        d = edges[i+1].corner;
        n0 = geomlib_vec3_normalize(face_normal(mesh, c/3));
        n1 = geomlib_vec3_normalize(face_normal(mesh, d/3));
        if (geomlib_vec3_length(n0) > 0.5f && geomlib_vec3_length(n1) > 0.5f &&
            geomlib_vec3_dot(n0, n1) < cos_limit) {
            sharp[c] = sharp[d] = 1;
            continue;
        }
        c1 = next_corner(c);
        d1 = next_corner(d);
        if (mesh->indices[c] == mesh->indices[d]) {
            join(parent, c, d);
            join(parent, c1, d1);
        } else {
            join(parent, c, d1);
            join(parent, c1, d);
        }
    }
    for (i = 0; i < total; ++i) parent[i] = find_root(parent, (uint32_t)i);
    free(edges);
    return GEOMLIB_MESH_SUCCESS;
}

/* Fill in the metric and the normals of ref. Curvature is measured on each side
 * of a sharp edge by itself, so that flat faces are flat up to their edges; a
 * vertex on such an edge takes the side that wants the shortest edges. */
static int measure_reference(reference_surface *ref, const uint32_t *group,
                             const geomlib_anisotropic_params *p)
{
    const geomlib_trimesh *mesh = &ref->mesh;
    size_t total = mesh->triangle_count*3, i;
    geomlib_metric3 *metric = NULL;
    geomlib_trimesh cut;   /* one vertex per group of corners */
    int rc = geomlib_trimesh_init(&cut, mesh->vertex_count, mesh->triangle_count);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    for (i = 0; i < total; ++i) {
        /* The first corner of a group comes before the others. */
        if (group[i] == i) {
            cut.indices[i] = (uint32_t)cut.vertex_count;
            rc = geomlib_trimesh_add_vertex(&cut, mesh->vertices[mesh->indices[i]], NULL, NULL);
            if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
        } else {
            cut.indices[i] = cut.indices[group[i]];
        }
    }
    cut.triangle_count = mesh->triangle_count;
    rc = geomlib_trimesh_compute_normals(&cut);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    metric = (geomlib_metric3 *)malloc(cut.vertex_count*sizeof(*metric));
    rc = metric ? geomlib_curvature_tensors(&cut, metric) : GEOMLIB_MESH_ERROR_MEMORY;
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    for (i = 0; i < cut.vertex_count; ++i)
        metric[i] = vertex_metric(&metric[i], cut.normals[i], p);
    memset(ref->metric, 0, mesh->vertex_count*sizeof(*ref->metric));
    for (i = 0; i < total; ++i) {
        const geomlib_metric3 *g = &metric[cut.indices[i]];
        geomlib_metric3 *out = &ref->metric[mesh->indices[i]];
        if (g->m[0][0]+g->m[1][1]+g->m[2][2] > out->m[0][0]+out->m[1][1]+out->m[2][2]) *out = *g;
        ref->normal[i] = cut.normals[cut.indices[i]];
    }
cleanup:
    free(metric);
    geomlib_trimesh_free(&cut);
    return rc;
}

/* How many triangles of metric edge length 1 the surface needs: its metric area
 * over that of one, and as many along the edges, for needles without area. */
static double wanted_triangles(const reference_surface *ref)
{
    const geomlib_trimesh *mesh = &ref->mesh;
    const geomlib_metric3 *metric = ref->metric;
    double sum = 0.0;
    size_t t;
    int k;
    for (t = 0; t < mesh->triangle_count; ++t) {
        const uint32_t *v = &mesh->indices[t*3];
        for (k = 0; k < 3; ++k) {
            /* The midpoints of the edges integrate a quadratic exactly. */
            uint32_t a = v[k], b = v[(k+1)%3];
            geomlib_metric3 g = geomlib_metric_interpolate(metric[a], metric[b], 0.5);
            geomlib_vec3 e = geomlib_vec3_sub(mesh->vertices[b], mesh->vertices[a]);
            geomlib_vec3 f = geomlib_vec3_sub(mesh->vertices[v[(k+2)%3]], mesh->vertices[a]);
            double le = geomlib_metric_norm(g, e), lf = geomlib_metric_norm(g, f);
            double lh = geomlib_metric_norm(g, geomlib_vec3_sub(f, e));
            double dot = 0.5*(le*le + lf*lf - lh*lh);
            sum += 0.5*sqrt(fmax(0.0, le*le*lf*lf - dot*dot))/0.4330127/3.0 + le;
        }
    }
    return sum;
}

/* Copy positions and the triangles with three distinct corners. */
static int copy_surface(const geomlib_trimesh *mesh, geomlib_trimesh *copy)
{
    size_t i, w = 0;
    int rc = geomlib_trimesh_init(copy, mesh->vertex_count, mesh->triangle_count);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    memcpy(copy->vertices, mesh->vertices, mesh->vertex_count*sizeof(*copy->vertices));
    copy->vertex_count = mesh->vertex_count;
    for (i = 0; i < mesh->triangle_count; ++i) {
        const uint32_t *f = &mesh->indices[i*3];
        if (f[0] == f[1] || f[1] == f[2] || f[2] == f[0]) continue;
        memcpy(&copy->indices[3*w++], f, 3*sizeof(uint32_t));
    }
    copy->triangle_count = w;
    return GEOMLIB_MESH_SUCCESS;
}

/* Is every index in range and every used position finite? */
static bool usable_mesh(const geomlib_trimesh *mesh)
{
    size_t i;
    if (!mesh || !mesh->vertices || !mesh->indices || !mesh->triangle_count) return false;
    for (i = 0; i < mesh->triangle_count*3; ++i) {
        geomlib_vec3 p;
        if (mesh->indices[i] >= mesh->vertex_count) return false;
        p = mesh->vertices[mesh->indices[i]];
        if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z)) return false;
    }
    return true;
}

/* Interpolate the texture coordinates of the input surface at each vertex. */
static int transfer_texcoords(const reference_surface *ref, const geomlib_vec2 *texcoords,
                              geomlib_trimesh *mesh)
{
    size_t i;
    mesh->texcoords = (geomlib_vec2 *)malloc(mesh->vertex_capacity*sizeof(geomlib_vec2));
    if (!mesh->texcoords) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < mesh->vertex_count; ++i) {
        geomlib_vec3 closest = mesh->vertices[i];
        const uint32_t *v;
        uint32_t t = 0;
        double w[3], x = 0.0, y = 0.0;
        int k;
        geomlib_bvh_closest_point(&ref->bvh, mesh->vertices[i], &closest, NULL, &t);
        triangle_weights(&ref->mesh, t, closest, w);
        v = &ref->mesh.indices[(size_t)t*3];
        for (k = 0; k < 3; ++k) {
            x += w[k]*texcoords[v[k]].x;
            y += w[k]*texcoords[v[k]].y;
        }
        mesh->texcoords[i].x = (float)x;
        mesh->texcoords[i].y = (float)y;
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Metric, normal and sharp edges at the vertices of the reference surface, to
 * start from. */
static int start_field(const reference_surface *ref, const uint32_t *group,
                       geomlib_premesh_field *field)
{
    size_t V = ref->mesh.vertex_count, total = ref->mesh.triangle_count*3, i;
    uint32_t *seen = (uint32_t *)malloc(V*sizeof(uint32_t));
    field->site = (geomlib_premesh_site *)malloc(V*sizeof(geomlib_premesh_site));
    if (!seen || !field->site) {
        free(seen);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < V; ++i) {
        field->site[i].metric = ref->metric[i];
        field->site[i].normal = geomlib_vec3_create(0, 0, 0);
        seen[i] = UINT32_MAX;
    }
    for (i = 0; i < total; ++i) {
        uint32_t v = ref->mesh.indices[i];
        /* A sharp edge ends or passes where the corners form several groups. */
        if (seen[v] == UINT32_MAX) field->site[v].normal = ref->normal[i];
        else if (seen[v] != group[i]) field->site[v].normal = geomlib_vec3_create(0, 0, 0);
        if (seen[v] == UINT32_MAX) seen[v] = group[i];
    }
    free(seen);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_remesh_anisotropic(geomlib_trimesh *mesh,
                               const geomlib_anisotropic_params *params)
{
    geomlib_anisotropic_params p = params ? *params : geomlib_anisotropic_params_default(0.1f);
    reference_surface ref;
    geomlib_trimesh work;
    geomlib_premesh_field field;
    uint32_t *group = NULL;
    double limit;
    size_t corners;
    int rc;

    if (!usable_mesh(mesh) || !(p.target_length > 0.0f) || !isfinite(p.target_length) ||
        !(p.curvature_scale >= 0.0f) || !isfinite(p.curvature_scale) ||
        !(p.min_length >= 0.0f) || !(p.min_length <= p.target_length) ||
        !(p.max_error >= 0.0f) || !isfinite(p.max_error))
        return GEOMLIB_MESH_ERROR_INVALID;
    if (p.iterations < 0) p.iterations = 0;
    if (p.iterations > 20) p.iterations = 20;
    memset(&ref, 0, sizeof(ref));
    memset(&work, 0, sizeof(work));
    memset(&field, 0, sizeof(field));

    rc = copy_surface(mesh, &ref.mesh);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = copy_surface(mesh, &work);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    if (!work.triangle_count) {
        rc = GEOMLIB_MESH_ERROR_INVALID;
        goto cleanup;
    }
    corners = work.triangle_count*3;
    ref.metric = (geomlib_metric3 *)malloc(ref.mesh.vertex_count*sizeof(geomlib_metric3));
    ref.normal = (geomlib_vec3 *)malloc(corners*sizeof(geomlib_vec3));
    field.sharp = (uint8_t *)malloc(corners);
    group = (uint32_t *)malloc(corners*sizeof(uint32_t));
    rc = ref.metric && ref.normal && field.sharp && group
        ? find_sharp_edges(&ref.mesh, p.preserve_features ? p.feature_angle : 0.0f,
                           field.sharp, group)
        : GEOMLIB_MESH_ERROR_MEMORY;
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = measure_reference(&ref, group, &p);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = start_field(&ref, group, &field);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;

    limit = LIMIT_MARGIN*(wanted_triangles(&ref) + (double)work.triangle_count);
    if (!(limit < (double)MAX_TRIANGLES) ||
        geomlib_bvh_build(&ref.bvh, &ref.mesh, GEOMLIB_BVH_QUALITY_MEDIUM) != GEOMLIB_MESH_SUCCESS) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }
    field.project = project_to_reference;
    field.ctx = &ref;
    rc = geomlib_premesh_metric(&work, &field, p.iterations, (size_t)limit);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_remove_isolated_vertices(&work);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_trimesh_compute_normals(&work);
    if (rc == GEOMLIB_MESH_SUCCESS && mesh->texcoords)
        rc = transfer_texcoords(&ref, mesh->texcoords, &work);
    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_trimesh_free(mesh);
        *mesh = work;
        memset(&work, 0, sizeof(work));
    }

cleanup:
    geomlib_bvh_free(&ref.bvh);
    geomlib_trimesh_free(&ref.mesh);
    geomlib_trimesh_free(&work);
    free(ref.metric);
    free(ref.normal);
    free(field.site);
    free(field.sharp);
    free(group);
    return rc;
}
