/*
 * geomlib - Curvature Computation Implementation
 * Based on Meyer et al. 2003 discrete differential geometry operators
 */

#include "geomlib/geomlib_curvature.h"
#include "geomlib_curvature_internal.h"
#include "geomlib/geomlib_healing.h"
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Create curvature structure */
geomlib_mesh_curvature geomlib_curvature_create(size_t vertex_count) {
    geomlib_mesh_curvature curv;
    curv.curvatures = calloc(vertex_count, sizeof(geomlib_vertex_curvature));
    curv.vertex_areas = calloc(vertex_count, sizeof(float));
    curv.vertex_count = vertex_count;
    return curv;
}

/* Free curvature structure */
void geomlib_curvature_free(geomlib_mesh_curvature *curv) {
    if (!curv) return;
    if (curv->curvatures) {
        free(curv->curvatures);
        curv->curvatures = NULL;
    }
    if (curv->vertex_areas) {
        free(curv->vertex_areas);
        curv->vertex_areas = NULL;
    }
    curv->vertex_count = 0;
}

/* Compute cotangent weight for edge (v0, v1) with opposite vertex v2 */
float geomlib_cotan_weight(
    const geomlib_vec3 *v0,
    const geomlib_vec3 *v1,
    const geomlib_vec3 *v2
) {
    /* Compute vectors from v2 to v0 and v1 */
    geomlib_vec3 e0 = geomlib_vec3_sub(*v0, *v2);
    geomlib_vec3 e1 = geomlib_vec3_sub(*v1, *v2);

    /* cos(angle) = dot(e0, e1) / (|e0| * |e1|) */
    /* cot(angle) = cos(angle) / sin(angle) */
    /* sin(angle) = |cross(e0, e1)| / (|e0| * |e1|) */

    float dot = geomlib_vec3_dot(e0, e1);
    geomlib_vec3 cross = geomlib_vec3_cross(e0, e1);
    float cross_len = geomlib_vec3_length(cross);

    if (cross_len < 1e-10f) return 0.0f;  /* Degenerate triangle */

    return dot / cross_len;
}

/* Compute mixed Voronoi area for a vertex */
float geomlib_compute_voronoi_area(
    const geomlib_trimesh *mesh,
    uint32_t vertex_idx
) {
    if (!mesh || vertex_idx >= mesh->vertex_count) return 0.0f;

    float area = 0.0f;

    /* Sum contributions from all adjacent triangles */
    for (size_t t = 0; t < mesh->triangle_count; t++) {
        uint32_t i0 = mesh->indices[t * 3 + 0];
        uint32_t i1 = mesh->indices[t * 3 + 1];
        uint32_t i2 = mesh->indices[t * 3 + 2];

        /* Check if this triangle contains our vertex */
        int vertex_pos = -1;
        if (i0 == vertex_idx) vertex_pos = 0;
        else if (i1 == vertex_idx) vertex_pos = 1;
        else if (i2 == vertex_idx) vertex_pos = 2;

        if (vertex_pos < 0) continue;

        /* Get triangle vertices */
        geomlib_vec3 p0 = mesh->vertices[i0];
        geomlib_vec3 p1 = mesh->vertices[i1];
        geomlib_vec3 p2 = mesh->vertices[i2];

        /* Compute triangle area */
        geomlib_vec3 e1 = geomlib_vec3_sub(p1, p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(p2, p0);
        float tri_area = geomlib_vec3_length(geomlib_vec3_cross(e1, e2)) * 0.5f;

        /* Check if triangle is obtuse */
        geomlib_vec3 v0 = geomlib_vec3_sub(p1, p0);
        geomlib_vec3 v1 = geomlib_vec3_sub(p2, p0);
        geomlib_vec3 v2 = geomlib_vec3_sub(p2, p1);

        float dot0 = geomlib_vec3_dot(v0, v1);
        float dot1 = geomlib_vec3_dot(geomlib_vec3_negate(v0), v2);
        float dot2 = geomlib_vec3_dot(geomlib_vec3_negate(v1),
                                       geomlib_vec3_negate(v2));

        bool obtuse_at_vertex = (vertex_pos == 0 && dot0 < 0) ||
                                (vertex_pos == 1 && dot1 < 0) ||
                                (vertex_pos == 2 && dot2 < 0);

        bool obtuse = (dot0 < 0 || dot1 < 0 || dot2 < 0);

        if (obtuse) {
            /* Use special formula for obtuse triangles */
            if (obtuse_at_vertex) {
                area += tri_area * 0.5f;  /* Half the triangle area */
            } else {
                area += tri_area * 0.25f;  /* Quarter the triangle area */
            }
        } else {
            /* Use Voronoi area (1/8 sum of cot-weighted edge lengths) */
            /* For simplicity, use 1/3 of triangle area */
            area += tri_area / 3.0f;
        }
    }

    return area > 0.0f ? area : 1.0f;  /* Prevent division by zero */
}

/* Compute mixed Voronoi areas for all vertices in one triangle pass. Each
 * vertex accumulates triangle contributions in ascending triangle order, the
 * same order as geomlib_compute_voronoi_area, so values are bit-identical. */
static int compute_voronoi_areas_all(const geomlib_trimesh *mesh, float *areas)
{
    size_t t, v;
    if (!mesh || !areas) return GEOMLIB_MESH_ERROR_INVALID;
    for (v = 0; v < mesh->vertex_count; ++v) areas[v] = 0.0f;
    for (t = 0; t < mesh->triangle_count; ++t) {
        uint32_t i0 = mesh->indices[t * 3 + 0];
        uint32_t i1 = mesh->indices[t * 3 + 1];
        uint32_t i2 = mesh->indices[t * 3 + 2];
        geomlib_vec3 p0 = mesh->vertices[i0];
        geomlib_vec3 p1 = mesh->vertices[i1];
        geomlib_vec3 p2 = mesh->vertices[i2];
        geomlib_vec3 e1 = geomlib_vec3_sub(p1, p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(p2, p0);
        float tri_area = geomlib_vec3_length(geomlib_vec3_cross(e1, e2)) * 0.5f;
        geomlib_vec3 v0 = geomlib_vec3_sub(p1, p0);
        geomlib_vec3 v1 = geomlib_vec3_sub(p2, p0);
        geomlib_vec3 v2 = geomlib_vec3_sub(p2, p1);
        float dot0 = geomlib_vec3_dot(v0, v1);
        float dot1 = geomlib_vec3_dot(geomlib_vec3_negate(v0), v2);
        float dot2 = geomlib_vec3_dot(geomlib_vec3_negate(v1),
                                       geomlib_vec3_negate(v2));
        bool obtuse = (dot0 < 0 || dot1 < 0 || dot2 < 0);
        if (obtuse) {
            areas[i0] += dot0 < 0 ? tri_area * 0.5f : tri_area * 0.25f;
            areas[i1] += dot1 < 0 ? tri_area * 0.5f : tri_area * 0.25f;
            areas[i2] += dot2 < 0 ? tri_area * 0.5f : tri_area * 0.25f;
        } else {
            float third = tri_area / 3.0f;
            areas[i0] += third;
            areas[i1] += third;
            areas[i2] += third;
        }
    }
    for (v = 0; v < mesh->vertex_count; ++v)
        if (!(areas[v] > 0.0f)) areas[v] = 1.0f;
    return GEOMLIB_MESH_SUCCESS;
}

/* Compute mean curvature using cotan-Laplacian */
static int compute_mean_curvature_areas(const geomlib_trimesh *mesh,
                                             const float *areas,
                                             float *mean_curvatures)
{
    geomlib_halfedge_mesh hemesh;
    size_t v, h, *voff = NULL, *cursor = NULL;
    uint32_t *vhe = NULL;
    int result = geomlib_halfedge_build(&hemesh, mesh);
    if (result != GEOMLIB_MESH_SUCCESS) return result;

    voff = (size_t *)calloc(mesh->vertex_count + 1, sizeof(size_t));
    cursor = (size_t *)calloc(mesh->vertex_count ? mesh->vertex_count : 1, sizeof(size_t));
    vhe = (uint32_t *)malloc((hemesh.halfedge_count ? hemesh.halfedge_count : 1) *
                             sizeof(uint32_t));
    if (!voff || !cursor || !vhe) {
        free(voff); free(cursor); free(vhe);
        geomlib_halfedge_free(&hemesh);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    /* Group outgoing half-edges by vertex in ascending half-edge order. */
    for (h = 0; h < hemesh.halfedge_count; ++h)
        voff[(size_t)hemesh.halfedges[h].vertex + 1]++;
    for (v = 0; v < mesh->vertex_count; ++v) voff[v + 1] += voff[v];
    for (h = 0; h < hemesh.halfedge_count; ++h) {
        uint32_t vv = hemesh.halfedges[h].vertex;
        vhe[voff[vv] + cursor[vv]++] = (uint32_t)h;
    }

    for (v = 0; v < mesh->vertex_count; v++) {
        geomlib_vec3 vertex = mesh->vertices[v];
        geomlib_vec3 laplacian = {0.0f, 0.0f, 0.0f};
        size_t hi;
        for (hi = voff[v]; hi < voff[v + 1]; ++hi) {
            size_t he_idx = vhe[hi];
            uint32_t next = hemesh.halfedges[he_idx].next;
            if (next == UINT32_MAX) continue;
            uint32_t neighbor_idx = hemesh.halfedges[next].vertex;
            geomlib_vec3 neighbor = mesh->vertices[neighbor_idx];
            uint32_t face = hemesh.halfedges[he_idx].face;
            uint32_t twin = hemesh.halfedges[next].twin;
            float cotan_sum = 0.0f;
            if (face != UINT32_MAX) {
                uint32_t i0 = mesh->indices[face * 3 + 0];
                uint32_t i1 = mesh->indices[face * 3 + 1];
                uint32_t i2 = mesh->indices[face * 3 + 2];
                uint32_t opposite = i0;
                if (opposite == v || opposite == neighbor_idx) opposite = i1;
                if (opposite == v || opposite == neighbor_idx) opposite = i2;
                geomlib_vec3 opp = mesh->vertices[opposite];
                cotan_sum += geomlib_cotan_weight(&vertex, &neighbor, &opp);
            }
            if (twin != UINT32_MAX) {
                uint32_t twin_face = hemesh.halfedges[twin].face;
                if (twin_face != UINT32_MAX) {
                    uint32_t i0 = mesh->indices[twin_face * 3 + 0];
                    uint32_t i1 = mesh->indices[twin_face * 3 + 1];
                    uint32_t i2 = mesh->indices[twin_face * 3 + 2];
                    uint32_t opposite = i0;
                    if (opposite == v || opposite == neighbor_idx) opposite = i1;
                    if (opposite == v || opposite == neighbor_idx) opposite = i2;
                    geomlib_vec3 opp = mesh->vertices[opposite];
                    cotan_sum += geomlib_cotan_weight(&vertex, &neighbor, &opp);
                }
            }
            geomlib_vec3 edge = geomlib_vec3_sub(neighbor, vertex);
            geomlib_vec3 weighted = geomlib_vec3_mul(edge, cotan_sum);
            laplacian = geomlib_vec3_add(laplacian, weighted);
        }
        float voronoi_area = areas[v];
        float laplacian_mag = geomlib_vec3_length(laplacian);
        mean_curvatures[v] = laplacian_mag / (4.0f * voronoi_area);
    }

    free(voff); free(cursor); free(vhe);
    geomlib_halfedge_free(&hemesh);
    return GEOMLIB_MESH_SUCCESS;
}

/* Compute mean curvature using cotan-Laplacian */
int geomlib_compute_mean_curvature(
    const geomlib_trimesh *mesh,
    float *mean_curvatures
) {
    float *areas;
    int rc;
    if (!mesh || !mean_curvatures) return GEOMLIB_MESH_ERROR_INVALID;
    areas = (float *)malloc((mesh->vertex_count ? mesh->vertex_count : 1) * sizeof(float));
    if (!areas) return GEOMLIB_MESH_ERROR_MEMORY;
    rc = compute_voronoi_areas_all(mesh, areas);
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = compute_mean_curvature_areas(mesh, areas, mean_curvatures);
    free(areas);
    return rc;
}

/* Compute Gaussian curvature using angle defect */
static int compute_gaussian_curvature_areas(const geomlib_trimesh *mesh,
                                            const float *areas,
                                            float *gaussian_curvatures)
{
    size_t v, t;
    for (v = 0; v < mesh->vertex_count; v++)
        gaussian_curvatures[v] = 2.0f * M_PI;
    for (t = 0; t < mesh->triangle_count; t++) {
        uint32_t i0 = mesh->indices[t * 3 + 0];
        uint32_t i1 = mesh->indices[t * 3 + 1];
        uint32_t i2 = mesh->indices[t * 3 + 2];
        geomlib_vec3 p0 = mesh->vertices[i0];
        geomlib_vec3 p1 = mesh->vertices[i1];
        geomlib_vec3 p2 = mesh->vertices[i2];
        geomlib_vec3 e0 = geomlib_vec3_sub(p1, p0);
        geomlib_vec3 e1 = geomlib_vec3_sub(p2, p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(p2, p1);
        float len_e0 = geomlib_vec3_length(e0);
        float len_e1 = geomlib_vec3_length(e1);
        float len_e2 = geomlib_vec3_length(e2);
        if (len_e0 < 1e-10f || len_e1 < 1e-10f || len_e2 < 1e-10f) continue;
        float cos_angle0 = geomlib_vec3_dot(e0, e1) / (len_e0 * len_e1);
        cos_angle0 = fmaxf(-1.0f, fminf(1.0f, cos_angle0));
        float angle0 = acosf(cos_angle0);
        geomlib_vec3 e0_neg = geomlib_vec3_negate(e0);
        float cos_angle1 = geomlib_vec3_dot(e0_neg, e2) / (len_e0 * len_e2);
        cos_angle1 = fmaxf(-1.0f, fminf(1.0f, cos_angle1));
        float angle1 = acosf(cos_angle1);
        geomlib_vec3 e1_neg = geomlib_vec3_negate(e1);
        geomlib_vec3 e2_neg = geomlib_vec3_negate(e2);
        float cos_angle2 = geomlib_vec3_dot(e1_neg, e2_neg) / (len_e1 * len_e2);
        cos_angle2 = fmaxf(-1.0f, fminf(1.0f, cos_angle2));
        float angle2 = acosf(cos_angle2);
        gaussian_curvatures[i0] -= angle0;
        gaussian_curvatures[i1] -= angle1;
        gaussian_curvatures[i2] -= angle2;
    }
    for (v = 0; v < mesh->vertex_count; v++)
        gaussian_curvatures[v] /= areas[v];
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_compute_gaussian_curvature(
    const geomlib_trimesh *mesh,
    float *gaussian_curvatures
) {
    float *areas;
    int rc;
    if (!mesh || !gaussian_curvatures) return GEOMLIB_MESH_ERROR_INVALID;
    areas = (float *)malloc((mesh->vertex_count ? mesh->vertex_count : 1) * sizeof(float));
    if (!areas) return GEOMLIB_MESH_ERROR_MEMORY;
    rc = compute_voronoi_areas_all(mesh, areas);
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = compute_gaussian_curvature_areas(mesh, areas, gaussian_curvatures);
    free(areas);
    return rc;
}

/* Compute principal curvatures from mean and Gaussian */
void geomlib_compute_principal_curvatures(
    float mean,
    float gaussian,
    float *k1,
    float *k2
) {
    /* k1, k2 are roots of: k^2 - 2*H*k + K = 0 */
    /* k1 = H + sqrt(H^2 - K) */
    /* k2 = H - sqrt(H^2 - K) */

    float discriminant = mean * mean - gaussian;

    if (discriminant < 0.0f) {
        /* Should not happen for valid surface, clamp to zero */
        discriminant = 0.0f;
    }

    float sqrt_disc = sqrtf(discriminant);
    *k1 = mean + sqrt_disc;
    *k2 = mean - sqrt_disc;
}

/* out += weight * u v^T, symmetrized. */
void geomlib_tensor_add(geomlib_metric3 *out, double weight, geomlib_vec3 u, geomlib_vec3 v)
{
    double a[3] = {u.x, u.y, u.z}, b[3] = {v.x, v.y, v.z};
    int i, j;
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j)
            out->m[i][j] += 0.5*weight*(a[i]*b[j] + a[j]*b[i]);
}

/* u^T M v */
static double tensor_apply(const geomlib_metric3 *t, geomlib_vec3 u, geomlib_vec3 v)
{
    double a[3] = {u.x, u.y, u.z}, b[3] = {v.x, v.y, v.z}, sum = 0.0;
    int i, j;
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j) sum += a[i]*t->m[i][j]*b[j];
    return sum;
}

/* Rusinkiewicz, "Estimating Curvatures and Their Derivatives on Triangle Meshes",
 * 3DPVT 2004: the area-weighted mean over their faces of
 * the tensor that best explains how the normal changes along the face's edges. */
int geomlib_curvature_tensors(const geomlib_trimesh *mesh, geomlib_metric3 *tensors)
{
    size_t t, i;
    double *weights = (double *)calloc(mesh->vertex_count, sizeof(double));
    if (!weights) return GEOMLIB_MESH_ERROR_MEMORY;
    memset(tensors, 0, mesh->vertex_count*sizeof(*tensors));
    for (t = 0; t < mesh->triangle_count; ++t) {
        const uint32_t *v = &mesh->indices[t*3];
        geomlib_vec3 u, w, n = geomlib_vec3_cross(
            geomlib_vec3_sub(mesh->vertices[v[1]], mesh->vertices[v[0]]),
            geomlib_vec3_sub(mesh->vertices[v[2]], mesh->vertices[v[0]]));
        double area = geomlib_vec3_length(n), uu = 0.0, uw = 0.0, ww = 0.0;
        double r0 = 0.0, r1 = 0.0, r2 = 0.0, mix, det;
        int k;
        if (!(area > 0.0)) continue;
        n = geomlib_vec3_normalize(n);
        u = geomlib_vec3_normalize(geomlib_vec3_sub(mesh->vertices[v[1]], mesh->vertices[v[0]]));
        w = geomlib_vec3_cross(n, u);
        for (k = 0; k < 3; ++k) {
            uint32_t a = v[k], b = v[(k+1)%3];
            geomlib_vec3 e = geomlib_vec3_sub(mesh->vertices[b], mesh->vertices[a]);
            geomlib_vec3 d = geomlib_vec3_sub(geomlib_vec3_normalize(mesh->normals[b]),
                                              geomlib_vec3_normalize(mesh->normals[a]));
            double eu = geomlib_vec3_dot(e, u), ew = geomlib_vec3_dot(e, w);
            double du = geomlib_vec3_dot(d, u), dw = geomlib_vec3_dot(d, w);
            uu += eu*eu; uw += eu*ew; ww += ew*ew;
            r0 += eu*du; r1 += eu*dw + ew*du; r2 += ew*dw;
        }
        /* Least squares for [x y; y z] e = d over the three edges. */
        mix = uu + ww;
        det = mix*(uu*ww - uw*uw);
        if (!(det > 1e-12*mix*mix*mix)) continue;
        {
            double y = (uu*ww*r1 - uw*ww*r0 - uw*uu*r2)/det;
            double x = (r0 - uw*y)/uu, z = (r2 - uw*y)/ww;
            for (k = 0; k < 3; ++k) {
                geomlib_tensor_add(&tensors[v[k]], area*x, u, u);
                geomlib_tensor_add(&tensors[v[k]], area*2.0*y, u, w);
                geomlib_tensor_add(&tensors[v[k]], area*z, w, w);
                weights[v[k]] += area;
            }
        }
    }
    for (i = 0; i < mesh->vertex_count; ++i)
        if (weights[i] > 0.0) {
            int a, b;
            for (a = 0; a < 3; ++a)
                for (b = 0; b < 3; ++b) tensors[i].m[a][b] /= weights[i];
        }
    free(weights);
    return GEOMLIB_MESH_SUCCESS;
}

void geomlib_principal_axes(const geomlib_metric3 *tensor, geomlib_vec3 normal, geomlib_vec3 t1,
                            geomlib_vec3 *d1, geomlib_vec3 *d2, double *k1, double *k2)
{
    geomlib_vec3 t2 = geomlib_vec3_cross(normal, t1);
    double a = tensor_apply(tensor, t1, t1);
    double b = tensor_apply(tensor, t1, t2);
    double c = tensor_apply(tensor, t2, t2);
    double angle = 0.5*atan2(2.0*b, a-c);
    *d1 = geomlib_vec3_normalize(geomlib_vec3_add(geomlib_vec3_mul(t1, (float)cos(angle)),
                                                  geomlib_vec3_mul(t2, (float)sin(angle))));
    *d2 = geomlib_vec3_cross(normal, *d1);
    *k1 = tensor_apply(tensor, *d1, *d1);
    *k2 = tensor_apply(tensor, *d2, *d2);
    if (fabs(*k2) > fabs(*k1)) {
        double k = *k1;
        *d1 = *d2; *d2 = geomlib_vec3_cross(normal, *d1);
        *k1 = *k2; *k2 = k;
    }
}

/* Compute all curvatures for mesh */
int geomlib_compute_curvature(
    const geomlib_trimesh *mesh,
    geomlib_mesh_curvature *curvature
) {
    if (!mesh || !curvature) return GEOMLIB_MESH_ERROR_INVALID;
    if (curvature->vertex_count != mesh->vertex_count) return GEOMLIB_MESH_ERROR_INVALID;

    float *areas = (float *)malloc((mesh->vertex_count ? mesh->vertex_count : 1) * sizeof(float));
    float *mean_curv = (float *)malloc((mesh->vertex_count ? mesh->vertex_count : 1) * sizeof(float));
    float *gaussian_curv = (float *)malloc((mesh->vertex_count ? mesh->vertex_count : 1) * sizeof(float));
    geomlib_metric3 *tensors = NULL;
    int result;
    if (!areas || !mean_curv || !gaussian_curv) {
        free(areas); free(mean_curv); free(gaussian_curv);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    result = compute_voronoi_areas_all(mesh, areas);
    if (result == GEOMLIB_MESH_SUCCESS)
        result = compute_mean_curvature_areas(mesh, areas, mean_curv);
    if (result == GEOMLIB_MESH_SUCCESS)
        result = compute_gaussian_curvature_areas(mesh, areas, gaussian_curv);
    if (result != GEOMLIB_MESH_SUCCESS) {
        free(areas); free(mean_curv); free(gaussian_curv);
        return result;
    }
    if (mesh->normals) {
        tensors = (geomlib_metric3 *)malloc((mesh->vertex_count ? mesh->vertex_count : 1) *
                                            sizeof(*tensors));
        result = tensors ? geomlib_curvature_tensors(mesh, tensors) : GEOMLIB_MESH_ERROR_MEMORY;
        if (result != GEOMLIB_MESH_SUCCESS) {
            free(areas); free(mean_curv); free(gaussian_curv); free(tensors);
            return result;
        }
    }

    /* Compute derived values for each vertex */
    for (size_t v = 0; v < mesh->vertex_count; v++) {
        curvature->curvatures[v].mean = mean_curv[v];
        curvature->curvatures[v].gaussian = gaussian_curv[v];

        /* Compute principal curvatures */
        geomlib_compute_principal_curvatures(
            mean_curv[v],
            gaussian_curv[v],
            &curvature->curvatures[v].principal_max,
            &curvature->curvatures[v].principal_min
        );

        /* Store Voronoi area */
        curvature->vertex_areas[v] = areas[v];

        /* Compute principal directions */
        if (mesh->normals) {
            geomlib_vec3 normal = mesh->normals[v];

            /* Build tangent frame: find perpendicular vectors to normal */
            geomlib_vec3 tangent1;

            /* Choose axis least aligned with normal */
            geomlib_vec3 axis;
            if (fabsf(normal.x) < fabsf(normal.y) && fabsf(normal.x) < fabsf(normal.z)) {
                axis = (geomlib_vec3){1.0f, 0.0f, 0.0f};
            } else if (fabsf(normal.y) < fabsf(normal.z)) {
                axis = (geomlib_vec3){0.0f, 1.0f, 0.0f};
            } else {
                axis = (geomlib_vec3){0.0f, 0.0f, 1.0f};
            }

            /* First tangent: perpendicular to normal */
            tangent1 = geomlib_vec3_normalize(geomlib_vec3_cross(normal, axis));

            double k1, k2;
            geomlib_principal_axes(&tensors[v], normal, tangent1,
                                   &curvature->curvatures[v].principal_dir_max,
                                   &curvature->curvatures[v].principal_dir_min, &k1, &k2);
        } else {
            /* No normals available - cannot compute directions */
            curvature->curvatures[v].principal_dir_max = (geomlib_vec3){0.0f, 0.0f, 0.0f};
            curvature->curvatures[v].principal_dir_min = (geomlib_vec3){0.0f, 0.0f, 0.0f};
        }
    }

    free(tensors);
    free(areas);
    free(mean_curv);
    free(gaussian_curv);

    return GEOMLIB_MESH_SUCCESS;
}
