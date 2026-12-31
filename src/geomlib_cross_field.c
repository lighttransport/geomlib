/*
 * geomlib - Cross fields (see geomlib_cross_field.h)
 *
 * Clean-room implementation of the standard cross-field combing procedure:
 * seed directions from the bending along the edges, propagate across mesh edges with
 * the 90-degree symmetry quotient taken into account.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_cross_field_internal.h"
#include "geomlib_sparse_chol.h"
#include "geomlib_mg.h"
#include "geomlib/geomlib_sparse.h"
#include "geomlib/geomlib_topology.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define PI_F 3.14159265358979323846f

geomlib_cross_field geomlib_cross_field_create(size_t count)
{
    geomlib_cross_field f;
    f.angles = (float *)malloc((count?count:1)*sizeof(float));
    f.normals_x = (float *)malloc((count?count:1)*sizeof(float));
    f.normals_y = (float *)malloc((count?count:1)*sizeof(float));
    f.count = count;
    if (!f.angles || !f.normals_x || !f.normals_y) geomlib_cross_field_free(&f);
    return f;
}

void geomlib_cross_field_free(geomlib_cross_field *f)
{
    if (!f) return;
    free(f->angles);
    free(f->normals_x);
    free(f->normals_y);
    f->angles = NULL;
    f->normals_x = NULL;
    f->normals_y = NULL;
    f->count = 0;
}

static float wrap90(float a)
{
    float q = PI_F*0.5f;
    while (a >= q) a -= q;
    while (a < 0.0f) a += q;
    return a;
}

/* Check the triangles and pick a factor for the coordinates. Products of edge
 * lengths leave the range of float on very large and very small meshes, so these
 * are brought to a size of about 1. A power of two keeps their digits. */
static int length_unit(const geomlib_trimesh *mesh, double *unit)
{
    double lo[3] = {DBL_MAX, DBL_MAX, DBL_MAX}, hi[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    double extent = 0.0;
    size_t i;
    int k;
    for (i = 0; i < mesh->triangle_count * 3; ++i) {
        geomlib_vec3 v;
        if (mesh->indices[i] >= mesh->vertex_count) return GEOMLIB_MESH_ERROR_INVALID;
        v = mesh->vertices[mesh->indices[i]];
        if (!isfinite(v.x) || !isfinite(v.y) || !isfinite(v.z)) return GEOMLIB_MESH_ERROR_INVALID;
        lo[0] = fmin(lo[0], v.x); hi[0] = fmax(hi[0], v.x);
        lo[1] = fmin(lo[1], v.y); hi[1] = fmax(hi[1], v.y);
        lo[2] = fmin(lo[2], v.z); hi[2] = fmax(hi[2], v.z);
    }
    for (k = 0; k < 3; ++k) extent = fmax(extent, hi[k] - lo[k]);
    *unit = extent > 0.0 && (extent < 1e-3 || extent > 1e6) ? ldexp(1.0, -ilogb(extent)) : 1.0;
    return GEOMLIB_MESH_SUCCESS;
}

static geomlib_vec3 scaled_vertex(const geomlib_trimesh *mesh, double unit, uint32_t i)
{
    geomlib_vec3 v = mesh->vertices[i];
    return geomlib_vec3_create((float)(v.x * unit), (float)(v.y * unit), (float)(v.z * unit));
}

/* Starting directions for the field solvers: the weighted mean of the bending
 * along the edges at each vertex. Unlike the principal directions this follows
 * the layout of the triangles, which is a better start on a sphere, where no
 * direction bends more than another. `out` gets one unit vector per vertex. */
static int layout_directions(const geomlib_trimesh *mesh, double unit,
                             const geomlib_vec3 *normals, geomlib_vec3 *out)
{
    size_t V = mesh->vertex_count, t, c, v;
    size_t *voff = (size_t *)calloc(V + 1, sizeof(size_t));
    size_t *cursor = (size_t *)calloc(V ? V : 1, sizeof(size_t));
    uint32_t *vtri = (uint32_t *)malloc((mesh->triangle_count ? mesh->triangle_count * 3 : 1) * sizeof(uint32_t));
    uint32_t *neighbor_seen = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    if (!voff || !cursor || !vtri || !neighbor_seen) {
        free(voff); free(cursor); free(vtri); free(neighbor_seen);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (c = 0; c < mesh->triangle_count * 3; ++c) voff[(size_t)mesh->indices[c] + 1]++;
    for (v = 0; v < V; ++v) voff[v + 1] += voff[v];
    for (t = 0; t < mesh->triangle_count; ++t)
        for (c = 0; c < 3; ++c) {
            uint32_t vv = mesh->indices[t * 3 + c];
            vtri[voff[vv] + cursor[vv]++] = (uint32_t)t;
        }
    for (v = 0; v < V; ++v) {
        geomlib_vec3 normal = normals[v];
        geomlib_vec3 tangent1, tangent2;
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

        /* Second tangent: complete orthonormal frame */
        tangent2 = geomlib_vec3_cross(normal, tangent1);

        out[v] = tangent1;

        /* Build 2x2 tensor in the tangent frame */
        float tensor[2][2] = {{0.0f, 0.0f}, {0.0f, 0.0f}};
        float total_weight = 0.0f;

        /* Accumulate height-based normal curvature along unique incident edges. */
        for (size_t ti = voff[v]; ti < voff[v + 1]; ++ti) {
            uint32_t t = vtri[ti];
            uint32_t i[3] = {mesh->indices[t * 3], mesh->indices[t * 3 + 1],
                             mesh->indices[t * 3 + 2]};
            for (int j = 0; j < 3; j++) {
                uint32_t neighbor = i[j];
                if (neighbor == v) continue;
                if (neighbor_seen[neighbor] == (uint32_t)v + 1) continue;
                neighbor_seen[neighbor] = (uint32_t)v + 1;
                geomlib_vec3 edge = geomlib_vec3_sub(scaled_vertex(mesh, unit, neighbor),
                                                     scaled_vertex(mesh, unit, (uint32_t)v));
                double length2 = (double)edge.x * edge.x + (double)edge.y * edge.y +
                                 (double)edge.z * edge.z;
                if (!(length2 > 1e-20)) continue;
                double height = geomlib_vec3_dot(edge, normal);
                double normal_curvature = 2.0 * height / length2;
                geomlib_vec3 projected = geomlib_vec3_sub(edge,
                    geomlib_vec3_mul(normal, geomlib_vec3_dot(edge, normal)));
                double t1 = geomlib_vec3_dot(projected, tangent1);
                double t2 = geomlib_vec3_dot(projected, tangent2);
                double t_length = sqrt(t1 * t1 + t2 * t2);
                if (!(t_length > 1e-12)) continue;
                t1 /= t_length;
                t2 /= t_length;
                double weight = length2;
                tensor[0][0] += (float)(weight * normal_curvature * t1 * t1);
                tensor[0][1] += (float)(weight * normal_curvature * t1 * t2);
                tensor[1][0] += (float)(weight * normal_curvature * t2 * t1);
                tensor[1][1] += (float)(weight * normal_curvature * t2 * t2);
                total_weight += (float)weight;
            }
        }

        if (total_weight > 1e-10f) {
            /* Normalize tensor */
            tensor[0][0] /= total_weight;
            tensor[0][1] /= total_weight;
            tensor[1][0] /= total_weight;
            tensor[1][1] /= total_weight;

            /* Eigenvector of the larger eigenvalue of [[a, b], [b, c]]. */
            float a = tensor[0][0];
            float b = (tensor[0][1] + tensor[1][0]) * 0.5f;  /* Symmetrize */
            float c = tensor[1][1];

            float trace = a + c;
            float det = a * c - b * b;
            float disc = trace * trace * 0.25f - det;

            if (disc >= 0.0f) {
                float sqrt_disc = sqrtf(disc);
                float lambda1 = trace * 0.5f + sqrt_disc;
                float lambda2 = trace * 0.5f - sqrt_disc;

                geomlib_vec3 dir_max;
                if (fabsf(b) > 1e-10f) {
                    float v1_x = lambda1 - c;
                    float v1_y = b;
                    float len = sqrtf(v1_x * v1_x + v1_y * v1_y);
                    v1_x /= len;
                    v1_y /= len;
                    dir_max = geomlib_vec3_add(
                        geomlib_vec3_mul(tangent1, v1_x),
                        geomlib_vec3_mul(tangent2, v1_y)
                    );
                } else {
                    dir_max = (lambda1 > lambda2) ? tangent1 : tangent2;
                }
                out[v] = geomlib_vec3_normalize(dir_max);
            }
        }
    }
    free(voff); free(cursor); free(vtri); free(neighbor_seen);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_compute_cross_field(const geomlib_trimesh *mesh,
                                geomlib_cross_field *out)
{
    geomlib_vertex_adjacency adj = {0};
    geomlib_vec3 *hint;
    size_t V, i, j, iter;
    geomlib_vec3 *nrm, *t1s, *t2s;
    bool *seen;

    if (!mesh || !out || !mesh->vertices || !mesh->indices ||
        mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    V = mesh->vertex_count;
    if (!out->angles || out->count < V) {
        geomlib_cross_field_free(out);
        *out = geomlib_cross_field_create(V);
        if (!out->angles) return GEOMLIB_MESH_ERROR_MEMORY;
    }

    geomlib_trimesh_compute_normals((geomlib_trimesh *)mesh);
    nrm = (geomlib_vec3 *)malloc(V*sizeof(geomlib_vec3));
    t1s = (geomlib_vec3 *)malloc(V*sizeof(geomlib_vec3));
    t2s = (geomlib_vec3 *)malloc(V*sizeof(geomlib_vec3));
    seen = (bool *)calloc(V, sizeof(bool));
    if (!nrm || !t1s || !t2s || !seen) {
        free(nrm); free(t1s); free(t2s); free(seen);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < V; ++i) nrm[i] = geomlib_vec3_normalize(mesh->normals[i]);

    /* Stable tangent frame per vertex. */
    for (i = 0; i < V; ++i) {
        geomlib_vec3 ref = geomlib_vec3_create(1,0,0);
        geomlib_vec3 t1, t2;
        if (fabsf(geomlib_vec3_dot(nrm[i], ref)) > 0.9f)
            ref = geomlib_vec3_create(0,1,0);
        t1 = geomlib_vec3_sub(ref, geomlib_vec3_mul(nrm[i],
                              geomlib_vec3_dot(ref, nrm[i])));
        if (geomlib_vec3_length(t1) < 1e-6f) t1 = geomlib_vec3_create(1,0,0);
        t1 = geomlib_vec3_normalize(t1);
        t2 = geomlib_vec3_cross(nrm[i], t1);
        t1s[i] = t1;
        t2s[i] = t2;
        out->normals_x[i] = t1.x;
        out->normals_y[i] = t2.x;
        out->angles[i] = 0.0f;
    }

    /* Seed from the bending along the edges. */
    hint = mesh->normals ? (geomlib_vec3 *)malloc((V ? V : 1) * sizeof(geomlib_vec3)) : NULL;
    if (hint && layout_directions(mesh, 1.0, mesh->normals, hint) == GEOMLIB_MESH_SUCCESS) {
        for (i = 0; i < V; ++i) {
            geomlib_vec3 d = hint[i];
            float u = geomlib_vec3_dot(d, t1s[i]);
            float v = geomlib_vec3_dot(d, t2s[i]);
            out->angles[i] = wrap90(atan2f(v, u));
        }
    }
    free(hint);

    /* Comb by propagating angles across edges with 90-degree symmetry. */
    adj = geomlib_build_vertex_adjacency(mesh);
    if (!adj.neighbor_counts) {
        free(nrm); free(t1s); free(t2s); free(seen);
        return GEOMLIB_MESH_ERROR_INVALID;
    }
    (void)seen;
    /* Relax every edge: replace each angle by the congruent representative
     * (mod 90 degrees) nearest to its neighbour's angle. */
    for (iter = 0; iter < V; ++iter) {
        int changed = 0;
        for (i = 0; i < V; ++i) {
            for (j = 0; j < adj.neighbor_counts[i]; ++j) {
                uint32_t nb = adj.neighbors[i][j];
                float q = PI_F*0.5f;
                float a = out->angles[nb];
                float target = out->angles[i];
                float k = floorf((target - a)/q + 0.5f);
                float cand = a + k*q;
                if (fabsf(cand-a) > 1e-6f) {
                    out->angles[nb] = cand;
                    changed = 1;
                }
            }
        }
        if (!changed) break;
    }

    geomlib_vertex_adjacency_free(&adj);
    free(nrm); free(t1s); free(t2s);
    free(seen);
    return GEOMLIB_MESH_SUCCESS;
}

/* ---------------------------------------------------------------------------
 * Orientation field with parallel transport
 * ------------------------------------------------------------------------- */

geomlib_orientation_field geomlib_orientation_field_create(size_t count)
{
    geomlib_orientation_field f;
    f.directions = (geomlib_vec3 *)malloc((count ? count : 1) * sizeof(geomlib_vec3));
    f.frame_x = (geomlib_vec3 *)malloc((count ? count : 1) * sizeof(geomlib_vec3));
    f.frame_y = (geomlib_vec3 *)malloc((count ? count : 1) * sizeof(geomlib_vec3));
    f.count = count;
    if (!f.directions || !f.frame_x || !f.frame_y) {
        geomlib_orientation_field_free(&f);
        f.count = 0;
    }
    return f;
}

void geomlib_orientation_field_free(geomlib_orientation_field *f)
{
    if (!f) return;
    free(f->directions);
    free(f->frame_x);
    free(f->frame_y);
    f->directions = NULL;
    f->frame_x = NULL;
    f->frame_y = NULL;
    f->count = 0;
}

/* Deterministic tangent frame from a unit normal. */
static void frame_from_normal(geomlib_vec3 n, geomlib_vec3 *t1, geomlib_vec3 *t2)
{
    geomlib_vec3 ref = geomlib_vec3_create(1, 0, 0);
    if (fabsf(geomlib_vec3_dot(n, ref)) > 0.9f) ref = geomlib_vec3_create(0, 1, 0);
    geomlib_vec3 a = geomlib_vec3_sub(ref, geomlib_vec3_mul(n, geomlib_vec3_dot(ref, n)));
    if (geomlib_vec3_length(a) < 1e-6f) a = geomlib_vec3_create(1, 0, 0);
    *t1 = geomlib_vec3_normalize(a);
    *t2 = geomlib_vec3_cross(n, *t1);
}

/* Rotate v about unit axis by angle (Rodrigues). */
static geomlib_vec3 rotate_axis(geomlib_vec3 v, geomlib_vec3 axis, float angle)
{
    float c = cosf(angle), s = sinf(angle);
    geomlib_vec3 kxv = geomlib_vec3_cross(axis, v);
    float kdv = geomlib_vec3_dot(axis, v);
    return geomlib_vec3_add(
        geomlib_vec3_add(geomlib_vec3_mul(v, c), geomlib_vec3_mul(kxv, s)),
        geomlib_vec3_mul(axis, kdv * (1.0f - c)));
}

/* Transport angle from b's frame into a's frame along edge (a, b): rotating
 * b's t1 by this angle in a's frame gives the transported direction. */
static float transport_angle(const geomlib_vec3 *nrm, const geomlib_vec3 *t1s,
                             const geomlib_vec3 *t2s, const geomlib_vec3 *pos,
                             uint32_t a, uint32_t b)
{
    geomlib_vec3 nb = nrm[b], na = nrm[a];
    geomlib_vec3 axis = geomlib_vec3_cross(nb, na);
    float s = geomlib_vec3_length(axis);
    geomlib_vec3 t;
    (void)pos;
    /* Discrete Levi-Civita transport: the minimal rotation taking n_b to n_a
     * (about n_b x n_a). Falls back to projection for nearly parallel
     * normals, where the rotation is the identity anyway. */
    if (s > 1e-6f) {
        geomlib_vec3 k = geomlib_vec3_mul(axis, 1.0f / s);
        float phi = atan2f(s, geomlib_vec3_dot(nb, na));
        t = rotate_axis(t1s[b], k, phi);
    } else {
        t = geomlib_vec3_sub(t1s[b], geomlib_vec3_mul(na, geomlib_vec3_dot(t1s[b], na)));
    }
    t = geomlib_vec3_sub(t, geomlib_vec3_mul(na, geomlib_vec3_dot(t, na)));
    return atan2f(geomlib_vec3_dot(t, t2s[a]), geomlib_vec3_dot(t, t1s[a]));
}

/* Direction of a sum of face normals. Any sum but zero has one, however small
 * the faces are. */
static geomlib_vec3 unit_normal(geomlib_vec3 n)
{
    float l = geomlib_vec3_length(n), m;
    if (l > 1e-12f) return geomlib_vec3_mul(n, 1.0f / l);
    m = fmaxf(fabsf(n.x), fmaxf(fabsf(n.y), fabsf(n.z)));
    return m > 0.0f ? geomlib_vec3_normalize(geomlib_vec3_div(n, m)) : geomlib_vec3_create(0, 0, 1);
}

static int build_transport_frames(const geomlib_trimesh *mesh, double unit,
                                  geomlib_vec3 **nrm_out, geomlib_vec3 **t1_out,
                                  geomlib_vec3 **t2_out) {
    geomlib_vec3 *nrm, *t1s, *t2s;
    size_t V = mesh->vertex_count, i, f;
    nrm = (geomlib_vec3 *)calloc(V ? V : 1, sizeof(geomlib_vec3));
    t1s = (geomlib_vec3 *)malloc((V ? V : 1) * sizeof(geomlib_vec3));
    t2s = (geomlib_vec3 *)malloc((V ? V : 1) * sizeof(geomlib_vec3));
    if (!nrm || !t1s || !t2s) {
        free(nrm); free(t1s); free(t2s);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (f = 0; f < mesh->triangle_count; ++f) {
        uint32_t i0 = mesh->indices[3 * f], i1 = mesh->indices[3 * f + 1], i2 = mesh->indices[3 * f + 2];
        geomlib_vec3 p = scaled_vertex(mesh, unit, i0);
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(scaled_vertex(mesh, unit, i1), p),
                                            geomlib_vec3_sub(scaled_vertex(mesh, unit, i2), p));
        nrm[i0] = geomlib_vec3_add(nrm[i0], n);
        nrm[i1] = geomlib_vec3_add(nrm[i1], n);
        nrm[i2] = geomlib_vec3_add(nrm[i2], n);
    }
    for (i = 0; i < V; ++i) {
        nrm[i] = unit_normal(nrm[i]);
        frame_from_normal(nrm[i], &t1s[i], &t2s[i]);
    }
    *nrm_out = nrm;
    *t1_out = t1s;
    *t2_out = t2s;
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_transport_angle(const geomlib_trimesh *mesh, uint32_t a, uint32_t b,
                            float *angle_out)
{
    geomlib_vec3 *nrm, *t1s, *t2s;
    double unit;
    int rc;
    if (!mesh || !mesh->vertices || !mesh->indices || !angle_out || a >= mesh->vertex_count ||
        b >= mesh->vertex_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    rc = length_unit(mesh, &unit);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = build_transport_frames(mesh, unit, &nrm, &t1s, &t2s);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    *angle_out = transport_angle(nrm, t1s, t2s, mesh->vertices, a, b);
    free(nrm); free(t1s); free(t2s);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_transport_angles(const geomlib_trimesh *mesh, const uint32_t *from,
                             const uint32_t *to, size_t n, float *angles)
{
    geomlib_vec3 *nrm, *t1s, *t2s;
    double unit;
    size_t i;
    int rc;
    if (!mesh || !mesh->vertices || !mesh->indices) return GEOMLIB_MESH_ERROR_INVALID;
    if (n == 0) return GEOMLIB_MESH_SUCCESS;
    if (!from || !to || !angles) return GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < n; ++i)
        if (from[i] >= mesh->vertex_count || to[i] >= mesh->vertex_count)
            return GEOMLIB_MESH_ERROR_INVALID;
    rc = length_unit(mesh, &unit);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = build_transport_frames(mesh, unit, &nrm, &t1s, &t2s);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    for (i = 0; i < n; ++i)
        angles[i] = transport_angle(nrm, t1s, t2s, mesh->vertices, from[i], to[i]);
    free(nrm); free(t1s); free(t2s);
    return GEOMLIB_MESH_SUCCESS;
}

/* Mark vertices that lie on a boundary edge (odd edge count). */
static int cmp_u32_pair(const void *pa, const void *pb)
{
    const uint32_t *x = (const uint32_t *)pa;
    const uint32_t *y = (const uint32_t *)pb;
    if (x[0] != y[0]) return x[0] < y[0] ? -1 : 1;
    if (x[1] != y[1]) return x[1] < y[1] ? -1 : 1;
    return 0;
}

static uint8_t *boundary_vertices(const geomlib_trimesh *mesh)
{
    size_t nc = mesh->triangle_count * 3, i, n = 0;
    uint32_t *keys = (uint32_t *)malloc((nc ? 2 * nc : 2) * sizeof(uint32_t));
    uint8_t *isb = (uint8_t *)calloc(mesh->vertex_count ? mesh->vertex_count : 1, 1);
    if (!keys || !isb) { free(keys); free(isb); return NULL; }
    for (i = 0; i < nc; ++i) {
        uint32_t a = mesh->indices[i], b = mesh->indices[(i / 3) * 3 + ((i + 1) % 3)];
        if (a == b) continue; /* a triangle that repeats a vertex */
        keys[2 * n] = a < b ? a : b;
        keys[2 * n + 1] = a < b ? b : a;
        ++n;
    }
    qsort(keys, n, 2 * sizeof(uint32_t), cmp_u32_pair);
    for (i = 0; i < n;) {
        size_t j = i + 1;
        while (j < n && keys[2 * j] == keys[2 * i] && keys[2 * j + 1] == keys[2 * i + 1]) ++j;
        if ((j - i) & 1u) { isb[keys[2 * i]] = 1; isb[keys[2 * i + 1]] = 1; }
        i = j;
    }
    free(keys);
    return isb;
}

int geomlib_compute_orientation_field(const geomlib_trimesh *mesh,
                                      geomlib_orientation_field *out)
{
    return geomlib_orientation_field_internal(mesh, out, 0);
}

/* Solve A x = b by CG, or by factorization when `*factored` is set or CG fails.
 * The factors stay in `chol` for the next call and belong to the caller. */
static int field_solve(const geomlib_spmat *a, const double *b, double *x,
                       const geomlib_sparse_solve_params *sp, geomlib_cg_workspace *ws,
                       geomlib_chol *chol, int *factored)
{
    if (!*factored) {
        int rc = geomlib_solve_cg_sparse_ws(a, b, x, sp, ws);
        if (rc == GEOMLIB_SPARSE_SUCCESS || rc == GEOMLIB_SPARSE_ERROR_MEMORY) return rc;
        rc = geomlib_chol_factor(a, chol);
        if (rc != GEOMLIB_SPARSE_SUCCESS) return rc;
        *factored = 1;
    }
    geomlib_chol_solve(chol, b, x);
    return GEOMLIB_SPARSE_SUCCESS;
}

static int orient_neighbor_cmp(const void *a, const void *b)
{
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

/* Assemble directly in CSR after boundary seeding has used the original
 * neighbor order. Use one complex entry or a real 2x2 block per neighbor.
 * The adjacency lists contain one occurrence per incident triangle, so
 * repeated edges must retain their multiplicity in both blocks. */
static int orient_matrix(geomlib_vertex_adjacency *adj, size_t n, const geomlib_vec3 *pos,
                         const geomlib_vec3 *nrm, const geomlib_vec3 *t1s, const geomlib_vec3 *t2s,
                         const float *pull, geomlib_spmat *a, double **imag)
{
    const size_t stride = imag ? 1 : 2;
    size_t nnz = 0;
    for (size_t i = 0; i < n; ++i) {
        uint32_t *nb = adj->neighbors[i];
        size_t count = adj->neighbor_counts[i], distinct = 0;
        if (count > 1) qsort(nb, count, sizeof(*nb), orient_neighbor_cmp);
        size_t degree = 0;
        for (size_t k = 0; k < count; ++k) {
            if (nb[k] == i) continue;
            if (!degree || nb[k] != nb[degree - 1]) ++distinct;
            nb[degree++] = nb[k];
        }
        adj->neighbor_counts[i] = (uint32_t)degree;
        adj->face_counts[i] = (uint32_t)distinct;
        if (nnz > SIZE_MAX / sizeof(double) - stride ||
            distinct > (SIZE_MAX / sizeof(double) - nnz - stride) / (stride * stride))
            return GEOMLIB_MESH_ERROR_MEMORY;
        nnz += stride + stride * stride * distinct;
    }
    *a = geomlib_spmat_create(stride * n, stride * n, nnz);
    if (!a->rowptr) return GEOMLIB_MESH_ERROR_MEMORY;
    if (imag) {
        *imag = (double *)calloc(nnz, sizeof(double));
        if (!*imag) { geomlib_spmat_free(a); return GEOMLIB_MESH_ERROR_MEMORY; }
    }

    size_t at = 0;
    for (size_t i = 0; i < n; ++i) {
        size_t width = stride * adj->face_counts[i] + 1;
        for (size_t r = 0; r < stride; ++r) {
            a->rowptr[stride * i + r] = at;
            at += width;
        }
        /* Reuse the no-longer-needed face counts as row cursors. */
        adj->face_counts[i] = 0;
    }
    a->rowptr[stride * n] = at;
    for (size_t i = 0; i < n; ++i) {
        const uint32_t *nb = adj->neighbors[i];
        size_t count = adj->neighbor_counts[i];
        double diag = (double)count + (0.05 + (double)pull[i]);
        size_t off = adj->face_counts[i]++;
        for (size_t r = stride * i; r < stride * (i + 1); ++r) {
            size_t p = a->rowptr[r] + off;
            a->colidx[p] = (uint32_t)r;
            a->values[p] = diag;
        }
        /* Lower columns already arrived from earlier vertices. Emit
         * the upper block and its transpose together in column order. */
        for (size_t k = 0; k < count;) {
            uint32_t j = nb[k++];
            if (j <= i) continue;
            float angle = transport_angle(nrm, t1s, t2s, pos, (uint32_t)i, j);
            double c = cosf(4.0f * angle), s = sinf(4.0f * angle);
            double cc = c, ss = s;
            while (k < count && nb[k] == j) { cc += c; ss += s; ++k; }
            size_t u = adj->face_counts[i], v = adj->face_counts[j];
            if (imag) {
                size_t p = a->rowptr[i] + u, q = a->rowptr[j] + v;
                a->colidx[p] = j;
                a->colidx[q] = (uint32_t)i;
                a->values[p] = a->values[q] = -cc;
                (*imag)[p] = -ss;
                (*imag)[q] = ss;
                ++adj->face_counts[i];
                ++adj->face_counts[j];
                continue;
            }
            adj->face_counts[i] += 2;
            adj->face_counts[j] += 2;
            for (size_t r = 0; r < 2; ++r) {
                for (size_t t = 0; t < 2; ++t) {
                    size_t p = a->rowptr[2*i+r] + u + t;
                    size_t q = a->rowptr[2*j+t] + v + r;
                    a->colidx[p] = 2*j + (uint32_t)t;
                    a->colidx[q] = (uint32_t)(2*i+r);
                    a->values[p] = a->values[q] = r == t ? -cc : r == 0 ? ss : -ss;
                }
            }
        }
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Native scratch files only. Keep separate names for a real fallback and a
 * packed solve. A failed diagnostic must not change the numerical result. */
static FILE *orient_dump(const char *prefix, const geomlib_spmat *a, const double *imag)
{
    char path[4096];
    const char *type = imag ? "packed" : "real";
    FILE *f;
    int ok, n = snprintf(path, sizeof(path), "%s.%s.matrix", prefix, type);
    if (n < 0 || (size_t)n >= sizeof(path)) return NULL;
    f = fopen(path, "wb");
    if (!f) return NULL;
    ok = fwrite(&a->nrows, sizeof(size_t), 1, f) == 1 &&
         fwrite(&a->nnz, sizeof(size_t), 1, f) == 1 &&
         fwrite(a->rowptr, sizeof(size_t), a->nrows + 1, f) == a->nrows + 1 &&
         fwrite(a->colidx, sizeof(uint32_t), a->nnz, f) == a->nnz &&
         fwrite(a->values, sizeof(double), a->nnz, f) == a->nnz &&
         (!imag || fwrite(imag, sizeof(double), a->nnz, f) == a->nnz);
    if (fclose(f) || !ok) return NULL;
    n = snprintf(path, sizeof(path), "%s.%s.rhs", prefix, type);
    if (n < 0 || (size_t)n >= sizeof(path)) return NULL;
    return fopen(path, "wb");
}

static double orient_time(int enabled)
{
    struct timespec now;
    if (!enabled || !timespec_get(&now, TIME_UTC)) return 0.0;
    return (double)now.tv_sec + now.tv_nsec * 1e-9;
}

static int orientation_field(const geomlib_trimesh *mesh, geomlib_orientation_field *out,
                             int direct, int packed, int steps)
{
    size_t V, i;
    geomlib_vec3 *nrm = NULL, *t1s = NULL, *t2s = NULL;
    float *theta = NULL, *seed = NULL, *pull = NULL;
    uint8_t *isb = NULL;
    geomlib_vertex_adjacency adj = {0};
    geomlib_vec3 *hint;
    double unit;
    int rc = GEOMLIB_MESH_SUCCESS;

    if (!mesh || !out || !mesh->vertices || !mesh->indices || mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    rc = length_unit(mesh, &unit);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    V = mesh->vertex_count;
    if (!out->directions || out->count < V) {
        geomlib_orientation_field_free(out);
        *out = geomlib_orientation_field_create(V);
        if (!out->directions) return GEOMLIB_MESH_ERROR_MEMORY;
    }
    out->count = V;

    rc = build_transport_frames(mesh, unit, &nrm, &t1s, &t2s);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    theta = (float *)calloc(V, sizeof(float));
    seed = (float *)calloc(V, sizeof(float));
    pull = (float *)calloc(V, sizeof(float));
    if (!theta || !seed || !pull) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }

    /* Seed from the bending along the edges. The normals of a mesh that needs
     * scaling may have been lost to the range of float. */
    if (mesh->normals) {
        hint = (geomlib_vec3 *)malloc((V ? V : 1) * sizeof(geomlib_vec3));
        rc = hint ? layout_directions(mesh, unit, unit == 1.0 ? mesh->normals : nrm, hint)
                  : GEOMLIB_MESH_ERROR_MEMORY;
        for (i = 0; i < V && rc == GEOMLIB_MESH_SUCCESS; ++i) {
            geomlib_vec3 d = hint[i];
            if (!(geomlib_vec3_length(d) >= 1e-6f)) continue;
            seed[i] = wrap90(atan2f(geomlib_vec3_dot(d, t2s[i]), geomlib_vec3_dot(d, t1s[i])));
            pull[i] = 0.05f;
        }
        free(hint);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }

    /* Boundary vertices align with their boundary edge. */
    isb = boundary_vertices(mesh);
    adj = geomlib_build_vertex_adjacency(mesh);
    if (!isb || !adj.neighbor_counts) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < V; ++i) {
        size_t k;
        if (!isb[i]) continue;
        for (k = 0; k < adj.neighbor_counts[i]; ++k) {
            uint32_t nb = adj.neighbors[i][k];
            if (nb == i || !isb[nb]) continue;
            geomlib_vec3 d = geomlib_vec3_sub(scaled_vertex(mesh, unit, nb),
                                              scaled_vertex(mesh, unit, (uint32_t)i));
            seed[i] = wrap90(atan2f(geomlib_vec3_dot(d, t2s[i]), geomlib_vec3_dot(d, t1s[i])));
            pull[i] = 0.5f;
            break;
        }
    }
    for (i = 0; i < V; ++i) theta[i] = seed[i];

    /* Smooth the field in the complex representation psi = exp(i 4 theta),
     * where the 90-degree ambiguity is gone and smoothness is linear:
     *
     *     min sum_edges |psi_b - R(4 dab) psi_a|^2 + mu sum_i |psi_i - seed_i|^2.
     *
     * The normal equations are SPD (mu > 0) and are solved with CG; psi is
     * then normalized back to unit length. This replaces the former angle
     * Jacobi iteration, which could stall in rough local minima. */
    {
        int profile = getenv("FQ_PROFILE") != NULL, completed = 0;
        double start, assemble_time, factor_time = 0.0, solve_time = 0.0;
        size_t nnz;
        const char *dump = getenv("FQ_ORIENT_DUMP");
        FILE *capture = NULL;
        geomlib_spmat A = {0};
        geomlib_sparse_solve_params sp = geomlib_sparse_solve_params_default();
        double *rhs = NULL, *x = NULL;
        geomlib_chol chol;
        geomlib_mg *mg = NULL;
        int factored = 0;
        double *imag = NULL;
        start = orient_time(profile);
        rc = orient_matrix(&adj, V, mesh->vertices, nrm, t1s, t2s, pull, &A, packed ? &imag : NULL);
        assemble_time = orient_time(profile) - start;
        nnz = A.nnz;
        if (rc != GEOMLIB_MESH_SUCCESS) goto orient_cleanup;
        if (dump && *dump) {
            capture = orient_dump(dump, &A, imag);
            if (!capture) fprintf(stderr, "fq: orientation dump failed\n");
        }
        geomlib_vertex_adjacency_free(&adj);
        free(nrm); nrm = NULL;
        free(isb); isb = NULL;
        if (packed) {
            start = orient_time(profile);
            if (geomlib_mg_enabled()) mg = geomlib_mg_take(&A, &imag);
            if (!mg)
                factored = geomlib_chol_factor_hermitian_take(&A, &imag, 1, &chol) == GEOMLIB_SPARSE_SUCCESS;
            factor_time += orient_time(profile) - start;
            free(imag);
            geomlib_spmat_free(&A);
            if (!mg && !factored) { rc = GEOMLIB_MESH_ERROR_INVALID; goto orient_cleanup; }
        }
        rhs = (double *)malloc(2 * V * sizeof(double));
        x = (double *)calloc(2 * V, sizeof(double));
        if (!rhs || !x) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto orient_cleanup; }
        for (i = 0; i < V; ++i) {
            double mu = 0.05 + (double)pull[i];
            rhs[2 * i] = mu * cos(4.0 * (double)seed[i]);
            rhs[2 * i + 1] = mu * sin(4.0 * (double)seed[i]);
        }
        sp.tolerance = 1e-6;
        /* Power iteration psi <- normalize((Lc + mu)^-1 mu psi). It converges
         * to the smoothest unit field allowed by the connection, i.e. the
         * smallest eigenvector of the connection Laplacian. */
        {
            double *psi = (double *)malloc(2 * V * sizeof(double));
            geomlib_cg_workspace cgws;
            int it;
            memset(&cgws, 0, sizeof(cgws));
            if (!psi) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto orient_cleanup; }
            for (i = 0; i < V; ++i) {
                psi[2 * i] = cos(4.0 * (double)seed[i]);
                psi[2 * i + 1] = sin(4.0 * (double)seed[i]);
            }
            /* The matrix is fixed across the iteration, so one factorization
             * serves every step. */
            if (direct && !mg && !factored) {
                start = orient_time(profile);
                factored = geomlib_chol_factor(&A, &chol) == GEOMLIB_SPARSE_SUCCESS;
                factor_time += orient_time(profile) - start;
            }
            for (it = 0; it < steps; ++it) {
                double maxd = 0.0;
                if (capture && (fwrite(&it, sizeof(it), 1, capture) != 1 ||
                                fwrite(rhs, sizeof(double), 2 * V, capture) != 2 * V)) {
                    fprintf(stderr, "fq: orientation RHS write failed\n");
                    fclose(capture);
                    capture = NULL;
                }
                start = orient_time(profile);
                if (mg) {
                    rc = geomlib_mg_solve(mg, rhs, x, 1e-8, 64);
                    if (rc != GEOMLIB_SPARSE_SUCCESS) {
                        rc = geomlib_mg_recover(&mg, &chol, x);
                        factored = rc == GEOMLIB_SPARSE_SUCCESS;
                    }
                } else {
                    rc = field_solve(&A, rhs, x, &sp, &cgws, &chol, &factored);
                }
                solve_time += orient_time(profile) - start;
                /* The directions reached so far are valid. */
                if (rc != GEOMLIB_SPARSE_SUCCESS) break;
                for (i = 0; i < V; ++i) {
                    double nx = x[2 * i], ny = x[2 * i + 1];
                    double len = sqrt(nx * nx + ny * ny);
                    double dr, di;
                    if (len < 1e-12) { nx = psi[2 * i]; ny = psi[2 * i + 1]; len = 1.0; }
                    nx /= len; ny /= len;
                    dr = fabs(nx - psi[2 * i]);
                    di = fabs(ny - psi[2 * i + 1]);
                    if (dr + di > maxd) maxd = dr + di;
                    psi[2 * i] = nx; psi[2 * i + 1] = ny;
                }
                ++completed;
                if (maxd < 1e-7) break;
                /* Retain the previous unnormalized solution as the CG warm start. */
                for (i = 0; i < V; ++i) {
                    double mu = 0.05 + (double)pull[i];
                    rhs[2 * i] = mu * psi[2 * i];
                    rhs[2 * i + 1] = mu * psi[2 * i + 1];
                }
            }
            if (profile) {
                size_t fnz = factored ? chol.lp[chol.n] : 0;
                fprintf(stderr, "fq orient: V=%zu nnz=%zu assemble_s=%.4f factor_s=%.4f factor_nnz=%zu iters=%d solve_s=%.4f packed=%d mg=%d\n",
                        V, nnz, assemble_time, factor_time, fnz, completed, solve_time, packed, mg != NULL);
            }
            for (i = 0; i < V; ++i) theta[i] = 0.25f * atan2f((float)psi[2 * i + 1], (float)psi[2 * i]);
            geomlib_cg_workspace_free(&cgws);
            free(psi);
        }
        if (packed && rc != GEOMLIB_SPARSE_SUCCESS) rc = GEOMLIB_MESH_ERROR_INVALID;
        else rc = rc == GEOMLIB_SPARSE_ERROR_MEMORY ? GEOMLIB_MESH_ERROR_MEMORY : GEOMLIB_MESH_SUCCESS;
orient_cleanup:
        if (capture && fclose(capture)) fprintf(stderr, "fq: orientation RHS close failed\n");
        geomlib_mg_free(mg);
        if (factored) geomlib_chol_free(&chol);
        geomlib_spmat_free(&A);
        free(rhs); free(x);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }

    for (i = 0; i < V; ++i) {
        out->directions[i] = geomlib_vec3_add(geomlib_vec3_mul(t1s[i], cosf(theta[i])),
                                              geomlib_vec3_mul(t2s[i], sinf(theta[i])));
        out->frame_x[i] = t1s[i];
        out->frame_y[i] = t2s[i];
    }

done:
    if (adj.neighbor_counts) geomlib_vertex_adjacency_free(&adj);
    free(nrm); free(t1s); free(t2s); free(theta); free(seed); free(pull);
    free(isb);
    return rc;
}

static int orientation_solve(const geomlib_trimesh *mesh, geomlib_orientation_field *out,
                             int direct, int packed_steps)
{
    /* Avoid keeping a second, real matrix during factorization. Rebuild
     * it only when the packed solve fails, preserving the CG fallback. */
    if (direct && mesh && mesh->vertex_count >= 4096 &&
        orientation_field(mesh, out, direct, 1, packed_steps) == GEOMLIB_MESH_SUCCESS)
        return GEOMLIB_MESH_SUCCESS;
    return orientation_field(mesh, out, direct, 0, 50);
}

int geomlib_orientation_field_internal(const geomlib_trimesh *mesh,
                                       geomlib_orientation_field *out,
                                       int direct)
{
    /* Only closed direct field solves use the shorter power iteration. */
    return orientation_solve(mesh, out, direct, 25);
}

/* ---------------------------------------------------------------------------
 * MIQ-style refinement: integer matching, index repair, angle lift
 *
 * The power iteration above finds the smoothest unit field, but leaves its
 * singularities wherever the topology forces them plus wherever the roughness
 * creates spurious pairs. The refinement works on the lift:
 *
 *   1. per-edge integer matching k_e: theta_b + T_ab - theta_a ~ (pi/2) k_e;
 *   2. per-vertex real index r_v = K_v + H_v, where K_v is the circulation of
 *      k around v and H_v = 2 * angle_defect / pi is the transport holonomy in
 *      quarter-turn units (sum_v r_v = 4 * chi on a closed mesh);
 *   3. index-consistent rounding q_v = integer near r_v with sum q = 4 * chi
 *      (independent rounding loses the Euler charge);
 *   4. cancel +/- pairs: add -1 to k along a shortest path from a positive to
 *      a negative index vertex (K changes by -1/+1 at the ends only);
 *   5. least-squares lift: min sum_e (theta_b - theta_a - c_e)^2 with the fixed
 *      matching, c_e = (pi/2) k_e - T_ab, then psi = exp(i 4 theta).
 *
 * Step 5 is a convex sparse solve, so unlike the power iteration it cannot
 * stall in a local minimum; the integer matching decides the singularity set.
 * ------------------------------------------------------------------------- */

/* Corner angle sum per vertex (for the angle defect). */
static void corner_angle_sums(const geomlib_trimesh *m, double unit, double *sum)
{
    size_t f;
    for (f = 0; f < m->triangle_count; ++f)
        for (int c = 0; c < 3; ++c) {
            uint32_t i0 = m->indices[3 * f + c];
            uint32_t i1 = m->indices[3 * f + (c + 1) % 3];
            uint32_t i2 = m->indices[3 * f + (c + 2) % 3];
            geomlib_vec3 p = scaled_vertex(m, unit, i0);
            geomlib_vec3 a = geomlib_vec3_sub(scaled_vertex(m, unit, i1), p);
            geomlib_vec3 b = geomlib_vec3_sub(scaled_vertex(m, unit, i2), p);
            float la = geomlib_vec3_length(a), lb = geomlib_vec3_length(b);
            float cs = la > 0.0f && lb > 0.0f ? geomlib_vec3_dot(a, b) / (la * lb) : 1.0f;
            cs = cs > 1.0f ? 1.0f : (cs < -1.0f ? -1.0f : cs);
            sum[i0] += acos((double)cs);
        }
}

/* Per-vertex connection data: unique edges, vertex adjacency, transport,
 * integer matching, holonomy and index. */
typedef struct orient_conn {
    size_t V, ne;
    uint32_t *ea, *eb;      /* unique undirected edge endpoints */
    uint32_t *voff, *nb;    /* vertex adjacency (voff[v] .. voff[v+1]) */
    uint32_t *cnt;         /* per-vertex slot count (= voff step) */
    float *T;              /* transport from eb's frame into ea's frame */
    int32_t *kdir;         /* matching per directed slot (antisymmetric) */
    double *holo;          /* quarter-turn holonomy per vertex */
    int32_t *q;            /* index per vertex (consistent-rounded) */
    geomlib_vec3 *nrm, *t1s, *t2s; /* per-vertex frames */
} orient_conn;

static void orient_conn_free(orient_conn *c)
{
    free(c->ea); free(c->eb); free(c->voff); free(c->nb); free(c->cnt);
    free(c->T); free(c->kdir); free(c->holo); free(c->q);
    free(c->nrm); free(c->t1s); free(c->t2s);
    memset(c, 0, sizeof(*c));
}

/* Field angle per vertex in its own frame. */
static void orient_theta(const orient_conn *c, const geomlib_orientation_field *field,
                         float *theta)
{
    size_t v;
    for (v = 0; v < c->V; ++v)
        theta[v] = atan2f(geomlib_vec3_dot(field->directions[v], c->t2s[v]),
                         geomlib_vec3_dot(field->directions[v], c->t1s[v]));
}

/* Recompute the integer matching from the angles. */
static void orient_matching(orient_conn *c, const float *theta)
{
    size_t k, s;
    for (k = 0; k < c->ne; ++k) {
        uint32_t a = c->ea[k], b = c->eb[k];
        uint32_t sa = c->voff[a], sb = c->voff[b];
        float d = theta[b] + c->T[k] - theta[a]; /* b's angle in a's frame */
        int32_t kk = (int32_t)lroundf(2.0f * d / (float)PI_F);
        for (s = 0; s < c->cnt[a]; ++s)
            if (c->nb[c->voff[a] + s] == b) { sa = c->voff[a] + s; break; }
        for (s = 0; s < c->cnt[b]; ++s)
            if (c->nb[c->voff[b] + s] == a) { sb = c->voff[b] + s; break; }
        c->kdir[sa] = kk;
        c->kdir[sb] = -kk;
    }
}

typedef struct orient_remainder {
    double fraction;
    uint32_t vertex;
} orient_remainder;

static int orient_remainder_cmp(const void *pa, const void *pb)
{
    const orient_remainder *a = (const orient_remainder *)pa;
    const orient_remainder *b = (const orient_remainder *)pb;
    if (a->fraction != b->fraction) return a->fraction > b->fraction ? -1 : 1;
    return (a->vertex > b->vertex) - (a->vertex < b->vertex);
}

/* Recompute the index: r_v = K_v + H_v, then carry the 4*chi charge with a
 * largest-remainder rounding. */
static void orient_round_index(orient_conn *c, int64_t expect)
{
    size_t v, j;
    orient_remainder *frac = (orient_remainder *)calloc(c->V ? c->V : 1, sizeof(*frac));
    int64_t sum = 0;
    if (!frac) return;
    for (v = 0; v < c->V; ++v) {
        int64_t K = 0;
        double r;
        for (j = 0; j < c->cnt[v]; ++j) K += c->kdir[c->voff[v] + j];
        r = (double)K + c->holo[v];
        c->q[v] = (int32_t)floor(r);
        frac[v].fraction = r - (double)c->q[v];
        frac[v].vertex = (uint32_t)v;
        sum += c->q[v];
    }
    sum = expect - sum;
    /* Repeated maxima cost O(V^2) on a noisy scan. Rank once, breaking
     * equal remainders by the same first-vertex rule as the small case. */
    if (sum > 16) {
        qsort(frac, c->V, sizeof(*frac), orient_remainder_cmp);
        for (v = 0; v < c->V && (int64_t)v < sum; ++v) ++c->q[frac[v].vertex];
    } else while (sum > 0) {
        size_t best = 0;
        for (v = 1; v < c->V; ++v)
            if (frac[v].fraction > frac[best].fraction) best = v;
        if (frac[best].fraction < 0.0) break;
        c->q[best] += 1;
        frac[best].fraction = -1.0;
        --sum;
    }
    free(frac);
}

/* Build the connection from a field and derive its index. */
static int orient_conn_build(const geomlib_trimesh *m,
                             const geomlib_orientation_field *field,
                             orient_conn *c)
{
    size_t i, j, n = 0, cap = 3 * m->triangle_count;
    uint32_t *pairs = NULL;
    float *theta = NULL;
    uint8_t *isb = NULL;
    int64_t expect;
    double unit;
    int rc = length_unit(m, &unit);

    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    memset(c, 0, sizeof(*c));
    c->V = m->vertex_count;
    pairs = (uint32_t *)malloc((cap ? 2 * cap : 2) * sizeof(uint32_t));
    if (!pairs) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < m->triangle_count; ++i)
        for (j = 0; j < 3; ++j) {
            uint32_t a = m->indices[3 * i + j], b = m->indices[3 * i + (j + 1) % 3];
            pairs[2 * n] = a < b ? a : b;
            pairs[2 * n + 1] = a < b ? b : a;
            ++n;
        }
    qsort(pairs, n, 2 * sizeof(uint32_t), cmp_u32_pair);
    for (i = 0; i < n;) {
        size_t e = i + 1;
        while (e < n && pairs[2 * e] == pairs[2 * i] && pairs[2 * e + 1] == pairs[2 * i + 1]) ++e;
        pairs[2 * c->ne] = pairs[2 * i];
        pairs[2 * c->ne + 1] = pairs[2 * i + 1];
        ++c->ne;
        i = e;
    }
    c->ea = (uint32_t *)malloc((c->ne ? c->ne : 1) * sizeof(uint32_t));
    c->eb = (uint32_t *)malloc((c->ne ? c->ne : 1) * sizeof(uint32_t));
    c->cnt = (uint32_t *)calloc(c->V ? c->V : 1, sizeof(uint32_t));
    c->voff = (uint32_t *)malloc((c->V + 1) * sizeof(uint32_t));
    if (!c->ea || !c->eb || !c->cnt || !c->voff) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < c->ne; ++i) { c->ea[i] = pairs[2 * i]; c->eb[i] = pairs[2 * i + 1]; }
    for (i = 0; i < c->ne; ++i) { c->cnt[c->ea[i]]++; c->cnt[c->eb[i]]++; }
    c->voff[0] = 0;
    for (i = 0; i < c->V; ++i) c->voff[i + 1] = c->voff[i] + c->cnt[i];
    c->nb = (uint32_t *)malloc((c->voff[c->V] ? c->voff[c->V] : 1) * sizeof(uint32_t));
    if (!c->nb) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    memset(c->cnt, 0, c->V * sizeof(uint32_t));
    for (i = 0; i < c->ne; ++i) {
        c->nb[c->voff[c->ea[i]] + c->cnt[c->ea[i]]++] = c->eb[i];
        c->nb[c->voff[c->eb[i]] + c->cnt[c->eb[i]]++] = c->ea[i];
    }
    c->T = (float *)malloc((c->ne ? c->ne : 1) * sizeof(float));
    c->kdir = (int32_t *)calloc(c->voff[c->V] ? c->voff[c->V] : 1, sizeof(int32_t));
    c->q = (int32_t *)calloc(c->V ? c->V : 1, sizeof(int32_t));
    c->holo = (double *)calloc(c->V ? c->V : 1, sizeof(double));
    theta = (float *)malloc(c->V * sizeof(float));
    if (!c->T || !c->kdir || !c->q || !c->holo || !theta) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    rc = geomlib_transport_angles(m, c->ea, c->eb, c->ne, c->T);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = build_transport_frames(m, unit, &c->nrm, &c->t1s, &c->t2s);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    orient_theta(c, field, theta);
    /* Holonomy H_v = 2 * angle_defect / pi (quarter-turn units). */
    corner_angle_sums(m, unit, c->holo);
    isb = boundary_vertices(m);
    for (i = 0; i < c->V; ++i) {
        double D = (isb && isb[i] ? (double)PI_F : 2.0 * (double)PI_F) - c->holo[i];
        c->holo[i] = 2.0 * D / (double)PI_F;
    }
    orient_matching(c, theta);
    expect = 4 * ((int64_t)c->V - (int64_t)c->ne + (int64_t)m->triangle_count);
    /* The holonomy sign is geometric, but the matching sign depends on the
     * transport convention: pick the sign whose index sum is closest to
     * 4*chi (the true real-valued sum is exactly 4*chi). */
    {
        int64_t s1 = 0, s2 = 0;
        for (i = 0; i < c->V; ++i) {
            int64_t K = 0;
            for (j = 0; j < c->cnt[i]; ++j) K += c->kdir[c->voff[i] + j];
            s1 += (int64_t)llround((double)K + c->holo[i]);
            s2 += (int64_t)llround((double)K - c->holo[i]);
        }
        if (llabs(s2 - expect) < llabs(s1 - expect))
            for (i = 0; i < c->V; ++i) c->holo[i] = -c->holo[i];
    }
    orient_round_index(c, expect);
done:
    free(pairs);
    free(theta);
    free(isb);
    if (rc != GEOMLIB_MESH_SUCCESS) orient_conn_free(c);
    return rc;
}

int geomlib_orientation_field_index(const geomlib_trimesh *mesh,
                                    const geomlib_orientation_field *field,
                                    int32_t **index_out)
{
    orient_conn c;
    int rc;
    if (!mesh || !field || !index_out || field->count != mesh->vertex_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    rc = orient_conn_build(mesh, field, &c);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    *index_out = (int32_t *)malloc((c.V ? c.V : 1) * sizeof(int32_t));
    if (*index_out) {
        memcpy(*index_out, c.q, c.V * sizeof(int32_t));
    } else {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
    }
    orient_conn_free(&c);
    return rc;
}

/* Integer cycle search: flipping the matching by +/-1 around a fundamental
 * cycle of the vertex graph preserves every vertex circulation (so the index
 * set is untouched) and changes the lift residual r_e by -/+ pi/2 per cycle
 * edge. Accept the best move while it lowers sum r_e^2: the exact integer
 * improvement over the greedy repair within the 1-exchange neighbourhood.
 * A cycle is the non-tree edge a->b plus the tree path b -> LCA -> a. */
static void orient_cycle_search(orient_conn *c, const float *theta, int rounds)
{
    size_t V = c->V, nn = c->voff[V];
    uint32_t *slot_edge = (uint32_t *)malloc((nn ? nn : 1) * sizeof(uint32_t));
    uint32_t *slot_rev = (uint32_t *)malloc((nn ? nn : 1) * sizeof(uint32_t));
    uint32_t *slot_vert = (uint32_t *)malloc((nn ? nn : 1) * sizeof(uint32_t));
    uint32_t *parent = (uint32_t *)malloc((V ? V : 1) * sizeof(uint32_t));
    uint32_t *queue = (uint32_t *)malloc((V ? V : 1) * sizeof(uint32_t));
    uint32_t *mark = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    uint32_t *cyc = (uint32_t *)malloc((2 * V + 1) * sizeof(uint32_t));
    uint32_t *best_cyc = (uint32_t *)malloc((2 * V + 1) * sizeof(uint32_t));
    int64_t *k0 = (int64_t *)calloc(V ? V : 1, sizeof(int64_t));
    double q2 = (double)PI_F * (double)PI_F / 4.0;
    double energy0 = 0.0, energy1 = 0.0, last_best = 0.0;
    uint32_t stamp = 0;
    size_t i, k, j;
    int round, applied = 0, bad = 0;
    if (!slot_edge || !slot_rev || !slot_vert || !parent || !queue || !mark || !cyc ||
        !best_cyc || !k0) {
        free(slot_edge); free(slot_rev); free(slot_vert); free(parent);
        free(queue); free(mark); free(cyc); free(best_cyc); free(k0);
        return;
    }
    for (i = 0; i < V; ++i) {
        for (j = c->voff[i]; j < c->voff[i + 1]; ++j) {
            slot_vert[j] = (uint32_t)i;
            k0[i] += c->kdir[j];
        }
    }
    {
        /* Initial energy of the lift residual. */
        for (k = 0; k < c->ne; ++k) {
            uint32_t a = c->ea[k], b = c->eb[k], sl;
            double r;
            for (sl = c->voff[a]; sl < c->voff[a + 1]; ++sl)
                if (c->nb[sl] == b) break;
            r = (double)theta[b] - (double)theta[a] -
                (((double)PI_F / 2.0) * (double)c->kdir[sl] - (double)c->T[k]);
            energy0 += r * r;
        }
    }
    for (k = 0; k < c->ne; ++k) {
        uint32_t a = c->ea[k], b = c->eb[k], s, sa = UINT32_MAX, sb = UINT32_MAX;
        for (s = c->voff[a]; s < c->voff[a + 1]; ++s)
            if (c->nb[s] == b) { sa = s; break; }
        for (s = c->voff[b]; s < c->voff[b + 1]; ++s)
            if (c->nb[s] == a) { sb = s; break; }
        if (sa == UINT32_MAX || sb == UINT32_MAX) continue;
        slot_edge[sa] = slot_edge[sb] = (uint32_t)k;
        slot_rev[sa] = sb;
        slot_rev[sb] = sa;
    }
    /* Each fundamental cycle consists of a chord and two tree paths.
     * The tree is fixed. Cache lengths and screen out losing cycles
     * using root-to-vertex residual sums, then score contenders in the
     * original traversal order. */
    double *prefix = V >= 4096 ? malloc(V * sizeof(*prefix)) : NULL;
    uint32_t *length = prefix ? malloc(c->ne * sizeof(*length)) : NULL;
    size_t tail = 0;
    for (i = 0; i < V; ++i) parent[i] = UINT32_MAX;
    if (V) {
        parent[0] = 0;
        queue[tail++] = 0;
    }
    for (size_t head = 0; head < tail; ++head) {
        uint32_t x = queue[head];
        for (j = c->voff[x]; j < c->voff[x + 1]; ++j) {
            uint32_t y = c->nb[j];
            if (parent[y] != UINT32_MAX) continue;
            parent[y] = x;
            queue[tail++] = y;
        }
    }
    for (round = 0; round < rounds; ++round) {
        size_t best_n = 0;
        double best = -1e-12;
        int best_sign = 0;
        if (length && round) {
            prefix[0] = 0;
            for (i = 1; i < tail; ++i) {
                uint32_t x = queue[i], y = parent[x];
                for (j = c->voff[y]; j < c->voff[y + 1]; ++j)
                    if (c->nb[j] == x) break;
                uint32_t e = slot_edge[j];
                double turn = y == c->ea[e] ? c->T[e] : -c->T[e];
                prefix[x] = prefix[y] + turn - ((double)PI_F / 2.0) * c->kdir[j];
            }
        }
        for (k = 0; k < c->ne; ++k) {
            uint32_t a = c->ea[k], b = c->eb[k], x, lca;
            size_t nc = 0, t;
            double sr = 0.0;
            if (parent[a] == b || parent[b] == a) continue; /* tree edge */
            if (parent[a] == UINT32_MAX || parent[b] == UINT32_MAX) continue;
            if (length && round) {
                /* The theta terms telescope. Leave a margin for rounding. */
                for (j = c->voff[a]; j < c->voff[a + 1]; ++j)
                    if (c->nb[j] == b) break;
                double sum = prefix[a] - prefix[b] + c->T[k] - ((double)PI_F / 2.0) * c->kdir[j];
                if (length[k] * q2 - (double)PI_F * fabs(sum) > best + 1e-6) continue;
            }
            ++stamp;
            for (x = a;; x = parent[x]) { mark[x] = stamp; if (parent[x] == x) break; }
            for (x = b; mark[x] != stamp; x = parent[x]) {}
            lca = x;
            /* Cycle edges, each in the loop direction: a->b, b->...->lca,
             * lca->...->a (the last enumerated upward from a, recording the
             * downward direction). Order does not matter for the sum. */
            {
                uint32_t sl;
                for (sl = c->voff[a]; sl < c->voff[a + 1]; ++sl)
                    if (c->nb[sl] == b) break;
                if (nc < 2 * V) cyc[nc++] = sl;
            }
            for (x = b; x != lca; x = parent[x]) {
                uint32_t sl;
                for (sl = c->voff[x]; sl < c->voff[x + 1]; ++sl)
                    if (c->nb[sl] == parent[x]) break;
                if (nc < 2 * V) cyc[nc++] = sl;
            }
            for (x = a; x != lca; x = parent[x]) {
                uint32_t sl, row = parent[x];
                for (sl = c->voff[row]; sl < c->voff[row + 1]; ++sl)
                    if (c->nb[sl] == x) break;
                if (nc < 2 * V) cyc[nc++] = sl;
            }
            if (length && !round) length[k] = (uint32_t)nc;
            for (t = 0; t < nc; ++t) {
                uint32_t sl = cyc[t], xx = slot_vert[sl], yy = c->nb[sl], e = slot_edge[sl];
                double Td = (xx == c->ea[e]) ? (double)c->T[e] : -(double)c->T[e];
                sr += (double)theta[yy] - (double)theta[xx] -
                      (((double)PI_F / 2.0) * (double)c->kdir[sl] - Td);
            }
            if (fabs(sr) * (double)PI_F > (double)nc * q2 + 1e-12) {
                double dE = -(double)PI_F * fabs(sr) + (double)nc * q2;
                if (dE < best) {
                    best = dE;
                    best_sign = sr > 0 ? 1 : -1;
                    best_n = nc;
                    memcpy(best_cyc, cyc, nc * sizeof(uint32_t));
                }
            }
        }
        last_best = best;
        if (best_sign == 0) break;
        for (j = 0; j < best_n; ++j) {
            c->kdir[best_cyc[j]] += best_sign;
            c->kdir[slot_rev[best_cyc[j]]] -= best_sign;
        }
        ++applied;
    }
    for (i = 0; i < V; ++i) {
        int64_t K = 0;
        for (j = c->voff[i]; j < c->voff[i + 1]; ++j) K += c->kdir[j];
        if (K != k0[i]) ++bad;
    }
    for (k = 0; k < c->ne; ++k) {
        uint32_t a = c->ea[k], b = c->eb[k], sl;
        double r;
        for (sl = c->voff[a]; sl < c->voff[a + 1]; ++sl)
            if (c->nb[sl] == b) break;
        r = (double)theta[b] - (double)theta[a] -
            (((double)PI_F / 2.0) * (double)c->kdir[sl] - (double)c->T[k]);
        energy1 += r * r;
    }
    if (getenv("FQ_DEBUG")) {
        /* Min-cost-flow optimality certificate: the last round found no
         * negative cycle, i.e. the integer subproblem is solved exactly. */
        fprintf(stderr,
                "miq: cycle moves applied=%d circulation-changed=%d "
                "energy=%.6g->%.6g min-cycle-dE=%.3g\n",
                applied, bad, energy0, energy1, last_best);
    }
    free(length); free(prefix);
    free(slot_edge);
    free(slot_rev);
    free(slot_vert);
    free(parent);
    free(queue);
    free(mark);
    free(cyc);
    free(best_cyc);
    free(k0);
}

/* Pick |4 chi| unit cones (sign from chi) at the vertices with the largest
 * holonomy. FQ_CONE_INTERIOR restricts candidates to interior valence 4-6
 * vertices (plan Phase 1 step 4). Measured negative: the sphere's chosen cones
 * were already interior valence 4-6 (identical field energy), while the disk
 * got worse (MIQ energy 21.8 -> 36.6, rough edges 120 -> 237), so the
 * restriction stays opt-in. */
static void orient_pick_cones(const geomlib_trimesh *mesh, const orient_conn *c,
                              int32_t sign, size_t ncone, int32_t *target, int interior)
{
    uint8_t *chosen = (uint8_t *)calloc(c->V ? c->V : 1, 1);
    uint8_t *isb = boundary_vertices(mesh);
    int restricted = interior || getenv("FQ_CONE_INTERIOR") != NULL;
    int use_q = getenv("FQ_CONE_INDEX") ? 1 : 0;
    size_t t, i;
    if (!chosen) { free(isb); return; }
    for (t = 0; t < ncone; ++t) {
        size_t pick = SIZE_MAX;
        double best = -1.0;
        for (i = 0; i < c->V; ++i) {
            double score;
            if (chosen[i]) continue;
            if (restricted && isb && isb[i]) continue;
            if (restricted && (c->cnt[i] < 4 || c->cnt[i] > 6)) continue;
            /* FQ_CONE_INDEX scores by the repaired rounded index (the field's
             * own charge) instead of the raw holonomy. */
            score = use_q ? fabs((double)c->q[i]) : fabs(c->holo[i]);
            if (score > best) { best = score; pick = i; }
        }
        if (pick == SIZE_MAX) {
            /* No interior 4-6 candidate left (e.g. the cube is all valence 3):
             * fall back to any unselected vertex. */
            for (i = 0; i < c->V; ++i) {
                double score;
                if (chosen[i]) continue;
                score = use_q ? fabs((double)c->q[i]) : fabs(c->holo[i]);
                if (score > best) { best = score; pick = i; }
            }
        }
        if (pick == SIZE_MAX) break;
        chosen[pick] = 1;
        target[pick] = sign;
        if (getenv("FQ_DEBUG"))
            fprintf(stderr, "cone: vertex=%zu valence=%u holonomy=%.3f q=%d\n",
                    pick, c->cnt[pick], c->holo[pick], c->q[pick]);
    }
    free(chosen);
    free(isb);
}

/* Cone set of the MIQ stage: |4 chi| unit cones (sign from chi) at the
 * vertices with the largest holonomy. */
int geomlib_orientation_field_cones(const geomlib_trimesh *mesh,
                                    const geomlib_orientation_field *field,
                                    int32_t **cones_out, size_t *ncones_out)
{
    return geomlib_field_cones_internal(mesh, field, cones_out, ncones_out, 0);
}

int geomlib_field_cones_internal(const geomlib_trimesh *mesh,
                                 const geomlib_orientation_field *field,
                                 int32_t **cones_out, size_t *ncones_out, int interior)
{
    orient_conn c;
    int32_t *cones = NULL;
    int64_t expect;
    size_t ncone;
    int rc;
    if (!mesh || !field || !cones_out || !ncones_out || field->count != mesh->vertex_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    rc = orient_conn_build(mesh, field, &c);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    expect = 4 * ((int64_t)c.V - (int64_t)c.ne + (int64_t)mesh->triangle_count);
    ncone = (size_t)(expect > 0 ? expect : -expect);
    if (ncone > c.V) ncone = c.V;
    cones = (int32_t *)calloc(c.V ? c.V : 1, sizeof(int32_t));
    if (!cones) { orient_conn_free(&c); return GEOMLIB_MESH_ERROR_MEMORY; }
    orient_pick_cones(mesh, &c, expect >= 0 ? 1 : -1, ncone, cones, interior);
    orient_conn_free(&c);
    *cones_out = cones;
    *ncones_out = ncone;
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_compute_orientation_field_miq(const geomlib_trimesh *mesh,
                                          geomlib_orientation_field *out)
{
    return geomlib_field_miq_internal(mesh, out, 0, 0);
}

static int orient_lift_solve(const geomlib_spmat *a, const double *b, double *x,
                             const geomlib_sparse_solve_params *sp, int direct)
{
    geomlib_cg_workspace ws = {0};
    geomlib_chol chol;
    int factored = direct && geomlib_chol_factor(a, &chol) == GEOMLIB_SPARSE_SUCCESS;
    int rc = field_solve(a, b, x, sp, &ws, &chol, &factored);
    geomlib_cg_workspace_free(&ws);
    if (factored) geomlib_chol_free(&chol);
    return rc;
}

int geomlib_field_miq_internal(const geomlib_trimesh *mesh,
                               geomlib_orientation_field *out, int interior,
                               int direct)
{
    orient_conn c;
    float *theta = NULL;
    int32_t *target = NULL;
    size_t i, j;
    int rc, pass;

    if (!mesh || !out || !mesh->vertices || !mesh->indices || mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    /* MIQ also runs on open meshes. Keep the original smoothing schedule. */
    rc = orientation_solve(mesh, out, direct, 50);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    rc = orient_conn_build(mesh, out, &c);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    theta = (float *)malloc(c.V * sizeof(float));
    if (!theta) { orient_conn_free(&c); return GEOMLIB_MESH_ERROR_MEMORY; }

    /* Alternating passes: round the matching from the current field, repair
     * the index set, lift. Each lift is convex; the matching is re-estimated
     * from its result, as in MIQ. */
    for (pass = 0; pass < 3; ++pass) {
        int lift_failed = 0;
        int64_t expect = 4 * ((int64_t)c.V - (int64_t)c.ne + (int64_t)mesh->triangle_count);
        /* Repair the index set. First pass: pair the rounded indices as they
         * are and freeze the result as the cone set. Later passes: drive the
         * matching toward that fixed set, so the lifted field carries exactly
         * the prescribed cones instead of fresh pairs. */
        {
            int32_t *delta = (int32_t *)malloc((c.V ? c.V : 1) * sizeof(int32_t));
            uint32_t *dist = (uint32_t *)calloc(c.V, sizeof(uint32_t));
            uint32_t *queue = (uint32_t *)malloc(c.V * sizeof(uint32_t));
            if (!delta || !dist || !queue) {
                free(delta); free(dist); free(queue);
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto done;
            }
            size_t deficits = 0, pos = 0;
            for (i = 0; i < c.V; ++i) {
                delta[i] = target ? c.q[i] - target[i] : c.q[i];
                if (delta[i] < 0) ++deficits;
            }
            /* Reverse the multi-source search. Finish just the first
             * layer containing deficits and start the path at the lowest
             * numbered one. Following decreasing distances in adjacency
             * order preserves the forward BFS tie break. */
            for (int guard = 0; guard < 100000 && deficits; ++guard) {
                while (pos < c.V && delta[pos] <= 0) ++pos;
                if (pos == c.V) break;
                size_t head = 0, tail = 1;
                uint32_t root = UINT32_MAX;
                queue[0] = (uint32_t)pos;
                dist[pos] = 1;
                while (head < tail && root == UINT32_MAX) {
                    size_t end = tail;
                    while (head < end) {
                        uint32_t x = queue[head++];
                        for (j = c.voff[x]; j < c.voff[x + 1]; ++j) {
                            uint32_t y = c.nb[j];
                            if (dist[y]) continue;
                            dist[y] = dist[x] + 1;
                            queue[tail++] = y;
                            if (delta[y] < 0 && y < root) root = y;
                        }
                    }
                }
                if (root == UINT32_MAX) ++pos;
                else {
                    --delta[pos];
                    --c.q[pos];
                    if (++delta[root] == 0) --deficits;
                    ++c.q[root];
                    for (uint32_t x = root; x != pos;) {
                        for (j = c.voff[x]; j < c.voff[x + 1]; ++j)
                            if (dist[c.nb[j]] + 1 == dist[x]) break;
                        uint32_t y = c.nb[j];
                        ++c.kdir[j];
                        for (j = c.voff[y]; j < c.voff[y + 1]; ++j)
                            if (c.nb[j] == x) { --c.kdir[j]; break; }
                        x = y;
                    }
                }
                for (i = 0; i < tail; ++i) dist[queue[i]] = 0;
            }
            if (!target) {
                /* Prescribe |4 chi| unit cones. Placement is centralized in
                 * orient_pick_cones (interior valence 4-6 candidates when
                 * possible); farthest-point spreading was measured rougher
                 * (sphere 614 vs 392 rough edges, cylinder 84 vs 0). */
                size_t ncone = (size_t)(expect > 0 ? expect : -expect);
                int32_t sign = expect >= 0 ? 1 : -1;
                target = (int32_t *)malloc((c.V ? c.V : 1) * sizeof(int32_t));
                if (!target) {
                    free(delta); free(dist); free(queue);
                    rc = GEOMLIB_MESH_ERROR_MEMORY; goto done;
                }
                if (ncone > c.V) ncone = c.V;
                for (i = 0; i < c.V; ++i) target[i] = 0;
                orient_pick_cones(mesh, &c, sign, ncone, target, interior);
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "miq: cone set has %zu vertices (sign %d)\n", ncone, sign);
            }
            free(delta); free(dist); free(queue);
        }
        /* Integer improvement over the repaired matching (circulation
         * preserving). */
        orient_theta(&c, out, theta);
        orient_cycle_search(&c, theta, 64);

        /* Least-squares lift with the repaired matching. */
        {
            geomlib_spmat A = {0};
            geomlib_sparse_solve_params sp = geomlib_sparse_solve_params_default();
            size_t cap = 4 * c.ne + c.V, nnz = 0;
            uint32_t *rows = (uint32_t *)malloc(cap * sizeof(uint32_t));
            uint32_t *cols = (uint32_t *)malloc(cap * sizeof(uint32_t));
            double *vals = (double *)malloc(cap * sizeof(double));
            double *rhs = (double *)calloc(c.V, sizeof(double));
            double *x = (double *)calloc(c.V, sizeof(double));
            if (!rows || !cols || !vals || !rhs || !x) {
                free(rows); free(cols); free(vals); free(rhs); free(x);
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto done;
            }
            for (i = 0; i < c.V; ++i)
                theta[i] = atan2f(geomlib_vec3_dot(out->directions[i], c.t2s[i]),
                                  geomlib_vec3_dot(out->directions[i], c.t1s[i]));
            for (i = 0; i < c.ne; ++i) {
                uint32_t a = c.ea[i], b = c.eb[i];
                uint32_t sa = c.voff[a], sl;
                double cc;
                for (sl = 0; sl < c.cnt[a]; ++sl)
                    if (c.nb[c.voff[a] + sl] == b) { sa = c.voff[a] + sl; break; }
                cc = (double)PI_F / 2.0 * (double)c.kdir[sa] - (double)c.T[i];
                rows[nnz] = a; cols[nnz] = a; vals[nnz] = 1.0; ++nnz;
                rows[nnz] = b; cols[nnz] = b; vals[nnz] = 1.0; ++nnz;
                rows[nnz] = a; cols[nnz] = b; vals[nnz] = -1.0; ++nnz;
                rows[nnz] = b; cols[nnz] = a; vals[nnz] = -1.0; ++nnz;
                rhs[a] -= cc;
                rhs[b] += cc;
            }
            for (i = 0; i < c.V; ++i) { /* gauge anchor */
                rows[nnz] = (uint32_t)i; cols[nnz] = (uint32_t)i; vals[nnz] = 1e-3; ++nnz;
                rhs[i] += 1e-3 * (double)theta[i];
            }
            sp.tolerance = 1e-6;
            rc = geomlib_spmat_from_triplets(rows, cols, vals, nnz, c.V, c.V, &A);
            if (rc == GEOMLIB_SPARSE_SUCCESS) rc = orient_lift_solve(&A, rhs, x, &sp, direct);
            if (rc == GEOMLIB_SPARSE_SUCCESS) {
                for (i = 0; i < c.V; ++i) {
                    float th = (float)x[i];
                    out->directions[i] = geomlib_vec3_add(
                        geomlib_vec3_mul(c.t1s[i], cosf(th)),
                        geomlib_vec3_mul(c.t2s[i], sinf(th)));
                }
            } else if (rc == GEOMLIB_SPARSE_ERROR_MEMORY) {
                rc = GEOMLIB_MESH_ERROR_MEMORY;
            } else {
                /* A failed convex lift must not invalidate the whole field:
                 * keep the previous (valid) pass and stop refining. */
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "miq: lift solve failed, keeping the previous field\n");
                lift_failed = 1;
                rc = GEOMLIB_MESH_SUCCESS;
            }
            geomlib_spmat_free(&A);
            free(rows); free(cols); free(vals); free(rhs); free(x);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        }
        if (lift_failed) break;
        /* Re-estimate the matching from the lifted field for the next pass. */
        orient_theta(&c, out, theta);
        orient_matching(&c, theta);
        orient_round_index(&c, expect);
    }
done:
    free(theta);
    free(target);
    orient_conn_free(&c);
    return rc;
}

/* Integer period jump (matching) per seam edge. For each undirected seam edge
 * (a,b) this returns k in Z such that the field frame at b, transported to a,
 * differs from the field frame at a by (pi/2)*k, i.e. the MIQ period jump.
 * The value is the matching on the directed edge a->b; b->a is -k. This is the
 * seam transition rotation used by a seamless parameterization. */
int geomlib_orientation_field_seam_jumps(const geomlib_trimesh *mesh,
                                         const geomlib_orientation_field *field,
                                         const uint32_t *seam_edges,
                                         size_t seam_count,
                                         int32_t **jumps_out)
{
    orient_conn c;
    float *theta = NULL;
    int32_t *jumps = NULL;
    size_t i;
    int rc;
    if (!mesh || !field || !seam_edges || !jumps_out ||
        field->count != mesh->vertex_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    *jumps_out = NULL;
    rc = orient_conn_build(mesh, field, &c);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    theta = (float *)malloc(c.V * sizeof(float));
    jumps = (int32_t *)malloc((seam_count ? seam_count : 1) * sizeof(int32_t));
    if (!theta || !jumps) {
        free(theta); free(jumps); orient_conn_free(&c);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    orient_theta(&c, field, theta);
    orient_matching(&c, theta);
    for (i = 0; i < seam_count; ++i) {
        uint32_t a = seam_edges[2 * i];
        uint32_t b = seam_edges[2 * i + 1];
        uint32_t sl, found = UINT32_MAX;
        if (a >= c.V || b >= c.V) { jumps[i] = 0; continue; }
        for (sl = 0; sl < c.cnt[a]; ++sl)
            if (c.nb[c.voff[a] + sl] == b) { found = c.voff[a] + sl; break; }
        jumps[i] = (found == UINT32_MAX) ? 0 : c.kdir[found];
    }
    free(theta);
    orient_conn_free(&c);
    *jumps_out = jumps;
    return GEOMLIB_MESH_SUCCESS;
}
