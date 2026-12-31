/*
 * geomlib - Quad mesh container: statistics, validation, conversion and
 * linear subdivision (see geomlib_quadremesh.h).
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * Public API: quadmesh helpers
 * ============================================================================ */

void geomlib_quadmesh_free(geomlib_quadmesh *m)
{
    if (!m) return;
    free(m->vertices);
    free(m->quads);
    free(m->triangles);
    memset(m, 0, sizeof(*m));
}

static bool qm_valid_face(const uint32_t *idx, size_t n, size_t vertex_count)
{
    size_t i, j;
    for (i = 0; i < n; ++i) {
        if (idx[i] >= vertex_count) return false;
        for (j = i + 1; j < n; ++j)
            if (idx[i] == idx[j]) return false;
    }
    return true;
}

/* Same edge order, thresholds and radius arithmetic as
 * geomlib_compute_triangle_quality. Most callers need only shape, so
 * avoid the angle calculations and optionally reuse lengths for aspect. */
static float qm_triangle_metrics(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c, float *aspect)
{
    geomlib_vec3 ab = geomlib_vec3_sub(b, a);
    geomlib_vec3 bc = geomlib_vec3_sub(c, b);
    geomlib_vec3 ca = geomlib_vec3_sub(a, c);
    float x = geomlib_vec3_length(ab), y = geomlib_vec3_length(bc), z = geomlib_vec3_length(ca);
    float area = geomlib_vec3_length(geomlib_vec3_cross(ab, geomlib_vec3_negate(ca))) * 0.5f;
    if (aspect) {
        float lo = fminf(x, fminf(y, z));
        float hi = fmaxf(x, fmaxf(y, z));
        *aspect = lo > 1e-12f ? hi / lo : FLT_MAX;
    }
    if (area < 1e-14f) return 0.0f;
    float inner = (2.0f * area) / (x + y + z);
    float outer = (x * y * z) / (4.0f * area);
    return outer > 1e-10f ? (inner / outer) * 2.0f : 0.0f;
}

float geomlib_qm_tri_shape(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    return qm_triangle_metrics(a, b, c, NULL);
}

static float qm_quad_planarity(const geomlib_vec3 *p, geomlib_vec3 *normal_out)
{
    geomlib_vec3 n = {0, 0, 0}, c = {0, 0, 0};
    float err = 0.0f;
    size_t k;
    for (k = 0; k < 4; ++k) {
        geomlib_vec3 u = p[k], v = p[(k + 1) % 4];
        n.x += (u.y - v.y) * (u.z + v.z);
        n.y += (u.z - v.z) * (u.x + v.x);
        n.z += (u.x - v.x) * (u.y + v.y);
        c = geomlib_vec3_add(c, p[k]);
    }
    c = geomlib_vec3_mul(c, 0.25f);
    if (!(geomlib_vec3_length(n) > 1e-12f)) {
        if (normal_out) *normal_out = geomlib_vec3_create(0, 0, 0);
        return 0.0f;
    }
    n = geomlib_vec3_normalize(n);
    for (k = 0; k < 4; ++k) {
        float d = fabsf(geomlib_vec3_dot(geomlib_vec3_sub(p[k], c), n));
        if (d > err) err = d;
    }
    if (normal_out) *normal_out = n;
    return err;
}

/* Mean and minimum over all quad corners of the sine of the corner angle,
 * negative where a corner turns against the normal of its quad. */
static void qm_corner_quality(const geomlib_quadmesh *q, float *min_out, float *mean_out)
{
    size_t i;
    int k;
    double lo = 1.0, sum = 0.0;
    for (i = 0; i < q->quad_count; ++i) {
        const uint32_t *f = &q->quads[4 * i];
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(q->vertices[f[2]], q->vertices[f[0]]),
                                            geomlib_vec3_sub(q->vertices[f[3]], q->vertices[f[1]]));
        double nl = (double)geomlib_vec3_length(n);
        for (k = 0; k < 4; ++k) {
            geomlib_vec3 a = geomlib_vec3_sub(q->vertices[f[(k + 1) & 3]], q->vertices[f[k]]);
            geomlib_vec3 b = geomlib_vec3_sub(q->vertices[f[(k + 3) & 3]], q->vertices[f[k]]);
            double d = (double)geomlib_vec3_length(a) * (double)geomlib_vec3_length(b) * nl;
            double s = d > 0.0 ? (double)geomlib_vec3_dot(geomlib_vec3_cross(a, b), n) / d : 0.0;
            if (s < lo) lo = s;
            sum += s;
        }
    }
    *min_out = q->quad_count ? (float)lo : 0.0f;
    *mean_out = q->quad_count ? (float)(sum / (4.0 * (double)q->quad_count)) : 0.0f;
}

void geomlib_qm_fit_stats(const geomlib_quadmesh *q, geomlib_quadmesh_stats *st)
{
    float lo = FLT_MAX;
    const geomlib_vec3 *v = q->vertices;
    qm_corner_quality(q, &st->min_corner_jacobian, &st->mean_corner_jacobian);
    for (size_t i = 0; i < q->quad_count; ++i) {
        const uint32_t *f = q->quads + 4 * i;
        float t0 = geomlib_qm_tri_shape(v[f[0]], v[f[1]], v[f[2]]);
        float t1 = geomlib_qm_tri_shape(v[f[0]], v[f[2]], v[f[3]]);
        lo = fminf(lo, fminf(t0, t1));
    }
    st->min_scaled_jacobian = q->quad_count ? lo : 0.0f;
}

int geomlib_quadmesh_compute_stats(const geomlib_quadmesh *m,
                                   geomlib_quadmesh_stats *stats)
{
    size_t F, maxe = 0, i, f;
    uint32_t *dedge = NULL; /* 2 per directed edge: a,b interleaved */
    size_t *valence = NULL;
    uint8_t *boundary = NULL;
    size_t edge_count = 0;
    size_t nonmanifold = 0, boundary_edges = 0;
    bool oriented = true;
    float min_jac = FLT_MAX, sum_jac = 0.0f;
    size_t jac_n = 0;
    float min_ang = FLT_MAX, max_ang = -FLT_MAX, angle_dev_sum = 0.0f;
    size_t angle_n = 0;
    float max_plan = 0.0f, sum_plan = 0.0f;
    size_t plan_n = 0;
    float min_aspect = FLT_MAX, max_aspect = -FLT_MAX;

    if (!m || !stats) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->vertex_count > 0 && !m->vertices) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->quad_count > 0 && !m->quads) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->triangle_count > 0 && !m->triangles)
        return GEOMLIB_MESH_ERROR_INVALID;
    memset(stats, 0, sizeof(*stats));
    stats->vertex_count = m->vertex_count;
    stats->quad_count = m->quad_count;
    stats->triangle_count = m->triangle_count;
    F = m->quad_count + m->triangle_count;

    for (f = 0; f < m->quad_count; ++f)
        if (!qm_valid_face(&m->quads[f * 4], 4, m->vertex_count))
            return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < m->triangle_count; ++f)
        if (!qm_valid_face(&m->triangles[f * 3], 3, m->vertex_count))
            return GEOMLIB_MESH_ERROR_INVALID;

    maxe = m->quad_count * 4 + m->triangle_count * 3;
    if (maxe > 0) {
        dedge = (uint32_t *)malloc(maxe * 2 * sizeof(uint32_t));
        valence = (size_t *)calloc(m->vertex_count ? m->vertex_count : 1,
                                   sizeof(size_t));
        boundary = (uint8_t *)calloc(m->vertex_count ? m->vertex_count : 1, 1);
        if (!dedge || !valence || !boundary) {
            free(dedge); free(valence); free(boundary);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        {
            size_t n = 0;
            for (f = 0; f < m->quad_count; ++f)
                for (i = 0; i < 4; ++i) {
                    dedge[n * 2 + 0] = m->quads[f * 4 + i];
                    dedge[n * 2 + 1] = m->quads[f * 4 + (i + 1) % 4];
                    ++n;
                }
            for (f = 0; f < m->triangle_count; ++f)
                for (i = 0; i < 3; ++i) {
                    dedge[n * 2 + 0] = m->triangles[f * 3 + i];
                    dedge[n * 2 + 1] = m->triangles[f * 3 + (i + 1) % 3];
                    ++n;
                }
            /* Sort directed edges by undirected key, then direction. */
            {
                qm_corner *cs = (qm_corner *)malloc(n * sizeof(qm_corner));
                if (!cs) {
                    free(dedge); free(valence); free(boundary);
                    return GEOMLIB_MESH_ERROR_MEMORY;
                }
                for (i = 0; i < n; ++i) {
                    uint32_t a = dedge[i * 2 + 0], b = dedge[i * 2 + 1];
                    cs[i].a = a < b ? a : b;
                    cs[i].b = a < b ? b : a;
                    cs[i].face = (a < b) ? 1u : 2u; /* 1 = forward, 2 = back */
                }
                geomlib_qm_sort_corners(cs, n);
                i = 0;
                while (i < n) {
                    size_t j = i + 1;
                    size_t fwd = (cs[i].face == 1) ? 1 : 0;
                    size_t bwd = (cs[i].face == 2) ? 1 : 0;
                    while (j < n && cs[j].a == cs[i].a && cs[j].b == cs[i].b) {
                        if (cs[j].face == 1) fwd++;
                        else bwd++;
                        ++j;
                    }
                    edge_count++;
                    valence[cs[i].a]++;
                    valence[cs[i].b]++;
                    if (j - i == 1) {
                        boundary_edges++;
                        boundary[cs[i].a] = 1;
                        boundary[cs[i].b] = 1;
                    } else if (j - i > 2) {
                        nonmanifold++;
                    }
                    if (!(fwd == 1 && bwd == 1) && j - i != 1)
                        oriented = false;
                    i = j;
                }
                free(cs);
            }
        }
        free(dedge);
    }

    stats->edge_count = edge_count;
    stats->boundary_edges = boundary_edges;
    stats->nonmanifold_edges = nonmanifold;
    stats->is_manifold = (nonmanifold == 0) ? 1 : 0;
    stats->is_oriented = (oriented && m->quad_count + m->triangle_count > 0) ? 1 : 0;
    stats->euler_characteristic =
        (int)m->vertex_count - (int)edge_count + (int)F;
    stats->all_quad_ratio = F ? (float)m->quad_count / (float)F : 0.0f;

    /* Quality. */
    qm_corner_quality(m, &stats->min_corner_jacobian, &stats->mean_corner_jacobian);
    for (f = 0; f < m->quad_count; ++f) {
        geomlib_vec3 p[4], n;
        float plan;
        for (i = 0; i < 4; ++i) p[i] = m->vertices[m->quads[f * 4 + i]];
        plan = qm_quad_planarity(p, &n);
        max_plan = fmaxf(max_plan, plan);
        sum_plan += plan;
        plan_n++;
        {
            float a0, a1;
            float q0 = qm_triangle_metrics(p[0], p[1], p[2], &a0);
            float q1 = qm_triangle_metrics(p[0], p[2], p[3], &a1);
            float jac = fminf(q0, q1);
            min_jac = fminf(min_jac, jac);
            sum_jac += jac;
            jac_n++;
            min_aspect = fminf(min_aspect, fminf(a0, a1));
            max_aspect = fmaxf(max_aspect, fmaxf(a0, a1));
        }
        for (i = 0; i < 4; ++i) {
            float ang = qm_angle_deg(p[(i + 3) % 4], p[i], p[(i + 1) % 4]);
            min_ang = fminf(min_ang, ang);
            max_ang = fmaxf(max_ang, ang);
            angle_dev_sum += fabsf(ang - 90.0f);
            angle_n++;
        }
    }
    for (f = 0; f < m->triangle_count; ++f) {
        geomlib_vec3 p[3];
        for (i = 0; i < 3; ++i) p[i] = m->vertices[m->triangles[f * 3 + i]];
        float aspect;
        float jac = qm_triangle_metrics(p[0], p[1], p[2], &aspect);
        float a0 = qm_angle_deg(p[1], p[0], p[2]);
        float a1 = qm_angle_deg(p[0], p[1], p[2]);
        float a2 = qm_angle_deg(p[0], p[2], p[1]);
        min_jac = fminf(min_jac, jac);
        sum_jac += jac;
        jac_n++;
        min_ang = fminf(min_ang, fminf(a0, fminf(a1, a2)));
        max_ang = fmaxf(max_ang, fmaxf(a0, fmaxf(a1, a2)));
        min_aspect = fminf(min_aspect, aspect);
        max_aspect = fmaxf(max_aspect, aspect);
    }
    stats->min_scaled_jacobian = (jac_n ? min_jac : 0.0f);
    stats->mean_scaled_jacobian = (jac_n ? sum_jac / (float)jac_n : 0.0f);
    stats->min_angle = (angle_n ? min_ang : 0.0f);
    stats->max_angle = (angle_n ? max_ang : 0.0f);
    stats->mean_angle_deviation = (angle_n ? angle_dev_sum / (float)angle_n : 0.0f);
    stats->max_planarity_error = (plan_n ? max_plan : 0.0f);
    stats->mean_planarity_error = (plan_n ? sum_plan / (float)plan_n : 0.0f);
    stats->min_aspect_ratio = (F ? min_aspect : 0.0f);
    stats->max_aspect_ratio = (F ? max_aspect : 0.0f);

    /* Valence histogram and irregular interior vertices. */
    if (valence) {
        stats->irregular_vertices = 0;
        for (i = 0; i < m->vertex_count; ++i) {
            size_t v = valence[i];
            stats->valence_histogram[v < 15 ? v : 15]++;
            if (!boundary[i] && v != 4) stats->irregular_vertices++;
        }
    }
    free(valence);
    free(boundary);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_quadmesh_validate(const geomlib_quadmesh *m,
                              geomlib_quadmesh_stats *stats)
{
    geomlib_quadmesh_stats local;
    int rc = geomlib_quadmesh_compute_stats(m, &local);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (stats) *stats = local;
    if (local.quad_count + local.triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (!local.is_manifold) return GEOMLIB_MESH_ERROR_INVALID;
    if (!local.is_oriented) return GEOMLIB_MESH_ERROR_INVALID;
    if (!(local.min_scaled_jacobian > 1e-6f))
        return GEOMLIB_MESH_ERROR_DEGENERATE;
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_quadmesh_to_trimesh(const geomlib_quadmesh *m,
                                geomlib_trimesh *out)
{
    size_t tri_total;
    size_t q, i;
    int rc;
    if (!m || !out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (m->vertex_count > 0 && !m->vertices) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->quad_count > 0 && !m->quads) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->triangle_count > 0 && !m->triangles)
        return GEOMLIB_MESH_ERROR_INVALID;
    for (q = 0; q < m->quad_count; ++q)
        if (!qm_valid_face(&m->quads[q * 4], 4, m->vertex_count))
            return GEOMLIB_MESH_ERROR_INVALID;
    for (q = 0; q < m->triangle_count; ++q)
        if (!qm_valid_face(&m->triangles[q * 3], 3, m->vertex_count))
            return GEOMLIB_MESH_ERROR_INVALID;
    tri_total = m->quad_count * 2 + m->triangle_count;
    rc = geomlib_trimesh_init(out, m->vertex_count ? m->vertex_count : 1,
                              tri_total ? tri_total : 1);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    for (i = 0; i < m->vertex_count; ++i)
        geomlib_trimesh_add_vertex(out, m->vertices[i], NULL, NULL);
    for (q = 0; q < m->quad_count; ++q) {
        uint32_t a = m->quads[q * 4 + 0];
        uint32_t b = m->quads[q * 4 + 1];
        uint32_t c = m->quads[q * 4 + 2];
        uint32_t d = m->quads[q * 4 + 3];
        geomlib_trimesh_add_triangle(out, a, b, c);
        geomlib_trimesh_add_triangle(out, a, c, d);
    }
    for (q = 0; q < m->triangle_count; ++q)
        geomlib_trimesh_add_triangle(out, m->triangles[q * 3 + 0],
                                     m->triangles[q * 3 + 1],
                                     m->triangles[q * 3 + 2]);
    return GEOMLIB_MESH_SUCCESS;
}

/* ============================================================================
 * Conforming linear Catmull-Clark split
 * ============================================================================ */

int geomlib_quadmesh_linear_subdivide(const geomlib_quadmesh *in,
                                      geomlib_quadmesh *out)
{
    size_t V, Q, T, F, i, f, edge_count = 0;
    size_t maxe;
    qm_corner *cs = NULL;
    qm_corner *uedge = NULL;
    uint32_t *face_edge = NULL;
    geomlib_vec3 *verts = NULL;
    uint32_t *quads = NULL;
    size_t nq = 0;

    if (!in || !out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (in->vertex_count > 0 && !in->vertices)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (in->quad_count > 0 && !in->quads)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (in->triangle_count > 0 && !in->triangles)
        return GEOMLIB_MESH_ERROR_INVALID;
    V = in->vertex_count;
    Q = in->quad_count;
    T = in->triangle_count;
    F = Q + T;
    if (F == 0) return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < Q; ++f)
        if (!qm_valid_face(&in->quads[f * 4], 4, V))
            return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < T; ++f)
        if (!qm_valid_face(&in->triangles[f * 3], 3, V))
            return GEOMLIB_MESH_ERROR_INVALID;
    maxe = Q * 4 + T * 3;

    cs = (qm_corner *)malloc(maxe * sizeof(qm_corner));
    face_edge = (uint32_t *)malloc(maxe * sizeof(uint32_t));
    if (!cs || !face_edge) {
        free(cs); free(face_edge);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    {
        size_t n = 0;
        for (f = 0; f < Q; ++f)
            for (i = 0; i < 4; ++i) {
                uint32_t a = in->quads[f * 4 + i];
                uint32_t b = in->quads[f * 4 + (i + 1) % 4];
                cs[n].a = a < b ? a : b;
                cs[n].b = a < b ? b : a;
                cs[n].face = (uint32_t)n;
                ++n;
            }
        for (f = 0; f < T; ++f)
            for (i = 0; i < 3; ++i) {
                uint32_t a = in->triangles[f * 3 + i];
                uint32_t b = in->triangles[f * 3 + (i + 1) % 3];
                cs[n].a = a < b ? a : b;
                cs[n].b = a < b ? b : a;
                cs[n].face = (uint32_t)n;
                ++n;
            }
        geomlib_qm_sort_corners(cs, n);
        uedge = (qm_corner *)malloc(n * sizeof(qm_corner));
        if (!uedge) {
            free(cs); free(face_edge);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        i = 0;
        while (i < n) {
            size_t j = i + 1;
            uint32_t eid = (uint32_t)edge_count;
            while (j < n && cs[j].a == cs[i].a && cs[j].b == cs[i].b) {
                face_edge[cs[j].face] = eid;
                ++j;
            }
            face_edge[cs[i].face] = eid;
            uedge[edge_count] = cs[i];
            edge_count++;
            i = j;
        }
    }

    verts = (geomlib_vec3 *)malloc((V + edge_count + F) * sizeof(geomlib_vec3));
    quads = (uint32_t *)malloc((Q * 4 + T * 3) * 4 * sizeof(uint32_t));
    if (!verts || !quads) {
        free(cs); free(face_edge); free(uedge); free(verts); free(quads);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < V; ++i) verts[i] = in->vertices[i];
    for (i = 0; i < edge_count; ++i) {
        geomlib_vec3 a = in->vertices[uedge[i].a];
        geomlib_vec3 b = in->vertices[uedge[i].b];
        verts[V + i] = geomlib_vec3_mul(geomlib_vec3_add(a, b), 0.5f);
    }
    for (f = 0; f < Q; ++f) {
        geomlib_vec3 c = {0, 0, 0};
        for (i = 0; i < 4; ++i) c = geomlib_vec3_add(c, in->vertices[in->quads[f * 4 + i]]);
        verts[V + edge_count + f] = geomlib_vec3_mul(c, 0.25f);
    }
    for (f = 0; f < T; ++f) {
        geomlib_vec3 c = {0, 0, 0};
        for (i = 0; i < 3; ++i) c = geomlib_vec3_add(c, in->vertices[in->triangles[f * 3 + i]]);
        verts[V + edge_count + Q + f] = geomlib_vec3_mul(c, 1.0f / 3.0f);
    }

    for (f = 0; f < F; ++f) {
        size_t deg = (f < Q) ? 4 : 3;
        const uint32_t *fv = (f < Q) ? &in->quads[f * 4] : &in->triangles[(f - Q) * 3];
        size_t base = (f < Q) ? f * 4 : Q * 4 + (f - Q) * 3;
        size_t cent = V + edge_count + f;
        for (i = 0; i < deg; ++i) {
            uint32_t v = fv[i];
            uint32_t e_next = V + face_edge[base + i];
            uint32_t e_prev = V + face_edge[base + (i + deg - 1) % deg];
            quads[nq * 4 + 0] = v;
            quads[nq * 4 + 1] = e_next;
            quads[nq * 4 + 2] = (uint32_t)cent;
            quads[nq * 4 + 3] = e_prev;
            ++nq;
        }
    }

    out->vertices = verts;
    out->vertex_count = V + edge_count + F;
    out->quads = quads;
    out->quad_count = nq;
    out->triangle_count = 0;
    free(cs); free(face_edge); free(uedge);
    return GEOMLIB_MESH_SUCCESS;
}

/* ============================================================================
 * Local residual-triangle split
 *
 * Splits only triangles into quads (3 per triangle), propagating T-junctions
 * to adjacent quads. Quads not adjacent to triangles pass through unchanged.
 * Produces fewer faces than linear_subdivide when the input has many quads.
 * ============================================================================ */

int geomlib_quadmesh_local_subdivide(const geomlib_quadmesh *in,
                                     geomlib_quadmesh *out)
{
    size_t V, Q, T, F, i, f;
    size_t maxe, edge_count = 0, mid_count = 0;
    qm_corner *cs = NULL;
    qm_corner *uedge = NULL;
    uint32_t *face_edge = NULL;
    uint8_t *edge_tri = NULL;  /* 1 if edge belongs to a triangle */
    uint32_t *edge_mid_idx = NULL;  /* vertex index of midpoint, or UINT32_MAX */
    uint32_t *quad_centre_idx = NULL;  /* vertex index of quad centre, or UINT32_MAX */
    geomlib_vec3 *verts = NULL;
    uint32_t *quads = NULL;
    uint8_t *kq = NULL;  /* Number of midpoint-bearing edges per quad */
    uint32_t *tri_out = NULL;
    size_t nq = 0, nt = 0, nv = 0;
    size_t quad_centre_count = 0;

    if (!in || !out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (in->vertex_count > 0 && !in->vertices)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (in->quad_count > 0 && !in->quads)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (in->triangle_count > 0 && !in->triangles)
        return GEOMLIB_MESH_ERROR_INVALID;
    V = in->vertex_count;
    Q = in->quad_count;
    T = in->triangle_count;
    F = Q + T;
    if (F == 0) return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < Q; ++f)
        if (!qm_valid_face(&in->quads[f * 4], 4, V))
            return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < T; ++f)
        if (!qm_valid_face(&in->triangles[f * 3], 3, V))
            return GEOMLIB_MESH_ERROR_INVALID;

    /* Special case: no triangles, just copy the mesh. */
    if (T == 0) {
        out->vertices = (geomlib_vec3 *)malloc(V * sizeof(geomlib_vec3));
        out->quads = (uint32_t *)malloc(Q * 4 * sizeof(uint32_t));
        if (!out->vertices || !out->quads) {
            free(out->vertices); free(out->quads);
            memset(out, 0, sizeof(*out));
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        memcpy(out->vertices, in->vertices, V * sizeof(geomlib_vec3));
        memcpy(out->quads, in->quads, Q * 4 * sizeof(uint32_t));
        out->vertex_count = V;
        out->quad_count = Q;
        out->triangle_count = 0;
        return GEOMLIB_MESH_SUCCESS;
    }

    maxe = Q * 4 + T * 3;
    cs = (qm_corner *)malloc(maxe * sizeof(qm_corner));
    face_edge = (uint32_t *)malloc(maxe * sizeof(uint32_t));
    if (!cs || !face_edge) {
        free(cs); free(face_edge);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    /* Build corner list for all edges. */
    {
        size_t n = 0;
        for (f = 0; f < Q; ++f)
            for (i = 0; i < 4; ++i) {
                uint32_t a = in->quads[f * 4 + i];
                uint32_t b = in->quads[f * 4 + (i + 1) % 4];
                cs[n].a = a < b ? a : b;
                cs[n].b = a < b ? b : a;
                cs[n].face = (uint32_t)n;
                ++n;
            }
        for (f = 0; f < T; ++f)
            for (i = 0; i < 3; ++i) {
                uint32_t a = in->triangles[f * 3 + i];
                uint32_t b = in->triangles[f * 3 + (i + 1) % 3];
                cs[n].a = a < b ? a : b;
                cs[n].b = a < b ? b : a;
                cs[n].face = (uint32_t)n;
                ++n;
            }
        geomlib_qm_sort_corners(cs, n);

        /* Deduplicate edges and mark which belong to triangles. */
        uedge = (qm_corner *)malloc(n * sizeof(qm_corner));
        edge_tri = (uint8_t *)calloc(n, 1);
        edge_mid_idx = (uint32_t *)malloc(n * sizeof(uint32_t));
        quad_centre_idx = (uint32_t *)malloc(Q * sizeof(uint32_t));
        if (!uedge || !edge_tri || !edge_mid_idx || !quad_centre_idx) {
            free(cs); free(face_edge); free(uedge); free(edge_tri); free(edge_mid_idx); free(quad_centre_idx);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (i = 0; i < n; ++i) edge_mid_idx[i] = UINT32_MAX;
        for (i = 0; i < Q; ++i) quad_centre_idx[i] = UINT32_MAX;

        i = 0;
        while (i < n) {
            size_t j = i + 1;
            uint32_t eid = (uint32_t)edge_count;
            /* Check if any corner of this edge belongs to a triangle. */
            int is_tri = (cs[i].face >= Q * 4) ? 1 : 0;
            while (j < n && cs[j].a == cs[i].a && cs[j].b == cs[i].b) {
                face_edge[cs[j].face] = eid;
                if (cs[j].face >= Q * 4) is_tri = 1;
                ++j;
            }
            face_edge[cs[i].face] = eid;
            uedge[edge_count] = cs[i];
            edge_tri[edge_count] = (uint8_t)is_tri;
            /* Don't allocate midpoint indices yet; we'll do that after counting quad splits. */
            edge_count++;
            i = j;
        }
    }

    /* Allocate midpoint indices for edges shared with a triangle. */
    mid_count = 0;
    for (i = 0; i < edge_count; ++i)
        if (edge_tri[i]) edge_mid_idx[i] = (uint32_t)(V + mid_count++);

    /* Red-green classification. k is the number of midpoint-bearing edges of
     * a quad: k = 0 keeps it, k = 1 and 3 leave one transition triangle,
     * k = 2 splits into two quads, k = 4 uses a centre vertex. No midpoint is
     * introduced on an edge that does not already have one, so the output is
     * conforming (no T-junctions) and the refinement stays local. */
    kq = (uint8_t *)calloc(Q, 1);
    if (!kq && Q > 0) {
        free(cs); free(face_edge); free(uedge); free(edge_tri); free(edge_mid_idx); free(quad_centre_idx);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    nq = 3 * T;
    for (f = 0; f < Q; ++f) {
        size_t base = f * 4;
        uint8_t k = 0;
        for (i = 0; i < 4; ++i)
            if (edge_mid_idx[face_edge[base + i]] != UINT32_MAX) ++k;
        kq[f] = k;
        switch (k) {
        case 0: ++nq; break;
        case 1: nq += 2; ++nt; break;
        case 2: nq += 2; break;
        case 3: nq += 2; ++nt; break;
        default:
            nq += 4;
            quad_centre_idx[f] = (uint32_t)(V + mid_count + T + quad_centre_count++);
            break;
        }
    }

    /* Allocate output: original vertices + edge midpoints + triangle centres
     * + quad centres (k = 4 quads only). */
    verts = (geomlib_vec3 *)malloc((V + mid_count + T + quad_centre_count) * sizeof(geomlib_vec3));
    quads = (uint32_t *)malloc(nq * 4 * sizeof(uint32_t));
    tri_out = (uint32_t *)malloc((nt > 0 ? nt : 1) * 3 * sizeof(uint32_t));
    if (!verts || !quads || !tri_out) {
        free(cs); free(face_edge); free(uedge); free(edge_tri); free(edge_mid_idx);
        free(verts); free(quads); free(tri_out); free(kq);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    /* Fill original vertices. */
    nv = 0;
    for (i = 0; i < V; ++i) verts[nv++] = in->vertices[i];

    /* Fill edge midpoints. */
    for (i = 0; i < edge_count; ++i) {
        if (edge_mid_idx[i] != UINT32_MAX) {
            geomlib_vec3 a = in->vertices[uedge[i].a];
            geomlib_vec3 b = in->vertices[uedge[i].b];
            verts[edge_mid_idx[i]] = geomlib_vec3_mul(geomlib_vec3_add(a, b), 0.5f);
        }
    }

    /* Fill quad centres for k = 4 quads. */
    for (f = 0; f < Q; ++f) {
        if (quad_centre_idx[f] != UINT32_MAX) {
            const uint32_t *qv = &in->quads[f * 4];
            geomlib_vec3 c = {0, 0, 0};
            for (i = 0; i < 4; ++i)
                c = geomlib_vec3_add(c, in->vertices[qv[i]]);
            verts[quad_centre_idx[f]] = geomlib_vec3_mul(c, 0.25f);
        }
    }

    /* Fill triangle centres. */
    for (f = 0; f < T; ++f) {
        geomlib_vec3 c = {0, 0, 0};
        for (i = 0; i < 3; ++i)
            c = geomlib_vec3_add(c, in->vertices[in->triangles[f * 3 + i]]);
        verts[V + mid_count + f] = geomlib_vec3_mul(c, 1.0f / 3.0f);
    }
    nv = V + mid_count + T + quad_centre_count;

    /* Emission cursors (the counting pass above left totals in nq/nt). */
    nq = 0;
    nt = 0;

    /* Emit triangle sub-quads (3 per triangle). */
    for (f = 0; f < T; ++f) {
        const uint32_t *tv = &in->triangles[f * 3];
        size_t base = Q * 4 + f * 3;
        /* Triangle centre is at V + mid_count + f. */
        uint32_t cent = (uint32_t)(V + mid_count + f);
        for (i = 0; i < 3; ++i) {
            uint32_t v = tv[i];
            uint32_t e_next = edge_mid_idx[face_edge[base + i]];
            uint32_t e_prev = edge_mid_idx[face_edge[base + (i + 2) % 3]];
            quads[nq * 4 + 0] = v;
            quads[nq * 4 + 1] = e_next;
            quads[nq * 4 + 2] = cent;
            quads[nq * 4 + 3] = e_prev;
            ++nq;
        }
    }

    /* Emit quad refinements (red-green, conforming). */
    for (f = 0; f < Q; ++f) {
        const uint32_t *qv = &in->quads[f * 4];
        size_t base = f * 4;
        uint32_t m[4];
        uint8_t k = kq[f];
        int i0 = 0;
        if (k == 0) {
            quads[nq * 4 + 0] = qv[0];
            quads[nq * 4 + 1] = qv[1];
            quads[nq * 4 + 2] = qv[2];
            quads[nq * 4 + 3] = qv[3];
            ++nq;
            continue;
        }
        for (i = 0; i < 4; ++i) m[i] = edge_mid_idx[face_edge[base + i]];
        if (k == 4) {
            uint32_t cent = quad_centre_idx[f];
            quads[nq * 4 + 0] = qv[0]; quads[nq * 4 + 1] = m[0]; quads[nq * 4 + 2] = cent; quads[nq * 4 + 3] = m[3]; ++nq;
            quads[nq * 4 + 0] = qv[1]; quads[nq * 4 + 1] = m[1]; quads[nq * 4 + 2] = cent; quads[nq * 4 + 3] = m[0]; ++nq;
            quads[nq * 4 + 0] = qv[2]; quads[nq * 4 + 1] = m[2]; quads[nq * 4 + 2] = cent; quads[nq * 4 + 3] = m[1]; ++nq;
            quads[nq * 4 + 0] = qv[3]; quads[nq * 4 + 1] = m[3]; quads[nq * 4 + 2] = cent; quads[nq * 4 + 3] = m[2]; ++nq;
            continue;
        }
        /* Rotate so the pattern is in canonical position. */
        if (k == 3) {
            for (i = 0; i < 4; ++i)
                if (m[i] == UINT32_MAX) i0 = (int)((i + 1) & 3);
        } else if (k == 2) {
            int s0 = -1, s1 = -1;
            for (i = 0; i < 4; ++i)
                if (m[i] != UINT32_MAX) { if (s0 < 0) s0 = (int)i; else s1 = (int)i; }
            i0 = (s0 == 0 && s1 == 3) ? 3 : s0;
        } else {
            for (i = 0; i < 4; ++i)
                if (m[i] != UINT32_MAX) { i0 = (int)i; break; }
        }
        {
            uint32_t a0 = qv[i0], a1 = qv[(i0 + 1) & 3], a2 = qv[(i0 + 2) & 3], a3 = qv[(i0 + 3) & 3];
            uint32_t mm0 = m[i0], mm1 = m[(i0 + 1) & 3], mm2 = m[(i0 + 2) & 3];
            if (k == 1) {
                tri_out[nt * 3 + 0] = a0; tri_out[nt * 3 + 1] = mm0; tri_out[nt * 3 + 2] = a3; ++nt;
                quads[nq * 4 + 0] = mm0; quads[nq * 4 + 1] = a1; quads[nq * 4 + 2] = a2; quads[nq * 4 + 3] = a3; ++nq;
            } else if (k == 2 && mm2 != UINT32_MAX) {
                quads[nq * 4 + 0] = mm0; quads[nq * 4 + 1] = a1; quads[nq * 4 + 2] = a2; quads[nq * 4 + 3] = mm2; ++nq;
                quads[nq * 4 + 0] = mm0; quads[nq * 4 + 1] = mm2; quads[nq * 4 + 2] = a3; quads[nq * 4 + 3] = a0; ++nq;
            } else if (k == 2) {
                quads[nq * 4 + 0] = a0; quads[nq * 4 + 1] = mm0; quads[nq * 4 + 2] = a1; quads[nq * 4 + 3] = mm1; ++nq;
                quads[nq * 4 + 0] = a0; quads[nq * 4 + 1] = mm1; quads[nq * 4 + 2] = a2; quads[nq * 4 + 3] = a3; ++nq;
            } else { /* k == 3: edges 0..2 split, edge 3 not */
                quads[nq * 4 + 0] = a0; quads[nq * 4 + 1] = mm0; quads[nq * 4 + 2] = a1; quads[nq * 4 + 3] = mm1; ++nq;
                quads[nq * 4 + 0] = mm1; quads[nq * 4 + 1] = a2; quads[nq * 4 + 2] = mm2; quads[nq * 4 + 3] = a3; ++nq;
                tri_out[nt * 3 + 0] = a0; tri_out[nt * 3 + 1] = mm1; tri_out[nt * 3 + 2] = a3; ++nt;
            }
        }
    }

    out->vertices = verts;
    out->vertex_count = nv;
    out->quads = quads;
    out->quad_count = nq;
    out->triangles = tri_out;
    out->triangle_count = nt;

    free(cs); free(face_edge); free(uedge); free(edge_tri); free(edge_mid_idx); free(quad_centre_idx);
    free(kq);
    return GEOMLIB_MESH_SUCCESS;
}
