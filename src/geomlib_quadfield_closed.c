/*
 * geomlib - Field-aligned quadrangulation of closed surfaces, driver.
 *
 * Every connected part is handled by itself: orientation field and cones, cut
 * graph through the cones, integer maps of the cut disk (see
 * geomlib_quadfield_lattice.c), unfolding where a map has folds, exact pullback
 * of the integer grid, and a polish that fits a square to every quad.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib_cross_field_internal.h"
#include "geomlib/geomlib_subdivision.h"
#include "geomlib/geomlib_topology.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define FQ_CLOSED_MAX_MAPS 8
/* Maps with folds cost a nonlinear solve each. */
#define FQ_CLOSED_MAX_UNFOLD 1
/* Below this many triangles the cones and cuts have no room. */
#define FQ_CLOSED_MIN_TRIANGLES 128

/* Move every vertex to the mean of the squares fitted to its quads. The best
 * square of a quad has its center and the mean of its half diagonals, each
 * turned back by its quarter turns. */
static int closed_fit_squares(geomlib_quadmesh *q, const geomlib_accel *acc, int iterations)
{
    size_t n = q->vertex_count, i;
    int it, k;
    geomlib_vec3 *sum = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
    uint32_t *cnt = (uint32_t *)malloc(n * sizeof(uint32_t));
    if (!sum || !cnt) { free(sum); free(cnt); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (it = 0; it < iterations; ++it) {
        memset(sum, 0, n * sizeof(geomlib_vec3));
        memset(cnt, 0, n * sizeof(uint32_t));
        for (i = 0; i < q->quad_count; ++i) {
            const uint32_t *f = &q->quads[4 * i];
            geomlib_vec3 p[4], c, d, e, nn, w, r;
            float nl;
            for (k = 0; k < 4; ++k) p[k] = q->vertices[f[k]];
            c = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(p[0], p[1]), geomlib_vec3_add(p[2], p[3])), 0.25f);
            d = geomlib_vec3_mul(geomlib_vec3_sub(p[0], p[2]), 0.5f);
            e = geomlib_vec3_mul(geomlib_vec3_sub(p[1], p[3]), 0.5f);
            nn = geomlib_vec3_cross(d, e);
            nl = geomlib_vec3_length(nn);
            if (!(nl > 1e-30f)) {
                for (k = 0; k < 4; ++k) { sum[f[k]] = geomlib_vec3_add(sum[f[k]], p[k]); ++cnt[f[k]]; }
                continue;
            }
            nn = geomlib_vec3_mul(nn, 1.0f / nl);
            /* e lies a quarter turn ahead of d, so turn it back by -90 degrees */
            w = geomlib_vec3_mul(geomlib_vec3_add(d, geomlib_vec3_cross(e, nn)), 0.5f);
            r = geomlib_vec3_cross(nn, w);
            sum[f[0]] = geomlib_vec3_add(sum[f[0]], geomlib_vec3_add(c, w));
            sum[f[1]] = geomlib_vec3_add(sum[f[1]], geomlib_vec3_add(c, r));
            sum[f[2]] = geomlib_vec3_add(sum[f[2]], geomlib_vec3_sub(c, w));
            sum[f[3]] = geomlib_vec3_add(sum[f[3]], geomlib_vec3_sub(c, r));
            for (k = 0; k < 4; ++k) ++cnt[f[k]];
        }
        for (i = 0; i < n; ++i) {
            if (!cnt[i]) continue;
            q->vertices[i] = geomlib_vec3_mul(sum[i], 1.0f / (float)cnt[i]);
            geomlib_qm_project_vertex(&q->vertices[i], acc);
        }
    }
    free(sum); free(cnt);
    return GEOMLIB_MESH_SUCCESS;
}

/* Score of a finished part: the triangle based minimum decides until it is safe. */
static double closed_score(const geomlib_quadmesh *q, geomlib_quadmesh_stats *st)
{
    if (geomlib_quadmesh_compute_stats(q, st) != GEOMLIB_MESH_SUCCESS) return -1e300;
    return fmin((double)st->min_scaled_jacobian, 0.25) * 4.0 + fmin((double)st->min_corner_jacobian, 0.5) +
           (double)st->mean_corner_jacobian;
}

int geomlib_fq_fit_best(geomlib_quadmesh *q, const geomlib_accel *acc)
{
    static const int steps[4] = {4, 8, 16, 32};
    size_t bytes = q->vertex_count * sizeof(geomlib_vec3);
    geomlib_vec3 *best = (geomlib_vec3 *)malloc(bytes);
    geomlib_quadmesh_stats st;
    double score, s;
    int k, rc = GEOMLIB_MESH_SUCCESS;
    if (!best) return GEOMLIB_MESH_ERROR_MEMORY;
    memcpy(best, q->vertices, bytes);
    score = closed_score(q, &st);
    for (k = 0; k < 4 && rc == GEOMLIB_MESH_SUCCESS; ++k) {
        rc = closed_fit_squares(q, acc, steps[k]);
        s = closed_score(q, &st);
        if (s > score) { score = s; memcpy(best, q->vertices, bytes); }
        else if (k > 1) break;
    }
    memcpy(q->vertices, best, bytes);
    free(best);
    return rc;
}

static int closed_polish(geomlib_quadmesh *q, const geomlib_quadremesh_params *p,
                         const geomlib_accel *acc)
{
    size_t i, bytes = q->vertex_count * sizeof(geomlib_vec3);
    uint8_t *locked;
    geomlib_vec3 *raw;
    geomlib_quadmesh_stats st;
    double score;
    int rc;
    if (!p->project_to_surface && p->smoothing_iterations <= 0 && p->planarize_iterations <= 0)
        return GEOMLIB_MESH_SUCCESS;
    locked = (uint8_t *)calloc(q->vertex_count, 1);
    raw = (geomlib_vec3 *)malloc(bytes);
    if (!locked || !raw) { free(locked); free(raw); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (i = 0; i < q->vertex_count; ++i) geomlib_qm_project_vertex(&q->vertices[i], acc);
    /* Smoothing rounds off the corners of a cube, so the plain grid competes. */
    memcpy(raw, q->vertices, bytes);
    score = closed_score(q, &st);
    geomlib_qm_relax(q, locked, p->smoothing_iterations, p->planarize_iterations, acc);
    rc = geomlib_fq_fit_best(q, acc);
    if (rc == GEOMLIB_MESH_SUCCESS && closed_score(q, &st) <= score) memcpy(q->vertices, raw, bytes);
    free(locked); free(raw);
    return rc;
}

/* Experiment behind FQ_CONT_PEN: reach the transitions of `uv` from the developed
 * flat metric by raising a seam penalty, instead of unfolding `uv`. */
static int closed_continue(const geomlib_trimesh *work, const geomlib_trimesh *cut,
                           const uint32_t *orig, const int32_t *cones,
                           const fq_seam_pair *pairs, size_t np, double *uv, size_t *folds)
{
    size_t n = cut->vertex_count, i;
    double *mu = NULL, *x = NULL, *y = NULL, *wx = NULL, *wy = NULL, *tx = NULL, *ty = NULL;
    double a = 0.0, b = 0.0, l = 0.0, mx = 0.0, my = 0.0, mu0 = 0.0, mv0 = 0.0;
    geomlib_uv_coords start = geomlib_uv_coords_create(n, cut->triangle_count);
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    tx = (double *)malloc((np + 1) * sizeof(double));
    ty = (double *)malloc((np + 1) * sizeof(double));
    if (!start.uvs || !tx || !ty) goto done;
    rc = geomlib_fq_discrete_conformal_metric(work, cones, 0, &mu);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_fq_develop_metric_uv(work, cut, orig, mu, &x, &y);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    /* Fit the development to the map by a similarity; half a unit per quad. */
    for (i = 0; i < n; ++i) { mx += x[i]; my += y[i]; mu0 += 0.5 * uv[2 * i]; mv0 += 0.5 * uv[2 * i + 1]; }
    mx /= (double)n; my /= (double)n; mu0 /= (double)n; mv0 /= (double)n;
    for (i = 0; i < n; ++i) {
        double px = x[i] - mx, py = y[i] - my, qx = 0.5 * uv[2 * i] - mu0, qy = 0.5 * uv[2 * i + 1] - mv0;
        a += px * qx + py * qy;
        b += px * qy - py * qx;
        l += px * px + py * py;
    }
    if (!(l > 0.0)) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
    a /= l; b /= l;
    for (i = 0; i < n; ++i) {
        double px = x[i] - mx, py = y[i] - my;
        start.uvs[i].x = (float)(a * px - b * py + mu0);
        start.uvs[i].y = (float)(b * px + a * py + mv0);
    }
    for (i = 0; i < np; ++i) {
        double px = uv[2 * pairs[i].a0], py = uv[2 * pairs[i].a0 + 1];
        fq_rot_vec(pairs[i].k, &px, &py);
        tx[i] = 0.5 * floor(uv[2 * pairs[i].a1] - px + 0.5);
        ty[i] = 0.5 * floor(uv[2 * pairs[i].a1 + 1] - py + 0.5);
    }
    rc = geomlib_fq_p4_penalty_continue(cut, &start, pairs, np, tx, ty, cones, orig,
                                        work->vertex_count, &wx, &wy);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < n; ++i) { uv[2 * i] = 2.0 * wx[i]; uv[2 * i + 1] = 2.0 * wy[i]; }
    *folds = geomlib_fq_count_folds(cut, uv);
done:
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: continuation rc=%d\n", rc);
    free(mu); free(x); free(y); free(wx); free(wy); free(tx); free(ty);
    geomlib_uv_coords_free(&start);
    return rc;
}

/* Largest distance of a transition from its integers. */
static double closed_seam_residual(const fq_seam_pair *pairs, size_t np, const double *uv)
{
    double worst = 0.0;
    size_t i;
    int e, c;
    for (i = 0; i < np; ++i) {
        double t[2][2];
        for (e = 0; e < 2; ++e) {
            uint32_t s0 = e ? pairs[i].b0 : pairs[i].a0, s1 = e ? pairs[i].b1 : pairs[i].a1;
            double px = uv[2 * s0], py = uv[2 * s0 + 1];
            fq_rot_vec(pairs[i].k, &px, &py);
            t[e][0] = uv[2 * s1] - px;
            t[e][1] = uv[2 * s1 + 1] - py;
        }
        for (c = 0; c < 2; ++c) {
            worst = fmax(worst, fabs(t[0][c] - t[1][c]));
            worst = fmax(worst, fabs(t[0][c] - floor(t[0][c] + 0.5)));
        }
    }
    return worst;
}

/* One field on one connected closed part. */
static int closed_attempt(const geomlib_trimesh *work, long long chi, double want, int miq,
                          const geomlib_quadremesh_params *p, const geomlib_accel *acc,
                          geomlib_quadmesh *out, double *score_out)
{
    geomlib_orientation_field field = {0};
    geomlib_trimesh cut = {0};
    fq_seam_pair *pairs = NULL;
    fq_lattice lat = {0};
    int32_t *cones = NULL;
    uint32_t *seams = NULL, *orig = NULL;
    float *alpha = NULL;
    size_t ncone = 0, ns = 0, np = 0, i, k;
    int rc, round, debug = getenv("FQ_DEBUG") != NULL, experiment = getenv("FQ_CONT_PEN") != NULL;

    *score_out = -1e300;
    rc = miq ? geomlib_field_miq_internal(work, &field, 0, 1)
             : geomlib_orientation_field_internal(work, &field, 1);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (chi == 0) {
        /* A torus needs no cones, and those of the field cancel out. */
        cones = (int32_t *)calloc(work->vertex_count, sizeof(int32_t));
        if (!cones) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        rc = geomlib_compute_cut_graph(work, &seams, &ns);
    } else {
        rc = geomlib_field_cones_internal(work, &field, &cones, &ncone, 0);
        if (rc == GEOMLIB_MESH_SUCCESS ) rc = geomlib_fq_place_cones(work, cones, ncone);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_cut_graph_through_cones(work, cones, &seams, &ns);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = geomlib_cut_mesh(work, seams, ns, &cut, &orig);
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = geomlib_fq_build_seam_pairs(&cut, orig, seams, ns, &pairs, &np);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (np != ns) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
    alpha = (float *)malloc(cut.triangle_count * sizeof(float));
    if (!alpha) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    geomlib_fq_field_angles(&cut, orig, field.directions, alpha);
    rc = geomlib_fq_lattice_maps(work, &cut, orig, cones, pairs, np, alpha, want,
                                 FQ_CLOSED_MAX_MAPS, &lat);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    /* Maps without folds first, then the others after unfolding them. The first
     * good result is taken, else the best one. */
    for (round = 0; round < 2; ++round) {
        size_t unfolded = 0;
        if (round == 1 && rc == GEOMLIB_MESH_SUCCESS) break;
        for (i = 0; i < lat.count; ++i) {
            fq_lattice_map *m = &lat.maps[i];
            size_t folds = m->folds;
            geomlib_quadmesh q = {0};
            geomlib_quadmesh_stats st;
            double score = -1e300, *u;
            int prc = GEOMLIB_MESH_SUCCESS, good = 0;
            if ((folds != 0) != (round == 1)) continue;
            if (experiment || folds) {
                if (unfolded++ == FQ_CLOSED_MAX_UNFOLD) break;
                prc = experiment ? closed_continue(work, &cut, orig, cones, pairs, np, m->uv, &folds)
                                 : geomlib_fq_unfold(&cut, lat.nvar, lat.var, lat.rot, m->off, m->uv, &folds);
                if (prc == GEOMLIB_MESH_ERROR_MEMORY) { rc = prc; goto done; }
            }
            if (prc == GEOMLIB_MESH_SUCCESS && folds) prc = GEOMLIB_MESH_ERROR_INVALID;
            if (prc == GEOMLIB_MESH_SUCCESS) {
                u = (double *)malloc(2 * cut.vertex_count * sizeof(double));
                if (!u) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                for (k = 0; k < cut.vertex_count; ++k) {
                    u[k] = 0.5 * m->uv[2 * k];
                    u[cut.vertex_count + k] = 0.5 * m->uv[2 * k + 1];
                }
                prc = geomlib_fq_pb_extract(&cut, u, u + cut.vertex_count, pairs, np, chi,
                                            &q.vertices, &q.vertex_count, &q.quads, &q.quad_count);
                free(u);
            }
            if (prc == GEOMLIB_MESH_SUCCESS) prc = closed_polish(&q, p, acc);
            if (prc == GEOMLIB_MESH_SUCCESS) prc = geomlib_quadmesh_validate(&q, &st);
            if (prc == GEOMLIB_MESH_SUCCESS) {
                score = closed_score(&q, &st);
                good = st.min_scaled_jacobian > 0.2f;
            }
            if (debug)
                fprintf(stderr, "fq: closed map %zu/%zu cost=%.4f excess=%.4f area=%.1f/%.1f folds=%zu->%zu residual=%.3g quads=%zu rc=%d\n",
                        i + 1, lat.count, m->cost, m->excess, m->area, want, m->folds, folds,
                        closed_seam_residual(pairs, np, m->uv), q.quad_count, prc);
            if (prc == GEOMLIB_MESH_SUCCESS && score > *score_out) {
                geomlib_quadmesh_free(out);
                *out = q;
                memset(&q, 0, sizeof(q));
                *score_out = score;
                rc = GEOMLIB_MESH_SUCCESS;
            }
            geomlib_quadmesh_free(&q);
            if (good) goto done;
        }
    }
done:
    if (debug)
        fprintf(stderr, "fq: closed attempt chi=%lld miq=%d cones=%zu seams=%zu rc=%d\n", chi, miq, ncone, ns, rc);
    geomlib_fq_lattice_free(&lat);
    free(alpha);
    free(pairs); free(cones); free(seams); free(orig);
    geomlib_trimesh_free(&cut);
    geomlib_orientation_field_free(&field);
    return rc;
}

/* The pairing method, which always closes a closed surface. */
static int closed_pairing(const geomlib_trimesh *part, double quad,
                          const geomlib_quadremesh_params *p, geomlib_quadmesh *out)
{
    int attempt, rc = GEOMLIB_MESH_ERROR_INVALID;
    for (attempt = 0; attempt < 2; ++attempt) {
        geomlib_quadremesh_params pp = *p;
        geomlib_quadmesh_stats st;
        pp.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
        /* The split into quads halves the edges. */
        pp.target_edge_length = attempt == 0 ? (float)(2.0 * quad) : 0.0f;
        rc = geomlib_remesh_to_quads(part, &pp, out);
        if (rc == GEOMLIB_MESH_SUCCESS) {
            rc = geomlib_quadmesh_validate(out, &st);
            if (rc == GEOMLIB_MESH_SUCCESS && (st.boundary_edges || out->triangle_count))
                rc = GEOMLIB_MESH_ERROR_INVALID;
        }
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: closed pairing %d rc=%d\n", attempt, rc);
        if (rc == GEOMLIB_MESH_SUCCESS || rc == GEOMLIB_MESH_ERROR_MEMORY) break;
        geomlib_quadmesh_free(out);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(out);
    return rc;
}

int geomlib_fq_closed_part(const geomlib_trimesh *part, double quad,
                           const geomlib_quadremesh_params *p, geomlib_quadmesh *out)
{
    qm_edgeset es;
    geomlib_accel *acc = NULL;
    geomlib_trimesh fine = {0};
    const geomlib_trimesh *work = part;
    double area = 0.0, want, score;
    long long chi;
    size_t t;
    int rc, k;
    memset(out, 0, sizeof(*out));
    memset(&es, 0, sizeof(es));
    rc = geomlib_qm_build_edges(part, &es);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    chi = (long long)part->vertex_count - (long long)es.count + (long long)part->triangle_count;
    geomlib_qm_edgeset_free(&es);
    for (t = 0; t < part->triangle_count; ++t) {
        const uint32_t *f = &part->indices[3 * t];
        area += 0.5 * (double)geomlib_vec3_length(geomlib_vec3_cross(
            geomlib_vec3_sub(part->vertices[f[1]], part->vertices[f[0]]),
            geomlib_vec3_sub(part->vertices[f[2]], part->vertices[f[0]])));
    }
    /* No all-quad sphere of valence 3 and 4 has fewer faces than a cube. */
    want = area / (quad * quad);
    if (chi == 2 && want < 6.0) want = 6.0;
    acc = geomlib_accel_create(part, GEOMLIB_ACCEL_BUILTIN);
    if (!acc) return GEOMLIB_MESH_ERROR_MEMORY;
    /* Splitting at the midpoints keeps the surface and gives the maps room. */
    while (work->triangle_count < FQ_CLOSED_MIN_TRIANGLES) {
        geomlib_trimesh next = {0};
        rc = geomlib_subdivide_midpoint(work, &next);
        geomlib_trimesh_free(&fine);
        if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_trimesh_free(&next); break; }
        fine = next;
        work = &fine;
    }
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (k = 0; k < 2; ++k) {
            rc = closed_attempt(work, chi, want, k ? !p->use_miq : p->use_miq != 0,
                                p, acc, out, &score);
            if (rc == GEOMLIB_MESH_SUCCESS || rc == GEOMLIB_MESH_ERROR_MEMORY) break;
        }
        if (rc != GEOMLIB_MESH_SUCCESS && rc != GEOMLIB_MESH_ERROR_MEMORY)
            rc = closed_pairing(part, quad, p, out);
    }
    geomlib_accel_free(acc);
    geomlib_trimesh_free(&fine);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(out);
    return rc;
}
