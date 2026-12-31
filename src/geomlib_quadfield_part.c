/*
 * geomlib - Field-aligned quadrangulation of one connected part.
 *
 * The cones come from an orientation field on closed surfaces, and from the corners of
 * the boundary on open ones. Then follow a cut graph through the cones, integer maps
 * of the cut disk (see geomlib_quadfield_lattice.c), unfolding where a map has folds,
 * exact pullback of the integer grid, and a polish that fits a square to every quad.
 * Where no map works, the pairing method takes over.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib_cross_field_internal.h"
#include "geomlib_closest_internal.h"
#include "geomlib_premesh.h"
#include "geomlib_mg.h"
#include "geomlib/geomlib_random.h"
#include "geomlib/geomlib_subdivision.h"
#include "geomlib/geomlib_topology.h"

#include <stdio.h>
#include <time.h>
#if defined(__linux__) && !defined(__EMSCRIPTEN__)
#include <sys/resource.h>
#endif
#include <stdlib.h>
#include <string.h>

#define FQ_PART_MAX_MAPS 8
/* Maps with folds cost a nonlinear solve each. */
#define FQ_PART_MAX_UNFOLD 1
/* Below this many triangles the cones and cuts have no room. */
#define FQ_PART_MIN_TRIANGLES 128
#define FQ_HANDLE_PAIRS 7
#define FQ_LARGE_PATCH 2048
/* Largest mesh that is refined for another try. */
#define FQ_OPEN_MAX_REFINED 30000
/* Boundaries further apart than this many quads get another search. */
#define FQ_OPEN_GOOD_CORNER 0.2 /* corner Jacobian at or below this is a dented quad */
#define FQ_OPEN_MIN_COVER 0.98 /* quad area over input area */
#define FQ_OPEN_MIN_RATIO 0.75 /* number of quads over the wanted number */
#define FQ_OPEN_MAX_RATIO 1.33
#define FQ_OPEN_MAX_GAP 0.15
/* Open maps that are stretched more than this are not worth unfolding. */
#define FQ_OPEN_MAX_EXCESS 0.3
/* A clear folded corner (negative sine) is not accepted as a final result while other
 * plans are left; mild creases at the rim are. */
#define FQ_OPEN_MIN_CORNER (-0.02f)
/* A boundary edge under this fraction of a quad has collapsed onto a rim corner. */
#define FQ_RIM_SHORT 0.05
/* Distance to leave between the two vertices of such an edge, and the Jacobian the
 * move must reach to be kept. */
#define FQ_RIM_MIN_SEP 0.2
static int part_separate_rim(geomlib_quadmesh *q, const geomlib_accel *acc, fq_rim *rim, double quad, int *changed);

static void part_profile(struct timespec *last, const char *stage);

typedef struct {
    geomlib_quadmesh *q;
    const geomlib_accel *acc;
    fq_rim *rim;
    geomlib_vec3 *squares, *sum;
    uint32_t *off, *corners, *hint;
} part_fit;

/* Separate the independent face and vertex passes. On large meshes gather
 * each vertex's contributions in the original face order, regardless of
 * worker count. Small meshes accumulate directly. */
static void part_square_range(size_t begin, size_t end, unsigned thread_id, void *user)
{
    part_fit *fit = (part_fit *)user;
    const geomlib_quadmesh *q = fit->q;
    (void)thread_id;
    for (size_t i = begin; i < end; ++i) {
        int k;
        const uint32_t *f = &q->quads[4 * i];
        geomlib_vec3 p[4], c, d, e, nn, w, r;
        float nl;
        for (k = 0; k < 4; ++k) p[k] = q->vertices[f[k]];
        c = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(p[0], p[1]), geomlib_vec3_add(p[2], p[3])), 0.25f);
        d = geomlib_vec3_mul(geomlib_vec3_sub(p[0], p[2]), 0.5f);
        e = geomlib_vec3_mul(geomlib_vec3_sub(p[1], p[3]), 0.5f);
        nn = geomlib_vec3_cross(d, e);
        nl = geomlib_vec3_length(nn);
        if (nl > 1e-30f) {
            nn = geomlib_vec3_mul(nn, 1.0f / nl);
            /* e lies a quarter turn ahead of d, so turn it back by -90 degrees */
            w = geomlib_vec3_mul(geomlib_vec3_add(d, geomlib_vec3_cross(e, nn)), 0.5f);
            r = geomlib_vec3_cross(nn, w);
            p[0] = geomlib_vec3_add(c, w);
            p[1] = geomlib_vec3_add(c, r);
            p[2] = geomlib_vec3_sub(c, w);
            p[3] = geomlib_vec3_sub(c, r);
        }
        if (fit->squares) memcpy(fit->squares + 4 * i, p, sizeof(p));
        else {
            for (k = 0; k < 4; ++k) fit->sum[f[k]] = geomlib_vec3_add(fit->sum[f[k]], p[k]);
        }
    }
}

static void part_project_range(size_t begin, size_t end, unsigned thread_id, void *user)
{
    part_fit *fit = (part_fit *)user;
    geomlib_vec3 *v = fit->q->vertices;
    (void)thread_id;
    for (size_t i = begin; i < end; ++i) {
        if (fit->rim && fit->rim->fixed[i]) continue;
        if (fit->off) {
            uint32_t count = fit->off[i + 1] - fit->off[i];
            geomlib_vec3 sum = {0};
            if (!count) continue;
            if (fit->sum) sum = fit->sum[i];
            else {
                for (uint32_t j = fit->off[i]; j < fit->off[i + 1]; ++j)
                    sum = geomlib_vec3_add(sum, fit->squares[fit->corners[j]]);
            }
            v[i] = geomlib_vec3_mul(sum, 1.0f / (float)count);
        }
        if (fit->rim && fit->rim->at[i] != SIZE_MAX) geomlib_fq_rim_project(fit->rim, i, &v[i]);
        else if (fit->hint) {
            geomlib_vec3 pt;
            if (geomlib_accel_project_hint(fit->acc, v[i], &pt, &fit->hint[i]) &&
                isfinite(pt.x) && isfinite(pt.y) && isfinite(pt.z)) v[i] = pt;
        } else geomlib_qm_project_vertex(&v[i], fit->acc);
    }
}

static void part_fit_squares(part_fit *fit, int iterations)
{
    size_t n = fit->q->vertex_count, faces = fit->q->quad_count;
    for (int it = 0; it < iterations; ++it) {
        if (fit->sum) {
            memset(fit->sum, 0, n * sizeof(geomlib_vec3));
            part_square_range(0, faces, 0, fit);
        } else qm_project_batch(faces, part_square_range, fit);
        if (fit->rim) part_project_range(0, n, 0, fit);
        else qm_project_batch(n, part_project_range, fit);
    }
}

/* Score of a finished part: the triangle based minimum decides until it is safe. */
static double part_score(const geomlib_quadmesh *q, geomlib_quadmesh_stats *st)
{
    if (!q->triangle_count) geomlib_qm_fit_stats(q, st);
    else if (geomlib_quadmesh_compute_stats(q, st) != GEOMLIB_MESH_SUCCESS) return -1e300;
    return fmin((double)st->min_scaled_jacobian, 0.25) * 4.0 + fmin((double)st->min_corner_jacobian, 0.5) +
           (double)st->mean_corner_jacobian;
}

#define FQ_PROXY_MAX_DEVIATION 0.3f

/* The square score can plateau just above the angle gate. Spend another
 * fitting batch only for a near miss, while the projection hints are live.
 * Use the same corners and accumulation order as the final validation. */
static int part_proxy_needs_fit(const geomlib_quadmesh *q)
{
    float sum = 0.0f;
    for (size_t i = 0; i < q->quad_count; ++i) {
        const uint32_t *f = q->quads + 4 * i;
        const geomlib_vec3 *v = q->vertices;
        for (int j = 0; j < 4; ++j) {
            float a = qm_angle_deg(v[f[(j + 3) % 4]], v[f[j]], v[f[(j + 1) % 4]]);
            sum += fabsf(a - 90.0f);
        }
    }
    float mean = sum / (4.0f * (float)q->quad_count);
    return mean > FQ_PROXY_MAX_DEVIATION && mean <= 1.2f * FQ_PROXY_MAX_DEVIATION;
}

static int part_fit_best(geomlib_quadmesh *q, const geomlib_accel *acc, fq_rim *rim, int proxy)
{
    static const int steps[4] = {4, 8, 16, 32};
    size_t n = q->vertex_count, bytes = n * sizeof(geomlib_vec3), nc = 4 * q->quad_count;
    geomlib_vec3 *best = NULL;
    geomlib_quadmesh_stats st;
    part_fit fit = {q, acc, rim, NULL, NULL, NULL, NULL, NULL};
    struct timespec last = {0};
    double score;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (q->quad_count > UINT32_MAX / 4 || nc > SIZE_MAX / sizeof(geomlib_vec3) ||
        n > SIZE_MAX / sizeof(geomlib_vec3)) return rc;
    best = (geomlib_vec3 *)malloc(bytes);
    fit.off = (uint32_t *)calloc(n + 2, sizeof(uint32_t));
    if (!best || !fit.off) goto done;
    for (size_t i = 0; i < nc; ++i) ++fit.off[q->quads[i] + 2];
    for (size_t i = 2; i <= n + 1; ++i) fit.off[i] += fit.off[i - 1];
    if (!rim && n >= 65536) {
        fit.corners = (uint32_t *)malloc(nc * sizeof(uint32_t));
        fit.squares = (geomlib_vec3 *)malloc(nc * sizeof(geomlib_vec3));
        if (!fit.corners || !fit.squares) goto done;
        for (size_t i = 0; i < nc; ++i)
            fit.corners[fit.off[q->quads[i] + 1]++] = (uint32_t)i;
        if (acc) {
            fit.hint = (uint32_t *)malloc(n * sizeof(uint32_t));
            if (!fit.hint) goto done;
            memset(fit.hint, 0xff, n * sizeof(uint32_t));
        }
    } else {
        memmove(fit.off, fit.off + 1, (n + 1) * sizeof(uint32_t));
        fit.sum = (geomlib_vec3 *)malloc(bytes);
        if (!fit.sum) goto done;
    }
    memcpy(best, q->vertices, bytes);
    score = part_score(q, &st);
    for (int k = 0; k < 4; ++k) {
        double s, gain;
        part_profile(&last, NULL);
        part_fit_squares(&fit, steps[k]);
        part_profile(&last, "fit");
        s = part_score(q, &st);
        part_profile(&last, "score");
        if (getenv("FQ_PROFILE"))
            fprintf(stderr, "fq fit: steps=%d min=%.6f corner=%.6f score=%.9f\n",
                    steps[k], st.min_scaled_jacobian, st.min_corner_jacobian, s);
        gain = s - score;
        if (gain > 0) { score = s; memcpy(best, q->vertices, bytes); }
        else if (k > 1) break;
        /* On a proxy the local fan pass below handles isolated poor faces.
         * Stop when further global fitting barely improves the mean. */
        if (proxy && k >= 1 && k < 3 && gain < 0.00005 && st.min_corner_jacobian > 0.5f &&
            (gain <= 0 || !part_proxy_needs_fit(q))) break;
    }
    memcpy(q->vertices, best, bytes);
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(fit.sum); free(fit.off); free(fit.corners); free(fit.squares); free(fit.hint);
    free(best);
    return rc;
}

static int part_polish(geomlib_quadmesh *q, const geomlib_quadremesh_params *p,
                       const geomlib_accel *acc, fq_rim *rim, int proxy)
{
    size_t i, bytes = q->vertex_count * sizeof(geomlib_vec3);
    uint8_t *locked;
    geomlib_vec3 *raw;
    geomlib_quadmesh_stats st;
    double score;
    int rc;
    if (!p->project_to_surface && p->smoothing_iterations <= 0 && p->planarize_iterations <= 0)
        return GEOMLIB_MESH_SUCCESS;
    locked = rim ? (uint8_t *)calloc(q->vertex_count, 1) : NULL;
    raw = (geomlib_vec3 *)malloc(bytes);
    if ((rim && !locked) || !raw) { free(locked); free(raw); return GEOMLIB_MESH_ERROR_MEMORY; }
    struct timespec last = {0};
    part_profile(&last, NULL);
    if (!rim) {
        part_fit initial = {q, acc, NULL, NULL, NULL, NULL, NULL, NULL};
        qm_project_batch(q->vertex_count, part_project_range, &initial);
    } else {
        for (i = 0; i < q->vertex_count; ++i) {
            locked[i] = rim->at[i] != SIZE_MAX;
            if (!locked[i]) geomlib_qm_project_vertex(&q->vertices[i], acc);
        }
    }
    part_profile(&last, "project");
    /* Smoothing rounds off the corners of a cube, so the plain grid competes. */
    memcpy(raw, q->vertices, bytes);
    score = part_score(q, &st);
    geomlib_qm_relax(q, locked, p->smoothing_iterations, p->planarize_iterations, acc);
    part_profile(&last, "relax");
    rc = part_fit_best(q, acc, rim, proxy);
    if (rc == GEOMLIB_MESH_SUCCESS && part_score(q, &st) <= score) memcpy(q->vertices, raw, bytes);
    free(locked); free(raw);
    return rc;
}

/* Largest distance of a transition from its integers. */
static double part_seam_residual(const fq_seam_pair *pairs, size_t np, const double *uv)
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

/* Move the free points by up to 1e-4 quads. On flat symmetric input many edges of the
 * mesh lie on grid lines up to rounding, which the pullback cannot trace. */
static void part_nudge(const fq_lattice *lat, const double *uv, size_t n, uint64_t seed, double *u)
{
    size_t i;
    int e;
    for (i = 0; i < n; ++i) {
        double d[2] = {0.0, 0.0}, x, y;
        for (e = 0; e < 2 && lat->var[i] >= 0; ++e) {
            geomlib_pcg32 rng;
            size_t a = 2 * (size_t)lat->var[i] + (size_t)e;
            if (lat->dof[a] < 0) continue;
            geomlib_pcg32_init(&rng, (uint64_t)a, seed);
            d[e] = 2e-4 * (geomlib_pcg32_nextd(&rng) - 0.5);
        }
        switch (lat->rot[i] & 3) {
            case 0: x = d[0]; y = d[1]; break;
            case 1: x = -d[1]; y = d[0]; break;
            case 2: x = -d[0]; y = -d[1]; break;
            default: x = d[1]; y = -d[0]; break;
        }
        u[i] = 0.5 * (uv[2 * i] + x);
        u[n + i] = 0.5 * (uv[2 * i + 1] + y);
    }
}

/* Smaller of the triangle shapes when a quad is split at vertex k. */
static float part_split(const geomlib_quadmesh *q, const uint32_t *v, int k)
{
    const geomlib_vec3 *x = q->vertices;
    geomlib_vec3 a = x[v[k]], c = x[v[k + 2]];
    return fminf(geomlib_qm_tri_shape(a, x[v[k + 1]], c), geomlib_qm_tri_shape(a, c, x[v[(k + 3) & 3]]));
}

/* Smallest sine of the corners of a quad, negative where it is dented, or the shape of
 * its triangles where that is worse. A square gets 1 for both. */
static double part_corner_score(const geomlib_quadmesh *q, size_t f, double scale)
{
    const uint32_t *v = &q->quads[4 * f];
    geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(q->vertices[v[2]], q->vertices[v[0]]),
                                        geomlib_vec3_sub(q->vertices[v[3]], q->vertices[v[1]]));
    double lo = 1.0, nl = (double)geomlib_vec3_length(n);
    int k;
    for (k = 0; k < 4; ++k) {
        geomlib_vec3 a = geomlib_vec3_sub(q->vertices[v[(k + 1) & 3]], q->vertices[v[k]]);
        geomlib_vec3 b = geomlib_vec3_sub(q->vertices[v[(k + 3) & 3]], q->vertices[v[k]]);
        double d = (double)geomlib_vec3_length(a) * (double)geomlib_vec3_length(b) * nl;
        lo = fmin(lo, d > 0.0 ? (double)geomlib_vec3_dot(geomlib_vec3_cross(a, b), n) / d : -1.0);
    }
    return fmin(lo, scale * (double)fmaxf(part_split(q, v, 0), part_split(q, v, 1)));
}

static double part_corner(const geomlib_quadmesh *q, size_t f)
{
    return part_corner_score(q, f, 1.2);
}

static geomlib_vec3 part_diagonal_normal(const geomlib_vec3 *v, const uint32_t *f)
{
    return geomlib_vec3_cross(geomlib_vec3_sub(v[f[2]], v[f[0]]), geomlib_vec3_sub(v[f[3]], v[f[1]]));
}

/* Keep the orientation of the original fan. Collapsed faces have no preferred side. */
static int part_keeps_fan(const geomlib_quadmesh *q, const geomlib_vec3 *original,
                          const uint32_t *fan, size_t count)
{
    size_t k;
    for (k = 0; k < count; ++k) {
        const uint32_t *f = &q->quads[4 * (size_t)fan[k]];
        geomlib_vec3 n = part_diagonal_normal(original, f);
        if (geomlib_vec3_dot(n, part_diagonal_normal(q->vertices, f)) < 0.0f) return 0;
    }
    return 1;
}

/* A face can span the tip of a ridge even when all four vertices lie on
 * the input. Bound the error of both triangles used for surface output. */
static double part_chord(const geomlib_quadmesh *q, size_t i, const geomlib_accel *acc)
{
    const uint32_t *f = q->quads + 4 * i;
    const geomlib_vec3 *v = q->vertices;
    double worst = 0;
    for (int k = 1; k <= 2; ++k) {
        geomlib_vec3 center = geomlib_vec3_mul(geomlib_vec3_add(v[f[0]],
            geomlib_vec3_add(v[f[k]], v[f[k + 1]])), 1.0f / 3.0f), hit;
        float dist;
        if (!geomlib_accel_closest_point(acc, center, &hit, &dist, NULL) || !isfinite(dist)) return HUGE_VAL;
        worst = fmax(worst, dist);
    }
    return worst;
}

typedef struct {
    const geomlib_quadmesh *q;
    const geomlib_accel *acc;
    double *errors;
    const geomlib_vec3 *source;
    const uint32_t *targets;
} part_chords;

static double part_ridge_error(const part_chords *d, size_t i)
{
    double chord = part_chord(d->q, i, d->acc);
    if (!d->targets[i]) return chord;
    geomlib_vec3 p = d->source[d->targets[i] - 1];
    /* Balance one edge length of source error against 0.8 of chord
     * error, leaving some margin below both acceptance limits. */
    return fmax(chord, 0.8 * sqrt(geomlib_fq_face_distance2(d->q, i, p)));
}

static void part_chord_range(size_t begin, size_t end, unsigned thread_id, void *user)
{
    const part_chords *d = user;
    (void)thread_id;
    for (size_t i = begin; i < end; ++i) d->errors[i] = part_ridge_error(d, i);
}

/* Use the fan scratch only after shape repair has fixed the diagonal.
 * Every changed vertex stays on the input surface, all incident normals
 * keep their orientation, and no already sound face can violate a gate. */
static int part_fit_ridges(geomlib_quadmesh *q, const geomlib_accel *acc, double quad,
                           const size_t *start, const uint32_t *fan, geomlib_vec3 *original,
                           double *errors, const geomlib_trimesh *source, int direct)
{
    uint32_t *targets = malloc(q->quad_count * sizeof(*targets));
    if (!targets) return GEOMLIB_MESH_ERROR_MEMORY;
    int rc = geomlib_fq_ridge_targets(source, q, quad, targets);
    if (rc != GEOMLIB_MESH_SUCCESS) { free(targets); return rc; }
    part_chords chords = {q, acc, errors, source->vertices, targets};
    const double threshold = (direct ? .64 : .70) * quad;
    memcpy(original, q->vertices, q->vertex_count * sizeof(geomlib_vec3));
    qm_project_batch(q->quad_count, part_chord_range, &chords);
    for (int sweep = 0; sweep < (direct ? 8 : 6); ++sweep) {
        double step = quad * 0.15 / (1 << sweep);
        int active = 0;
        for (size_t i = 0; i < q->vertex_count; ++i) {
            double worst = 0;
            geomlib_vec3 at, best, n = {0}, x, y;
            for (size_t j = start[i]; j < start[i + 1]; ++j) worst = fmax(worst, errors[fan[j]]);
            if (worst <= threshold) continue;
            active = 1;
            at = best = q->vertices[i];
            for (size_t j = start[i]; j < start[i + 1]; ++j)
                n = geomlib_vec3_add(n, part_diagonal_normal(q->vertices, q->quads + 4 * (size_t)fan[j]));
            if (!(geomlib_vec3_length(n) > 0)) continue;
            n = geomlib_vec3_normalize(n);
            x = fabsf(n.x) < 0.8f ? geomlib_vec3_create(1, 0, 0) : geomlib_vec3_create(0, 1, 0);
            x = geomlib_vec3_normalize(geomlib_vec3_cross(n, x));
            y = geomlib_vec3_cross(n, x);
            for (int d = 0; d < (direct ? 14 : 8); ++d) {
                double angle = d * (M_PI / 4.0), error = 0;
                geomlib_vec3 trial = geomlib_vec3_add(at, geomlib_vec3_add(
                    geomlib_vec3_mul(x, (float)(step * cos(angle))), geomlib_vec3_mul(y, (float)(step * sin(angle)))));
                if (direct && d >= 8) {
                    float shift = (float)((d & 1 ? 1 : -1) * step * 2);
                    trial = at;
                    if (d < 10) trial.x += shift;
                    else if (d < 12) trial.y += shift;
                    else trial.z += shift;
                }
                if (!geomlib_accel_closest_point(acc, trial, &q->vertices[i], NULL, NULL) ||
                    geomlib_vec3_length(geomlib_vec3_sub(q->vertices[i], original[i])) > (direct ? .6 : .3) * quad ||
                    !part_keeps_fan(q, original, fan + start[i], start[i + 1] - start[i])) continue;
                for (size_t j = start[i]; j < start[i + 1] && error < worst; ++j) {
                    uint32_t f = fan[j];
                    if (part_split(q, q->quads + 4 * (size_t)f, 0) < (direct ? .24f : .47f) ||
                        part_corner_score(q, f, 2.0) < (direct ? .50 : .8)) { error = HUGE_VAL; break; }
                    error = fmax(error, part_ridge_error(&chords, f));
                }
                if (error < worst) { worst = error; best = q->vertices[i]; }
            }
            q->vertices[i] = best;
            for (size_t j = start[i]; j < start[i + 1]; ++j)
                errors[fan[j]] = part_ridge_error(&chords, fan[j]);
        }
        if (!active) break;
    }
    free(targets);
    /* Direct fits refresh targets until both errors are small. */
    if (direct) {
        for (size_t i = 0; i < q->quad_count; ++i)
            if (errors[i] > .80 * quad) return GEOMLIB_MESH_ERROR_INVALID;
        return GEOMLIB_MESH_SUCCESS;
    }
    /* A target may now be closer to a different face. Only the actual
     * chord is binding here. Source coverage is checked separately. */
    for (size_t i = 0; i < q->quad_count; ++i)
        if (!(errors[i] <= 0.85 * quad) && !(part_chord(q, i, acc) <= 0.85 * quad))
            return GEOMLIB_MESH_ERROR_INVALID;
    return GEOMLIB_MESH_SUCCESS;
}

enum { FQ_FIT_NORMAL, FQ_FIT_DEGENERATE, FQ_FIT_PAIRED, FQ_FIT_DIRECT };

/* The fits above average over all quads, which can leave dents next to sharp corners of
 * the boundary. Move the vertices of the flat quads one by one to where the worst corner
 * around them opens most. */
static int part_fit_corners(geomlib_quadmesh *q, const geomlib_accel *acc, fq_rim *rim, double quad,
                            int mode, const geomlib_trimesh *proxy)
{
    int degenerate = mode == FQ_FIT_DEGENERATE;
    int direct = mode == FQ_FIT_DIRECT;
    const double scale = proxy ? 0.805 / 0.475 : (mode == FQ_FIT_PAIRED ? 1.0 : 1.2);
    /* Nearly collapsed pairings need smaller steps than a dented field
     * mesh. For both closed fits, bound movement from the initial mesh. */
    const double flat = proxy ? 0.805 : degenerate ? 0.1 : (rim ? 0.35 : 0.25);
    const double limit = (degenerate ? 0.1 : 0.25) * quad;
    geomlib_vec3 *original = NULL;
    size_t n = q->vertex_count, i, k, *start = (size_t *)calloc(n + 2, sizeof(size_t));
    uint32_t *fan = (uint32_t *)malloc((4 * q->quad_count + 1) * sizeof(uint32_t));
    int sweep, moved = 1, d;
    double step = (rim ? 0.3 : (degenerate ? 0.03 : 0.12)) * quad;
    if (!start || !fan) { free(start); free(fan); return GEOMLIB_MESH_ERROR_MEMORY; }
    if (!rim) {
        original = (geomlib_vec3 *)malloc(n * sizeof(*original));
        if (!original) { free(start); free(fan); return GEOMLIB_MESH_ERROR_MEMORY; }
        memcpy(original, q->vertices, n * sizeof(*original));
    }
    for (i = 0; i < 4 * q->quad_count; ++i) ++start[q->quads[i] + 2];
    for (i = 0; i < n; ++i) start[i + 2] += start[i + 1];
    for (i = 0; i < 4 * q->quad_count; ++i) fan[start[q->quads[i] + 1]++] = (uint32_t)(i / 4);
    /* Only accepted moves change the baseline score of an incident
     * face. Scores are capped at one, so two marks an invalid entry.
     * Never store scores for tentative positions. */
    double *cached = malloc(q->quad_count * sizeof(*cached));
    if (cached)
        for (i = 0; i < q->quad_count; ++i) cached[i] = 2.0;
    for (sweep = 0; !direct && sweep < 40 && step > (rim ? 0.005 : 0.0005) * quad; ++sweep) {
        for (i = 0, moved = 0; i < n; ++i) {
            geomlib_vec3 at = q->vertices[i], best = at, e1, e2, nn = {0.0f, 0.0f, 0.0f};
            size_t edge = rim ? rim->at[i] : SIZE_MAX, best_edge = edge;
            double lo, top;
            if (rim && rim->fixed[i]) continue;
            top = 1.0;
            for (k = start[i]; k < start[i + 1]; ++k) {
                uint32_t f = fan[k];
                if (cached && cached[f] > 1.0) cached[f] = part_corner_score(q, f, scale);
                top = fmin(top, cached ? cached[f] : part_corner_score(q, f, scale));
            }
            if (top >= flat) continue;
            for (k = start[i]; k < start[i + 1]; ++k) {
                const uint32_t *v = &q->quads[4 * (size_t)fan[k]];
                nn = geomlib_vec3_add(nn, geomlib_vec3_cross(geomlib_vec3_sub(q->vertices[v[2]], q->vertices[v[0]]),
                                                             geomlib_vec3_sub(q->vertices[v[3]], q->vertices[v[1]])));
            }
            if (!(geomlib_vec3_length(nn) > 0.0f)) continue;
            nn = geomlib_vec3_normalize(nn);
            e1 = geomlib_vec3_sub(q->vertices[q->quads[4 * (size_t)fan[start[i]]]],
                                  q->vertices[q->quads[4 * (size_t)fan[start[i]] + 2]]);
            e1 = geomlib_vec3_sub(e1, geomlib_vec3_mul(nn, geomlib_vec3_dot(e1, nn)));
            if (!(geomlib_vec3_length(e1) > 0.0f)) continue;
            e1 = geomlib_vec3_normalize(e1);
            e2 = geomlib_vec3_cross(nn, e1);
            for (d = 0; d < 8; ++d) {
                double an = d * (3.14159265358979323846 / 4.0);
                q->vertices[i] = geomlib_vec3_add(at, geomlib_vec3_add(geomlib_vec3_mul(e1, (float)(step * cos(an))),
                                                                       geomlib_vec3_mul(e2, (float)(step * sin(an)))));
                if (rim) rim->at[i] = edge;
                if (edge != SIZE_MAX) geomlib_fq_rim_project(rim, i, &q->vertices[i]);
                else geomlib_qm_project_vertex(&q->vertices[i], acc);
                if (!rim && (geomlib_vec3_length(geomlib_vec3_sub(q->vertices[i], original[i])) > limit ||
                             !part_keeps_fan(q, original, fan + start[i], start[i + 1] - start[i]))) continue;
                /* One corner at or below the threshold rules out this move. */
                lo = 1.0;
                for (k = start[i]; k < start[i + 1] && lo > top; ++k)
                    lo = fmin(lo, part_corner_score(q, fan[k], scale));
                if (lo > top + (rim ? 1e-4 : 1e-12)) {
                    top = lo;
                    best = q->vertices[i];
                    if (rim) best_edge = rim->at[i];
                    moved = 1;
                }
            }
            q->vertices[i] = best;
            if (cached && (best.x != at.x || best.y != at.y || best.z != at.z))
                for (k = start[i]; k < start[i + 1]; ++k) cached[fan[k]] = 2.0;
            if (rim) rim->at[i] = best_edge;
        }
        if (!moved || (!rim && sweep % 6 == 5)) step *= 0.5;
    }
    /* A quad is split along the diagonal at its first vertex. Take the better one. */
    for (i = 0; !direct && i < q->quad_count; ++i) {
        uint32_t *v = &q->quads[4 * i], first = v[0];
        float a = part_split(q, v, 0), b = part_split(q, v, 1);
        if (a >= (proxy ? 0.475f : 0.35f) || b <= a) continue;
        v[0] = v[1]; v[1] = v[2]; v[2] = v[3]; v[3] = first;
    }
    int rc = GEOMLIB_MESH_SUCCESS;
    if (proxy) rc = cached ? part_fit_ridges(q, acc, quad, start, fan, original, cached, proxy, direct)
                           : GEOMLIB_MESH_ERROR_MEMORY;
    free(cached);
    free(original); free(start); free(fan);
    return rc;
}

/* Polish with a vertex on every bend of the boundary, or without if that costs too
 * much quality. */
static int part_polish_open(geomlib_quadmesh *q, const geomlib_quadremesh_params *p, const geomlib_accel *acc,
                            const geomlib_trimesh *work, const fq_boundary *bd)
{
    size_t bytes = q->vertex_count * sizeof(geomlib_vec3);
    geomlib_vec3 *raw = (geomlib_vec3 *)malloc(bytes);
    int rc = GEOMLIB_MESH_SUCCESS, snap;
    if (!raw) return GEOMLIB_MESH_ERROR_MEMORY;
    memcpy(raw, q->vertices, bytes);
    for (snap = bd->shift ? 2 : 1; snap >= 0 && rc == GEOMLIB_MESH_SUCCESS; --snap) {
        fq_rim rim;
        geomlib_quadmesh_stats st;
        int sep = 0;
        memcpy(q->vertices, raw, bytes);
        rc = geomlib_fq_rim_init(&rim, work, bd, snap, q);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = part_polish(q, p, acc, &rim, 0);
        if (rc == GEOMLIB_MESH_SUCCESS && p->project_to_surface)
            rc = part_fit_corners(q, acc, &rim, bd->quad, FQ_FIT_NORMAL, NULL);
        if (rc == GEOMLIB_MESH_SUCCESS && p->project_to_surface)
            rc = part_separate_rim(q, acc, &rim, bd->quad, &sep);
        geomlib_fq_rim_free(&rim);
        if (rc == GEOMLIB_MESH_SUCCESS && geomlib_quadmesh_compute_stats(q, &st) == GEOMLIB_MESH_SUCCESS &&
            st.min_scaled_jacobian > 0.2f) {
            if (sep || !p->project_to_surface) break;
            {
                double min_corner = 1.0;
                size_t f;
                for (f = 0; f < q->quad_count; ++f)
                    min_corner = fmin(min_corner, part_corner(q, f));
                if (min_corner > 0.2) break;
            }
        }
    }
    free(raw);
    return rc;
}

/* Whether an earlier attempt on the same cut mesh has unfolded the same map. */
static int part_seen(const fq_lattice *seen, const fq_lattice_map *m, size_t n)
{
    size_t i;
    for (i = 0; i < seen->count; ++i)
        if (seen->maps[i].tried && memcmp(seen->maps[i].uv, m->uv, 2 * n * sizeof(double)) == 0 &&
            memcmp(seen->maps[i].off, m->off, 2 * n * sizeof(double)) == 0)
            return 1;
    return 0;
}

#define FQ_PIN_MAX_FOLDS 4 /* folds above this are too slow to unfold with the loop held still */

/* Unfold a folded map keeping the points of the boundary loop where they are: they
 * decide how the rim is traced, and moving them loses corners. Only the inside moves. */
static int part_unfold(const geomlib_trimesh *cut, const fq_lattice *lat, const double *off,
                       double *uv, size_t *folds, int pin)
{
    int *dof = NULL;
    double *off2 = NULL;
    size_t v;
    int rc;
    if (pin && lat->rim && lat->nvar) {
        dof = (int *)malloc(2 * lat->nvar * sizeof(int));
        off2 = (double *)malloc(2 * cut->vertex_count * sizeof(double));
    }
    if (dof && off2) {
        memcpy(dof, lat->dof, 2 * lat->nvar * sizeof(int));
        memcpy(off2, off, 2 * cut->vertex_count * sizeof(double));
        for (v = 0; v < cut->vertex_count; ++v)
            if (lat->rim[v] && lat->var[v] >= 0) {
                dof[2 * (size_t)lat->var[v]] = -1;
                dof[2 * (size_t)lat->var[v] + 1] = -1;
                off2[2 * v] = uv[2 * v];
                off2[2 * v + 1] = uv[2 * v + 1];
            }
    }
    rc = geomlib_fq_unfold(cut, lat->nvar, lat->var, lat->rot, dof ? dof : lat->dof,
                           off2 ? off2 : off, uv, folds);
    free(dof);
    free(off2);
    return rc;
}

/* Turn d by k quarter turns. */
static void part_turn(int k, const double d[2], double out[2])
{
    switch (k & 3) {
        case 0: out[0] = d[0]; out[1] = d[1]; break;
        case 1: out[0] = -d[1]; out[1] = d[0]; break;
        case 2: out[0] = -d[0]; out[1] = -d[1]; break;
        default: out[0] = d[1]; out[1] = -d[0]; break;
    }
}

/* Whether two vertices of the cut mesh are copies of one vertex on a seam. */
static int part_same_vertex(const geomlib_trimesh *cut, const fq_lattice *lat, size_t a, size_t b)
{
    return lat->var[a] >= 0 && lat->var[a] == lat->var[b] &&
           memcmp(&cut->vertices[a], &cut->vertices[b], sizeof(geomlib_vec3)) == 0;
}

typedef struct fq_side_point {
    uint32_t v;     /* cut vertex */
    double dir[2];  /* direction of the side in the map there */
    double at, arc; /* distance from the first corner in the map and on the surface */
} fq_side_point;

/* A side between two corners can run past one of them in the map and come back without
 * a fold. That corner then gets two quads too few and a vertex next to it two too many.
 * Spread the vertices of such sides by their distance on the surface. */
static int part_straighten(const geomlib_trimesh *cut, const fq_lattice *lat, double *uv, size_t *changed)
{
    size_t V = cut->vertex_count, n = 3 * cut->triangle_count, i, j, k;
    uint32_t *opp = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    uint32_t *next = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    fq_side_point *s = (fq_side_point *)malloc((V + 1) * sizeof(fq_side_point));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    *changed = 0;
    if (!opp || !next || !s) goto done;
    rc = geomlib_fq_half_edges(cut, opp);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < V; ++i) next[i] = UINT32_MAX;
    /* No edge inside the surface joins two boundary vertices, so none of these is a seam. */
    for (i = 0; i < n; ++i) {
        uint32_t a = cut->indices[i], b = cut->indices[i % 3 == 2 ? i - 2 : i + 1];
        if (opp[i] == UINT32_MAX && lat->rim[a] && lat->rim[b]) next[a] = b;
    }
    for (i = 0; i < V; ++i) {
        size_t m = 1;
        double far = 0.0, all;
        int back = 0;
        if (lat->rim[i] != 2 || next[i] == UINT32_MAX) continue;
        s[0].v = (uint32_t)i;
        s[0].at = s[0].arc = s[0].dir[0] = s[0].dir[1] = 0.0;
        /* The side is a straight line. Its first part shows along which axis. */
        for (j = i; next[j] != UINT32_MAX;) {
            double d[2], len;
            j = next[j];
            d[0] = uv[2 * j] - uv[2 * i];
            d[1] = uv[2 * j + 1] - uv[2 * i + 1];
            len = sqrt(d[0] * d[0] + d[1] * d[1]);
            if (len > far) { far = len; s[0].dir[0] = d[0] / len; s[0].dir[1] = d[1] / len; }
            if (lat->rim[j] == 2) break;
        }
        if (!(far > 1e-6)) continue;
        while (m < V) {
            const fq_side_point *a = &s[m - 1];
            fq_side_point *b = &s[m];
            uint32_t w = next[a->v];
            if (w != UINT32_MAX) {
                b->v = w;
                b->dir[0] = a->dir[0];
                b->dir[1] = a->dir[1];
                b->at = a->at + (uv[2 * w] - uv[2 * a->v]) * a->dir[0] + (uv[2 * w + 1] - uv[2 * a->v + 1]) * a->dir[1];
                b->arc = a->arc + (double)geomlib_vec3_length(geomlib_vec3_sub(cut->vertices[w], cut->vertices[a->v]));
                ++m;
                if (lat->rim[w] == 2) break;
            } else {
                /* A seam ends here. The side goes on at the other copy of the vertex. */
                for (k = 0; k < V && (k == a->v || next[k] == UINT32_MAX || !part_same_vertex(cut, lat, k, a->v)); ++k) {}
                if (k == V) break;
                *b = *a;
                b->v = (uint32_t)k;
                part_turn(lat->rot[k] - lat->rot[a->v], a->dir, b->dir);
                ++m;
            }
        }
        if (lat->rim[s[m - 1].v] != 2) continue;
        all = s[m - 1].at;
        if (!(fabs(all) > 1e-6) || !(s[m - 1].arc > 0.0)) continue;
        for (j = 1; j < m; ++j)
            back |= next[s[j - 1].v] == s[j].v && !((s[j].at - s[j - 1].at) * all > 0.0);
        if (!back) continue;
        for (j = 1; j + 1 < m; ++j) {
            double move = all * s[j].arc / s[m - 1].arc - s[j].at;
            if (next[s[j].v] != UINT32_MAX && next[s[j - 1].v] == s[j].v) {
                uv[2 * s[j].v] += move * s[j].dir[0];
                uv[2 * s[j].v + 1] += move * s[j].dir[1];
            } else if (next[s[j].v] == UINT32_MAX) {
                /* All copies of a vertex on a seam move together. */
                for (k = 0; k < V; ++k) {
                    double d[2];
                    if (!part_same_vertex(cut, lat, k, s[j].v)) continue;
                    part_turn(lat->rot[k] - lat->rot[s[j].v], s[j].dir, d);
                    uv[2 * k] += move * d[0];
                    uv[2 * k + 1] += move * d[1];
                }
            }
        }
        ++*changed;
    }
done:
    free(opp); free(next); free(s);
    return rc;
}

/* Two vertices of a coarse boundary edge can project onto the same rim corner, leaving
 * one sliver quad. Move the free one along its rim edge until the pair is apart. */
static int part_separate_rim(geomlib_quadmesh *q, const geomlib_accel *acc, fq_rim *rim, double quad, int *moved)
{
    size_t n = 4 * q->quad_count, i, j;
    qm_corner *c = (qm_corner *)malloc((n + 1) * sizeof(qm_corner));
    double minsep = FQ_RIM_MIN_SEP * quad, small = FQ_RIM_SHORT * quad;
    int pass;
    *moved = 0;
    if (!c) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < n; ++i) {
        uint32_t x = q->quads[i], y = q->quads[i % 4 == 3 ? i - 3 : i + 1];
        c[i].a = x < y ? x : y;
        c[i].b = x < y ? y : x;
        c[i].face = (uint32_t)(i / 4);
    }
    geomlib_qm_sort_corners(c, n);
    for (pass = 0; pass < 4; ++pass) {
        int changed = 0;
        for (i = 0; i < n; i = j) {
            uint32_t a, b;
            geomlib_quadmesh_stats st;
            double base, best = -1e300;
            geomlib_vec3 bestx = {0.0f, 0.0f, 0.0f};
            int side, bw = -1;
            for (j = i + 1; j < n && c[j].a == c[i].a && c[j].b == c[i].b; ++j) {}
            if (j - i != 1) continue;
            a = c[i].a; b = c[i].b;
            if (rim->at[a] == SIZE_MAX || rim->at[b] == SIZE_MAX) continue;
            if (!(geomlib_vec3_length(geomlib_vec3_sub(q->vertices[a], q->vertices[b])) < (float)small)) continue;
            if (geomlib_quadmesh_compute_stats(q, &st) != GEOMLIB_MESH_SUCCESS) continue;
            base = st.min_scaled_jacobian;
            for (side = 0; side < 2; ++side) {
                uint32_t w = side ? b : a, o = side ? a : b;
                geomlib_vec3 A, B, dir, w0, old;
                size_t k;
                float len, bq, cq, disc, s, cand[6];
                int nc = 0, ci;
                if (rim->fixed[w]) continue;
                k = rim->at[w];
                A = rim->m->vertices[rim->b->vert[k]];
                B = rim->m->vertices[rim->b->vert[geomlib_fq_rim_next(rim->b, k)]];
                dir = geomlib_vec3_sub(B, A);
                len = geomlib_vec3_length(dir);
                if (!(len > 0.0f)) continue;
                dir = geomlib_vec3_mul(dir, 1.0f / len);
                w0 = geomlib_vec3_sub(q->vertices[o], A);
                bq = geomlib_vec3_dot(w0, dir);
                cq = geomlib_vec3_dot(w0, w0) - (float)(minsep * minsep);
                disc = bq * bq - cq;
                cand[nc++] = 0.0f;
                cand[nc++] = len;
                if (disc > 0.0f) {
                    cand[nc++] = bq - sqrtf(disc);
                    cand[nc++] = bq + sqrtf(disc);
                }
                cand[nc++] = geomlib_vec3_dot(geomlib_vec3_sub(q->vertices[w], A), dir);
                old = q->vertices[w];
                for (ci = 0; ci < nc; ++ci) {
                    geomlib_vec3 p;
                    double d;
                    s = cand[ci];
                    if (s < 0.0f) s = 0.0f;
                    if (s > len) s = len;
                    p = geomlib_vec3_add(A, geomlib_vec3_mul(dir, s));
                    d = geomlib_vec3_length(geomlib_vec3_sub(p, q->vertices[o]));
                    if (d < (double)minsep * 0.99) continue;
                    q->vertices[w] = p;
                    if (geomlib_quadmesh_compute_stats(q, &st) == GEOMLIB_MESH_SUCCESS &&
                        st.min_scaled_jacobian > best) {
                        best = st.min_scaled_jacobian;
                        bw = (int)w;
                        bestx = p;
                    }
                }
                q->vertices[w] = old;
            }
            if (bw >= 0 && best > base + 1e-5 && best > 0.2) {
                q->vertices[bw] = bestx;
                changed = 1;
                *moved = 1;
                break;
            }
        }
        if (!changed) break;
    }
    free(c);
    if (*moved) {
        size_t v;
        uint8_t *save = (uint8_t *)malloc(q->vertex_count + 1);
        geomlib_vec3 *before = (geomlib_vec3 *)malloc((q->vertex_count + 1) * sizeof(geomlib_vec3));
        geomlib_quadmesh_stats was, now;
        if (save && before) {
            memcpy(before, q->vertices, q->vertex_count * sizeof(geomlib_vec3));
            geomlib_quadmesh_compute_stats(q, &was);
            memcpy(save, rim->fixed, q->vertex_count);
            for (v = 0; v < q->vertex_count; ++v) if (rim->at[v] != SIZE_MAX) rim->fixed[v] = 1;
            part_fit_corners(q, acc, rim, quad, FQ_FIT_NORMAL, NULL);
            memcpy(rim->fixed, save, q->vertex_count);
            if (geomlib_quadmesh_compute_stats(q, &now) != GEOMLIB_MESH_SUCCESS ||
                now.min_scaled_jacobian <= 0.2f || now.min_corner_jacobian < was.min_corner_jacobian)
                memcpy(q->vertices, before, q->vertex_count * sizeof(geomlib_vec3));
        }
        free(save);
        free(before);
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Take the quads of the first good map, else of the best one. For closed
 * parts, work is the original projection surface and lazy_acc caches its
 * index across attempts. Round 0 takes the maps without folds, round 1 the
 * others, except those that `seen` has unfolded. */
static int part_try_maps(const geomlib_trimesh *cut, const fq_seam_pair *pairs, size_t np, fq_lattice *lat,
                         long long chi, double want, const geomlib_quadremesh_params *p, const geomlib_accel *acc,
                         geomlib_accel **lazy_acc, const geomlib_trimesh *work, const fq_boundary *bd,
                         int first, int rounds, const fq_lattice *seen,
                         geomlib_quadmesh *out, double *score_out, int pin)
{
    int rc = GEOMLIB_MESH_ERROR_INVALID, round, debug = getenv("FQ_DEBUG") != NULL;
    size_t i, k;
    /* Maps without folds first, then the others after unfolding them. The first
     * good result is taken, else the best one. */
    for (round = first; round < rounds; ++round) {
        size_t unfolded = 0;
        if (round == 1 && rc == GEOMLIB_MESH_SUCCESS) break;
        for (i = 0; i < lat->count; ++i) {
            if (lat->stream) geomlib_fq_materialize(lat, i, cut);
            fq_lattice_map *m = &lat->maps[i];
            size_t folds = m->folds, wrapped = 0;
            geomlib_quadmesh q = {0};
            geomlib_quadmesh_stats st;
            double score = -1e300, *u, *uv = m->uv, *moved = NULL;
            int prc = GEOMLIB_MESH_SUCCESS, good = 0, tries;
            if ((folds != 0) != (round == 1)) continue;
            /* Unfolding with the boundary loop held still is slow; only maps with a
             * few folds gain from it. */
            if (pin && folds > FQ_PIN_MAX_FOLDS) continue;
            if (folds) {
                if (unfolded++ == FQ_PART_MAX_UNFOLD) break;
                if (bd && m->excess > FQ_OPEN_MAX_EXCESS) break;
                m->tried = 1;
                if (seen && part_seen(seen, m, cut->vertex_count)) continue;
                /* The map stays as it is, to be compared with those of a later attempt. */
                uv = moved = (double *)malloc(2 * cut->vertex_count * sizeof(double));
                if (!uv) return GEOMLIB_MESH_ERROR_MEMORY;
                memcpy(uv, m->uv, 2 * cut->vertex_count * sizeof(double));
                prc = part_unfold(cut, lat, m->off, uv, &folds, pin);
                if (prc == GEOMLIB_MESH_SUCCESS && !folds) prc = geomlib_fq_wrapped(cut, uv, &wrapped);
                if (prc == GEOMLIB_MESH_ERROR_MEMORY) { free(moved); return prc; }
            }
            /* Moving the sides can fold triangles next to them. */
            if (bd && bd->shift && prc == GEOMLIB_MESH_SUCCESS && !folds && !wrapped) {
                size_t sides = 0;
                if (!moved) {
                    moved = (double *)malloc(2 * cut->vertex_count * sizeof(double));
                    if (!moved) return GEOMLIB_MESH_ERROR_MEMORY;
                    memcpy(moved, uv, 2 * cut->vertex_count * sizeof(double));
                    uv = moved;
                }
                prc = part_straighten(cut, lat, uv, &sides);
                if (prc == GEOMLIB_MESH_SUCCESS && sides) {
                    size_t was = folds = geomlib_fq_count_folds(cut, uv);
                    if (folds) prc = part_unfold(cut, lat, m->off, uv, &folds, 1);
                    if (prc == GEOMLIB_MESH_SUCCESS && !folds) prc = geomlib_fq_wrapped(cut, uv, &wrapped);
                    if (debug) fprintf(stderr, "fq: straightened %zu sides folds=%zu->%zu wrapped=%zu\n", sides, was, folds, wrapped);
                }
                if (prc == GEOMLIB_MESH_ERROR_MEMORY) { free(moved); return prc; }
            }
            if (prc == GEOMLIB_MESH_SUCCESS && (folds || wrapped)) prc = GEOMLIB_MESH_ERROR_INVALID;
            struct timespec stage = {0};
            part_profile(&stage, NULL);
            if (prc == GEOMLIB_MESH_SUCCESS) {
                u = (double *)malloc(2 * cut->vertex_count * sizeof(double));
                if (!u) { free(moved); return GEOMLIB_MESH_ERROR_MEMORY; }
                for (k = 0; k < cut->vertex_count; ++k) {
                    u[k] = 0.5 * uv[2 * k];
                    u[cut->vertex_count + k] = 0.5 * uv[2 * k + 1];
                }
                for (tries = 0; tries < (bd ? 3 : 1); ++tries) {
                    if (bd) part_nudge(lat, uv, cut->vertex_count, (uint64_t)tries, u);
                    prc = geomlib_fq_pb_extract(cut, u, u + cut->vertex_count, pairs, np, chi, bd ? bd->nloop : 0,
                                                &q.vertices, &q.vertex_count, &q.quads, &q.quad_count);
                    if (prc != GEOMLIB_MESH_ERROR_INVALID) break;
                }
                free(u);
                part_profile(&stage, "pullback");
            }
            if (prc == GEOMLIB_MESH_SUCCESS && bd) prc = part_polish_open(&q, p, acc, work, bd);
            else if (prc == GEOMLIB_MESH_SUCCESS && !lazy_acc) {
                /* Proxy extraction defers all projection until the maps and cut
                 * have been released. Validate the final mesh after polishing. */
                free(moved);
                *out = q;
                return GEOMLIB_MESH_SUCCESS;
            } else if (prc == GEOMLIB_MESH_SUCCESS) {
                /* The pullback workspace is gone before building the surface index. */
                if (!*lazy_acc) *lazy_acc = geomlib_accel_create(work, GEOMLIB_ACCEL_BUILTIN);
                if (!*lazy_acc) {
                    free(moved);
                    geomlib_quadmesh_free(&q);
                    return GEOMLIB_MESH_ERROR_MEMORY;
                }
                part_profile(&stage, "index");
                prc = part_polish(&q, p, *lazy_acc, NULL, 0);
                part_profile(&stage, "polish");
            }
            if (prc == GEOMLIB_MESH_SUCCESS) prc = geomlib_quadmesh_validate(&q, &st);
            if (prc == GEOMLIB_MESH_SUCCESS) {
                double min_corner = 1.0;
                size_t f;
                score = part_score(&q, &st);
                for (f = 0; f < q.quad_count; ++f)
                    min_corner = fmin(min_corner, part_corner(&q, f));
                good = st.min_scaled_jacobian > 0.2f &&
                       (!p->project_to_surface || min_corner > 0.2);
            }
            part_profile(&stage, "validate");
            if (debug)
                fprintf(stderr, "fq: map %zu/%zu cost=%.4f excess=%.4f area=%.1f/%.1f folds=%zu->%zu wrapped=%zu residual=%.3g quads=%zu rc=%d\n",
                        i + 1, lat->count, m->cost, m->excess, m->area, want, m->folds, folds, wrapped,
                        part_seam_residual(pairs, np, uv), q.quad_count, prc);
            free(moved);
            if (prc == GEOMLIB_MESH_SUCCESS && score > *score_out) {
                geomlib_quadmesh_free(out);
                *out = q;
                memset(&q, 0, sizeof(q));
                *score_out = score;
                rc = GEOMLIB_MESH_SUCCESS;
            }
            geomlib_quadmesh_free(&q);
            if (good) return rc;
        }
    }
    return rc;
}

/* Opt-in diagnostics. RSS is the process high-water mark in KiB on Linux. */
static void part_profile(struct timespec *last, const char *stage)
{
    struct timespec now;
    if (!getenv("FQ_PROFILE") || !timespec_get(&now, TIME_UTC)) return;
    if (stage && last->tv_sec) {
        double elapsed = difftime(now.tv_sec, last->tv_sec) + (now.tv_nsec - last->tv_nsec) * 1e-9;
        long peak = -1, rss = -1;
#if defined(__linux__) && !defined(__EMSCRIPTEN__)
        struct rusage usage;
        if (!getrusage(RUSAGE_SELF, &usage)) peak = usage.ru_maxrss;
        FILE *status = fopen("/proc/self/status", "r");
        if (status) {
            char line[128];
            while (fgets(line, sizeof(line), status))
                if (sscanf(line, "VmRSS: %ld", &rss) == 1) break;
            fclose(status);
        }
#endif
        fprintf(stderr, "fq stage=%s wall_s=%.4f peak_kib=%ld rss_kib=%ld\n", stage, elapsed, peak, rss);
    }
    *last = now;
}

/* One field on one connected closed part. */
static int closed_attempt(const geomlib_trimesh *work, long long chi, double want, int miq, int balanced,
                          const geomlib_quadremesh_params *p, const geomlib_trimesh *source,
                          geomlib_accel **acc,
                          geomlib_quadmesh *out, double *score_out)
{
    geomlib_orientation_field field = {0};
    geomlib_trimesh cut = {0};
    fq_seam_pair *pairs = NULL;
    fq_lattice lat = {0};
    int32_t *cones = NULL;
    uint32_t *seams = NULL, *orig = NULL;
    float *alpha = NULL;
    double *potential = NULL;
    size_t ncone = 0, ns = 0, np = 0;
    int rc, debug = getenv("FQ_DEBUG") != NULL;

    struct timespec last = {0};
    part_profile(&last, NULL);
    *score_out = -1e300;
    rc = miq ? geomlib_field_miq_internal(work, &field, 0, 1)
             : geomlib_orientation_field_internal(work, &field, 1);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    part_profile(&last, "orientation");
    if (chi == 0 && !balanced) {
        /* A torus needs no cones, and those of the field cancel out. */
        cones = (int32_t *)calloc(work->vertex_count, sizeof(int32_t));
        if (!cones) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        rc = geomlib_compute_cut_graph(work, &seams, &ns);
    } else {
        rc = geomlib_field_cones_internal(work, &field, &cones, &ncone, 0);
        if (rc == GEOMLIB_MESH_SUCCESS && balanced) {
            /* A thin handle may absorb nearly the entire cone-free grid.
             * Seven cancelling pairs give the curvature solver freedom to
             * move scale between the handle and the rest of the surface. */
            ncone = 2 * FQ_HANDLE_PAIRS;
            for (size_t i = 0; i < ncone; ++i) cones[i] = i < ncone / 2 ? 1 : -1;
        }
        if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_fq_place_cones(work, cones, ncone, &potential);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_cut_graph_through_cones(work, cones, &seams, &ns);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    part_profile(&last, "cones_and_graph");
    rc = geomlib_cut_mesh(work, seams, ns, &cut, &orig);
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = geomlib_fq_build_seam_pairs(&cut, orig, seams, ns, &pairs, &np);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (np != ns) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
    alpha = (float *)malloc(cut.triangle_count * sizeof(float));
    if (!alpha) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    geomlib_fq_field_angles(&cut, orig, field.directions, alpha);
    geomlib_orientation_field_free(&field);
    part_profile(&last, "cut");
    rc = geomlib_fq_lattice_maps(work, &cut, orig, cones, pairs, np, NULL, alpha, want, 0, 0,
                                 FQ_PART_MAX_MAPS, potential, &lat);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    part_profile(&last, "lattice");
    free(potential); potential = NULL;
    free(alpha); alpha = NULL;
    free(cones); cones = NULL;
    free(seams); seams = NULL;
    free(orig); orig = NULL;
    rc = part_try_maps(&cut, pairs, np, &lat, chi, want, p, NULL, acc, source, NULL,
                       0, 2, NULL, out, score_out, 0);
    part_profile(&last, "pullback_index_and_polish");
done:
    if (debug)
        fprintf(stderr, "fq: closed attempt chi=%lld miq=%d cones=%zu seams=%zu rc=%d\n", chi, miq, ncone, ns, rc);
    geomlib_fq_lattice_free(&lat);
    free(potential);
    free(alpha);
    free(pairs); free(cones); free(seams); free(orig);
    geomlib_trimesh_free(&cut);
    geomlib_orientation_field_free(&field);
    return rc;
}

/* What the attempts on one choice of corners share. */
typedef struct fq_open_setup {
    geomlib_trimesh work, cut;
    fq_boundary bd;
    fq_seam_pair *pairs;
    fq_lattice lat;
    size_t np, ncone, nseam;
    long long chi;
    int rc; /* GEOMLIB_MESH_SUCCESS when there are maps to try */
} fq_open_setup;

static void open_setup_free(fq_open_setup *s)
{
    geomlib_fq_lattice_free(&s->lat);
    free(s->pairs);
    geomlib_fq_boundary_free(&s->bd);
    geomlib_trimesh_free(&s->cut);
    geomlib_trimesh_free(&s->work);
    memset(s, 0, sizeof(*s));
    s->rc = GEOMLIB_MESH_ERROR_INVALID;
}

typedef enum { PART_FIRST, PART_CLOSE_RIM, PART_BALANCE_RIM, PART_SHIFT_RIM } part_search;

/* A tooth rounded to a half turn can require a cone inside the surface. If
 * there is just one such corner and a quarter turn there balances the whole
 * boundary, try the grid without that cone, keeping both sides of the tooth. */
static int part_balance_rim(fq_boundary *bd, long long chi)
{
    size_t i, tooth = SIZE_MAX;
    if (4 * chi - bd->turns != 1) return 0;
    for (i = 0; i < bd->nb; ++i) {
        if (bd->corner[bd->vert[i]] != -2) continue;
        if (tooth != SIZE_MAX) return 0;
        tooth = bd->vert[i];
    }
    if (tooth == SIZE_MAX) return 0;
    bd->corner[tooth] = -1;
    ++bd->turns;
    return 1;
}

/* Shift-only retries let vertices meet bends without forcing extra steps
 * along every long side. */
static void open_setup_build(const geomlib_trimesh *w, double quad, fq_corners corners, int level,
                             double want, int even, part_search search, fq_open_setup *s)
{
    int floor_sides = search == PART_CLOSE_RIM || search == PART_BALANCE_RIM;
    geomlib_trimesh fine = {0}, next = {0};
    int32_t *cones = NULL;
    uint32_t *seams = NULL, *orig = NULL;
    int rc, i, mode;
    memset(s, 0, sizeof(*s));
    rc = geomlib_qm_copy_trimesh(w, &fine);
    for (i = 0; i < level && rc == GEOMLIB_MESH_SUCCESS; ++i) {
        rc = geomlib_subdivide_midpoint(&fine, &next);
        geomlib_trimesh_free(&fine);
        fine = next;
        memset(&next, 0, sizeof(next));
    }
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_fq_split_bridges(&fine, &s->work);
    geomlib_trimesh_free(&fine);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_fq_boundary_build(&s->work, quad, corners, &s->bd);
    s->bd.shift = search != PART_FIRST;
    /* Skip the ways that find the corners of an earlier one. */
    for (mode = 0; mode < (int)corners && rc == GEOMLIB_MESH_SUCCESS; ++mode) {
        fq_boundary other = {0};
        rc = geomlib_fq_boundary_build(&s->work, quad, (fq_corners)mode, &other);
        if (rc == GEOMLIB_MESH_SUCCESS &&
            memcmp(s->bd.corner, other.corner, s->work.vertex_count * sizeof(int32_t)) == 0)
            rc = GEOMLIB_MESH_ERROR_INVALID;
        geomlib_fq_boundary_free(&other);
    }
    if (rc == GEOMLIB_MESH_SUCCESS) {
        cones = (int32_t *)calloc(s->work.vertex_count, sizeof(int32_t));
        if (!cones) rc = GEOMLIB_MESH_ERROR_MEMORY;
    }
    if (rc == GEOMLIB_MESH_SUCCESS) {
        s->chi = (long long)s->work.vertex_count - (long long)(3 * s->work.triangle_count + s->bd.nb) / 2 +
                 (long long)s->work.triangle_count;
        if (search == PART_BALANCE_RIM && !part_balance_rim(&s->bd, s->chi)) rc = GEOMLIB_MESH_ERROR_INVALID;
        else rc = geomlib_fq_open_cones(&s->work, &s->bd, cones, &s->ncone);
    }
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_fq_open_cut(&s->work, &s->bd, cones, &seams, &s->nseam);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_cut_mesh(&s->work, seams, s->nseam, &s->cut, &orig);
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = geomlib_fq_build_seam_pairs(&s->cut, orig, seams, s->nseam, &s->pairs, &s->np);
    if (rc == GEOMLIB_MESH_SUCCESS && s->np != s->nseam) rc = GEOMLIB_MESH_ERROR_INVALID;
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = geomlib_fq_lattice_maps(&s->work, &s->cut, orig, cones, s->pairs, s->np, &s->bd, NULL, want, even, floor_sides,
                                     FQ_PART_MAX_MAPS, NULL, &s->lat);
    free(cones); free(seams); free(orig);
    s->rc = rc;
}

/* The pairing method, which keeps the topology of every surface. */
static int part_pairing(const geomlib_trimesh *part, double quad,
                          const geomlib_quadremesh_params *p, const geomlib_accel *acc, int closed, int one_sided,
                          geomlib_quadmesh *out)
{
    int attempt, rc = GEOMLIB_MESH_ERROR_INVALID;
    /* A one-sided strip often pairs into quads one-for-one as it is. Pairing without
     * pre-remeshing or splitting keeps those quads and their angles; the split modes
     * below build four quads per quad and three per triangle instead. */
    if (one_sided) {
        geomlib_quadremesh_params pp = *p;
        geomlib_quadmesh_stats st;
        pp.output_mode = GEOMLIB_QUAD_OUTPUT_MIXED;
        pp.target_edge_length = 0.0f;
        rc = geomlib_qm_pair(part, &pp, 0.0f, acc, out);
        if (rc == GEOMLIB_MESH_SUCCESS) {
            int vr = geomlib_quadmesh_validate(out, &st);
            int ok = vr == GEOMLIB_MESH_SUCCESS ||
                     (vr == GEOMLIB_MESH_ERROR_INVALID && st.is_manifold);
            if (ok && out->triangle_count == 0 && st.min_scaled_jacobian > 0.2f) return GEOMLIB_MESH_SUCCESS;
        }
        geomlib_quadmesh_free(out);
    }
    for (attempt = 0; attempt < 2; ++attempt) {
        geomlib_quadremesh_params pp = *p;
        geomlib_quadmesh_stats st;
        pp.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
        /* The split into quads halves the edges. */
        pp.target_edge_length = attempt == 0 ? (float)(2.0 * quad) : 0.0f;
        rc = geomlib_qm_pair(part, &pp, 0.0f, acc, out);
        if (rc == GEOMLIB_MESH_SUCCESS) {
            rc = geomlib_quadmesh_validate(out, &st);
            if (rc == GEOMLIB_MESH_ERROR_DEGENERATE && closed &&
                p->project_to_surface && p->smoothing_iterations > 0) {
                rc = part_fit_corners(out, acc, NULL, quad, FQ_FIT_DEGENERATE, NULL);
                if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_quadmesh_validate(out, &st);
            }
            /* A one-sided surface has no orientation to keep. */
            if (rc == GEOMLIB_MESH_ERROR_INVALID && one_sided && st.is_manifold && st.min_scaled_jacobian > 1e-6f)
                rc = GEOMLIB_MESH_SUCCESS;
            if (rc == GEOMLIB_MESH_SUCCESS && ((closed && st.boundary_edges) || out->triangle_count))
                rc = GEOMLIB_MESH_ERROR_INVALID;
        }
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: pairing %d rc=%d\n", attempt, rc);
        if (rc == GEOMLIB_MESH_SUCCESS || rc == GEOMLIB_MESH_ERROR_MEMORY) break;
        geomlib_quadmesh_free(out);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(out);
    return rc;
}

/* Boundary vertices of a quad mesh: an edge that appears once marks both ends. */
static uint8_t *part_boundary_vertices(const geomlib_quadmesh *q)
{
    size_t n = q->quad_count * 4 + q->triangle_count * 3, i, k = 0;
    qm_corner *cs = (qm_corner *)malloc((n ? n : 1) * sizeof(qm_corner));
    uint8_t *boundary = (uint8_t *)calloc(q->vertex_count ? q->vertex_count : 1, 1);
    if (!cs || !boundary) { free(cs); free(boundary); return NULL; }
    for (i = 0; i < q->quad_count; ++i) {
        size_t e;
        for (e = 0; e < 4; ++e) {
            uint32_t a = q->quads[4 * i + e], b = q->quads[4 * i + (e + 1) % 4];
            cs[k].a = a < b ? a : b;
            cs[k].b = a < b ? b : a;
            cs[k].face = 1;
            ++k;
        }
    }
    for (i = 0; i < q->triangle_count; ++i) {
        size_t e;
        for (e = 0; e < 3; ++e) {
            uint32_t a = q->triangles[3 * i + e], b = q->triangles[3 * i + (e + 1) % 3];
            cs[k].a = a < b ? a : b;
            cs[k].b = a < b ? b : a;
            cs[k].face = 1;
            ++k;
        }
    }
    geomlib_qm_sort_corners(cs, n);
    for (i = 0; i < n;) {
        size_t j = i + 1;
        while (j < n && cs[j].a == cs[i].a && cs[j].b == cs[i].b) ++j;
        if (j == i + 1) {
            boundary[cs[i].a] = 1;
            boundary[cs[i].b] = 1;
        }
        i = j;
    }
    free(cs);
    return boundary;
}

static geomlib_quadmesh part_clone_mesh(const geomlib_quadmesh *q)
{
    geomlib_quadmesh c = {0};
    size_t vn = q->vertex_count, qn = q->quad_count, tn = q->triangle_count;
    c.vertex_count = vn;
    c.quad_count = qn;
    c.triangle_count = tn;
    if (vn) c.vertices = (geomlib_vec3 *)malloc(vn * sizeof(geomlib_vec3));
    if (qn) c.quads = (uint32_t *)malloc(qn * 4 * sizeof(uint32_t));
    if (tn) c.triangles = (uint32_t *)malloc(tn * 3 * sizeof(uint32_t));
    if ((vn && !c.vertices) || (qn && !c.quads) || (tn && !c.triangles)) {
        geomlib_quadmesh_free(&c);
        memset(&c, 0, sizeof(c));
        return c;
    }
    if (vn) memcpy(c.vertices, q->vertices, vn * sizeof(geomlib_vec3));
    if (qn) memcpy(c.quads, q->quads, qn * 4 * sizeof(uint32_t));
    if (tn) memcpy(c.triangles, q->triangles, tn * 3 * sizeof(uint32_t));
    return c;
}

/* A pairing fallback can leave a few thin quads. Extra Laplacian steps with the
 * boundary held still often lift their Jacobian; keep them when they do. */
static void part_improve_open(geomlib_quadmesh *q, const geomlib_quadremesh_params *p,
                              const geomlib_accel *acc, double quad, int fit_mode)
{
    static const int steps[] = {2, 5, 10, 15};
    geomlib_quadmesh_stats st, best_st;
    geomlib_quadmesh trial;
    size_t bytes;
    uint8_t *locked;
    float base;
    size_t i;
    if (q->quad_count == 0 || p->smoothing_iterations <= 0) return;
    if (geomlib_quadmesh_compute_stats(q, &st) != GEOMLIB_MESH_SUCCESS ||
        st.min_scaled_jacobian > 0.2f)
        return;
    locked = part_boundary_vertices(q);
    if (!locked) return;
    base = st.min_scaled_jacobian;
    /* Relaxation only changes positions. Continue from each checkpoint
     * even when its score lost, keeping the best positions in q. */
    trial = *q;
    bytes = q->vertex_count * sizeof(*q->vertices);
    trial.vertices = (geomlib_vec3 *)malloc(bytes);
    if (trial.vertices) {
        memcpy(trial.vertices, q->vertices, bytes);
        for (i = 0; i < sizeof(steps) / sizeof(steps[0]); ++i) {
            int extra = steps[i] - (i ? steps[i - 1] : 0);
            geomlib_qm_relax(&trial, locked, extra, 0, p->project_to_surface ? acc : NULL);
            if (geomlib_quadmesh_compute_stats(&trial, &best_st) == GEOMLIB_MESH_SUCCESS &&
                best_st.min_scaled_jacobian > base) {
                memcpy(q->vertices, trial.vertices, bytes);
                base = best_st.min_scaled_jacobian;
            }
        }
        free(trial.vertices);
    }
    /* Local corner moves on interior vertices can open the remaining flat quads. */
    if (p->project_to_surface && acc && base <= 0.2f) {
        fq_rim rim;
        geomlib_quadmesh cand = part_clone_mesh(q);
        if (cand.vertices) {
            memset(&rim, 0, sizeof(rim));
            rim.fixed = locked;
            rim.at = (size_t *)malloc((q->vertex_count ? q->vertex_count : 1) * sizeof(size_t));
            if (rim.at) {
                size_t k;
                for (k = 0; k < q->vertex_count; ++k) rim.at[k] = SIZE_MAX;
                if (part_fit_corners(&cand, acc, &rim, quad, fit_mode, NULL) == GEOMLIB_MESH_SUCCESS &&
                    geomlib_quadmesh_compute_stats(&cand, &st) == GEOMLIB_MESH_SUCCESS &&
                    st.min_scaled_jacobian > base) {
                    geomlib_quadmesh_free(q);
                    *q = cand;
                } else geomlib_quadmesh_free(&cand);
                free(rim.at);
            } else geomlib_quadmesh_free(&cand);
        } else geomlib_quadmesh_free(&cand);
    }
    free(locked);
}

static double part_area(const geomlib_trimesh *part)
{
    double area = 0.0;
    size_t t;
    for (t = 0; t < part->triangle_count; ++t) {
        const uint32_t *f = &part->indices[3 * t];
        area += 0.5 * (double)geomlib_vec3_length(geomlib_vec3_cross(
            geomlib_vec3_sub(part->vertices[f[1]], part->vertices[f[0]]),
            geomlib_vec3_sub(part->vertices[f[2]], part->vertices[f[0]])));
    }
    return area;
}

/* Splitting at the midpoints keeps the surface and gives the maps room. */
static int part_refine(const geomlib_trimesh *part, geomlib_trimesh *fine, const geomlib_trimesh **work)
{
    int rc = GEOMLIB_MESH_SUCCESS;
    *work = part;
    while ((*work)->triangle_count < FQ_PART_MIN_TRIANGLES) {
        geomlib_trimesh next = {0};
        rc = geomlib_subdivide_midpoint(*work, &next);
        geomlib_trimesh_free(fine);
        if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_trimesh_free(&next); break; }
        *fine = next;
        *work = fine;
    }
    return rc;
}

static int part_open_once(const geomlib_trimesh *part, double quad, part_search search,
                          const geomlib_quadremesh_params *p, geomlib_quadmesh *out)
{
    /* Which corners count, how often the mesh is refined first, and whether sides with an
     * uneven number of quads cost extra. Small holes need room for the cones around them,
     * even sides fit bends better but can make worse quads, and outlines like a saw make
     * no good grid lines. Attempts with `from` unfold the maps with folds of that earlier
     * one, which is slow, except those that `seen` has unfolded; `pin` holds the boundary
     * loop still while unfolding. */
    static const struct { fq_corners corners; int level, even, from, seen, pin; } plan[] = {
        {FQ_CORNERS_JOINT, 0, 1, -1, -1, 0}, {FQ_CORNERS_JOINT, 0, 1, 0, -1, 1}, {FQ_CORNERS_JOINT, 0, 0, -1, -1, 0},
        {FQ_CORNERS_JOINT, 1, 0, -1, -1, 0}, {FQ_CORNERS_JOINT, 0, 1, 0, -1, 0}, {FQ_CORNERS_JOINT, 0, 0, 2, 0, 0},
        {FQ_CORNERS_EACH, 0, 0, -1, -1, 0}, {FQ_CORNERS_EACH, 1, 0, -1, -1, 0}, {FQ_CORNERS_EACH, 0, 0, 6, -1, 0},
        {FQ_CORNERS_SHARP, 0, 0, -1, -1, 0}, {FQ_CORNERS_SHARPER, 0, 0, -1, -1, 0}, {FQ_CORNERS_SHARPER, 0, 0, 10, -1, 0}};
    enum { PLANS = sizeof(plan) / sizeof(plan[0]) };
    /* The balanced rim only needs the joint map and its pinned unfold. */
    const int plans = search == PART_BALANCE_RIM ? 2 : PLANS;
    fq_open_setup setup[PLANS];
    geomlib_accel *acc;
    geomlib_trimesh fine = {0};
    const geomlib_trimesh *w;
    uint32_t *opp = (uint32_t *)malloc((3 * part->triangle_count + 1) * sizeof(uint32_t));
    double want = part_area(part) / (quad * quad), best = -1e300;
    int rc, k, j, two_sided, good = 0;
    memset(out, 0, sizeof(*out));
    if (!opp) return GEOMLIB_MESH_ERROR_MEMORY;
    two_sided = geomlib_fq_half_edges(part, opp) == GEOMLIB_MESH_SUCCESS;
    free(opp);
    acc = geomlib_accel_create(part, GEOMLIB_ACCEL_BUILTIN);
    if (!acc) return GEOMLIB_MESH_ERROR_MEMORY;
    rc = part_refine(part, &fine, &w);
    memset(setup, 0, sizeof(setup));
    for (k = 0; k < plans && two_sided && !good && rc != GEOMLIB_MESH_ERROR_MEMORY; ++k) {
        const int unfold = plan[k].from >= 0;
        fq_open_setup *s = &setup[unfold ? plan[k].from : k];
        geomlib_quadmesh q = {0};
        geomlib_quadmesh_stats st;
        double score = -1e300;
        if (!unfold) {
            s->rc = GEOMLIB_MESH_ERROR_INVALID;
            if (plan[k].level && (w->triangle_count << (2 * plan[k].level)) > FQ_OPEN_MAX_REFINED) continue;
            open_setup_build(w, quad, plan[k].corners, plan[k].level, want, plan[k].even, search, s);
        }
        rc = s->rc;
        if (rc == GEOMLIB_MESH_SUCCESS) {
            rc = part_try_maps(&s->cut, s->pairs, s->np, &s->lat, s->chi, want, p, acc, NULL, &s->work, &s->bd,
                               unfold, unfold + 1, plan[k].seen >= 0 ? &setup[plan[k].seen].lat : NULL, &q, &score,
                               plan[k].pin);
            if (getenv("FQ_DEBUG"))
                fprintf(stderr, "fq: open attempt %d chi=%lld loops=%zu corners=%lld cones=%zu seams=%zu rc=%d\n", k,
                        s->chi, s->bd.nloop, (long long)s->bd.turns, s->ncone, s->nseam, rc);
        }
        /* The first good result ends the search, even if a flat one scored better. */
        good = rc == GEOMLIB_MESH_SUCCESS &&
               geomlib_quadmesh_compute_stats(&q, &st) == GEOMLIB_MESH_SUCCESS && st.min_scaled_jacobian > 0.2f &&
               st.min_corner_jacobian > FQ_OPEN_MIN_CORNER;
        if (rc == GEOMLIB_MESH_SUCCESS && (good || score > best)) {
            geomlib_quadmesh_free(out);
            *out = q;
            memset(&q, 0, sizeof(q));
            best = score;
        }
        geomlib_quadmesh_free(&q);
        /* Maps with folds are not unfolded when the others gave quads. */
        if (rc == GEOMLIB_MESH_SUCCESS && !unfold) s->rc = GEOMLIB_MESH_ERROR_INVALID;
        /* Free what no later attempt needs. */
        for (j = 0; j <= k; ++j) {
            int l = k + 1;
            while (l < plans && plan[l].from != j && plan[l].seen != j) ++l;
            if (l == plans) open_setup_free(&setup[j]);
        }
    }
    for (k = 0; k < PLANS; ++k) open_setup_free(&setup[k]);
    if (rc != GEOMLIB_MESH_ERROR_MEMORY) {
        if (out->quad_count) rc = GEOMLIB_MESH_SUCCESS;
        else if (search == PART_BALANCE_RIM) rc = GEOMLIB_MESH_ERROR_INVALID;
        else rc = part_pairing(part, quad, p, acc, 0, !two_sided, out);
    }
    if (rc == GEOMLIB_MESH_SUCCESS && out->quad_count) part_improve_open(out, p, acc, quad, FQ_FIT_NORMAL);
    geomlib_accel_free(acc);
    geomlib_trimesh_free(&fine);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(out);
    return rc;
}

/* Area of the quads as planar pieces, the same way the coverage measure counts it. */
static double part_quad_area(const geomlib_quadmesh *q)
{
    double sum = 0.0;
    size_t i;
    for (i = 0; i < q->quad_count; ++i) {
        const uint32_t *f = &q->quads[4 * i];
        geomlib_vec3 a = geomlib_vec3_sub(q->vertices[f[2]], q->vertices[f[0]]);
        geomlib_vec3 b = geomlib_vec3_sub(q->vertices[f[3]], q->vertices[f[1]]);
        sum += 0.5 * (double)geomlib_vec3_length(geomlib_vec3_cross(a, b));
    }
    return sum;
}

/* The edges that only one face uses, moved to the front of `c`. */
static size_t part_rim_edges(const uint32_t *f, size_t faces, size_t sides, qm_corner *c)
{
    size_t n = sides * faces, i, j, count = 0;
    for (i = 0; i < n; ++i) {
        uint32_t x = f[i], y = f[i % sides == sides - 1 ? i + 1 - sides : i + 1];
        c[i].a = x < y ? x : y;
        c[i].b = x < y ? y : x;
        c[i].face = (uint32_t)(i / sides);
    }
    geomlib_qm_sort_corners(c, n);
    for (i = 0; i < n; i = j) {
        for (j = i + 1; j < n && c[j].a == c[i].a && c[j].b == c[i].b; ++j) {}
        if (j == i + 1) c[count++] = c[i];
    }
    return count;
}

/* Largest squared distance of the ends and middles of the edges `a` from the edges `b`. */
static double part_rim_far(const qm_corner *a, size_t na, const geomlib_vec3 *va,
                           const qm_corner *b, size_t nb, const geomlib_vec3 *vb)
{
    double worst = 0.0;
    size_t i, k;
    int h;
    for (i = 0; i < na; ++i)
        for (h = 0; h < 3; ++h) {
            geomlib_vec3 x = h == 0 ? va[a[i].a] : h == 1 ? va[a[i].b]
                             : geomlib_vec3_mul(geomlib_vec3_add(va[a[i].a], va[a[i].b]), 0.5f);
            double best = 1e300;
            for (k = 0; k < nb && best > worst; ++k) {
                geomlib_vec3 d = geomlib_vec3_sub(vb[b[k].b], vb[b[k].a]), w = geomlib_vec3_sub(x, vb[b[k].a]);
                float l = geomlib_vec3_dot(d, d), t = l > 0.0f ? qm_clampf(geomlib_vec3_dot(w, d) / l, 0.0f, 1.0f) : 0.0f;
                w = geomlib_vec3_sub(w, geomlib_vec3_mul(d, t));
                best = fmin(best, (double)geomlib_vec3_dot(w, w));
            }
            if (best > worst) worst = best;
        }
    return worst;
}

/* Number of loops the edges form. */
static int part_rim_loops(const qm_corner *c, size_t n, size_t vertices, size_t *loops)
{
    uint32_t *up = (uint32_t *)malloc((vertices + 1) * sizeof(uint32_t));
    size_t i;
    *loops = 0;
    if (!up) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < vertices; ++i) up[i] = UINT32_MAX;
    for (i = 0; i < n; ++i) {
        uint32_t x = c[i].a, y = c[i].b;
        if (up[x] == UINT32_MAX) { up[x] = x; ++*loops; }
        if (up[y] == UINT32_MAX) { up[y] = y; ++*loops; }
        while (up[x] != x) x = up[x] = up[up[x]];
        while (up[y] != y) y = up[y] = up[up[y]];
        if (x != y) { up[x] = y; --*loops; }
    }
    free(up);
    return GEOMLIB_MESH_SUCCESS;
}

/* What decides whether one result on an open part replaces another. */
typedef struct fq_open_quality {
    double gap;          /* distance of the boundaries, in wanted quads */
    double cover, ratio; /* quad area and count against the wanted ones */
    double jac, corner, deviation;
    size_t loops, input_edges;
    int chi;
} fq_open_quality;

static int part_open_quality(const geomlib_trimesh *part, double quad, double area,
                             const geomlib_quadmesh *q, fq_open_quality *r)
{
    qm_corner *in = (qm_corner *)malloc((3 * part->triangle_count + 1) * sizeof(qm_corner));
    qm_corner *on = (qm_corner *)malloc((4 * q->quad_count + 1) * sizeof(qm_corner));
    geomlib_quadmesh_stats st;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (in && on) {
        size_t ni = part_rim_edges(part->indices, part->triangle_count, 3, in);
        size_t no = part_rim_edges(q->quads, q->quad_count, 4, on);
        r->input_edges = ni;
        r->gap = sqrt(fmax(part_rim_far(in, ni, part->vertices, on, no, q->vertices),
                           part_rim_far(on, no, q->vertices, in, ni, part->vertices))) / quad;
        r->cover = part_quad_area(q) / area;
        r->ratio = (double)q->quad_count * quad * quad / area;
        rc = part_rim_loops(on, no, q->vertex_count, &r->loops);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_quadmesh_compute_stats(q, &st);
        if (rc == GEOMLIB_MESH_SUCCESS) {
            r->jac = st.min_scaled_jacobian;
            r->deviation = st.mean_angle_deviation;
            r->corner = st.min_corner_jacobian;
            r->chi = st.euler_characteristic;
        }
    }
    free(in); free(on);
    return rc;
}

/* A measure may drop as long as it stays above its gate; below it, it must not. */
static int part_keeps(double now, double was, double gate)
{
    return now > gate || now >= was;
}

/* Whether the boundaries are too far apart, a quad is dented, or the cover or the number
 * of quads is off. */
static int part_wants_retry(const fq_open_quality *q)
{
    return q->gap > FQ_OPEN_MAX_GAP || q->corner <= FQ_OPEN_GOOD_CORNER ||
           q->cover < FQ_OPEN_MIN_COVER || q->ratio > FQ_OPEN_MAX_RATIO || q->ratio < FQ_OPEN_MIN_RATIO;
}

/* The first of gap, worst corner, cover and count that is off has to get better, and
 * nothing that was good may be lost. */
static int part_closer(const fq_open_quality *now, const fq_open_quality *was)
{
    int gain;
    if (was->gap > FQ_OPEN_MAX_GAP) gain = now->gap < was->gap;
    else if (now->gap > FQ_OPEN_MAX_GAP) gain = 0;
    else if (was->corner <= FQ_OPEN_GOOD_CORNER) gain = now->corner > was->corner;
    else if (was->cover < FQ_OPEN_MIN_COVER) gain = now->cover > was->cover;
    else gain = was->ratio > FQ_OPEN_MAX_RATIO ? now->ratio < was->ratio
                                               : was->ratio < FQ_OPEN_MIN_RATIO && now->ratio > was->ratio;
    return gain && now->loops == was->loops && now->chi == was->chi &&
           part_keeps(now->jac, was->jac, 0.2) && part_keeps(now->corner, was->corner, FQ_OPEN_GOOD_CORNER) &&
           part_keeps(now->cover, was->cover, FQ_OPEN_MIN_COVER) && part_keeps(-now->ratio, -was->ratio, -FQ_OPEN_MAX_RATIO) &&
           part_keeps(now->ratio, was->ratio, FQ_OPEN_MIN_RATIO);
}

/* Even with the vertices on the surface, straight edges can cut well inside it.
 * Move each interior vertex by the mean projection error of its edge midpoints,
 * then project the vertex back. Stop as soon as the cover is enough: further
 * steps can flatten corners. The caller checks the finished mesh again. */
static int part_fit_edges(const geomlib_trimesh *part, geomlib_quadmesh *q, double area)
{
    size_t i, n = q->vertex_count;
    geomlib_accel *acc = geomlib_accel_create(part, GEOMLIB_ACCEL_BUILTIN);
    uint8_t *locked = part_boundary_vertices(q);
    geomlib_vec3 *sum = (geomlib_vec3 *)calloc(n, sizeof(*sum));
    size_t *count = (size_t *)calloc(n, sizeof(*count));
    int step, rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!acc || !locked || !sum || !count) goto done;
    for (i = 0; i < 4 * q->quad_count; ++i) count[q->quads[i]] += 2;
    for (step = 0; step < 32; ++step) {
        double cover;
        memset(sum, 0, n * sizeof(*sum));
        for (i = 0; i < q->quad_count; ++i) {
            const uint32_t *f = &q->quads[4 * i];
            int k;
            for (k = 0; k < 4; ++k) {
                uint32_t a = f[k], b = f[(k + 1) & 3];
                geomlib_vec3 mid = geomlib_vec3_mul(geomlib_vec3_add(q->vertices[a], q->vertices[b]), 0.5f);
                geomlib_vec3 v = mid;
                geomlib_qm_project_vertex(&v, acc);
                v = geomlib_vec3_sub(v, mid);
                sum[a] = geomlib_vec3_add(sum[a], v);
                sum[b] = geomlib_vec3_add(sum[b], v);
            }
        }
        for (i = 0; i < n; ++i) {
            if (locked[i] || !count[i]) continue;
            q->vertices[i] = geomlib_vec3_add(q->vertices[i], geomlib_vec3_mul(sum[i], 1.0f / (float)count[i]));
            geomlib_qm_project_vertex(&q->vertices[i], acc);
        }
        cover = part_quad_area(q) / area;
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: edge fit %d cover=%.6f\n", step + 1, cover);
        if (cover >= FQ_OPEN_MIN_COVER) break;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    if (acc) geomlib_accel_free(acc);
    free(locked); free(sum); free(count);
    return rc;
}

/* A grid edge can cut across a bend even when both endpoints are on the
 * rim. Slide free endpoints along their own source segment, keeping every
 * vertex already snapped to a source corner. Only keep a complete repair. */
static void part_slide_rim(const geomlib_trimesh *part, double quad, geomlib_quadmesh *q,
                           const qm_corner *in, size_t ni, const qm_corner *on, size_t no, double gap)
{
    size_t i, j;
    double limit = FQ_OPEN_MAX_GAP * quad;
    int pass;
    gap = (gap * quad) * (gap * quad);
    for (pass = 0; pass < 4 && gap > limit * limit; ++pass) {
        double before = gap;
        for (i = 0; i < 2 * no && gap > limit * limit; ++i) {
            uint32_t v = i % 2 ? on[i / 2].b : on[i / 2].a;
            geomlib_vec3 old = q->vertices[v], best = old;
            for (j = 0; j < ni; ++j) {
                geomlib_vec3 a = part->vertices[in[j].a], b = part->vertices[in[j].b];
                geomlib_vec3 d = geomlib_vec3_sub(b, a), w = geomlib_vec3_sub(old, a);
                float l = geomlib_vec3_dot(d, d), t = l > 0 ? geomlib_vec3_dot(w, d) / l : 0;
                int k;
                if (t <= 0.001f || t >= 0.999f ||
                    geomlib_vec3_length(geomlib_vec3_sub(w, geomlib_vec3_mul(d, t))) > 1e-4 * quad) continue;
                for (k = 0; k < 4; ++k) {
                    geomlib_vec3 x = k & 1 ? b : a;
                    double score;
                    size_t f;
                    if (k >= 2) x = geomlib_vec3_mul(geomlib_vec3_add(old, x), 0.5f);
                    if (geomlib_vec3_length(geomlib_vec3_sub(x, old)) > 0.75 * quad) continue;
                    q->vertices[v] = x;
                    for (f = 0; f < 4 * q->quad_count; ++f)
                        if (q->quads[f] == v && part_corner(q, f / 4) <= 0.2) break;
                    if (f < 4 * q->quad_count) continue;
                    score = part_rim_far(in, ni, part->vertices, on, no, q->vertices);
                    if (score >= gap) continue;
                    score = fmax(score, part_rim_far(on, no, q->vertices, in, ni, part->vertices));
                    if (score < gap) { gap = score; best = x; }
                }
                break;
            }
            q->vertices[v] = best;
        }
        if (before == gap) break;
    }
}

/* Try to repair a missed rim or area gate without changing the connectivity.
 * Roll back all coordinates unless the finished mesh passes every gate. */
static int part_refit(const geomlib_trimesh *part, double quad, double area, geomlib_quadmesh *q,
                      fq_open_quality *was)
{
    size_t i, bytes = q->vertex_count * sizeof(geomlib_vec3);
    geomlib_vec3 *original;
    fq_open_quality now;
    int rc = GEOMLIB_MESH_SUCCESS;
    if (part->triangle_count > FQ_OPEN_MAX_REFINED ||
        (was->gap <= FQ_OPEN_MAX_GAP && was->cover >= FQ_OPEN_MIN_COVER) ||
        was->ratio > FQ_OPEN_MAX_RATIO || was->ratio < FQ_OPEN_MIN_RATIO ||
        q->triangle_count || !q->quad_count) return rc;
    original = (geomlib_vec3 *)malloc(bytes);
    if (!original) return GEOMLIB_MESH_ERROR_MEMORY;
    memcpy(original, q->vertices, bytes);
    if (was->gap > FQ_OPEN_MAX_GAP) {
        qm_corner *in = (qm_corner *)malloc(3 * part->triangle_count * sizeof(*in));
        qm_corner *on = (qm_corner *)malloc(4 * q->quad_count * sizeof(*on));
        if (in && on) {
            size_t ni = part_rim_edges(part->indices, part->triangle_count, 3, in);
            size_t no = part_rim_edges(q->quads, q->quad_count, 4, on);
            /* Each slide tests both entire rims. Bound this cubic search. */
            if (ni > 128 || no > 128) {
                free(in); free(on); free(original);
                return GEOMLIB_MESH_SUCCESS;
            }
            part_slide_rim(part, quad, q, in, ni, on, no, was->gap);
        } else rc = GEOMLIB_MESH_ERROR_MEMORY;
        free(in); free(on);
    } else {
        rc = part_fit_edges(part, q, area);
    }
    if (rc == GEOMLIB_MESH_SUCCESS) rc = part_open_quality(part, quad, area, q, &now);
    if (rc == GEOMLIB_MESH_SUCCESS && !part_wants_retry(&now) && now.jac > 0.2 &&
        now.cover <= 1.03 && part_closer(&now, was)) {
        for (i = 0; i < q->quad_count; ++i) {
            const uint32_t *f = q->quads + 4 * i;
            if (!(geomlib_vec3_dot(part_diagonal_normal(original, f), part_diagonal_normal(q->vertices, f)) > 0))
                break;
        }
        if (i == q->quad_count) {
            *was = now;
            free(original);
            return rc;
        }
    }
    memcpy(q->vertices, original, bytes);
    free(original);
    return rc;
}

static void disk_choose_splits(geomlib_quadmesh *q)
{
    size_t i;
    for (i = 0; i < q->quad_count; i++) {
        uint32_t *v = q->quads + 4 * i;
        if (part_split(q, v, 1) > part_split(q, v, 0)) {
            uint32_t a = v[0];
            v[0] = v[1];
            v[1] = v[2];
            v[2] = v[3];
            v[3] = a;
        }
    }
}

/* Minimize the sum of absolute angle errors in a vertex fan. */
static double disk_angles(const geomlib_quadmesh *q, const uint32_t *fan, size_t n)
{
    double cost = 0;
    size_t i;
    for (i = 0; i < n; i++) {
        const uint32_t *f = q->quads + 4 * (size_t)fan[i];
        geomlib_vec3 normal = part_diagonal_normal(q->vertices, f);
        float nl = geomlib_vec3_length(normal);
        int j;
        for (j = 0; j < 4; j++) {
            geomlib_vec3 a = geomlib_vec3_sub(q->vertices[f[(j + 1) & 3]], q->vertices[f[j]]);
            geomlib_vec3 b = geomlib_vec3_sub(q->vertices[f[(j + 3) & 3]], q->vertices[f[j]]);
            double l = (double)geomlib_vec3_length(a) * geomlib_vec3_length(b);
            if (!(geomlib_vec3_dot(geomlib_vec3_cross(a, b), normal) > 0.2 * nl * l)) return 1e10;
            cost += asin(fmin(1.0, fabs((double)geomlib_vec3_dot(a, b)) / l));
        }
        if (part_split(q, f, 0) <= 0.2f && part_split(q, f, 1) <= 0.2f) return 1e10;
    }
    return cost;
}

static void disk_relax(geomlib_quadmesh *q, const geomlib_accel *acc, double quad, const uint8_t *locked)
{
    size_t i, j, k;
    int sweep;
    for (sweep = 0; sweep < 6; sweep++) {
        float step = (float)(0.12 * quad / (1 << (sweep / 2)));
        for (i = 0; i < q->vertex_count; i++) {
            uint32_t fan[16];
            size_t nf = 0;
            geomlib_vec3 old = q->vertices[i], best = old;
            double cost;
            if (locked[i]) continue;
            for (j = 0; j < 4 * q->quad_count && nf < 16; j++)
                if (q->quads[j] == i) fan[nf++] = (uint32_t)(j / 4);
            if (!nf || nf == 16) continue;
            cost = disk_angles(q, fan, nf);
            if (cost >= 1e10) continue;
            for (j = 0; j < nf; j++) {
                const uint32_t *f = q->quads + 4 * (size_t)fan[j];
                size_t l;
                for (k = 0; k < 4; k++)
                    if (f[k] == i) break;
                for (l = 1; l <= 2; l++) {
                    geomlib_vec3 v = geomlib_vec3_sub(q->vertices[f[(k + l) & 3]], old);
                    double now;
                    q->vertices[i] = geomlib_vec3_add(old, geomlib_vec3_mul(geomlib_vec3_normalize(v), step));
                    geomlib_qm_project_vertex(q->vertices + i, acc);
                    now = disk_angles(q, fan, nf);
                    if (now < cost - 1e-6) {
                        cost = now;
                        best = q->vertices[i];
                    }
                }
            }
            q->vertices[i] = best;
        }
    }
    disk_choose_splits(q);
}
/* Small disk with a densely sampled rim. Lay out one unit grid edge
 * per source edge, then fill the simple polygon with unit squares. */
#define FQ_DISK_RIM 64
#define FQ_DISK_BEAM 64
enum {
    DISK_FIRST,
    DISK_OPPOSITE,
    DISK_ORIGINAL,
    DISK_WIDE,
    DISK_TILT = DISK_WIDE + 8,
    DISK_SPLIT = DISK_TILT + 8,
    DISK_SPREAD = DISK_SPLIT + 128,
    DISK_END = DISK_SPREAD + 64
};

static int disk_width(int retry)
{
    return retry >= DISK_WIDE && retry < DISK_TILT ? 4 * FQ_DISK_BEAM : FQ_DISK_BEAM;
}
#define FQ_DISK_STRIDE (FQ_DISK_RIM / 2 + 1)
#define FQ_DISK_GRID (FQ_DISK_STRIDE * FQ_DISK_STRIDE)
typedef struct {
    int8_t x[FQ_DISK_RIM + 1], y[FQ_DISK_RIM + 1];
    int dir, area, order;
    double cost, drift, penalty, xx, yy, rr, dot, cross;
} fq_disk_path;

static int disk_compare(const void *a, const void *b)
{
    const fq_disk_path *p = a, *q = b;
    return p->cost < q->cost ? -1 : p->cost > q->cost ? 1 : p->order - q->order;
}

/* Breadth-first search, pruning repeated vertices and paths that can
 * no longer close. Integral unit edges cannot cross between vertices. */
static int disk_paths(const double *u, const double *v, const double *turn, int n, double want,
                      int retry, fq_disk_path *paths)
{
    static const int dx[] = {1, 0, -1, 0}, dy[] = {0, 1, 0, -1};
    fq_disk_path *next = paths + disk_width(retry);
    int count = 1, i, j, t, k;
    double sx = u[1], sy = v[1], rad = u[1] * u[1] + v[1] * v[1];
    paths[0].x[1] = 1;
    paths[0].xx = 1;
    paths[0].rr = 1;
    paths[0].dot = u[1];
    paths[0].cross = v[1];
    for (i = 1; i < n; ++i) {
        int used = 0;
        double inv = 1.0 / (i + 2);
        sx += u[i + 1];
        sy += v[i + 1];
        rad += u[i + 1] * u[i + 1] + v[i + 1] * v[i + 1];
        for (j = 0; j < count; ++j)
            for (t = -1; t <= 1; ++t) {
                const fq_disk_path *p = paths + j;
                int dir = (p->dir + t + 4) % 4;
                int x = p->x[i] + dx[dir], y = p->y[i] + dy[dir];
                int area = p->area + p->x[i] * dy[dir];
                double error = turn[i] - t;
                fq_disk_path *q;
                if (abs(x) + abs(y) > n - i - 1 || fabs(error) > (retry ? 1.95 : 1.05)) continue;
                /* A left turn puts three consecutive rim vertices on
                 * one quad. No interior fit can open that fixed corner.
                 * A straight step or right turn can spread the error
                 * across multiple quads, so allow larger mismatches.
                 * 0.13 quarter turns approximates asin(0.2). */
                if (retry && ((t == 1 && turn[i] < 0.13) ||
                              (i == n - 1 && dir == 3 && turn[0] < 0.13))) continue;
                if (i == n - 1 && (area < FQ_OPEN_MIN_RATIO * want || area > FQ_OPEN_MAX_RATIO * want)) continue;
                for (k = (i == n - 1 ? 1 : 0); k < i; ++k)
                    if (x == p->x[k] && y == p->y[k]) break;
                if (k < i) continue;
                q = next + used;
                *q = *p;
                q->dir = dir;
                q->x[i + 1] = (int8_t)x;
                q->y[i + 1] = (int8_t)y;
                q->area = area;
                q->order = used++;
                q->drift = (retry ? 0.65 : 0.8) * p->drift + error;
                q->penalty += error * error + q->drift * q->drift;
                /* Centered moments give the squared residual after fitting a
                 * similarity to the partial outline, without replaying it. */
                q->xx += x;
                q->yy += y;
                q->rr += x * x + y * y;
                q->dot += u[i + 1] * x + v[i + 1] * y;
                q->cross += v[i + 1] * x - u[i + 1] * y;
                {
                    double a = q->dot - inv * (q->xx * sx + q->yy * sy),
                           b = q->cross - inv * (q->xx * sy - q->yy * sx);
                    double var = q->rr - inv * (q->xx * q->xx + q->yy * q->yy);
                    double residual = rad - inv * (sx * sx + sy * sy) - (a * a + b * b) / var;
                    q->cost = q->penalty + (retry ? 0.05 : 0.15) * residual;
                }
                if (i == n - 1) {
                    double last = turn[0] - (dir == 3 ? 1 : -dir);
                    q->cost += 2 * last * last + 10 * (area / want - 1) * (area / want - 1);
                }
            }
        if (!used) return 0;
        qsort(next, (size_t)used, sizeof(*next), disk_compare);
        count = used < disk_width(retry) ? used : disk_width(retry);
        memcpy(paths, next, (size_t)count * sizeof(*paths));
    }
    return count;
}

/* Crossings of vertical edges toggle the fill of a scan line. All
 * boundary positions are fixed. Interior positions start harmonic. */
static int disk_fill(const fq_disk_path *p, const geomlib_vec3 *rim, int n, geomlib_quadmesh *q,
                     const geomlib_accel *acc, geomlib_vec3 normal, double area, double *score, double quad,
                     int *tries)
{
    enum { W = FQ_DISK_STRIDE };
    int id[FQ_DISK_GRID], site[FQ_DISK_GRID], minx = 0, miny = 0;
    uint8_t cross[FQ_DISK_GRID] = {0};
    static const int off[4] = {0, 1, 1 + W, W};
    int i, j, k, nv = n, nf = 0;
    geomlib_vec3 center = {0};
    geomlib_quadmesh_stats st;
    for (i = 0; i < FQ_DISK_GRID; ++i) id[i] = -1;
    for (i = 0; i < n; ++i) {
        if (minx > p->x[i]) minx = p->x[i];
        if (miny > p->y[i]) miny = p->y[i];
        center = geomlib_vec3_add(center, rim[i]);
        q->vertices[i] = rim[i];
    }
    center = geomlib_vec3_mul(center, 1.0f / n);
    for (i = 0; i < n; ++i) {
        int h = p->x[i] - minx + W * (p->y[i] - miny);
        id[h] = i;
        if (p->y[i + 1] > p->y[i]) cross[h] = 1;
        if (p->y[i + 1] < p->y[i]) cross[h - W] = 1;
    }
    for (j = 0; j < W - 1; ++j) {
        int inside = 0;
        for (i = 0; i < W - 1; ++i) {
            int h = j * W + i;
            inside ^= cross[h];
            if (!inside) continue;
            for (k = 0; k < 4; ++k) {
                int pos = h + off[k];
                if (id[pos] < 0) {
                    q->vertices[nv] = center;
                    site[nv] = pos;
                    id[pos] = nv++;
                }
                q->quads[4 * nf + k] = (uint32_t)id[pos];
            }
            ++nf;
        }
    }
    if (nf != p->area || nv != nf + n / 2 + 1) return 0;
    q->quad_count = (size_t)nf;
    q->vertex_count = (size_t)nv;
    /* A non-rim site must have all four neighbors. */
    for (i = n; i < nv; i++) {
        int h = site[i];
        if (h < W || h >= FQ_DISK_GRID - W || h % W == 0 || h % W == W - 1 || id[h - 1] < 0 || id[h + 1] < 0 ||
            id[h - W] < 0 || id[h + W] < 0)
            return 0;
    }
    for (k = 0; k < 32; ++k)
        for (i = n; i < nv; ++i) {
            int h = site[i];
            geomlib_vec3 a = geomlib_vec3_add(q->vertices[id[h - 1]], q->vertices[id[h + 1]]);
            geomlib_vec3 b = geomlib_vec3_add(q->vertices[id[h - W]], q->vertices[id[h + W]]);
            q->vertices[i] = geomlib_vec3_mul(geomlib_vec3_add(a, b), 0.25f);
        }
    for (i = n; i < nv; ++i) geomlib_qm_project_vertex(&q->vertices[i], acc);
    {
        double worst = 1;
        int bad = 0;
        for (i = 0; i < nf; i++) {
            uint32_t *v = q->quads + 4 * i;
            double lo = part_corner(q, i);
            if (lo < 0.3) {
                bad++;
                for (k = 0; k < 4; k++)
                    if (v[k] < (unsigned)n && v[(k + 1) % 4] < (unsigned)n && v[(k + 3) % 4] < (unsigned)n) {
                        geomlib_vec3 a = geomlib_vec3_sub(q->vertices[v[(k + 1) % 4]], q->vertices[v[k]]);
                        geomlib_vec3 b = geomlib_vec3_sub(q->vertices[v[(k + 3) % 4]], q->vertices[v[k]]);
                        if (geomlib_vec3_dot(geomlib_vec3_cross(a, b), normal) <
                            0.19 * geomlib_vec3_length(a) * geomlib_vec3_length(b))
                            return 0;
                    }
            }
            if (lo < worst) worst = lo;
        }
        if (worst < 0.29 && *tries > 0 && bad <= 14) {
            uint8_t fixed[FQ_DISK_GRID] = {0};
            size_t at[FQ_DISK_GRID];
            fq_rim r = {0};
            for (i = 0; i < nv; i++) at[i] = SIZE_MAX;
            memset(fixed, 1, n);
            r.at = at;
            r.fixed = fixed;
            --*tries;
            if (part_fit_corners(q, acc, &r, quad, FQ_FIT_NORMAL, NULL) != GEOMLIB_MESH_SUCCESS) return 0;
        }
    }
    disk_choose_splits(q);
    for (i = 0; i < nf; ++i) {
        const uint32_t *v = q->quads + 4 * i;
        if (!(geomlib_vec3_dot(normal, part_diagonal_normal(q->vertices, v)) > 0)) return 0;
    }
    if (geomlib_quadmesh_validate(q, &st) != GEOMLIB_MESH_SUCCESS || st.min_corner_jacobian <= 0.2f ||
        st.min_scaled_jacobian <= 0.2f || st.euler_characteristic != 1 || st.boundary_edges != (size_t)n)
        return 0;
    {
        double cover = part_quad_area(q) / area;
        if (cover < 0.98 || cover > 1.03) return 0;
    }
    *score = st.mean_angle_deviation;
    return 1;
}

static int part_disk(const geomlib_trimesh *part, double quad, double area, int retry,
                     geomlib_quadmesh *out)
{
    fq_boundary bd = {0};
    geomlib_vec3 rim[FQ_DISK_RIM], normal = {0};
    fq_disk_path *paths = NULL;
    geomlib_accel *acc = NULL;
    geomlib_quadmesh q = {0};
    double turn[FQ_DISK_RIM], best = 1e300;
    int tries = retry >= DISK_TILT ? 10 : retry ? 4 : 2;
    int fills = retry >= DISK_TILT ? 50 : retry >= DISK_WIDE ? 80 : retry ? 20 : 10;
    int n, i, start, count, rc = geomlib_fq_boundary_build(part, quad, FQ_CORNERS_EACH, &bd);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (bd.nloop != 1 || bd.nb > FQ_DISK_RIM || bd.nb < 12 || (!retry && bd.nb % 2)) goto done;
    n = (int)bd.nb;
    /* Restart halfway around the rim. Beam pruning depends on where
     * the prefix begins, even though the target polygon is cyclic. */
    start = retry == DISK_OPPOSITE ? n / 2 : 0;
    if (retry >= DISK_SPREAD)
        start = ((retry - DISK_SPREAD) % 8) * n / 8;
    else if (retry >= DISK_SPLIT)
        start = ((retry - DISK_SPLIT) % 16) * n / 16;
    else if (retry >= DISK_WIDE)
        start = ((retry - DISK_WIDE) % 8) * n / 8;
    for (i = 0; i < n; i++) rim[i] = part->vertices[bd.vert[(i + start) % n]];
    /* Two edge bisections free a corner constrained by three
     * fixed rim sites. Insert the later midpoint first. */
    if (retry >= DISK_SPLIT) {
        int first =
            retry >= DISK_SPREAD ? ((retry - DISK_SPREAD) / 8) * n / 8 : ((retry - DISK_SPLIT) / 16) * n / 8;
        if (n % 2 || n + 2 > FQ_DISK_RIM) goto done;
        int second = (first + 1 + (retry >= DISK_SPREAD ? ((retry - DISK_SPREAD) % 8) * n / 10 : 0)) % n;
        if (first > second) {
            int tmp = first;
            first = second;
            second = tmp;
        }
        for (int k = 0; k < 2; k++) {
            int e = k ? first : second;
            geomlib_vec3 mid = geomlib_vec3_mul(geomlib_vec3_add(rim[e], rim[(e + 1) % n]), 0.5f);
            for (i = n; i > e + 1; --i) rim[i] = rim[i - 1];
            rim[e + 1] = mid;
            ++n;
        }
    }
    if (n % 2) {
        /* A quad disk has even perimeter. Bisect the longest source
         * edge without dropping a corner or moving the boundary. */
        int edge = 0;
        float longest = 0;
        for (i = 0; i < n; ++i) {
            float length = geomlib_vec3_length(geomlib_vec3_sub(rim[(i + 1) % n], rim[i]));
            if (length > longest) { longest = length; edge = i; }
        }
        geomlib_vec3 end = rim[(edge + 1) % n];
        for (i = n; i > edge + 1; --i) rim[i] = rim[i - 1];
        rim[edge + 1] = geomlib_vec3_mul(geomlib_vec3_add(rim[edge], end), 0.5f);
        ++n;
    }
    for (i = 1; i < n - 1; i++)
        normal = geomlib_vec3_add(
            normal, geomlib_vec3_cross(geomlib_vec3_sub(rim[i], rim[0]), geomlib_vec3_sub(rim[i + 1], rim[0])));
    normal = geomlib_vec3_normalize(normal);
    /* Rotate toward the least aligned face. The ordinary facing
     * check below still applies to every triangle. */
    if (retry >= DISK_TILT) {
        for (int t = 0; t < 50; ++t) {
            double lo = 1;
            geomlib_vec3 worst = normal;
            for (i = 0; i < (int)part->triangle_count; ++i) {
                geomlib_vec3 no = geomlib_trimesh_triangle_normal(part, i);
                double v = geomlib_vec3_dot(no, normal);
                if (v < lo) {
                    worst = no;
                    lo = v;
                }
            }
            if (lo > 0.04) break;
            normal = geomlib_vec3_normalize(geomlib_vec3_add(normal, geomlib_vec3_mul(worst, (float)(0.08 - lo))));
        }
    }
    /* Only use a single planar chart on a consistently facing disk. */
    for (i = 0; i < (int)part->triangle_count; i++) {
        const uint32_t *f = part->indices + 3 * i;
        geomlib_vec3 a = geomlib_vec3_sub(part->vertices[f[1]], part->vertices[f[0]]);
        geomlib_vec3 b = geomlib_vec3_sub(part->vertices[f[2]], part->vertices[f[0]]);
        if (!(geomlib_vec3_dot(normal, geomlib_vec3_cross(a, b)) > 0)) goto done;
    }
    for (i = 0; i < n; i++) {
        geomlib_vec3 a = geomlib_vec3_sub(rim[i], rim[(i + n - 1) % n]),
                     b = geomlib_vec3_sub(rim[(i + 1) % n], rim[i]);
        turn[i] = atan2(geomlib_vec3_dot(normal, geomlib_vec3_cross(a, b)), geomlib_vec3_dot(a, b)) / (0.5 * M_PI);
    }
    paths = calloc(4 * disk_width(retry), sizeof(*paths));
    if (!paths) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    {
        double u[FQ_DISK_RIM + 1], v[FQ_DISK_RIM + 1];
        geomlib_vec3 a = geomlib_vec3_normalize(geomlib_vec3_sub(rim[1], rim[0])),
                     b = geomlib_vec3_cross(normal, a);
        for (i = 0; i <= n; i++) {
            geomlib_vec3 w = geomlib_vec3_sub(rim[i % n], rim[0]);
            u[i] = geomlib_vec3_dot(a, w) / quad;
            v[i] = geomlib_vec3_dot(b, w) / quad;
        }
        count = disk_paths(u, v, turn, n, area / (quad * quad), retry, paths);
    }
    if (!count) goto done;
    acc = geomlib_accel_create(part, GEOMLIB_ACCEL_BUILTIN);
    q.vertices = malloc(FQ_DISK_GRID * sizeof(*q.vertices));
    q.quads = malloc(4 * FQ_DISK_GRID * sizeof(*q.quads));
    if (!acc || !q.vertices || !q.quads) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < count && i < fills; i++) {
        double score;
        if (disk_fill(paths + i, rim, n, &q, acc, normal, area, &score, quad, &tries) && score < best) {
            geomlib_quadmesh next = part_clone_mesh(&q);
            if (!next.vertices) {
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto done;
            }
            geomlib_quadmesh_free(out);
            *out = next;
            best = score;
            rc = GEOMLIB_MESH_SUCCESS;
        }
    }
    if (rc == GEOMLIB_MESH_SUCCESS) {
        uint8_t fixed[FQ_DISK_GRID] = {0};
        memset(fixed, 1, n);
        disk_relax(out, acc, quad, fixed);
        for (i = 0; i < (int)out->quad_count; i++)
            if (!(geomlib_vec3_dot(normal, part_diagonal_normal(out->vertices, out->quads + 4 * i)) > 0))
                rc = GEOMLIB_MESH_ERROR_INVALID;
    }
done:
    free(paths);
    geomlib_quadmesh_free(&q);
    geomlib_fq_boundary_free(&bd);
    if (acc) geomlib_accel_free(acc);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(out);
    return rc;
}

/* A disk trial is optional. Leave the field mesh intact until the full
 * validation and all comparisons at the requested size succeed. */
static int disk_pass(const fq_open_quality *q)
{
    return !part_wants_retry(q) && q->jac > 0.2 && q->cover <= 1.03 && q->chi == 1 && q->loops == 1;
}

static int disk_trial(const geomlib_trimesh *part, double quad, double area, int retry,
                      geomlib_quadmesh *disk, fq_open_quality *trial)
{
    geomlib_quadmesh_stats st;
    if (part_disk(part, quad, area, retry, disk) != GEOMLIB_MESH_SUCCESS) return 0;
    if (geomlib_quadmesh_validate(disk, &st) == GEOMLIB_MESH_SUCCESS &&
        part_open_quality(part, quad, area, disk, trial) == GEOMLIB_MESH_SUCCESS &&
        disk_pass(trial) && trial->deviation <= 22.5) return 1;
    geomlib_quadmesh_free(disk);
    return 0;
}

static void disk_improve_angles(const geomlib_trimesh *part, double quad, double area, geomlib_quadmesh *q,
                                fq_open_quality *was)
{
    geomlib_quadmesh cand;
    geomlib_accel *acc;
    uint8_t *locked;
    fq_open_quality now;
    size_t i;
    if (was->deviation <= 15 || q->quad_count > 256 || was->corner <= 0.2 || was->jac <= 0.2) return;
    cand = part_clone_mesh(q);
    if (!cand.vertices) return;
    locked = part_boundary_vertices(q);
    acc = geomlib_accel_create(part, GEOMLIB_ACCEL_BUILTIN);
    if (!locked || !acc) goto done;
    disk_relax(&cand, acc, quad, locked);
    if (part_open_quality(part, quad, area, &cand, &now) != GEOMLIB_MESH_SUCCESS ||
        now.deviation >= was->deviation || now.jac <= 0.2 || now.corner <= 0.2 ||
        now.cover < fmin(0.98, was->cover) || now.cover > fmax(1.03, was->cover))
        goto done;
    for (i = 0; i < cand.quad_count; i++) {
        geomlib_vec3 a = part_diagonal_normal(q->vertices, q->quads + 4 * i);
        geomlib_vec3 b = part_diagonal_normal(cand.vertices, cand.quads + 4 * i);
        if (!(geomlib_vec3_dot(a, b) > 0)) goto done;
    }
    geomlib_quadmesh_free(q);
    *q = cand;
    *was = now;
    memset(&cand, 0, sizeof(cand));
done:
    geomlib_quadmesh_free(&cand);
    if (acc) geomlib_accel_free(acc);
    free(locked);
}

/* The lattice dimension grows with the number of turns on a jagged
 * outline. Try a coarser premesh before solving those large systems.
 * Count sharp corners by intrinsic angle, including at curved rims. */
static size_t part_sharp_rim(const geomlib_trimesh *part, qm_corner *edges, size_t count)
{
    double *angles = (double *)calloc(part->vertex_count, sizeof(double));
    size_t i, n = 0;
    if (!angles) return 0;
    for (i = 0; i < 3 * part->triangle_count; ++i) {
        const uint32_t *f = part->indices + i - i % 3;
        geomlib_vec3 at = part->vertices[f[i % 3]];
        geomlib_vec3 a = geomlib_vec3_sub(part->vertices[f[(i + 1) % 3]], at);
        geomlib_vec3 b = geomlib_vec3_sub(part->vertices[f[(i + 2) % 3]], at);
        angles[f[i % 3]] += atan2(geomlib_vec3_length(geomlib_vec3_cross(a, b)), geomlib_vec3_dot(a, b));
    }
    for (i = 0; i < count; ++i) {
        uint32_t v[2] = {edges[i].a, edges[i].b};
        int k;
        for (k = 0; k < 2; ++k) {
            if (fabs(angles[v[k]] - M_PI) <= M_PI / 4 + 1e-4) continue;
            angles[v[k]] = -1.0;
        }
    }
    for (i = 0; i < part->vertex_count; ++i)
        if (angles[i] < 0) edges[n++].a = (uint32_t)i;
    free(angles);
    return n;
}

static int part_retains_corners(const geomlib_trimesh *part, const qm_corner *corners, size_t count,
                                const geomlib_quadmesh *q)
{
    uint8_t *rim = part_boundary_vertices(q);
    size_t i, j;
    if (!rim) return 0;
    for (i = 0; i < count; ++i) {
        geomlib_vec3 a = part->vertices[corners[i].a];
        for (j = 0; j < q->vertex_count; ++j) {
            geomlib_vec3 b = q->vertices[j];
            if (rim[j] && a.x == b.x && a.y == b.y && a.z == b.z) break;
        }
        if (j == q->vertex_count) break;
    }
    free(rim);
    return i == count;
}

/* The consumer triangulates on 0--2. Compare both diagonals at the
 * resulting triangle centroids, keeping the original winding. */
static double part_centroid_error(const geomlib_vec3 *v, const uint32_t *f, const geomlib_accel *acc)
{
    geomlib_vec3 c = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(v[f[0]], v[f[1]]), v[f[2]]), 1.0f / 3.0f);
    geomlib_vec3 p = c;
    geomlib_qm_project_vertex(&p, acc);
    return geomlib_vec3_length(geomlib_vec3_sub(c, p));
}

static void part_fit_diagonals(geomlib_quadmesh *q, const geomlib_accel *acc, float floor_shape)
{
    size_t i;
    for (i = 0; i < q->quad_count; ++i) {
        uint32_t *f = q->quads + 4 * i;
        uint32_t ring[6] = {f[0], f[1], f[2], f[3], f[0], f[1]};
        double a = part_centroid_error(q->vertices, ring, acc);
        double b = part_centroid_error(q->vertices, ring + 2, acc);
        double c = part_centroid_error(q->vertices, ring + 1, acc);
        double d = part_centroid_error(q->vertices, ring + 3, acc);
        if (part_split(q, f, 1) >= floor_shape && fmax(c, d) < fmax(a, b) && c + d < a + b)
            memcpy(f, ring + 1, 4 * sizeof(*f));
    }
}

static int part_try_jagged(const geomlib_trimesh *part, double quad, double area,
                           const geomlib_quadremesh_params *p, geomlib_quadmesh *out)
{
    static const struct { float straight_cos; double scale; } plan[] = {
        {0.985f, 1.2}, {0.97f, 1.2}, {0.98f, 1.3}, {0.98f, 1.4}
    };
    geomlib_quadremesh_params pp = *p;
    geomlib_accel *acc = NULL;
    qm_corner *edges;
    size_t i, count, loops, sharp;
    double best = 22.5;
    long long chi;
    if (part->triangle_count < 512 || !p->preserve_boundaries || !p->project_to_surface ||
        p->smoothing_iterations <= 0 || !(area > 0.0)) return 0;
    edges = (qm_corner *)malloc(3 * part->triangle_count * sizeof(*edges));
    if (!edges) return 0;
    count = part_rim_edges(part->indices, part->triangle_count, 3, edges);
    if (count <= FQ_DISK_RIM || count > 2048 ||
        part_rim_loops(edges, count, part->vertex_count, &loops) != GEOMLIB_MESH_SUCCESS) goto done;
    chi = (long long)part->vertex_count - (long long)(part->triangle_count + count) / 2;
    sharp = part_sharp_rim(part, edges, count);
    /* Large sheets with several holes can spend most of the solve
     * unfolding the same inverted triangles. Try a stricter matching
     * with the original rim locked before building a cut. */
    if (part->triangle_count >= 65536 && loops > 1 && p->min_quad_angle <= 45 &&
        p->max_quad_angle >= 135) {
        geomlib_quadmesh q = {0};
        fq_open_quality quality;
        geomlib_quadremesh_params locked = *p;
        locked.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
        locked.min_quad_angle = 45;
        locked.max_quad_angle = 135;
        locked.target_edge_length = (float)(2.3 * quad);
        acc = geomlib_accel_create(part, GEOMLIB_ACCEL_BUILTIN);
        if (!acc) goto done;
        if (!geomlib_qm_pair(part, &locked, 0, acc, &q)) {
            part_improve_open(&q, p, acc, quad, FQ_FIT_PAIRED);
            if (!q.triangle_count && !geomlib_quadmesh_validate(&q, NULL) &&
                !part_open_quality(part, quad, area, &q, &quality) && quality.loops == loops &&
                quality.chi == chi && quality.jac > .2 && quality.deviation <= 15 &&
                !part_wants_retry(&quality) && quality.cover <= 1.03 &&
                part_retains_corners(part, edges, sharp, &q)) {
                *out = q;
                goto done;
            }
        }
        geomlib_quadmesh_free(&q);
        geomlib_accel_free(acc);
        acc = NULL;
    }
    if (sharp < (part->triangle_count >= FQ_LARGE_PATCH ? 96u : 32u) || 3 * sharp < count) goto done;
    /* Only the compacted sharp corners are needed during pairing. */
    {
        qm_corner *compact = (qm_corner *)realloc(edges, sharp * sizeof(*edges));
        if (compact) edges = compact;
    }
    acc = geomlib_accel_create(part, GEOMLIB_ACCEL_BUILTIN);
    if (!acc) goto done;
    /* The all-quad split halves the edge length. Allow extra room
     * for the additional faces around the constrained boundary. */
    pp.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
    for (i = 0; i < sizeof(plan) / sizeof(plan[0]); ++i) {
        geomlib_quadmesh q = {0};
        geomlib_quadmesh_stats st;
        fq_open_quality quality;
        double ratio;
        pp.target_edge_length = (float)(2.0 * quad * plan[i].scale);
        if (geomlib_qm_pair(part, &pp, plan[i].straight_cos, acc, &q) != GEOMLIB_MESH_SUCCESS) continue;
        /* Smoothing cannot change the face count checked by part_wants_retry. */
        ratio = (double)q.quad_count * quad * quad / area;
        if (q.triangle_count || ratio < FQ_OPEN_MIN_RATIO || ratio > FQ_OPEN_MAX_RATIO) {
            geomlib_quadmesh_free(&q);
            continue;
        }
        part_improve_open(&q, p, acc, quad, FQ_FIT_NORMAL);
        if (geomlib_quadmesh_validate(&q, &st) == GEOMLIB_MESH_SUCCESS &&
            /* The split doubles the premesh rim. Unless at least 5%
             * of its edges were removed, prefer the field solve. This keeps
             * regular toothed grids on the field path. */
            (part->triangle_count < FQ_LARGE_PATCH || 10 * st.boundary_edges <= 19 * count) &&
            st.euler_characteristic == chi && st.mean_angle_deviation < best &&
            st.min_scaled_jacobian > 0.2f && st.min_corner_jacobian > 0.2f &&
            part_open_quality(part, quad, area, &q, &quality) == GEOMLIB_MESH_SUCCESS &&
            quality.loops == loops && !part_wants_retry(&quality) && quality.cover <= 1.03 &&
            part_retains_corners(part, edges, sharp, &q)) {
            part_fit_diagonals(&q, acc, st.min_scaled_jacobian);
            geomlib_quadmesh_free(out);
            *out = q;
            best = st.mean_angle_deviation;
            if (best <= 15.0) break;
        } else geomlib_quadmesh_free(&q);
    }
done:
    geomlib_accel_free(acc);
    free(edges);
    return out->vertices != NULL;
}

/* Boundary edges of several quads cut across a jagged rim. When the boundaries are too
 * far apart, search again with a step for every quad that fits on a long side and a
 * vertex on every bend, then with quads of a slightly different size: often the side
 * lengths fit, but the cover or the number of quads just does not. A dented quad on the
 * rim often comes from a side that runs past its corner, which this search straightens. */
static int part_close_gap(const geomlib_trimesh *part, double quad, double area,
                          const geomlib_quadremesh_params *p, geomlib_quadmesh *best)
{
    static const double sizes[] = {1.0, 0.90, 0.95, 1.05};
    fq_open_quality was, now, trial = {0};
    geomlib_quadmesh saved = {0}, disk = {0};
    int small_disk, restarted = 0;
    double cover = 0.0;
    size_t i;
    int rc;
    if (best->quad_count == 0 || best->triangle_count) return GEOMLIB_MESH_SUCCESS;
    rc = part_open_quality(part, quad, area, best, &was);
    /* For a triangulated disk, 2V - F - B = 2. Avoid fitting a grid
     * over a handle even if an earlier candidate lost the handle. */
    small_disk = rc == GEOMLIB_MESH_SUCCESS && p->project_to_surface && p->smoothing_iterations > 0 &&
                 part->triangle_count <= 512 && was.loops == 1 && was.chi == 1 &&
                 was.input_edges >= 12 && was.input_edges <= FQ_DISK_RIM &&
                 2 * part->vertex_count == 2 + part->triangle_count + was.input_edges;
    /* Try a second start when the usual grid search leaves no usable
     * layout. Only a clean fit can bypass the field solves. */
    if (small_disk && !disk_pass(&was)) {
        if (!disk_trial(part, quad, area, DISK_FIRST, &disk, &trial) && was.gap > FQ_OPEN_MAX_GAP) {
            disk_trial(part, quad, area, DISK_OPPOSITE, &disk, &trial);
            restarted = 1;
        }
        if (disk.vertices && trial.deviation <= 15.0) {
            geomlib_quadmesh_free(best);
            *best = disk;
            return GEOMLIB_MESH_SUCCESS;
        }
    }
    for (i = 0; i < sizeof(sizes) / sizeof(sizes[0]) && rc == GEOMLIB_MESH_SUCCESS && part_wants_retry(&was); ++i) {
        geomlib_quadmesh q = {0};
        rc = part_open_once(part, sizes[i] * quad, PART_CLOSE_RIM, p, &q);
        /* A search that finds nothing leaves the result as it is. */
        if (rc != GEOMLIB_MESH_SUCCESS) {
            if (rc != GEOMLIB_MESH_ERROR_MEMORY) rc = GEOMLIB_MESH_SUCCESS;
            continue;
        }
        if (q.quad_count && !q.triangle_count) {
            rc = part_open_quality(part, quad, area, &q, &now);
            if (rc == GEOMLIB_MESH_SUCCESS && getenv("FQ_DEBUG"))
                fprintf(stderr, "fq: gap retry %.2f %s gap=%.3f->%.3f jac=%.3f->%.3f corner=%.3f->%.3f cover=%.4f->%.4f "
                        "ratio=%.3f->%.3f loops=%zu->%zu chi=%d->%d\n", sizes[i], part_closer(&now, &was) ? "kept" : "dropped",
                        was.gap, now.gap, was.jac, now.jac, was.corner, now.corner, was.cover, now.cover,
                        was.ratio, now.ratio, was.loops, now.loops, was.chi, now.chi);
            if (rc == GEOMLIB_MESH_SUCCESS && part_closer(&now, &was)) {
                geomlib_quadmesh_free(best);
                *best = q;
                memset(&q, 0, sizeof(q));
                was = now;
            } else if (rc == GEOMLIB_MESH_SUCCESS && p->project_to_surface && was.gap > FQ_OPEN_MAX_GAP &&
                       now.gap <= FQ_OPEN_MAX_GAP && now.cover < FQ_OPEN_MIN_COVER && now.cover > cover &&
                       now.loops == was.loops && now.chi == was.chi && now.jac > 0.2 &&
                       now.corner > FQ_OPEN_GOOD_CORNER && now.ratio >= FQ_OPEN_MIN_RATIO && now.ratio <= FQ_OPEN_MAX_RATIO) {
                /* Keep the closest miss on cover in case no size closes the gap. */
                geomlib_quadmesh_free(&saved);
                saved = q;
                memset(&q, 0, sizeof(q));
                cover = now.cover;
            }
        }
        geomlib_quadmesh_free(&q);
    }
    /* After the ordinary retries, try fitting the saved mesh, then changing
     * the corner turns. Either must clear every gate to replace the result. */
    for (i = 0; i < 2 && rc == GEOMLIB_MESH_SUCCESS && was.gap > FQ_OPEN_MAX_GAP; ++i) {
        if (i == 0) {
            if (!saved.vertices) continue;
            rc = part_fit_edges(part, &saved, area);
        } else {
            geomlib_quadmesh_free(&saved);
            rc = part_open_once(part, quad, PART_BALANCE_RIM, p, &saved);
            if (rc != GEOMLIB_MESH_SUCCESS) {
                if (rc != GEOMLIB_MESH_ERROR_MEMORY) rc = GEOMLIB_MESH_SUCCESS;
                break;
            }
        }
        if (rc == GEOMLIB_MESH_SUCCESS) rc = part_open_quality(part, quad, area, &saved, &now);
        if (rc == GEOMLIB_MESH_SUCCESS && !part_wants_retry(&now) && now.jac > 0.2 && part_closer(&now, &was)) {
            geomlib_quadmesh_free(best);
            was = now;
            *best = saved;
            memset(&saved, 0, sizeof(saved));
            break;
        }
    }
    if (rc == GEOMLIB_MESH_SUCCESS && p->project_to_surface)
        rc = part_refit(part, quad, area, best, &was);
    /* On a small disk the extra steps can consume much of the face
     * budget. Try shifting alone, then a coarser grid with the step
     * constraint. Compare every candidate at the original size. */
    if (rc == GEOMLIB_MESH_SUCCESS && p->project_to_surface && was.gap > FQ_OPEN_MAX_GAP &&
        was.loops == 1 && was.chi == 1 && part->triangle_count <= 512) {
        static const double scale[] = {1.0, 0.95, 1.25};
        for (i = 0; i < sizeof(scale) / sizeof(scale[0]); ++i) {
            geomlib_quadmesh_free(&saved);
            rc = part_open_once(part, quad * scale[i], i < 2 ? PART_SHIFT_RIM : PART_CLOSE_RIM, p, &saved);
            if (rc == GEOMLIB_MESH_ERROR_MEMORY) break;
            if (rc != GEOMLIB_MESH_SUCCESS || !saved.quad_count || saved.triangle_count) {
                rc = GEOMLIB_MESH_SUCCESS;
                continue;
            }
            rc = part_open_quality(part, quad, area, &saved, &now);
            if (rc == GEOMLIB_MESH_SUCCESS) rc = part_refit(part, quad, area, &saved, &now);
            if (rc != GEOMLIB_MESH_SUCCESS) break;
            if (!part_wants_retry(&now) && now.jac > 0.2 && now.cover <= 1.03 && part_closer(&now, &was)) {
                geomlib_quadmesh_free(best);
                was = now;
                *best = saved;
                memset(&saved, 0, sizeof(saved));
                break;
            }
        }
    }
    geomlib_quadmesh_free(&saved);
    if (rc == GEOMLIB_MESH_SUCCESS && small_disk) {
        /* Give the original start the same turn budget if the gap
         * persists. Keep the less skewed of the acceptable layouts. */
        if ((!disk.vertices || restarted) && was.gap > FQ_OPEN_MAX_GAP) {
            for (i = restarted ? DISK_ORIGINAL : DISK_OPPOSITE; i <= DISK_ORIGINAL; ++i) {
                geomlib_quadmesh alt = {0};
                if (disk_trial(part, quad, area, (int)i, &alt, &now) &&
                    (!disk.vertices || now.deviation < trial.deviation)) {
                    geomlib_quadmesh_free(&disk);
                    disk = alt;
                    trial = now;
                    if (trial.deviation <= 15.0) break;
                } else geomlib_quadmesh_free(&alt);
            }
        }
        if (!disk.vertices && was.gap > FQ_OPEN_MAX_GAP && was.input_edges >= 24) {
            for (i = DISK_WIDE; i < DISK_END; ++i)
                if (disk_trial(part, quad, area, (int)i, &disk, &trial)) break;
        }
        if (!disk.vertices || disk_pass(&was)) disk_improve_angles(part, quad, area, best, &was);
        if (disk.vertices && (!disk_pass(&was) || trial.deviation < was.deviation)) {
            geomlib_quadmesh_free(best);
            *best = disk;
            return rc;
        }
    }
    geomlib_quadmesh_free(&disk);
    /* For smaller patches exhaust the field retries first. They often
     * recover a much more regular mesh than a successful pairing. */
    if (rc == GEOMLIB_MESH_SUCCESS && part->triangle_count < FQ_LARGE_PATCH &&
        was.input_edges > FQ_DISK_RIM && part_wants_retry(&was) &&
        part_try_jagged(part, quad, area, p, &saved)) {
        geomlib_quadmesh_free(best);
        *best = saved;
        return GEOMLIB_MESH_SUCCESS;
    }
    return rc;
}

int geomlib_fq_open_part(const geomlib_trimesh *part, double quad,
                         const geomlib_quadremesh_params *p, geomlib_quadmesh *out)
{
    geomlib_quadmesh first = {0}, retry = {0};
    geomlib_quadmesh_stats st;
    double area = part_area(part), cover;
    int rc;
    memset(out, 0, sizeof(*out));
    /* On large inputs avoid the expensive lattice solves altogether
     * when a constrained pairing passes. Smaller inputs get the field
     * solve first, which can give much more regular grids. */
    if (part->triangle_count >= FQ_LARGE_PATCH && part_try_jagged(part, quad, area, p, out))
        return GEOMLIB_MESH_SUCCESS;
    rc = part_open_once(part, quad, PART_FIRST, p, &first);
    if (rc != GEOMLIB_MESH_SUCCESS || !(area > 0.0)) return rc;
    cover = part_quad_area(&first) / area;
    /* A coarse planar cover can miss more than the requested size; retry once with a
     * slightly smaller quad so the surface is covered, unless the count would leave
     * the size gate or the retry is not better. */
    if (cover < 0.98 && (double)first.quad_count * quad * quad <= 1.33 * area) {
        double q2 = 0.90 * quad;
        if (part_open_once(part, q2, PART_FIRST, p, &retry) == GEOMLIB_MESH_SUCCESS &&
            geomlib_quadmesh_compute_stats(&retry, &st) == GEOMLIB_MESH_SUCCESS &&
            st.min_scaled_jacobian > 0.2f && (double)retry.quad_count * quad * quad <= 1.33 * area &&
            part_quad_area(&retry) / area > cover) {
            geomlib_quadmesh_free(&first);
            first = retry;
            memset(&retry, 0, sizeof(retry));
        }
        geomlib_quadmesh_free(&retry);
    }
    rc = part_close_gap(part, quad, area, p, &first);
    if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_quadmesh_free(&first); return rc; }
    *out = first;
    return rc;
}

/* A closed field solution can have the right size and topology but a
 * dent on a crease. Try projected moves without altering connectivity.
 * Keep the original unless both Jacobian minima clear their gates. */
static void part_closed_dents(geomlib_quadmesh *q, const geomlib_accel *acc, double quad,
                              double want, long long chi)
{
    geomlib_quadmesh_stats was, now;
    geomlib_quadmesh cand;
    if (q->triangle_count || q->quad_count < FQ_OPEN_MIN_RATIO * want ||
        q->quad_count > FQ_OPEN_MAX_RATIO * want ||
        geomlib_quadmesh_compute_stats(q, &was) != GEOMLIB_MESH_SUCCESS ||
        (was.min_scaled_jacobian > 0.2f && was.min_corner_jacobian > 0.2f)) return;
    cand = part_clone_mesh(q);
    if (!cand.vertices) return;
    if (part_fit_corners(&cand, acc, NULL, quad, FQ_FIT_NORMAL, NULL) == GEOMLIB_MESH_SUCCESS &&
        geomlib_quadmesh_validate(&cand, &now) == GEOMLIB_MESH_SUCCESS &&
        !now.boundary_edges && now.euler_characteristic == chi &&
        now.min_scaled_jacobian > 0.2f && now.min_corner_jacobian > 0.2f &&
        now.mean_angle_deviation <= was.mean_angle_deviation + 1.0 &&
        (was.mean_angle_deviation > 15.0 || now.mean_angle_deviation <= 15.0)) {
        geomlib_quadmesh_free(q);
        *q = cand;
    } else geomlib_quadmesh_free(&cand);
}

/* Pairing a shell smaller than the requested edge can collapse it to
 * two coincident triangles. For a convex octahedron its dual gives the
 * minimum six quads with one corner on every input face. Giving opposite
 * vertices equal barycentric weights makes the dual a parallelepiped.
 * Limit its edge ratio to six to keep the long sides triangulable. */
static void part_small_dual(const geomlib_trimesh *m, double quad, geomlib_quadmesh *q)
{
    geomlib_quadmesh_stats was, now;
    geomlib_vec3 points[8];
    uint32_t faces[24], incident[6][6] = {{0}};
    geomlib_quadmesh dual = {points, 8, faces, 6, NULL, 0};
    const geomlib_vec3 *p = m->vertices;
    double axis[6], shortest = HUGE_VAL;
    int side = 0;
    if (m->vertex_count != 6 || m->triangle_count != 8 || q->quad_count != 6 ||
        q->vertex_count != 8 || q->triangle_count ||
        geomlib_quadmesh_compute_stats(q, &was) != GEOMLIB_MESH_SUCCESS ||
        (was.min_scaled_jacobian > 0.2f && was.min_corner_jacobian > 0.2f)) return;

    for (uint32_t t = 0; t < 8; ++t) {
        const uint32_t *f = m->indices + 3 * t;
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(p[f[1]], p[f[0]]),
                                          geomlib_vec3_sub(p[f[2]], p[f[0]]));
        for (int k = 0; k < 3; ++k) {
            uint32_t *edge = &incident[f[k]][f[(k + 1) % 3]];
            if (*edge) return;
            *edge = t + 1;
        }
        for (uint32_t i = 0; i < 6; ++i) {
            if (i == f[0] || i == f[1] || i == f[2]) continue;
            double d = geomlib_vec3_dot(n, geomlib_vec3_sub(p[i], p[f[0]]));
            if (!side) side = d > 0 ? 1 : -1;
            if (!(side * d > 0)) return;
        }
    }
    for (uint32_t i = 0; i < 6; ++i) {
        uint32_t first = 6, opposite = 6;
        for (uint32_t j = 0; j < 6; ++j) {
            if (j == i) continue;
            double d = geomlib_vec3_length(geomlib_vec3_sub(p[i], p[j]));
            if (!(d > 0 && d <= 0.5 * quad)) return;
            if (incident[i][j]) first = j;
            else {
                if (opposite != 6) return;
                opposite = j;
                axis[i] = d;
                shortest = fmin(shortest, d);
            }
        }
        if (opposite == 6 || first == 6) return;
        uint32_t j = first;
        for (int k = 0; k < 4; ++k) {
            if (!incident[i][j]) return;
            uint32_t t = incident[i][j] - 1;
            const uint32_t *f = m->indices + 3 * t;
            faces[4 * i + k] = t;
            j = f[0] == i ? f[2] : f[1] == i ? f[0] : f[1];
        }
        if (j != first) return;
    }
    for (int i = 0; i < 6; ++i) axis[i] = fmin(1.0, 6.0 * shortest / axis[i]);
    for (int t = 0; t < 8; ++t) {
        const uint32_t *f = m->indices + 3 * t;
        double total = axis[f[0]] + axis[f[1]] + axis[f[2]];
        geomlib_vec3 a = p[f[0]];
        points[t] = geomlib_vec3_add(a, geomlib_vec3_add(
            geomlib_vec3_mul(geomlib_vec3_sub(p[f[1]], a), (float)(axis[f[1]] / total)),
            geomlib_vec3_mul(geomlib_vec3_sub(p[f[2]], a), (float)(axis[f[2]] / total))));
    }
    if (geomlib_quadmesh_validate(&dual, &now) != GEOMLIB_MESH_SUCCESS ||
        now.boundary_edges || now.euler_characteristic != 2 || now.irregular_vertices != 8 ||
        !(now.min_scaled_jacobian > 0.2f && now.min_corner_jacobian > 0.2f &&
          now.mean_angle_deviation <= 15.0f && now.mean_angle_deviation <= was.mean_angle_deviation + 1))
        return;
    memcpy(q->vertices, points, sizeof(points));
    memcpy(q->quads, faces, sizeof(faces));
}

/* An edge-manifold voxel boundary can still touch itself at a vertex.
 * Walk the link of each vertex and join adjacent vertices in the same
 * pass to rule out both pinches and disconnected shells. */
static int part_block_links(const geomlib_quadmesh *q)
{
    size_t n = q->vertex_count, m = q->quad_count * 4;
    uint32_t *up = malloc(n * sizeof(*up));
    if (!up) return 0;
    for (size_t i = 0; i < n; i++) up[i] = (uint32_t)i;
    size_t components = n;
    for (size_t i = 0; i < n; i++) {
        uint32_t prev[8], next[8], v;
        int count = 0;
        for (size_t j = 0; j < m; j++)
            if (q->quads[j] == i) {
                if (count == 8) goto fail;
                prev[count] = q->quads[j - j % 4 + (j + 3) % 4];
                next[count++] = q->quads[j - j % 4 + (j + 1) % 4];
                uint32_t a = (uint32_t)i, b = next[count - 1];
                while (up[a] != a) a = up[a];
                while (up[b] != b) b = up[b];
                if (a != b) {
                    up[a] = b;
                    --components;
                }
            }
        if (count < 3) goto fail;
        v = prev[0];
        for (int j = 0; j < count; j++) {
            int k = 0;
            while (k < count && prev[k] != v) ++k;
            if (k == count) goto fail;
            v = next[k];
            if ((v == prev[0]) != (j == count - 1)) goto fail;
        }
    }
    free(up);
    return components == 1;
fail:
    free(up);
    return 0;
}

/* Six times the signed volume. Subtract a common reference point so
 * the estimate stays useful away from the coordinate origin. */
static double part_signed_volume(const geomlib_vec3 *v, const uint32_t *faces, size_t count, int sides)
{
    double sum = 0;
    for (size_t i = 0; i < count; i++) {
        const uint32_t *f = faces + i * sides;
        geomlib_vec3 a = geomlib_vec3_sub(v[f[0]], v[0]);
        for (int j = 2; j < sides; j++) {
            geomlib_vec3 b = geomlib_vec3_sub(v[f[j - 1]], v[0]), c = geomlib_vec3_sub(v[f[j]], v[0]);
            sum += geomlib_vec3_dot(a, geomlib_vec3_cross(b, c));
        }
    }
    return sum;
}

/* A coarse lattice can miss a thin protrusion even when its genus is
 * right. Bound the distance from each source vertex to a retained
 * sample and prefer candidates with less shrinkage. */
static double part_block_score(const geomlib_trimesh *part, const geomlib_quadmesh *q, double volume, double quad)
{
    double ratio = part_signed_volume(q->vertices, q->quads, q->quad_count, 4) / volume;
    if (!(ratio >= .7 && ratio <= 1.3)) return 1e30;
    double error = 0;
    for (size_t i = 0; i < part->vertex_count; i++) {
        double best = 1e30;
        for (size_t j = 0; j < q->vertex_count; j++) {
            geomlib_vec3 d = geomlib_vec3_sub(part->vertices[i], q->vertices[j]);
            best = fmin(best, geomlib_vec3_dot(d, d));
        }
        if (!(best <= 6.25 * quad * quad)) return 1e30;
        error += best;
    }
    return fabs(ratio - 1) + error / (part->vertex_count * quad * quad);
}

/* Reject coarse grids that lose a protrusion or bridge a recess. */
static int part_block_close(const geomlib_trimesh *part, const geomlib_quadmesh *q,
                            const geomlib_accel *acc, double quad)
{
    for (size_t i = 0; i < q->quad_count; ++i)
        if (!(part_chord(q, i, acc) <= .85 * quad)) return 0;
    for (size_t i = 0; i < part->vertex_count; ++i) {
        size_t j;
        for (j = 0; j < q->quad_count; ++j)
            if (geomlib_fq_face_distance2(q, j, part->vertices[i]) <= quad * quad) break;
        if (j == q->quad_count) return 0;
    }
    return 1;
}

/* For a closed part check the two output triangles, then sample all
 * source edges, including sharp ones, with the reverse coverage index. */
static int part_pair_near(const geomlib_trimesh *part, const geomlib_accel *acc,
                          const geomlib_quadmesh *q, double quad)
{
    for (size_t i = 0; i < q->quad_count; ++i)
        if (!(part_chord(q, i, acc) <= .85 * quad)) return 0;
    uint8_t *edges = malloc(part->triangle_count);
    if (!edges) return 0;
    memset(edges, 7, part->triangle_count);
    int rc = geomlib_fq_covers_source(part, q, edges, quad);
    free(edges);
    return rc == GEOMLIB_MESH_SUCCESS;
}

/* A full split halves each matched edge. Retry with stricter matches on
 * scans, or simplify runs of nearly collinear crease edges on CAD parts.
 * Commit the new mesh only after topology, shape and distance checks. */
static void part_retry_pair(const geomlib_trimesh *part, const geomlib_accel *acc,
                            double quad, double want, long long chi,
                            const geomlib_quadremesh_params *p, geomlib_quadmesh *out)
{
    geomlib_quadmesh_stats old, st;
    geomlib_quadremesh_params trial = *p;
    geomlib_quadmesh q = {0};
    if (geomlib_quadmesh_compute_stats(out, &old) != GEOMLIB_MESH_SUCCESS ||
        (old.min_scaled_jacobian > .2f && old.min_corner_jacobian > .2f)) return;

    int large = part->triangle_count >= 65536;
    float straight = 0.0f;
    if (large) {
        trial.min_quad_angle = fmaxf(45, p->min_quad_angle);
        trial.max_quad_angle = fminf(135, p->max_quad_angle);
        trial.target_edge_length = (float)(2.2 * quad);
    } else {
        /* Keep turns above 45 degrees. The caller still controls
         * the dihedral threshold used to identify sharp edges. */
        straight = 0.70710678f;
        trial.target_edge_length = (float)(2 * quad);
        trial.pre_remesh_passes = 3;
    }
    trial.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
    if (geomlib_qm_pair(part, &trial, straight, acc, &q) != GEOMLIB_MESH_SUCCESS) goto done;
    if (q.triangle_count || !q.quad_count || q.quad_count < FQ_OPEN_MIN_RATIO * want ||
        (large ? q.quad_count > FQ_OPEN_MAX_RATIO * want : q.quad_count >= out->quad_count)) goto done;
    part_improve_open(&q, p, acc, quad, FQ_FIT_PAIRED);
    disk_choose_splits(&q);
    if (geomlib_quadmesh_validate(&q, &st) != GEOMLIB_MESH_SUCCESS ||
        st.euler_characteristic != chi || st.boundary_edges) goto done;
    if (large) {
        if (st.mean_scaled_jacobian < .8f ||
            st.min_scaled_jacobian <= .2f || st.min_corner_jacobian <= .2f ||
            st.mean_angle_deviation > 15) goto done;
    } else if (st.mean_scaled_jacobian < old.mean_scaled_jacobian ||
               st.min_scaled_jacobian <= old.min_scaled_jacobian ||
               st.min_corner_jacobian <= old.min_corner_jacobian ||
               st.mean_angle_deviation >= old.mean_angle_deviation) goto done;
    if (!part_pair_near(part, acc, &q, quad)) goto done;
    geomlib_quadmesh_free(out);
    *out = q;
    return;
done:
    geomlib_quadmesh_free(&q);
}

/* For an oversized closed pairing with poor corners, sample cubical
 * boundaries on translated grids. Try isotropic cells first, then
 * elongated cells for a thin cross-section. Keep the field solution
 * until a projected, connected candidate passes every gate. */
static int part_block(const geomlib_trimesh *part, const geomlib_accel *acc, double quad, double want,
                      long long chi, geomlib_quadmesh *out)
{
    float lo[3] = {1e30, 1e30, 1e30}, hi[3] = {-1e30, -1e30, -1e30};
    int step[3], dim[3];
    for (size_t i = 0; i < part->vertex_count; i++) {
        geomlib_vec3 p = part->vertices[i];
        float t[3] = {p.x, p.y, p.z};
        for (int j = 0; j < 3; j++) {
            lo[j] = fminf(lo[j], t[j]);
            hi[j] = fmaxf(hi[j], t[j]);
        }
    }
    double volume = part_signed_volume(part->vertices, part->indices, part->triangle_count, 3);
    if (!(volume > 0)) return 0;
    double best = 1e20;
    /* 240 isotropic scale/phase pairs. The elongated grid enumerates
     * three axes, twelve scales and 3 x 5 x 5 translations. */
    enum { isotropic = 240, elongated = 3 * 12 * 3 * 5 * 5 };
    /* Last resort for thin mechanical parts: vary the three pitches
     * independently, with a different period for the grid translation.
     * Stop at the first candidate passing the additional distance checks. */
    enum { independent = isotropic + elongated, trials = 3000 };
    for (int tr = 0; tr < independent + trials; tr++) {
        if ((tr == isotropic || tr >= independent) && out->vertices) break;
        int iso = tr < isotropic, t = iso ? tr : tr - isotropic;
        float h = quad * (iso ? .78 + .035 * (t % 15) : 1.09 + .012 * ((t / 3) % 12)), origin[3], pitch[3];
        int n = 1;
        for (int j = 0; j < 3; j++) {
            pitch[j] = h * (iso ? 1 : j == t % 3 ? 1.75 : .68);
            if (tr >= independent) {
                static const int stride2[3] = {47, 127, 337};
                int u = tr - independent;
                pitch[j] = quad * (.55 + 1.32 * ((u * stride2[j]) % 997) / 997.0);
            }
            step[j] = n;
            double span = (hi[j] - lo[j]) / pitch[j];
            if (!(span >= 0 && span < 20000 / n - 5)) { n = 0; break; }
            dim[j] = 5 + (int)span;
            n *= dim[j];
            static const int stride[3] = {37, 59, 83};
            double shift;
            if (iso || tr >= independent) shift = (t * stride[j]) % 101 / 101.0 - .5;
            else if (j == t % 3) shift = .12 + .02 * ((t / 36) % 3);
            else shift = ((t / (j == (t + 1) % 3 ? 108 : 540)) % 5 - 2) * .125;
            origin[j] = (lo[j] + hi[j] - pitch[j] * dim[j]) * .5 + pitch[j] * shift;
        }

        if (!n) continue;
        unsigned char *inside = calloc(n, 1);
        uint32_t *id = calloc(n, sizeof(*id));
        geomlib_quadmesh q = {0};
        q.vertices = calloc(n, sizeof(*q.vertices));
        q.quads = calloc(n * 24, sizeof(*q.quads));
        if (!inside || !id || !q.vertices || !q.quads) {
            free(id);
            free(inside);
            geomlib_quadmesh_free(&q);
            break;
        }
        /* A ray whose first crossing exits the solid starts inside.
         * Keep one layer of empty cells on each side. */
        for (int i = 0; i < n; i++) {
            float t[3];
            int ok = 1;
            for (int j = 0; j < 3; j++) {
                int idx = (i / step[j]) % dim[j];
                t[j] = origin[j] + pitch[j] * (idx + .5);
                if (idx == 0 || idx == dim[j] - 1 || t[j] < lo[j] || t[j] > hi[j]) ok = 0;
            }
            if (!ok) continue;
            geomlib_ray ray = {{t[0], t[1], t[2]}, {.8f, .48f, .36f}, 0, 1e30f};
            geomlib_ray_hit hit;
            if (geomlib_accel_trace_ray(acc, &ray, &hit) &&
                geomlib_vec3_dot(geomlib_trimesh_triangle_normal(part, hit.primitive_id), ray.direction) > 0)
                inside[i] = 1;
        }
        for (int i = 0; i < n; i++)
            if (inside[i])
                for (int j = 0; j < 3; j++)
                    for (int sign = -1; sign <= 1; sign += 2) {
                        if (inside[i + sign * step[j]]) continue;
                        int a = i + (sign > 0 ? step[j] : 0), b = step[(j + 1) % 3], c = step[(j + 2) % 3];
                        int corners[4] = {a, a + b, a + b + c, a + c};
                        for (int k = 0; k < 4; k++) {
                            int v = corners[(4 + k * sign) % 4];
                            if (!id[v]) {
                                float t[3];
                                for (int l = 0; l < 3; l++) t[l] = origin[l] + pitch[l] * ((v / step[l]) % dim[l]);
                                q.vertices[q.vertex_count++] = geomlib_vec3_create(t[0], t[1], t[2]);
                                id[v] = q.vertex_count;
                            }
                            q.quads[4 * q.quad_count + k] = id[v] - 1;
                        }
                        q.quad_count++;
                    }
        free(id);
        free(inside);
        geomlib_quadmesh_stats st;
        /* Any closed quad manifold has E = 2F, hence chi = V - F.
         * Discard impossible grids before sorting edges for validation. */
        if (q.quad_count >= .75 * want && q.quad_count <= 1.33 * want &&
            (long long)q.vertex_count - (long long)q.quad_count == chi &&
            geomlib_quadmesh_validate(&q, &st) == GEOMLIB_MESH_SUCCESS &&
            st.euler_characteristic == chi && !st.boundary_edges && part_block_links(&q)) {
            double err = 0;

            for (size_t i = 0; i < q.vertex_count; i++) {
                geomlib_vec3 x = q.vertices[i];
                geomlib_qm_project_vertex(q.vertices + i, acc);
                err += geomlib_vec3_length(geomlib_vec3_sub(x, q.vertices[i]));
            }
            disk_choose_splits(&q);
            part_fit_corners(&q, acc, NULL, quad, FQ_FIT_NORMAL, NULL);
            disk_choose_splits(&q);
            if (!geomlib_quadmesh_validate(&q, &st) && st.min_corner_jacobian > .2 &&
                st.min_scaled_jacobian > .2 && st.mean_angle_deviation <= 15) {
                double score = part_block_score(part, &q, volume, quad) + err / (q.vertex_count * quad);
                if (!(score < best) || (tr >= independent && !part_block_close(part, &q, acc, quad))) {
                    geomlib_quadmesh_free(&q);
                    continue;
                }
                geomlib_quadmesh_free(out);
                *out = q;
                best = score;
                continue;
            }
        }
        geomlib_quadmesh_free(&q);
    }
    return out->vertices != NULL;
}

/* Limit the grid search to modest, axis-aligned mechanical parts.
 * Curved organic shapes lack substantial axis-aligned face area. */
static int part_axial(const geomlib_trimesh *part)
{
    double total = 0, aligned = 0;
    for (size_t i = 0; i < part->triangle_count; i++) {
        const uint32_t *f = part->indices + 3 * i;
        geomlib_vec3 v = part->vertices[f[0]];
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(part->vertices[f[1]], v),
                                            geomlib_vec3_sub(part->vertices[f[2]], v));
        double area = geomlib_vec3_length(n);
        total += area;
        if (fmax(fabs(n.x), fmax(fabs(n.y), fabs(n.z))) > .9999 * area) aligned += area;
    }
    return aligned > .25 * total;
}

/* The pullback finishes before the original surface index is built.
 * Consume the reduced mesh here so the two working sets never overlap. */
static int part_proxy_solve(const geomlib_trimesh *part, geomlib_trimesh *reduced,
                            double area, double want, const geomlib_quadremesh_params *p,
                            unsigned levels, geomlib_quadmesh *q)
{
    geomlib_accel *acc = NULL;
    geomlib_quadmesh_stats st;
    struct timespec last = {0};
    double score;
    int rc = closed_attempt(reduced, 2, want / (1u << (2 * levels)), 0, 0, p, part, NULL, q, &score);
    geomlib_trimesh_free(reduced);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    /* A conforming split multiplies the face count by exactly four. */
    if (q->triangle_count || fabs((double)q->quad_count * (1u << (2 * levels)) - want) > 0.005 * want)
        return GEOMLIB_MESH_ERROR_INVALID;

    part_profile(&last, NULL);
    acc = geomlib_accel_create(part, GEOMLIB_ACCEL_BUILTIN);
    if (!acc) return GEOMLIB_MESH_ERROR_MEMORY;
    part_profile(&last, "index");
    rc = part_polish(q, p, acc, NULL, 1);
    for (unsigned i = 0; i < levels && rc == GEOMLIB_MESH_SUCCESS; ++i) {
        geomlib_quadmesh next = {0};
        if (q->quad_count > UINT32_MAX / 16 || q->quad_count > SIZE_MAX / (16 * sizeof(qm_corner))) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            break;
        }
        rc = geomlib_quadmesh_linear_subdivide(q, &next);
        if (rc != GEOMLIB_MESH_SUCCESS) break;
        geomlib_quadmesh_free(q);
        *q = next;
        rc = part_polish(q, p, acc, NULL, 1);
    }
    part_profile(&last, "polish");
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = part_fit_corners(q, acc, NULL, sqrt(area / want), FQ_FIT_NORMAL, part);
    geomlib_accel_free(acc);
    part_profile(&last, "fit_corners");
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_quadmesh_validate(q, &st);
    if (rc == GEOMLIB_MESH_SUCCESS) {
        if (getenv("FQ_PROFILE"))
            fprintf(stderr, "fq proxy: Q=%zu irr=%zu jac=%.6f/%.6f corner=%.6f dev=%.6f\n",
                    q->quad_count, st.irregular_vertices, st.min_scaled_jacobian,
                    st.mean_scaled_jacobian, st.min_corner_jacobian, st.mean_angle_deviation);
        if (q->triangle_count || st.boundary_edges || st.euler_characteristic != 2 ||
            st.irregular_vertices != 8 || fabs(q->quad_count - want) > 0.005 * want ||
            !(st.min_scaled_jacobian >= 0.470f && st.mean_scaled_jacobian >= 0.820f &&
              st.min_corner_jacobian >= 0.8f && st.mean_angle_deviation <= FQ_PROXY_MAX_DEVIATION))
            rc = GEOMLIB_MESH_ERROR_INVALID;
    }
    part_profile(&last, "validate");
    return rc;
}

/* A coarse field rarely clears the angle gate on small output grids.
 * Near the cutoff require smoother input. Cap the RMS change of adjacent
 * unit normals to the chord of a 5.5 degree fold. The density
 * window also excludes undersampled details and extreme refinement.
 * This predicts whether the attempt is worthwhile, never mesh validity. */
double geomlib_fq_proxy_limit(size_t triangles, double want)
{
    if (!(want >= 131072 && want >= 0.25 * triangles && want <= 0.5 * triangles)) return 0;
    return 2.0 * (1.0 - cos(5.5 * M_PI / 180.0)) * fmin(1.0, want / 262144.0);
}

/* Only try the shortcut on a complete, consistently wound genus-zero
 * shell. A rejected candidate leaves the normal field solver available. */
int geomlib_fq_try_proxy(const geomlib_trimesh *part, const geomlib_quadremesh_params *p,
                         geomlib_quadmesh *out)
{
    const char *mode = getenv("FQ_PROXY"), *sub = getenv("FQ_PROXY_LEVELS");
    int automatic = !mode || !strcmp(mode, "auto");
    unsigned divisor = 8, levels = 0;
    geomlib_trimesh reduced = {0};
    struct timespec last = {0};
    geomlib_proxy_filter filter = {0, -1};
    double sum = 0.0, area, want;
    float quad = p->target_edge_length;
    int rc;
    if (!automatic) {
        if (!strcmp(mode, "4")) divisor = 4;
        else if (!strcmp(mode, "16")) divisor = 16;
        else if (strcmp(mode, "8")) return GEOMLIB_MESH_ERROR_INVALID;
        if (sub && !strcmp(sub, "1")) levels = 1;
        if (sub && !strcmp(sub, "2")) levels = 2;
    }
    if (p->use_miq || p->max_memory_bytes || !p->project_to_surface ||
        geomlib_mg_enabled() || part->triangle_count < 65536 || part->triangle_count % 2 ||
        part->vertex_count != part->triangle_count / 2 + 2 ||
        part->triangle_count > UINT32_MAX / 3 || part->triangle_count > SIZE_MAX / (3 * sizeof(uint32_t)))
        return GEOMLIB_MESH_ERROR_INVALID;
    if (automatic && (part->triangle_count < 262144 || p->smoothing_iterations <= 0 ||
                      !p->preserve_features || !(p->feature_angle > 0 && p->feature_angle <= 45)))
        return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < 3 * part->triangle_count; ++i) {
        uint32_t a = part->indices[i], b = part->indices[i % 3 == 2 ? i - 2 : i + 1];
        if (a >= part->vertex_count || b >= part->vertex_count || a == b) return GEOMLIB_MESH_ERROR_INVALID;
        sum += (double)geomlib_vec3_length(geomlib_vec3_sub(part->vertices[b], part->vertices[a]));
    }
    if (!(quad > 0.0f)) quad = (float)(sum / (3.0 * (double)part->triangle_count));
    if (!(quad > 1e-12f)) return GEOMLIB_MESH_ERROR_INVALID;
    area = part_area(part);
    want = area / (quad * quad);
    if (!(want >= 4096 && want <= (double)(UINT32_MAX / 16))) return GEOMLIB_MESH_ERROR_INVALID;
    if (automatic) {
        filter.limit = geomlib_fq_proxy_limit(part->triangle_count, want);
        if (!filter.limit) {
            if (getenv("FQ_PROFILE"))
                fprintf(stderr, "fq auto: tri=%zu want=%.0f solve=skip reason=density\n",
                        part->triangle_count, want);
            return GEOMLIB_MESH_ERROR_INVALID;
        }
    }
    size_t target = (part->triangle_count / divisor) & ~(size_t)1;
    float len = (float)sqrt(2.0 * area / (double)target);
    uint8_t *sharp = malloc(part->triangle_count);
    if (!sharp) return GEOMLIB_MESH_ERROR_MEMORY;
    part_profile(&last, NULL);
    rc = geomlib_qm_copy_trimesh(part, &reduced);
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = geomlib_premesh_proxy(&reduced, target, len, p->preserve_features ? p->feature_angle : 0,
                                   sharp, automatic ? &filter : NULL);
    part_profile(&last, "proxy");
    if (getenv("FQ_PROFILE")) {
        if (automatic)
            fprintf(stderr, "fq auto: tri=%zu want=%.0f normal_delta2=%.7f limit=%.7f solve=%s\n",
                    part->triangle_count, want, filter.mean, filter.limit,
                    rc == GEOMLIB_MESH_SUCCESS ? "proxy" : "skip");
        fprintf(stderr, "fq proxy: triangles=%zu target=%zu levels=%u rc=%d\n",
                reduced.triangle_count, target, levels, rc);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) {
        geomlib_trimesh_free(&reduced);
        free(sharp);
        return rc;
    }
    rc = part_proxy_solve(part, &reduced, area, want, p, levels, out);
    if (rc == GEOMLIB_MESH_SUCCESS) {
        part_profile(&last, NULL);
        rc = geomlib_fq_covers_source(part, out, sharp, quad);
        part_profile(&last, "coverage");
    }
    free(sharp);
    if (getenv("FQ_PROFILE"))
        fprintf(stderr, "fq proxy: divisor=%u levels=%u rc=%d fallback=%d\n",
                divisor, levels, rc, rc != GEOMLIB_MESH_SUCCESS && rc != GEOMLIB_MESH_ERROR_MEMORY);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(out);
    return rc;
}

int geomlib_fq_closed_part(const geomlib_trimesh *part, double quad,
                           const geomlib_quadremesh_params *p, geomlib_quadmesh *out)
{
    geomlib_accel *acc = NULL;
    geomlib_trimesh fine = {0};
    const geomlib_trimesh *work = part;
    double area, want, score;
    long long chi;
    int rc, k;
    memset(out, 0, sizeof(*out));
    /* The component labeller verified two incident triangles per edge. */
    chi = (long long)part->vertex_count - (long long)(part->triangle_count / 2);
    area = part_area(part);
    /* No all-quad sphere of valence 3 and 4 has fewer faces than a cube. */
    want = area / (quad * quad);
    if (chi == 2 && want < 6.0) want = 6.0;
    rc = part_refine(part, &fine, &work);
    if (rc == GEOMLIB_MESH_SUCCESS) {
        int balanced = 0;
        for (k = 0; k < 2; ++k) {
            int miq = k && !balanced ? !p->use_miq : p->use_miq != 0;
            rc = closed_attempt(work, chi, want, miq, balanced, p, part, &acc, out, &score);
            /* A coarse torus can legitimately lose area to short chords.
             * Require room for at least eight faces per added singularity. */
            if (rc == GEOMLIB_MESH_SUCCESS && chi == 0 && want >= 16 * FQ_HANDLE_PAIRS &&
                work->vertex_count >= 2 * FQ_HANDLE_PAIRS &&
                part_quad_area(out) < 0.5 * area) {
                geomlib_quadmesh_free(out);
                rc = GEOMLIB_MESH_ERROR_INVALID;
                balanced = 1;
            }
            if (rc == GEOMLIB_MESH_SUCCESS || rc == GEOMLIB_MESH_ERROR_MEMORY) break;
        }
        if (rc == GEOMLIB_MESH_SUCCESS && p->project_to_surface && p->smoothing_iterations > 0)
            part_closed_dents(out, acc, quad, want, chi);
        if (rc == GEOMLIB_MESH_SUCCESS && part->triangle_count >= 65536 &&
            p->project_to_surface && p->smoothing_iterations > 0 && !p->max_memory_bytes) {
            geomlib_quadmesh_stats st;
            if (!geomlib_quadmesh_compute_stats(out, &st) && st.min_corner_jacobian < .7 &&
                st.min_corner_jacobian > .2 && st.min_scaled_jacobian > .2) {
                /* Refresh nearest-face targets as the fitted ridge advances. */
                for (int pass = 0; pass < 10; ++pass)
                    if (part_fit_corners(out, acc, NULL, quad, FQ_FIT_DIRECT, part) !=
                        GEOMLIB_MESH_ERROR_INVALID) break;
            }
        }
        if (rc != GEOMLIB_MESH_SUCCESS && rc != GEOMLIB_MESH_ERROR_MEMORY) {
            if (!acc) acc = geomlib_accel_create(part, GEOMLIB_ACCEL_BUILTIN);
            rc = acc ? part_pairing(part, quad, p, acc, 1, 0, out) : GEOMLIB_MESH_ERROR_MEMORY;
            if (rc == GEOMLIB_MESH_SUCCESS && part->triangle_count >= 65536 && p->project_to_surface &&
                p->smoothing_iterations > 0 && !p->max_memory_bytes) {
                part_improve_open(out, p, acc, quad, FQ_FIT_PAIRED);
                /* Corner fitting scores both diagonals. Emit the better split. */
                disk_choose_splits(out);
                part_retry_pair(part, acc, quad, want, chi, p, out);
            }
        }
        if (rc == GEOMLIB_MESH_SUCCESS && chi == 2 && want == 6 && p->project_to_surface &&
            p->smoothing_iterations > 0)
            part_small_dual(part, quad, out);
    }
    if (rc == GEOMLIB_MESH_SUCCESS && chi <= 0 && part->triangle_count <= 4096 && want >= 32 && want <= 512 &&
        out->quad_count > FQ_OPEN_MAX_RATIO * want && p->project_to_surface && p->smoothing_iterations > 0 &&
        !p->max_memory_bytes && part_axial(part)) {
        geomlib_quadmesh cand = {0};
        geomlib_quadmesh_stats st;
        if (geomlib_quadmesh_compute_stats(out, &st) == GEOMLIB_MESH_SUCCESS &&
            (st.min_scaled_jacobian <= 0.2f || st.min_corner_jacobian <= 0.2f) &&
            acc && part_block(part, acc, quad, want, chi, &cand)) {
            geomlib_quadmesh_free(out);
            *out = cand;
        } else if (acc) {
            part_retry_pair(part, acc, quad, want, chi, p, out);
        }
    }
    geomlib_accel_free(acc);
    geomlib_trimesh_free(&fine);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(out);
    return rc;
}
