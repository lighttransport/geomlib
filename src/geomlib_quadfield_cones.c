/*
 * geomlib - Field-aligned quadrangulation of closed surfaces: cone placement.
 *
 * A flat metric with cones K' has the log scale u with L u = K' - K, where K is
 * the curvature of the surface. Its Dirichlet energy measures how much the size
 * of the quads must vary. As a function of the cones it is that of equal charges:
 * they repel each other and are drawn to curvature of their own sign.
 *
 * On a surface with handles the metric must also turn by whole quarter turns
 * around every loop. The turn around a loop is a sum over the cones of a harmonic
 * function that jumps by one turn across the loop. Without this condition the map
 * has to be far from conformal, and it folds near the cones.
 *
 * Both parts are cheap to evaluate at all vertices, so the cones move one after
 * the other to the best vertex until none moves.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib/geomlib_sparse.h"
#include "geomlib_sparse_chol.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Positive cotangent-like weight of every corner, and the angle defects. */
int geomlib_fq_connection_weights(const geomlib_trimesh *m, double *w, double *curvature)
{
    size_t t, i;
    int e;
    for (i = 0; i < m->vertex_count; ++i) curvature[i] = 2.0 * 3.14159265358979323846;
    for (t = 0; t < m->triangle_count; ++t) {
        const uint32_t *f = &m->indices[3 * t];
        for (e = 0; e < 3; ++e) {
            geomlib_vec3 o = m->vertices[f[e]];
            geomlib_vec3 p = geomlib_vec3_sub(m->vertices[f[(e + 1) % 3]], o);
            geomlib_vec3 q = geomlib_vec3_sub(m->vertices[f[(e + 2) % 3]], o);
            double cr = (double)geomlib_vec3_length(geomlib_vec3_cross(p, q));
            double dt = (double)geomlib_vec3_dot(p, q);
            curvature[f[e]] -= atan2(cr, dt);
            w[3 * t + (size_t)e] = cr > 1e-30 ? fmin(1e3, fmax(1e-3, 0.5 * dt / cr)) : 1e-3;
        }
    }
    return GEOMLIB_MESH_SUCCESS;
}

double geomlib_fq_edge_angle(const geomlib_trimesh *m, size_t t, int a, int b)
{
    const uint32_t *f = &m->indices[3 * t];
    geomlib_vec3 o = m->vertices[f[0]], e1 = geomlib_vec3_sub(m->vertices[f[1]], o), n, e2, d;
    n = geomlib_vec3_cross(e1, geomlib_vec3_sub(m->vertices[f[2]], o));
    e1 = geomlib_vec3_normalize(e1);
    e2 = geomlib_vec3_cross(geomlib_vec3_normalize(n), e1);
    d = geomlib_vec3_sub(m->vertices[f[b]], m->vertices[f[a]]);
    return atan2((double)geomlib_vec3_dot(d, e2), (double)geomlib_vec3_dot(d, e1));
}

typedef struct fq_cone_solver {
    geomlib_chol chol;
    size_t n; /* all vertices but the last */
    int ready;
} fq_cone_solver;

static int cones_factor(const geomlib_trimesh *m, const double *w, fq_cone_solver *s)
{
    size_t T = m->triangle_count, n = m->vertex_count - 1, nnz = 0, t;
    uint32_t *rows = (uint32_t *)malloc(12 * T * sizeof(uint32_t));
    uint32_t *cols = (uint32_t *)malloc(12 * T * sizeof(uint32_t));
    double *vals = (double *)malloc(12 * T * sizeof(double));
    geomlib_spmat a;
    int e, rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!rows || !cols || !vals) goto done;
    for (t = 0; t < T; ++t)
        for (e = 0; e < 3; ++e) {
            uint32_t p = m->indices[3 * t + (size_t)((e + 1) % 3)], q = m->indices[3 * t + (size_t)((e + 2) % 3)];
            double x = w[3 * t + (size_t)e];
            if (p < n) { rows[nnz] = p; cols[nnz] = p; vals[nnz++] = x; }
            if (q < n) { rows[nnz] = q; cols[nnz] = q; vals[nnz++] = x; }
            if (p < n && q < n) {
                rows[nnz] = p; cols[nnz] = q; vals[nnz++] = -x;
                rows[nnz] = q; cols[nnz] = p; vals[nnz++] = -x;
            }
        }
    if (geomlib_spmat_from_triplets(rows, cols, vals, nnz, n, n, &a) != GEOMLIB_SPARSE_SUCCESS) goto done;
    rc = geomlib_chol_factor(&a, &s->chol) == GEOMLIB_SPARSE_SUCCESS ? GEOMLIB_MESH_SUCCESS
                                                                    : GEOMLIB_MESH_ERROR_INVALID;
    geomlib_spmat_free(&a);
    s->n = n;
    s->ready = rc == GEOMLIB_MESH_SUCCESS;
done:
    free(rows); free(cols); free(vals);
    return rc;
}

/* Solution of L x = b with mean zero; the sum of b must be zero. */
static void cones_solve(fq_cone_solver *s, const double *b, double *x)
{
    size_t i;
    double mean = 0.0;
    geomlib_chol_solve(&s->chol, b, x);
    x[s->n] = 0.0;
    for (i = 0; i <= s->n; ++i) mean += x[i];
    mean /= (double)(s->n + 1);
    for (i = 0; i <= s->n; ++i) x[i] -= mean;
}

/* For every independent loop: the turn that the curvature and the triangles give
 * (in quarter turns), and the turn that one cone at each vertex takes away. */
static int cones_loops(const geomlib_trimesh *m, const double *w, const double *u,
                       fq_cone_solver *s, size_t nloop, double *base, double *h)
{
    size_t T = m->triangle_count, V = m->vertex_count, t, i, qh, qt, found = 0;
    int e, rc = GEOMLIB_MESH_ERROR_MEMORY;
    fq_map he;
    uint8_t *mark = (uint8_t *)calloc(3 * T, 1), *seen = (uint8_t *)calloc(T > V ? T : V, 1);
    uint32_t *queue = (uint32_t *)malloc((T > V ? T : V) * sizeof(uint32_t));
    uint32_t *up = (uint32_t *)malloc(T * sizeof(uint32_t)); /* half-edge to the parent */
    uint32_t *opp = (uint32_t *)malloc(3 * T * sizeof(uint32_t));
    uint32_t *depth = (uint32_t *)calloc(T, sizeof(uint32_t));
    uint32_t *start = (uint32_t *)calloc(V + 1, sizeof(uint32_t)), *fan = (uint32_t *)malloc(3 * T * sizeof(uint32_t));
    double *f = (double *)malloc(V * sizeof(double));
    memset(&he, 0, sizeof(he));
    if (!mark || !seen || !queue || !up || !opp || !depth || !start || !fan || !f ||
        geomlib_fq_map_init(&he, 3 * T + 1, 1) != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < 3 * T; ++i) {
        uint32_t a = m->indices[i], b = m->indices[i % 3 == 2 ? i - 2 : i + 1];
        size_t k = geomlib_fq_map_slot(&he, ((uint64_t)a << 32) | b, NULL);
        if (k == SIZE_MAX) goto done;
        he.val[k] = (uint32_t)i;
        ++start[a + 1];
    }
    rc = GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < 3 * T; ++i) {
        uint32_t a = m->indices[i], b = m->indices[i % 3 == 2 ? i - 2 : i + 1];
        size_t k = geomlib_fq_map_find(&he, ((uint64_t)b << 32) | a);
        if (k == SIZE_MAX) goto done;
        opp[i] = he.val[k];
    }
    for (i = 0; i < V; ++i) start[i + 1] += start[i];
    for (i = 3 * T; i-- > 0;) fan[--start[m->indices[i] + 1]] = (uint32_t)i;
    for (i = 0; i < V; ++i) start[i] = start[i + 1];
    start[V] = (uint32_t)(3 * T);
    /* Tree over the vertices, then a tree over the triangles that does not cross
     * it. Every edge in neither closes one loop of triangles. */
    qh = qt = 0;
    queue[qt++] = 0;
    seen[0] = 1;
    while (qh < qt) {
        uint32_t v = queue[qh++], k;
        for (k = start[v]; k < start[v + 1]; ++k) {
            uint32_t g = fan[k], q = m->indices[g % 3 == 2 ? g - 2 : g + 1];
            if (seen[q]) continue;
            seen[q] = 1;
            mark[g] = mark[opp[g]] = 1;
            queue[qt++] = q;
        }
    }
    memset(seen, 0, T > V ? T : V);
    qh = qt = 0;
    queue[qt++] = 0;
    seen[0] = 1;
    up[0] = UINT32_MAX;
    while (qh < qt) {
        t = queue[qh++];
        for (e = 0; e < 3; ++e) {
            size_t g = 3 * t + (size_t)e, t2 = opp[g] / 3;
            if (mark[g] || seen[t2]) continue;
            seen[t2] = 1;
            mark[g] = mark[opp[g]] = 1;
            up[t2] = opp[g];
            depth[t2] = depth[t] + 1;
            queue[qt++] = (uint32_t)t2;
        }
    }
    if (qt != T) goto done;
    for (i = 0; i < 3 * T; ++i) {
        uint32_t t1, t2;
        double turn = 0.0;
        size_t v;
        if (mark[i] || opp[i] < i) continue;
        if (found == nloop) goto done;
        memset(f, 0, V * sizeof(double));
        /* Cross edge i, then walk both sides to where their paths meet. */
        t1 = (uint32_t)(i / 3);
        t2 = opp[i] / 3;
        {
            uint32_t list = (uint32_t)i;
            int side = 0; /* 0: edge i, 1: up from t2, 2: up from t1 against the loop */
            for (;;) {
                uint32_t g = list, o = opp[g];
                uint32_t a = m->indices[g], b = m->indices[g % 3 == 2 ? g - 2 : g + 1];
                double we = w[g % 3 == 0 ? g + 2 : g - 1] + w[o % 3 == 0 ? o + 2 : o - 1];
                double dir = side == 2 ? -1.0 : 1.0;
                int e1 = (int)(g % 3), e2 = (int)(o % 3);
                turn += dir * (geomlib_fq_edge_angle(m, g / 3, e1, (e1 + 1) % 3) -
                               geomlib_fq_edge_angle(m, o / 3, (e2 + 1) % 3, e2));
                f[b] += dir * we;
                f[a] -= dir * we;
                if (t1 == t2) break;
                if (depth[t2] >= depth[t1]) { side = 1; list = up[t2]; t2 = opp[list] / 3; }
                else { side = 2; list = up[t1]; t1 = opp[list] / 3; }
            }
        }
        base[found] = turn / (0.5 * 3.14159265358979323846);
        for (v = 0; v < V; ++v) base[found] += f[v] * u[v] / (0.5 * 3.14159265358979323846);
        cones_solve(s, f, h + found * V);
        ++found;
    }
    rc = found == nloop ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
done:
    geomlib_fq_map_free(&he);
    free(mark); free(seen); free(queue); free(up); free(opp); free(depth);
    free(start); free(fan); free(f);
    return rc;
}

int geomlib_fq_place_cones(const geomlib_trimesh *m, int32_t *cones, size_t ncone)
{
    const double q = 0.5 * 3.14159265358979323846;
    size_t V = m->vertex_count, T = m->triangle_count, i, j, v, nloop = 0;
    double *w = NULL, *k = NULL, *u = NULL, *g = NULL, *h = NULL, *base = NULL, *rhs = NULL, *pot = NULL;
    uint32_t *at = NULL;
    double sign = 0.0;
    long long total = 0;
    fq_cone_solver s;
    int rc = GEOMLIB_MESH_ERROR_MEMORY, sweep, moved = 1;
    memset(&s, 0, sizeof(s));
    if (ncone == 0) return GEOMLIB_MESH_SUCCESS;
    for (v = 0, j = 0; v < V; ++v) {
        total += cones[v];
        if (cones[v] == 0) continue;
        if (cones[v] != 1 && cones[v] != -1) return GEOMLIB_MESH_SUCCESS;
        if (sign != 0.0 && sign != cones[v]) return GEOMLIB_MESH_SUCCESS;
        sign = cones[v];
        ++j;
    }
    if (j != ncone || (total & 3) != 0) return GEOMLIB_MESH_SUCCESS;
    if (total < 8) nloop = (size_t)((8 - total) / 4); /* 2 - chi */
    w = (double *)malloc(3 * T * sizeof(double));
    k = (double *)malloc(4 * V * sizeof(double));
    g = (double *)malloc(ncone * V * sizeof(double));
    h = (double *)malloc((nloop ? nloop : 1) * V * sizeof(double));
    base = (double *)calloc(nloop ? nloop : 1, sizeof(double));
    at = (uint32_t *)malloc(ncone * sizeof(uint32_t));
    if (!w || !k || !g || !h || !base || !at) goto done;
    u = k + V; rhs = u + V; pot = rhs + V;
    geomlib_fq_connection_weights(m, w, k);
    rc = cones_factor(m, w, &s);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    /* u: potential of the curvature. g: of a unit cone at each current place. */
    {
        double mean = 0.0;
        for (v = 0; v < V; ++v) mean += k[v];
        mean /= (double)V;
        for (v = 0; v < V; ++v) rhs[v] = k[v] - mean;
        cones_solve(&s, rhs, u);
        for (v = 0, j = 0; v < V; ++v) if (cones[v]) at[j++] = (uint32_t)v;
        for (j = 0; j < ncone; ++j) {
            for (v = 0; v < V; ++v) rhs[v] = -1.0 / (double)V;
            rhs[at[j]] += 1.0;
            cones_solve(&s, rhs, g + j * V);
        }
    }
    if (nloop) {
        rc = cones_loops(m, w, u, &s, nloop, base, h);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    for (sweep = 0; sweep < 40 && moved; ++sweep) {
        /* First the spread of the cones, then more and more the loops. */
        double loops = nloop ? fmin(100.0, 1.0 * pow(2.0, sweep)) : 0.0;
        moved = loops > 0.0 && loops < 100.0;
        for (j = 0; j < ncone; ++j) {
            size_t best = at[j];
            double e0, eb;
            for (v = 0; v < V; ++v) pot[v] = -sign * q * u[v];
            for (i = 0; i < ncone; ++i) {
                const double *gi = g + i * V;
                if (i == j) continue;
                for (v = 0; v < V; ++v) pot[v] += q * q * gi[v];
            }
            for (i = 0; i < nloop; ++i) {
                const double *hi = h + i * V;
                double r = base[i];
                size_t c;
                for (c = 0; c < ncone; ++c) if (c != j) r -= sign * hi[at[c]];
                for (v = 0; v < V; ++v) {
                    double d = r - sign * hi[v];
                    d -= floor(d + 0.5);
                    pot[v] += loops * d * d;
                }
            }
            for (i = 0; i < ncone; ++i) if (i != j) pot[at[i]] = 1e300;
            e0 = eb = pot[at[j]];
            for (v = 0; v < V; ++v) if (pot[v] < eb - 1e-9) { eb = pot[v]; best = v; }
            if (best == at[j] || !(eb < e0 - 1e-6)) continue;
            at[j] = (uint32_t)best;
            moved = 1;
            for (v = 0; v < V; ++v) rhs[v] = -1.0 / (double)V;
            rhs[best] += 1.0;
            cones_solve(&s, rhs, g + j * V);
        }
    }
    memset(cones, 0, V * sizeof(int32_t));
    for (j = 0; j < ncone; ++j) cones[at[j]] = (int32_t)sign;
    if (getenv("FQ_DEBUG")) {
        fprintf(stderr, "fq: cones placed in %d sweeps:", sweep);
        for (j = 0; j < ncone; ++j) fprintf(stderr, " %u", at[j]);
        fprintf(stderr, "; loop turns off by");
        for (i = 0; i < nloop; ++i) {
            double r = base[i];
            for (j = 0; j < ncone; ++j) r -= sign * h[i * V + at[j]];
            fprintf(stderr, " %.3f", r - floor(r + 0.5));
        }
        fprintf(stderr, "\n");
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    if (s.ready) geomlib_chol_free(&s.chol);
    free(w); free(k); free(g); free(h); free(base); free(at);
    return rc;
}
