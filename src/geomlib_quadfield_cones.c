/*
 * geomlib - Field-aligned quadrangulation: cone placement.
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
 * On an open surface the metric has straight boundary lines with corners. The corners
 * are fixed charges, and a cone is pushed away from the boundary by its mirror image,
 * which is part of its own energy. Lines on different loops must be a whole number of
 * quarter turns apart; these conditions are of the same kind as those of the handles.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib/geomlib_sparse.h"
#include "geomlib_sparse_chol.h"
#include "geomlib_mg.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Every cone needs a vector over all vertices, and a larger lattice. */
#define FQ_OPEN_MAX_CONES 200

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
    geomlib_mg *mg;
    size_t n; /* all vertices but the last */
    int ready;
} fq_cone_solver;

static int cones_column_cmp(const void *a, const void *b)
{
    uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b;
    return (x > y) - (x < y);
}

/* Each free vertex contributes one diagonal and two neighbors per
 * incident triangle. Compact sorted rows before allocating values. */
int geomlib_fq_pattern(const geomlib_trimesh *m, size_t n, const int *var, geomlib_spmat *a)
{
    size_t t = m->triangle_count, nz = 0;
    if (!n || n > UINT32_MAX || n > SIZE_MAX / sizeof(double) || t > (SIZE_MAX / sizeof(double) - n) / 6)
        return 0;
    a->nrows = a->ncols = n;
    a->rowptr = calloc(n + 1, sizeof(size_t));
    a->colidx = malloc((n + 6 * t) * sizeof(uint32_t));
    if (!a->rowptr || !a->colidx) return 0;
    for (size_t k = 0; k < 3 * t; ++k) {
        uint32_t i = var ? (uint32_t)var[m->indices[k]] : m->indices[k];
        if (i < n) a->rowptr[i + 1] += 2;
    }
    for (size_t i = 0; i < n; ++i) {
        a->rowptr[i + 1] += a->rowptr[i] + 1;
        a->colidx[a->rowptr[i]] = (uint32_t)i;
    }
    size_t total = a->rowptr[n];
    /* Fill backwards, leaving the diagonal at the start of each row. */
    for (size_t k = 0; k < 3 * t; k += 3) {
        const uint32_t *f = m->indices + k;
        uint32_t ids[3];
        for (size_t j = 0; j < 3; ++j) ids[j] = var ? (uint32_t)var[f[j]] : f[j];
        f = ids;
        for (size_t j = 0; j < 3; ++j) {
            size_t i = f[j];
            if (i >= n) continue;
            a->colidx[--a->rowptr[i + 1]] = f[(j + 1) % 3];
            a->colidx[--a->rowptr[i + 1]] = f[(j + 2) % 3];
        }
    }
    for (size_t i = 0; i < n; ++i) {
        size_t begin = a->rowptr[i + 1] - 1;
        size_t end = i + 1 < n ? a->rowptr[i + 2] - 1 : total;
        qsort(a->colidx + begin, end - begin, sizeof(uint32_t), cones_column_cmp);
        a->rowptr[i] = nz;
        for (size_t p = begin; p < end && a->colidx[p] < n; ++p)
            if (nz == a->rowptr[i] || a->colidx[p] != a->colidx[nz - 1])
                a->colidx[nz++] = a->colidx[p];
    }
    a->nnz = a->rowptr[n] = nz;
    a->values = calloc(nz, sizeof(double));
    return a->values != NULL;
}

size_t geomlib_fq_slot(const geomlib_spmat *a, size_t i, size_t j)
{
    size_t lo = a->rowptr[i], hi = a->rowptr[i + 1];
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (a->colidx[mid] < j) lo = mid + 1;
        else hi = mid;
    }
    return lo;
}

static int cones_factor(const geomlib_trimesh *m, const double *w, fq_cone_solver *s, int iterative)
{
    size_t n = m->vertex_count - 1;
    geomlib_spmat a = {0};
    if (!geomlib_fq_pattern(m, n, NULL, &a)) {
        geomlib_spmat_free(&a);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t t = 0; t < m->triangle_count; ++t)
        for (size_t e = 0; e < 3; ++e) {
            uint32_t p = m->indices[3*t + (e+1)%3], q = m->indices[3*t + (e+2)%3];
            double x = w[3*t + e];
            if (p < n) a.values[geomlib_fq_slot(&a, p, p)] += x;
            if (q < n) a.values[geomlib_fq_slot(&a, q, q)] += x;
            if (p < n && q < n) {
                a.values[geomlib_fq_slot(&a, p, q)] += -x;
                a.values[geomlib_fq_slot(&a, q, p)] += -x;
            }
        }
    if (iterative) s->mg = geomlib_mg_take(&a, NULL);
    if (!s->mg) s->ready = geomlib_chol_factor(&a, &s->chol) == GEOMLIB_SPARSE_SUCCESS;
    geomlib_spmat_free(&a);
    s->n = n;
    return s->ready || s->mg ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
}

/* Solution of L x = b with mean zero; the sum of b must be zero. */
static int cones_solve(fq_cone_solver *s, const double *b, double *x)
{
    size_t i;
    double mean = 0.0;
    if (s->mg) {
        memset(x, 0, s->n * sizeof(double));
        if (geomlib_mg_solve(s->mg, b, x, 1e-10, 192) != GEOMLIB_SPARSE_SUCCESS) {
            if (geomlib_mg_recover(&s->mg, &s->chol, x) != GEOMLIB_SPARSE_SUCCESS)
                return GEOMLIB_MESH_ERROR_INVALID;
            s->ready = 1;
        }
    } else geomlib_chol_solve(&s->chol, b, x);
    x[s->n] = 0.0;
    for (i = 0; i <= s->n; ++i) mean += x[i];
    mean /= (double)(s->n + 1);
    for (i = 0; i <= s->n; ++i) x[i] -= mean;
    return GEOMLIB_MESH_SUCCESS;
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
        geomlib_fq_map_init(&he, 3 * T + 1) != GEOMLIB_MESH_SUCCESS) goto done;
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
        rc = cones_solve(s, f, h + found * V);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        ++found;
    }
    rc = found == nloop ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
done:
    geomlib_fq_map_free(&he);
    free(mark); free(seen); free(queue); free(up); free(opp); free(depth);
    free(start); free(fan); free(f);
    return rc;
}

int geomlib_fq_place_cones(const geomlib_trimesh *m, int32_t *cones, size_t ncone, double **potential)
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
    *potential = NULL;
    if (ncone == 0) return GEOMLIB_MESH_SUCCESS;
    for (v = 0, j = 0; v < V; ++v) {
        total += cones[v];
        if (cones[v] == 0) continue;
        if (cones[v] != 1 && cones[v] != -1) return GEOMLIB_MESH_SUCCESS;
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
    rc = cones_factor(m, w, &s, geomlib_mg_enabled());
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    /* u: potential of the curvature. g: of a unit cone at each current place. */
    {
        double mean = 0.0;
        for (v = 0; v < V; ++v) mean += k[v];
        mean /= (double)V;
        for (v = 0; v < V; ++v) rhs[v] = k[v] - mean;
        rc = cones_solve(&s, rhs, u);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        for (v = 0, j = 0; v < V; ++v) if (cones[v]) at[j++] = (uint32_t)v;
        for (j = 0; j < ncone; ++j) {
            for (v = 0; v < V; ++v) rhs[v] = -1.0 / (double)V;
            rhs[at[j]] += 1.0;
            rc = cones_solve(&s, rhs, g + j * V);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        }
    }
    if (nloop) {
        rc = cones_loops(m, w, u, &s, nloop, base, h);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    for (sweep = 0; sweep < (total ? 40 : 10) && moved; ++sweep) {
        /* First the spread of the cones, then more and more the loops. */
        double loops = nloop ? fmin(100.0, 1.0 * pow(2.0, sweep)) : 0.0;
        moved = loops > 0.0 && loops < 100.0;
        for (j = 0; j < ncone; ++j) {
            /* Opposite charges reverse the interaction energy. Keep each
             * charge attached to its moving vertex throughout the sweep. */
            size_t best = at[j];
            sign = cones[at[j]];
            double e0, eb;
            for (v = 0; v < V; ++v) pot[v] = -sign * q * u[v];
            for (i = 0; i < ncone; ++i) {
                const double *gi = g + i * V;
                if (i == j) continue;
                double interaction = sign * cones[at[i]] * q * q;
                for (v = 0; v < V; ++v) pot[v] += interaction * gi[v];
            }
            for (i = 0; i < nloop; ++i) {
                const double *hi = h + i * V;
                double r = base[i];
                size_t c;
                for (c = 0; c < ncone; ++c) if (c != j) r -= cones[at[c]] * hi[at[c]];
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
            cones[at[j]] = 0;
            cones[best] = (int32_t)sign;
            at[j] = (uint32_t)best;
            moved = 1;
            for (v = 0; v < V; ++v) rhs[v] = -1.0 / (double)V;
            rhs[best] += 1.0;
            rc = cones_solve(&s, rhs, g + j * V);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        }
    }
    /* The closed lattice needs one more solve with this exact matrix.
     * If the optional buffer is unavailable it can still factor afresh. */
    *potential = (double *)malloc(V * sizeof(double));
    if (*potential) {
        for (v = 0; v < V; ++v) rhs[v] = k[v] - q * cones[v];
        rc = cones_solve(&s, rhs, *potential);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    if (getenv("FQ_DEBUG")) {
        fprintf(stderr, "fq: cones placed in %d sweeps:", sweep);
        for (j = 0; j < ncone; ++j) fprintf(stderr, " %u", at[j]);
        fprintf(stderr, "; loop turns off by");
        for (i = 0; i < nloop; ++i) {
            double r = base[i];
            for (j = 0; j < ncone; ++j) r -= cones[at[j]] * h[i * V + at[j]];
            fprintf(stderr, " %.3f", r - floor(r + 0.5));
        }
        fprintf(stderr, "\n");
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    geomlib_mg_free(s.mg);
    if (s.ready) geomlib_chol_free(&s.chol);
    free(w); free(k); free(g); free(h); free(base); free(at);
    return rc;
}

/* Add the crossing of half-edge g to the turn of a path: a fixed part, and the weights
 * f of the potential. */
static void cones_cross(const geomlib_trimesh *m, const double *w, const uint32_t *opp, uint32_t g, double dir,
                        double *turn, double *f)
{
    uint32_t o = opp[g];
    int e1 = (int)(g % 3), e2 = (int)(o % 3);
    double we = w[e1 == 0 ? g + 2 : g - 1] + w[e2 == 0 ? o + 2 : o - 1];
    *turn += dir * (geomlib_fq_edge_angle(m, g / 3, e1, (e1 + 1) % 3) -
                    geomlib_fq_edge_angle(m, o / 3, (e2 + 1) % 3, e2));
    f[m->indices[o]] += dir * we;
    f[m->indices[g]] -= dir * we;
}

/* Turning conditions of an open surface: two per handle, then one per loop but the
 * first, which compares the direction of one of its edges with one of the first loop. */
static int cones_open_loops(const geomlib_trimesh *m, const fq_boundary *bd, const double *w, const double *u,
                            fq_cone_solver *s, size_t nloop, double *base, double *h)
{
    const double quarter = 0.5 * 3.14159265358979323846;
    size_t T = m->triangle_count, V = m->vertex_count, n = 3 * T, P = V + bd->nloop, i, k, v, qh, qt, found = 0;
    uint32_t *opp = (uint32_t *)malloc(n * sizeof(uint32_t)), *up = (uint32_t *)malloc(T * sizeof(uint32_t));
    uint32_t *depth = (uint32_t *)calloc(T, sizeof(uint32_t)), *queue = (uint32_t *)malloc((P + T) * sizeof(uint32_t));
    uint32_t *start = (uint32_t *)calloc(P + 1, sizeof(uint32_t)), *fan = (uint32_t *)malloc(n * sizeof(uint32_t));
    uint32_t *edge = (uint32_t *)malloc((bd->nloop + 1) * sizeof(uint32_t)), *fill = (uint32_t *)calloc(P + 1, sizeof(uint32_t));
    uint8_t *mark = (uint8_t *)calloc(n, 1), *seen = (uint8_t *)calloc(P + T, 1);
    double *f = (double *)malloc(V * sizeof(double));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
#define NODE(x) (bd->loop[x] >= 0 ? V + (size_t)bd->loop[x] : (size_t)(x))
#define TIP(g) m->indices[(g) % 3 == 2 ? (g) - 2 : (g) + 1]
    if (!opp || !up || !depth || !queue || !start || !fan || !edge || !fill || !mark || !seen || !f) goto done;
    rc = geomlib_fq_half_edges(m, opp);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < n; ++i) {
        ++start[NODE(m->indices[i]) + 1];
        if (opp[i] != UINT32_MAX) continue;
        edge[bd->loop[m->indices[i]]] = (uint32_t)i;
        mark[i] = 1;
    }
    for (i = 0; i < P; ++i) start[i + 1] += start[i];
    for (i = 0; i < n; ++i) { v = NODE(m->indices[i]); fan[start[v] + fill[v]++] = (uint32_t)i; }
    /* The trees of geomlib_fq_open_cut. */
    queue[0] = (uint32_t)V;
    seen[V] = 1;
    for (qh = 0, qt = 1; qh < qt; ++qh)
        for (k = start[queue[qh]]; k < start[queue[qh] + 1]; ++k) {
            uint32_t g = fan[k];
            size_t q = NODE(TIP(g));
            if (opp[g] == UINT32_MAX || seen[q]) continue;
            seen[q] = 1;
            mark[g] = mark[opp[g]] = 1;
            queue[qt++] = (uint32_t)q;
        }
    memset(seen, 0, P + T);
    queue[0] = 0;
    seen[0] = 1;
    up[0] = UINT32_MAX;
    for (qh = 0, qt = 1; qh < qt; ++qh)
        for (k = 0; k < 3; ++k) {
            size_t g = 3 * (size_t)queue[qh] + k, t2;
            if (mark[g] || seen[t2 = opp[g] / 3]) continue;
            seen[t2] = 1;
            mark[g] = mark[opp[g]] = 1;
            up[t2] = opp[g];
            depth[t2] = depth[queue[qh]] + 1;
            queue[qt++] = (uint32_t)t2;
        }
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (qt != T) goto done;
    /* Edges in neither tree close the handles; then come the pairs of loops. */
    for (i = 0; i < n + bd->nloop - 1; ++i) {
        uint32_t t1, t2, g;
        double turn = 0.0, way = i < n ? 1.0 : -1.0;
        int pass, e;
        if (i < n && (mark[i] || opp[i] < i)) continue;
        if (found == nloop) goto done;
        memset(f, 0, V * sizeof(double));
        if (i < n) {
            t1 = (uint32_t)(i / 3);
            t2 = opp[i] / 3;
            cones_cross(m, w, opp, (uint32_t)i, 1.0, &turn, f);
        } else {
            t1 = edge[0] / 3;
            t2 = edge[i - n + 1] / 3;
            for (pass = 0; pass < 2; ++pass) {
                double dir = pass ? 1.0 : -1.0;
                g = edge[pass ? i - n + 1 : 0];
                e = (int)(g % 3);
                turn += dir * geomlib_fq_edge_angle(m, g / 3, e, (e + 1) % 3);
                f[TIP(g)] += dir * w[e == 0 ? g + 2 : g - 1];
                f[m->indices[g]] -= dir * w[e == 0 ? g + 2 : g - 1];
            }
        }
        /* Go up from both triangles to where the paths meet. A loop goes on from t2
         * and comes back to t1; the way between two boundaries leads from t1 to t2. */
        while (t1 != t2) {
            if (depth[t2] >= depth[t1]) {
                cones_cross(m, w, opp, up[t2], way, &turn, f);
                t2 = opp[up[t2]] / 3;
            } else {
                cones_cross(m, w, opp, up[t1], -way, &turn, f);
                t1 = opp[up[t1]] / 3;
            }
        }
        base[found] = turn / quarter;
        for (v = 0; v < V; ++v) base[found] += f[v] * u[v] / quarter;
        rc = cones_solve(s, f, h + found * V);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        ++found;
    }
    rc = found == nloop ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
#undef NODE
#undef TIP
done:
    free(opp); free(up); free(depth); free(queue); free(start); free(fan);
    free(edge); free(fill); free(mark); free(seen); free(f);
    return rc;
}

int geomlib_fq_open_cones(const geomlib_trimesh *m, const fq_boundary *bd, int32_t *cones, size_t *ncone)
{
    const double pi = 3.14159265358979323846, q = 0.5 * pi;
    size_t V = m->vertex_count, T = m->triangle_count, i, j, v, n, nloop, placed;
    long long chi, total;
    double *w = NULL, *k = NULL, *u, *rhs, *pot, *self, *room, need, *g = NULL, *h = NULL, *base = NULL, sign;
    uint32_t *at = NULL;
    fq_cone_solver s;
    int rc = GEOMLIB_MESH_ERROR_MEMORY, sweep, moved = 1, e;
    memset(&s, 0, sizeof(s));
    /* E = (3 T + nb) / 2 */
    chi = (long long)V - (long long)(3 * T + bd->nb) / 2 + (long long)T;
    total = 4 * chi - (long long)bd->turns;
    n = (size_t)(total < 0 ? -total : total);
    sign = total < 0 ? -1.0 : 1.0;
    memcpy(cones, bd->corner, V * sizeof(int32_t));
    *ncone = n;
    if (n == 0) return GEOMLIB_MESH_SUCCESS;
    if (n > FQ_OPEN_MAX_CONES || n + bd->nb >= V) return GEOMLIB_MESH_ERROR_INVALID;
    nloop = (size_t)(2 - chi - (long long)bd->nloop) + bd->nloop - 1; /* 2 genus + loops - 1 */
    w = (double *)malloc(3 * T * sizeof(double));
    k = (double *)malloc(6 * V * sizeof(double));
    g = (double *)malloc(n * V * sizeof(double));
    h = (double *)malloc((nloop ? nloop : 1) * V * sizeof(double));
    base = (double *)calloc(nloop ? nloop : 1, sizeof(double));
    at = (uint32_t *)malloc(n * sizeof(uint32_t));
    if (!w || !k || !g || !h || !base || !at) goto done;
    u = k + V; rhs = u + V; pot = rhs + V; self = pot + V; room = self + V;
    geomlib_fq_connection_weights(m, w, k);
    for (i = 0; i < bd->nb; ++i) k[bd->vert[i]] -= pi + q * bd->corner[bd->vert[i]];
    rc = cones_factor(m, w, &s, 0);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {   /* Energy of a unit cone at every vertex. The part that only comes from the size
         * of the triangles around it, log(1 / size) / 2 pi, is taken out. */
        double mean = 0.0, ones = 0.0;
        if (geomlib_chol_inverse_diagonal(&s.chol, self) != GEOMLIB_SPARSE_SUCCESS) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        self[V - 1] = 0.0;
        for (v = 0; v < V; ++v) rhs[v] = 1.0;
        geomlib_chol_solve(&s.chol, rhs, u);
        u[V - 1] = 0.0;
        for (v = 0; v < V; ++v) ones += u[v];
        memset(pot, 0, V * sizeof(double));
        for (i = 0; i < T; ++i) {
            const uint32_t *f = &m->indices[3 * i];
            double a = (double)geomlib_vec3_length(geomlib_vec3_cross(
                geomlib_vec3_sub(m->vertices[f[1]], m->vertices[f[0]]),
                geomlib_vec3_sub(m->vertices[f[2]], m->vertices[f[0]])));
            for (e = 0; e < 3; ++e) pot[f[e]] += a;
        }
        for (v = 0; v < V; ++v)
            self[v] += -2.0 * u[v] / (double)V + ones / ((double)V * (double)V) +
                       0.25 / pi * log(fmax(pot[v], 1e-30));
        for (v = 0; v < V; ++v) mean += k[v];
        mean /= (double)V;
        for (v = 0; v < V; ++v) rhs[v] = k[v] - mean;
        rc = cones_solve(&s, rhs, u);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    if (nloop) {
        rc = cones_open_loops(m, bd, w, u, &s, nloop, base, h);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    /* Cones and boundary lines are at least one quad apart in the grid. Keep that room
     * on the surface too, or less where there is none. */
    for (v = 0; v < V; ++v) room[v] = bd->loop[v] >= 0 ? -1.0 : 1e300;
    for (i = 0; i < bd->nb; ++i) {
        geomlib_vec3 a = m->vertices[bd->vert[i]];
        geomlib_vec3 e1 = geomlib_vec3_sub(m->vertices[bd->vert[geomlib_fq_rim_next(bd, i)]], a);
        float l = geomlib_vec3_dot(e1, e1);
        for (v = 0; v < V; ++v) {
            geomlib_vec3 d = geomlib_vec3_sub(m->vertices[v], a);
            float t = l > 0.0f ? qm_clampf(geomlib_vec3_dot(d, e1) / l, 0.0f, 1.0f) : 0.0f;
            room[v] = fmin(room[v], (double)geomlib_vec3_length(geomlib_vec3_sub(d, geomlib_vec3_mul(e1, t))));
        }
    }
    if (sign < 0.0) {
        /* Five quarter turns fold too easily over fewer than five triangles. */
        size_t open = 0;
        memset(pot, 0, V * sizeof(double));
        for (i = 0; i < 3 * T; ++i) pot[m->indices[i]] += 1.0;
        for (v = 0; v < V; ++v) open += room[v] >= 0.0 && pot[v] > 4.5;
        for (v = 0; v < V && open >= 4 * n; ++v) if (pot[v] < 4.5) room[v] = -1.0;
    }
    for (need = 0.9 * bd->quad;; need = need > 0.2 * bd->quad ? 0.5 * need : 0.0) {
        size_t open = 0;
        for (v = 0; v < V; ++v) open += room[v] >= need;
        if (open >= 4 * n || need == 0.0) break;
    }
    /* Sweep 0 puts in one cone after the other; then they move as on closed surfaces. */
    for (sweep = 0, placed = 0; sweep < 41 && moved; ++sweep) {
        double loops = nloop && sweep ? fmin(100.0, pow(2.0, sweep - 1)) : 0.0;
        moved = sweep == 0 || (loops > 0.0 && loops < 100.0);
        for (j = 0; j < n; ++j) {
            size_t best = V;
            double e0 = 1e300, eb = 1e300;
            if (sweep == 0) placed = j;
            for (v = 0; v < V; ++v) pot[v] = -sign * q * u[v] + 0.5 * q * q * self[v];
            for (i = 0; i < placed; ++i) {
                const double *gi = g + i * V;
                if (i == j) continue;
                for (v = 0; v < V; ++v) pot[v] += q * q * gi[v];
            }
            for (i = 0; i < nloop && loops > 0.0; ++i) {
                const double *hi = h + i * V;
                double r = base[i];
                size_t c;
                for (c = 0; c < n; ++c) if (c != j) r -= sign * hi[at[c]];
                for (v = 0; v < V; ++v) {
                    double d = r - sign * hi[v];
                    d -= floor(d + 0.5);
                    pot[v] += loops * d * d;
                }
            }
            for (v = 0; v < V; ++v) if (room[v] < need) pot[v] = 1e300;
            for (i = 0; i < placed; ++i) {
                if (i == j) continue;
                for (v = 0; v < V; ++v) {
                    geomlib_vec3 d = geomlib_vec3_sub(m->vertices[v], m->vertices[at[i]]);
                    if ((double)geomlib_vec3_length(d) < need) pot[v] = 1e300;
                }
                pot[at[i]] = 1e300;
            }
            if (sweep) { best = at[j]; e0 = eb = pot[best]; }
            for (v = 0; v < V; ++v) if (pot[v] < eb - 1e-9) { eb = pot[v]; best = v; }
            if (best == V) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
            if (sweep && (best == at[j] || !(eb < e0 - 1e-6))) continue;
            at[j] = (uint32_t)best;
            moved = 1;
            for (v = 0; v < V; ++v) rhs[v] = -1.0 / (double)V;
            rhs[best] += 1.0;
            rc = cones_solve(&s, rhs, g + j * V);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        }
        placed = n;
    }
    for (j = 0; j < n; ++j) cones[at[j]] = (int32_t)sign;
    if (getenv("FQ_DEBUG")) {
        fprintf(stderr, "fq: open cones placed in %d sweeps:", sweep);
        for (j = 0; j < n; ++j) fprintf(stderr, " %u", at[j]);
        fprintf(stderr, "; turns off by");
        for (i = 0; i < nloop; ++i) {
            double r = base[i];
            for (j = 0; j < n; ++j) r -= sign * h[i * V + at[j]];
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
