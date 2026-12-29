/*
 * geomlib - Field-aligned quadrangulation: removing the folds of an integer map.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Fold removal on the seam-reduced variables.
 *
 * Every seam copy is an affine image (quarter turn + integer translation) of the
 * unknown of its class, so any update of the unknowns keeps the transitions
 * exactly. The Dirichlet energy with a shifted log barrier on the determinants is
 * minimized by L-BFGS with backtracking; the shift admits starting states that
 * contain flipped triangles. */
typedef struct {
    const geomlib_trimesh *cut;
    size_t V, T, nvar;
    int *vvar;
    int8_t *vm;
    double *vox, *voy;
    double *fx, *fy;
    double *uvx, *uvy;
    double *t00, *t01, *t11;
    double *tarea;
    const int *dof; /* -1 for the parts of the unknowns that stay 0 */
} fq_unfold_ctx;

static void fq_unfold_uv(const fq_unfold_ctx *c, const double *z)
{
    size_t v;
    for (v = 0; v < c->V; ++v) {
        int vi = c->vvar[v];
        if (vi >= 0) {
            double x = z[2 * (size_t)vi];
            double y = z[2 * (size_t)vi + 1];
            fq_rot_vec((int)c->vm[v], &x, &y);
            c->uvx[v] = x + c->vox[v];
            c->uvy[v] = y + c->voy[v];
        } else {
            c->uvx[v] = c->fx[v];
            c->uvy[v] = c->fy[v];
        }
    }
}

static double fq_unfold_eval(const fq_unfold_ctx *c, const double *z, double *g,
                             double mu, double C, double scale,
                             double *mindet_out, size_t *flips_out)
{
    const geomlib_trimesh *m = c->cut;
    size_t t;
    double E = 0.0, mind = 1e300;
    size_t flips = 0;
    fq_unfold_uv(c, z);
    if (g) memset(g, 0, 2 * c->nvar * sizeof(double));
    for (t = 0; t < c->T; ++t) {
        uint32_t i0, i1, i2;
        double ar, d00, d01, d10, d11, rdet;
        double j00, j01, j10, j11, jf2;
        double g00, g01, g10, g11, gd00, gd01, gd10, gd11;
        double t00, t01, t11;
        double gv[3][2];
        if (c->tarea[t] <= 0.0) continue;
        ar = c->tarea[t];
        i0 = m->indices[3 * t];
        i1 = m->indices[3 * t + 1];
        i2 = m->indices[3 * t + 2];
        d00 = c->uvx[i1] - c->uvx[i0];
        d01 = c->uvx[i2] - c->uvx[i0];
        d10 = c->uvy[i1] - c->uvy[i0];
        d11 = c->uvy[i2] - c->uvy[i0];
        rdet = d00 * d11 - d10 * d01;
        if (rdet < mind) mind = rdet;
        if (rdet <= 0.0) ++flips;
        t00 = c->t00[t]; t01 = c->t01[t];
        t11 = c->t11[t];
        /* The inverse triangle frame is upper triangular (fr[2] = 0). */
        j00 = d00 * t00;
        j01 = d00 * t01 + d01 * t11;
        j10 = d10 * t00;
        j11 = d10 * t01 + d11 * t11;
        jf2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;
        E += ar * jf2;
        gv[0][0] = gv[0][1] = gv[1][0] = gv[1][1] = gv[2][0] = gv[2][1] = 0.0;
        if (g) {
            g00 = 2.0 * ar * j00;
            g01 = 2.0 * ar * j01;
            g10 = 2.0 * ar * j10;
            g11 = 2.0 * ar * j11;
            gd00 = g00 * t00 + g01 * t01;
            gd01 = g01 * t11;
            gd10 = g10 * t00 + g11 * t01;
            gd11 = g11 * t11;
            gv[0][0] = -(gd00 + gd01);
            gv[0][1] = -(gd10 + gd11);
            gv[1][0] = gd00;
            gv[1][1] = gd10;
            gv[2][0] = gd01;
            gv[2][1] = gd11;
        }
        if (mu > 0.0) {
            double dd = rdet / scale + C;
            double w;
            if (!(dd > 1e-14) || !isfinite(dd)) {
                if (mindet_out) *mindet_out = mind;
                if (flips_out) *flips_out = flips;
                if (g) memset(g, 0, 2 * c->nvar * sizeof(double));
                return 1e100;
            }
            E -= mu * log(dd);
            if (g) {
                w = -mu / (dd * scale);
                gv[0][0] += w * (-d11 + d10);
                gv[0][1] += w * (d01 - d00);
                gv[1][0] += w * d11;
                gv[1][1] += -w * d01;
                gv[2][0] += w * (-d10);
                gv[2][1] += w * d00;
            }
        }
        if (g && (c->vm[i0] | c->vm[i1] | c->vm[i2]) == 0 &&
            (c->vvar[i0] | c->vvar[i1] | c->vvar[i2]) >= 0) {
            /* Away from the cut, the three coordinates usually need no rotation. */
            double *a = g + 2 * (size_t)c->vvar[i0];
            double *b = g + 2 * (size_t)c->vvar[i1];
            double *d = g + 2 * (size_t)c->vvar[i2];
            a[0] += gv[0][0]; a[1] += gv[0][1];
            b[0] += gv[1][0]; b[1] += gv[1][1];
            d[0] += gv[2][0]; d[1] += gv[2][1];
        } else if (g) {
            uint32_t vs[3];
            int k;
            vs[0] = i0; vs[1] = i1; vs[2] = i2;
            for (k = 0; k < 3; ++k) {
                uint32_t v = vs[k];
                int vi = c->vvar[v];
                double gx, gy;
                if (vi < 0) continue;
                gx = gv[k][0]; gy = gv[k][1];
                fq_rot_vec((4 - (int)c->vm[v]) & 3, &gx, &gy);
                g[2 * (size_t)vi] += gx;
                g[2 * (size_t)vi + 1] += gy;
            }
        }
    }
    if (g) for (t = 0; t < 2 * c->nvar; ++t) if (c->dof[t] < 0) g[t] = 0.0;
    if (mindet_out) *mindet_out = mind;
    if (flips_out) *flips_out = flips;
    return E;
}

/* The energy adds one term of about 1 per triangle. A step that promises less than this
 * share of it is lost in rounding: the line search then halves it dozens of times for
 * nothing, in every iteration up to the limit. */
#define FQ_UNFOLD_ROUNDING 1e-15

/* x += a * y, followed by dot(next, x) when another history pair follows. */
static double fq_update_dot(size_t n, double *x, double a, const double *y, const double *next)
{
    size_t i;
    double dot = 0.0;
    for (i = 0; i < n; ++i) {
        x[i] += a * y[i];
        if (next) dot += next[i] * x[i];
    }
    return dot;
}

static void fq_unfold_lbfgs(const fq_unfold_ctx *c, double *z,
                            double mu, double C, double scale,
                            int maxit, double tol, int verbose,
                            double *E_out, double *mindet_out, size_t *flips_out)
{
    size_t N = 2 * c->nvar, i;
    int hist_m = 15, head = 0, hist = 0, it = 0;
    double *g, *gn, *zn, *qv, *S, *Y, *rho, *al;
    double gamma = 1.0, E, mind = 1e300;
    size_t flips = 0;
    E = fq_unfold_eval(c, z, NULL, mu, C, scale, &mind, &flips);
    if (E_out) *E_out = E;
    if (mindet_out) *mindet_out = mind;
    if (flips_out) *flips_out = flips;
    if (c->nvar == 0 || maxit <= 0) return;
    g = (double *)malloc(N * sizeof(double));
    gn = (double *)malloc(N * sizeof(double));
    zn = (double *)malloc(N * sizeof(double));
    qv = (double *)malloc(N * sizeof(double));
    S = (double *)calloc((size_t)hist_m * N, sizeof(double));
    Y = (double *)calloc((size_t)hist_m * N, sizeof(double));
    rho = (double *)calloc((size_t)hist_m, sizeof(double));
    al = (double *)malloc((size_t)hist_m * sizeof(double));
    if (!g || !gn || !zn || !qv || !S || !Y || !rho || !al) {
        free(g); free(gn); free(zn); free(qv);
        free(S); free(Y); free(rho); free(al);
        return;
    }
    E = fq_unfold_eval(c, z, g, mu, C, scale, &mind, &flips);
    for (it = 0; it < maxit; ++it) {
        double gnorm = 0.0, gd = 0.0, maxp = 0.0, step = 1.0;
        int j, ls, accepted = 0;
        for (i = 0; i < N; ++i) gnorm += g[i] * g[i];
        gnorm = sqrt(gnorm);
        if (verbose && (it % 500 == 0 || it == maxit - 1))
            fprintf(stderr, "fq: unfold it=%d E=%.6g flips=%zu mindet=%.5g gn=%.3g\n",
                    it, E, flips, mind, gnorm);
        if (gnorm < tol) break;
        if (c->T > 512 && flips == 0 && gnorm < 0.1) break;
        /* Each history update also computes the next dot product, in the
         * same coordinate order as a separate pass. The backward sweep ends
         * at the oldest pair, where the forward sweep starts. */
        {
            int idx = (head + hist_m - 1) % hist_m;
            double dot = 0.0;
            for (i = 0; i < N; ++i) {
                qv[i] = g[i];
                if (hist) dot += S[(size_t)idx * N + i] * g[i];
            }
            for (j = hist - 1; j >= 0; --j) {
                int prev = (idx + hist_m - 1) % hist_m;
                al[j] = rho[idx] * dot;
                dot = fq_update_dot(N, qv, -al[j], Y + (size_t)idx * N, j ? S + (size_t)prev * N : NULL);
                if (j) idx = prev;
            }
            for (i = 0; i < N; ++i) {
                gn[i] = gamma * qv[i];
                if (hist) dot += Y[(size_t)idx * N + i] * gn[i];
            }
            for (j = 0; j < hist; ++j) {
                int next = (idx + 1) % hist_m;
                double factor = al[j] - rho[idx] * dot;
                dot = fq_update_dot(N, gn, factor, S + (size_t)idx * N, j + 1 < hist ? Y + (size_t)next * N : NULL);
                idx = next;
            }
        }
        for (i = 0; i < N; ++i) {
            gn[i] = -gn[i];
            gd += g[i] * gn[i];
        }
        if (!(gd < 0.0)) {
            double g2 = 0.0;
            for (i = 0; i < N; ++i) { gn[i] = -g[i]; g2 += g[i] * g[i]; }
            gd = -g2;
            head = 0; hist = 0; gamma = 1.0;
        }
        if (-gd <= FQ_UNFOLD_ROUNDING * ((double)c->T + fabs(E))) break;
        for (i = 0; i < N; ++i) {
            double ax = fabs(gn[i]);
            if (ax > maxp) maxp = ax;
        }
        if (maxp > 1.0) step = 1.0 / maxp;
        {
            double En = 0.0, mn = 0.0;
            size_t fn = 0;
            int have_grad = 0;
            for (ls = 0; ls < 60; ++ls) {
                double Et, mt;
                size_t ft;
                for (i = 0; i < N; ++i) zn[i] = z[i] + step * gn[i];
                if (ls == 0) {
                    /* Most steps accept at ls=0; evaluate the gradient into qv
                     * (not gn, which is the search direction) so the accepted
                     * step does not repeat the full energy pass. */
                    Et = fq_unfold_eval(c, zn, qv, mu, C, scale, &mt, &ft);
                    have_grad = isfinite(Et);
                } else {
                    Et = fq_unfold_eval(c, zn, NULL, mu, C, scale, &mt, &ft);
                    have_grad = 0;
                }
                if (isfinite(Et) && Et <= E + 1e-4 * step * gd) {
                    accepted = 1;
                    En = Et; mn = mt; fn = ft;
                    break;
                }
                step *= 0.5;
            }
            if (!accepted) {
                if (verbose) fprintf(stderr, "fq: unfold line search failed it=%d E=%.6g gn=%.3g\n", it, E, gnorm);
                break;
            }
            /* A step rounded back to the same coordinates leaves the
             * gradient and L-BFGS history unchanged on every repeat. */
            if (memcmp(z, zn, N * sizeof(double)) == 0) break;
            if (have_grad) {
                memcpy(gn, qv, N * sizeof(double));
                mind = mn;
                flips = fn;
            } else {
                En = fq_unfold_eval(c, zn, gn, mu, C, scale, &mind, &flips);
            }
            {
                double sy = 0.0, yy = 0.0;
                for (i = 0; i < N; ++i) {
                    double ds = zn[i] - z[i];
                    double dy = gn[i] - g[i];
                    sy += ds * dy;
                    yy += dy * dy;
                    qv[i] = dy;
                }
                if (sy > 1e-16 * (1.0 + fabs(sy))) {
                    int idx = head;
                    for (i = 0; i < N; ++i) {
                        S[(size_t)idx * N + i] = zn[i] - z[i];
                        Y[(size_t)idx * N + i] = qv[i];
                    }
                    rho[idx] = 1.0 / sy;
                    gamma = yy > 1e-30 ? sy / yy : 1.0;
                    head = (head + 1) % hist_m;
                    if (hist < hist_m) ++hist;
                }
                memcpy(z, zn, N * sizeof(double));
                memcpy(g, gn, N * sizeof(double));
                E = En;
            }
        }
    }
    if (verbose) fprintf(stderr, "fq: unfold done it=%d E=%.6g flips=%zu mindet=%.5g scale=%.3g\n", it, E, flips, mind, scale);
    if (E_out) *E_out = E;
    if (mindet_out) *mindet_out = mind;
    if (flips_out) *flips_out = flips;
    free(g); free(gn); free(zn); free(qv);
    free(S); free(Y); free(rho); free(al);
}

static int fq_double_cmp(const void *pa, const void *pb)
{
    double a = *(const double *)pa, b = *(const double *)pb;
    return a < b ? -1 : a > b;
}

int geomlib_fq_wrapped(const geomlib_trimesh *cut, const double *uv, size_t *count)
{
    size_t V = cut->vertex_count, n = 3 * cut->triangle_count, i;
    uint32_t *opp = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    double *sum = (double *)calloc(V + 1, sizeof(double));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    *count = 0;
    if (!opp || !sum) goto done;
    rc = geomlib_fq_half_edges(cut, opp);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < n; ++i) {
        uint32_t a = cut->indices[i], b = cut->indices[i % 3 == 2 ? i - 2 : i + 1];
        uint32_t c = cut->indices[i % 3 == 0 ? i + 2 : i - 1];
        double px = uv[2 * b] - uv[2 * a], py = uv[2 * b + 1] - uv[2 * a + 1];
        double qx = uv[2 * c] - uv[2 * a], qy = uv[2 * c + 1] - uv[2 * a + 1];
        sum[a] += atan2(px * qy - py * qx, px * qx + py * qy);
        /* The turn around a point on the cut or the boundary is not known here. */
        if (opp[i] == UINT32_MAX) sum[a] = sum[b] = -1e30;
    }
    for (i = 0; i < V; ++i) *count += sum[i] > 7.0;
done:
    free(opp); free(sum);
    return rc;
}

/* Whether two cut vertices share one point, whatever the unknowns are: two fixed ones, such
 * as neighbouring cones on the same grid point, or two with the same unknown. */
static int fq_unfold_same(const int *var, const int *rot, const double *off, size_t a, size_t b)
{
    return var[a] == var[b] && (var[a] < 0 || ((rot[a] ^ rot[b]) & 3) == 0) &&
           fabs(off[2 * a] - off[2 * b]) < 1e-9 && fabs(off[2 * a + 1] - off[2 * b + 1]) < 1e-9;
}

/* Whether some triangle stays flat, wherever its corners move: two of them share one
 * point, or all three are on one straight side. */
static int fq_unfold_pinned(const geomlib_trimesh *cut, const int *var, const int *rot, const int *dof,
                            const double *off, const double *uv)
{
    size_t t;
    int k, e;
    for (t = 0; t < cut->triangle_count; ++t) {
        const uint32_t *f = &cut->indices[3 * t];
        int fixed[2] = {1, 1};
        for (k = 0; k < 3; ++k)
            if (fq_unfold_same(var, rot, off, f[k], f[(k + 1) % 3])) return 1;
        for (k = 0; k < 3; ++k)
            for (e = 0; e < 2 && var[f[k]] >= 0; ++e)
                /* Unknown e moves the vertex along x or y, turned by its quarter turns. */
                if (dof[2 * (size_t)var[f[k]] + (size_t)e] >= 0) fixed[(e + rot[f[k]]) & 1] = 0;
        for (e = 0; e < 2; ++e)
            if (fixed[e] && fabs(uv[2 * f[1] + e] - uv[2 * f[0] + e]) < 1e-9 &&
                fabs(uv[2 * f[2] + e] - uv[2 * f[0] + e]) < 1e-9)
                return 1;
    }
    return 0;
}

/* Unfolding gives up after two rounds without fewer folds in which the worst triangle is
 * flat, or when the progress is too slow to open in a few rounds. */
#define FQ_UNFOLD_FLAT 0.01 /* area against that of the median triangle */
#define FQ_UNFOLD_ROUNDS 12
#define FQ_UNFOLD_MAX_ROUNDS 12 /* maps that open do so within a few rounds */

int geomlib_fq_unfold(const geomlib_trimesh *cut, size_t nvar, const int *var, const int *rot,
                      const int *dof, const double *off, double *uv, size_t *folds)
{
    size_t V = cut->vertex_count, T = cut->triangle_count, v, t, npos = 0, flips = 0, fewest;
    double *buf = (double *)calloc(6 * V + 5 * T, sizeof(double));
    double *z = (double *)calloc(nvar ? 2 * nvar : 1, sizeof(double)), *pos;
    int8_t *vm = (int8_t *)malloc(V ? V : 1);
    int *vvar = (int *)malloc((V ? V : 1) * sizeof(int));
    double E, mind = 0.0, scale = 1.0, margin = 0.05, last = -1.0;
    int st, flat = 0, slow = 0, verbose = getenv("FQ_DEBUG") != NULL;
    fq_unfold_ctx c;
    if (fq_unfold_pinned(cut, var, rot, dof, off, uv)) {
        free(buf); free(z); free(vm); free(vvar);
        *folds = geomlib_fq_count_folds(cut, uv);
        return GEOMLIB_MESH_SUCCESS;
    }
    if (!buf || !z || !vm || !vvar) {
        free(buf); free(z); free(vm); free(vvar);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    memset(&c, 0, sizeof(c));
    c.cut = cut; c.V = V; c.T = T; c.nvar = nvar;
    c.vvar = vvar; c.vm = vm; c.dof = dof;
    c.vox = buf; c.voy = buf + V; c.fx = buf + 2 * V; c.fy = buf + 3 * V;
    c.uvx = buf + 4 * V; c.uvy = buf + 5 * V;
    c.t00 = buf + 6 * V; c.t01 = c.t00 + T; c.t11 = c.t01 + T;
    c.tarea = c.t11 + T;
    pos = c.tarea + T;
    for (v = 0; v < V; ++v) {
        double x = uv[2 * v] - off[2 * v], y = uv[2 * v + 1] - off[2 * v + 1];
        vvar[v] = var[v];
        vm[v] = (int8_t)(rot[v] & 3);
        c.vox[v] = c.fx[v] = off[2 * v];
        c.voy[v] = c.fy[v] = off[2 * v + 1];
        if (var[v] < 0) continue;
        fq_rot_vec((4 - (rot[v] & 3)) & 3, &x, &y);
        z[2 * (size_t)var[v]] = x;
        z[2 * (size_t)var[v] + 1] = y;
    }
    for (t = 0; t < T; ++t) {
        double fr[4], area;
        const uint32_t *f = &cut->indices[3 * t];
        double d = (uv[2 * f[1]] - uv[2 * f[0]]) * (uv[2 * f[2] + 1] - uv[2 * f[0] + 1]) -
                   (uv[2 * f[2]] - uv[2 * f[0]]) * (uv[2 * f[1] + 1] - uv[2 * f[0] + 1]);
        if (d > 0.0) pos[npos++] = d;
        if (!geomlib_fq_triangle_frame(cut, t, fr, &area)) continue;
        c.t00[t] = fr[0]; c.t01[t] = fr[1]; c.t11[t] = fr[3];
        c.tarea[t] = area;
    }
    if (npos) {
        qsort(pos, npos, sizeof(double), fq_double_cmp);
        if (pos[npos / 2] > 1e-12) scale = pos[npos / 2];
    }
    E = fq_unfold_eval(&c, z, NULL, 0.0, 0.0, scale, &mind, &flips);
    fewest = flips;
    for (st = 0; st < FQ_UNFOLD_MAX_ROUNDS && flips > 0 && nvar > 0; ++st) {
        double dn = mind / scale, C = fmax(-dn + margin * fmax(0.01, fabs(dn)), 1e-4);
        double e0 = E, m0 = mind;
        fq_unfold_lbfgs(&c, z, 1.0, C, scale, 600, 1e-9, verbose, &E, &mind, &flips);
        if (margin == 1e-4 && C == last && E == e0 && mind == m0) break;
        /* In maps that open, the worst triangle grows in even steps. In the others it
         * comes ever closer to flat, or stalls, and would use up all rounds. */
        flat = flips >= fewest && fabs(mind) < FQ_UNFOLD_FLAT * scale ? flat + 1 : 0;
        slow = flips >= fewest && !(mind > m0 && -mind <= FQ_UNFOLD_ROUNDS * (mind - m0)) ? slow + 1 : 0;
        if (flips < fewest) fewest = flips;
        if (flat == 2 || slow == 2) break;
        last = C;
        margin = fmax(0.5 * margin, 1e-4);
    }
    fq_unfold_uv(&c, z);
    for (v = 0; v < V; ++v) { uv[2 * v] = c.uvx[v]; uv[2 * v + 1] = c.uvy[v]; }
    *folds = geomlib_fq_count_folds(cut, uv);
    free(buf); free(z); free(vm); free(vvar);
    return GEOMLIB_MESH_SUCCESS;
}
