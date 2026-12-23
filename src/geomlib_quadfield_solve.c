/*
 * geomlib - Field-aligned quadrangulation: integer seam translations and the
 * fold-free solve on seam-reduced variables.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib/geomlib_parameterization.h"
#include "geomlib/geomlib_sparse.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* P4: fold-free optimization on the DSU-reduced seam variables.
 *
 * Every seam copy is an affine image (quarter-turn rotation + integer
 * translation) of its equivalence-class representative, so any update of the
 * reduced variables preserves the hard transitions exactly (residual stays at
 * float precision).  Free representatives (including cone reps, which only
 * start on the integer lattice) and interior vertices are optimized with
 * symmetric Dirichlet plus a quadratic hinge below a positive target
 * determinant; L-BFGS with Armijo backtracking unfolds starting states that
 * already contain flipped triangles.  Rotation-holonomy classes stay pinned
 * because their representative is fixed by the cycle equation. */
typedef struct {
    const geomlib_trimesh *cut;
    size_t V, T, nvar;
    int *vvar;
    int8_t *vm;
    double *vox, *voy;
    double *fx, *fy;
    double *uvx, *uvy;
    double *t00, *t01, *t10, *t11;
    double *tarea;
    const uint8_t *pin_mask;
    const double *pin_tx, *pin_ty;
    double pinw;
    const fq_seam_pair *pen_pairs;
    size_t pen_np;
    const double *pen_tx, *pen_ty;
    double penw;
    const uint32_t *orig;
    size_t norig;
    const int32_t *metric_cones;
    double angw;
    double *oang;
    double cone_w;
    const double *ctar_x, *ctar_y;
} fq_p4_ctx;

static void fq_p4_uv(const fq_p4_ctx *c, const double *z)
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

static double fq_p4_eval(const fq_p4_ctx *c, const double *z, double *g,
                         double mu, double C, double scale, double wdir,
                         double *mindet_out, size_t *flips_out)
{
    const geomlib_trimesh *m = c->cut;
    size_t t;
    double E = 0.0, mind = 1e300;
    size_t flips = 0;
    fq_p4_uv(c, z);
    if (g) memset(g, 0, 2 * c->nvar * sizeof(double));
    if (c->angw > 0.0 && c->oang && c->orig && c->norig > 0)
        memset(c->oang, 0, c->norig * sizeof(double));
    for (t = 0; t < c->T; ++t) {
        uint32_t i0, i1, i2;
        double ar, d00, d01, d10, d11, rdet;
        double j00, j01, j10, j11, jf2;
        double g00, g01, g10, g11, gd00, gd01, gd10, gd11;
        double t00, t01, t10, t11;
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
        if (c->angw > 0.0 && c->oang && c->orig && c->norig > 0) {
            uint32_t vv[3];
            int kk;
            vv[0] = i0; vv[1] = i1; vv[2] = i2;
            for (kk = 0; kk < 3; ++kk) {
                uint32_t va = vv[(kk + 1) % 3], vb = vv[(kk + 2) % 3];
                double ax = c->uvx[va] - c->uvx[vv[kk]];
                double ay = c->uvy[va] - c->uvy[vv[kk]];
                double bx = c->uvx[vb] - c->uvx[vv[kk]];
                double by = c->uvy[vb] - c->uvy[vv[kk]];
                double ss = ax * by - ay * bx;
                double cc = ax * bx + ay * by;
                uint32_t oo = c->orig[vv[kk]];
                if ((size_t)oo < c->norig)
                    c->oang[oo] += atan2(ss, cc);
            }
        }
        t00 = c->t00[t]; t01 = c->t01[t];
        t10 = c->t10[t]; t11 = c->t11[t];
        j00 = d00 * t00 + d01 * t10;
        j01 = d00 * t01 + d01 * t11;
        j10 = d10 * t00 + d11 * t10;
        j11 = d10 * t01 + d11 * t11;
        jf2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;
        E += wdir * ar * jf2;
        gv[0][0] = gv[0][1] = gv[1][0] = gv[1][1] = gv[2][0] = gv[2][1] = 0.0;
        if (g) {
            g00 = 2.0 * wdir * ar * j00;
            g01 = 2.0 * wdir * ar * j01;
            g10 = 2.0 * wdir * ar * j10;
            g11 = 2.0 * wdir * ar * j11;
            gd00 = g00 * t00 + g01 * t01;
            gd01 = g00 * t10 + g01 * t11;
            gd10 = g10 * t00 + g11 * t01;
            gd11 = g10 * t10 + g11 * t11;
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
        if (g) {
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
    if (c->angw > 0.0 && c->oang && c->orig && c->norig > 0) {
        size_t ov;
        const double halfpi = 0.5 * 3.14159265358979323846;
        for (ov = 0; ov < c->norig; ++ov) {
            double units = c->oang[ov] / halfpi;
            double target = 4.0 - (c->metric_cones ? (double)c->metric_cones[ov] : 0.0);
            double du = units - target;
            E += 0.5 * c->angw * du * du;
        }
        if (g) {
            for (t = 0; t < c->T; ++t) {
                uint32_t vv[3];
                double px[3], py[3];
                int kk;
                if (c->tarea[t] <= 0.0) continue;
                vv[0] = c->cut->indices[3 * t];
                vv[1] = c->cut->indices[3 * t + 1];
                vv[2] = c->cut->indices[3 * t + 2];
                for (kk = 0; kk < 3; ++kk) {
                    px[kk] = c->uvx[vv[kk]];
                    py[kk] = c->uvy[vv[kk]];
                }
                for (kk = 0; kk < 3; ++kk) {
                    int ka = (kk + 1) % 3, kb = (kk + 2) % 3;
                    double ax = px[ka] - px[kk], ay = py[ka] - py[kk];
                    double bx = px[kb] - px[kk], by = py[kb] - py[kk];
                    double ss = ax * by - ay * bx;
                    double cc = ax * bx + ay * by;
                    double r2 = ss * ss + cc * cc;
                    double dax, day, dbx, dby, coef;
                    uint32_t oo;
                    if (r2 < 1e-30) continue;
                    oo = c->orig[vv[kk]];
                    if ((size_t)oo >= c->norig) continue;
                    {
                        double units = c->oang[oo] / halfpi;
                        double target = 4.0 - (c->metric_cones ? (double)c->metric_cones[oo] : 0.0);
                        coef = c->angw * (units - target) / halfpi;
                    }
                    dax = (cc * by - ss * bx) / r2;
                    day = (-cc * bx - ss * by) / r2;
                    dbx = (-cc * ay - ss * ax) / r2;
                    dby = (cc * ax - ss * ay) / r2;
                    {
                        const int vidx[3] = {kk, ka, kb};
                        double gx[3], gy[3];
                        int q;
                        gx[0] = -(dax + dbx); gy[0] = -(day + dby);
                        gx[1] = dax; gy[1] = day;
                        gx[2] = dbx; gy[2] = dby;
                        for (q = 0; q < 3; ++q) {
                            uint32_t v = vv[vidx[q]];
                            int vi = c->vvar[v];
                            double tx = coef * gx[q], ty = coef * gy[q];
                            if (vi < 0) continue;
                            fq_rot_vec((4 - (int)c->vm[v]) & 3, &tx, &ty);
                            g[2 * (size_t)vi] += tx;
                            g[2 * (size_t)vi + 1] += ty;
                        }
                    }
                }
            }
        }
    }
    if (c->cone_w > 0.0 && c->ctar_x && c->ctar_y && c->orig &&
        c->metric_cones && c->norig > 0) {
        size_t cv;
        for (cv = 0; cv < c->V; ++cv) {
            uint32_t ov = c->orig[cv];
            double dx, dy;
            int vi;
            if ((size_t)ov >= c->norig || c->metric_cones[ov] == 0) continue;
            dx = c->uvx[cv] - c->ctar_x[cv];
            dy = c->uvy[cv] - c->ctar_y[cv];
            E += 0.5 * c->cone_w * (dx * dx + dy * dy);
            if (g) {
                double gx = c->cone_w * dx;
                double gy = c->cone_w * dy;
                vi = c->vvar[cv];
                if (vi < 0) continue;
                fq_rot_vec((4 - (int)c->vm[cv]) & 3, &gx, &gy);
                g[2 * (size_t)vi] += gx;
                g[2 * (size_t)vi + 1] += gy;
            }
        }
    }
    if (c->pinw > 0.0 && c->pin_mask) {
        size_t pv;
        for (pv = 0; pv < c->V; ++pv) {
            double dx, dy;
            int vi;
            if (!c->pin_mask[pv]) continue;
            dx = c->uvx[pv] - c->pin_tx[pv];
            dy = c->uvy[pv] - c->pin_ty[pv];
            E += c->pinw * (dx * dx + dy * dy);
            if (g) {
                vi = c->vvar[pv];
                if (vi >= 0) {
                    double gx = 2.0 * c->pinw * dx;
                    double gy = 2.0 * c->pinw * dy;
                    fq_rot_vec((4 - (int)c->vm[pv]) & 3, &gx, &gy);
                    g[2 * (size_t)vi] += gx;
                    g[2 * (size_t)vi + 1] += gy;
                }
            }
        }
    }
    if (c->penw > 0.0 && c->pen_pairs) {
        size_t pi;
        double w = 2.0 * c->penw;
        for (pi = 0; pi < c->pen_np; ++pi) {
            const fq_seam_pair *pp = &c->pen_pairs[pi];
            int k = ((pp->k % 4) + 4) % 4;
            double a0x = c->uvx[pp->a0], a0y = c->uvy[pp->a0];
            double b0x = c->uvx[pp->b0], b0y = c->uvy[pp->b0];
            double rax = c->uvx[pp->a1], ray = c->uvy[pp->a1];
            double rbx = c->uvx[pp->b1], rby = c->uvy[pp->b1];
            double dx, dy;
            fq_rot_vec(k, &a0x, &a0y);
            fq_rot_vec(k, &b0x, &b0y);
            dx = rax - (a0x + c->pen_tx[pi]);
            dy = ray - (a0y + c->pen_ty[pi]);
            E += c->penw * (dx * dx + dy * dy);
            if (g) {
                int v1 = c->vvar[pp->a1], v0 = c->vvar[pp->a0];
                if (v1 >= 0) {
                    double gx = w * dx, gy = w * dy;
                    fq_rot_vec((4 - (int)c->vm[pp->a1]) & 3, &gx, &gy);
                    g[2 * (size_t)v1] += gx;
                    g[2 * (size_t)v1 + 1] += gy;
                }
                if (v0 >= 0) {
                    double gx = dx, gy = dy;
                    fq_rot_vec((4 - k) & 3, &gx, &gy);
                    gx *= -w; gy *= -w;
                    fq_rot_vec((4 - (int)c->vm[pp->a0]) & 3, &gx, &gy);
                    g[2 * (size_t)v0] += gx;
                    g[2 * (size_t)v0 + 1] += gy;
                }
            }
            dx = rbx - (b0x + c->pen_tx[pi]);
            dy = rby - (b0y + c->pen_ty[pi]);
            E += c->penw * (dx * dx + dy * dy);
            if (g) {
                int v1 = c->vvar[pp->b1], v0 = c->vvar[pp->b0];
                if (v1 >= 0) {
                    double gx = w * dx, gy = w * dy;
                    fq_rot_vec((4 - (int)c->vm[pp->b1]) & 3, &gx, &gy);
                    g[2 * (size_t)v1] += gx;
                    g[2 * (size_t)v1 + 1] += gy;
                }
                if (v0 >= 0) {
                    double gx = dx, gy = dy;
                    fq_rot_vec((4 - k) & 3, &gx, &gy);
                    gx *= -w; gy *= -w;
                    fq_rot_vec((4 - (int)c->vm[pp->b0]) & 3, &gx, &gy);
                    g[2 * (size_t)v0] += gx;
                    g[2 * (size_t)v0 + 1] += gy;
                }
            }
        }
    }
    if (mindet_out) *mindet_out = mind;
    if (flips_out) *flips_out = flips;
    return E;
}

static void fq_p4_lbfgs(const fq_p4_ctx *c, double *z,
                        double mu, double C, double scale, double wdir,
                        int maxit, double tol, int verbose,
                        double *E_out, double *mindet_out, size_t *flips_out)
{
    size_t N = 2 * c->nvar, i;
    int hist_m = 15, head = 0, hist = 0, it = 0;
    double *g, *gn, *zn, *qv, *S, *Y, *rho, *al;
    double E, mind = 1e300;
    size_t flips = 0;
    E = fq_p4_eval(c, z, NULL, mu, C, scale, wdir, &mind, &flips);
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
    E = fq_p4_eval(c, z, g, mu, C, scale, wdir, &mind, &flips);
    for (it = 0; it < maxit; ++it) {
        double gnorm = 0.0, gd = 0.0, maxp = 0.0, step = 1.0;
        int j, ls, accepted = 0;
        for (i = 0; i < N; ++i) gnorm += g[i] * g[i];
        gnorm = sqrt(gnorm);
        if (verbose && (it % 500 == 0 || it == maxit - 1))
            fprintf(stderr, "fq: P4 it=%d E=%.6g flips=%zu mindet=%.5g gn=%.3g\n",
                    it, E, flips, mind, gnorm);
        if (gnorm < tol) break;
        if (c->T > 512 && flips == 0 && gnorm < 0.1 && !(c->penw > 0.0)) break;
        memcpy(qv, g, N * sizeof(double));
        for (j = hist - 1; j >= 0; --j) {
            int idx = (head - hist + j + hist_m) % hist_m;
            double dot = 0.0;
            for (i = 0; i < N; ++i) dot += S[(size_t)idx * N + i] * qv[i];
            al[j] = rho[idx] * dot;
            for (i = 0; i < N; ++i) qv[i] -= al[j] * Y[(size_t)idx * N + i];
        }
        {
            double gamma = 1.0;
            if (hist > 0) {
                int last = (head - 1 + hist_m) % hist_m;
                double sy = 0.0, yy = 0.0;
                for (i = 0; i < N; ++i) {
                    sy += S[(size_t)last * N + i] * Y[(size_t)last * N + i];
                    yy += Y[(size_t)last * N + i] * Y[(size_t)last * N + i];
                }
                if (sy > 0.0 && yy > 1e-30) gamma = sy / yy;
            }
            for (i = 0; i < N; ++i) gn[i] = gamma * qv[i];
        }
        for (j = 0; j < hist; ++j) {
            int idx = (head - hist + j + hist_m) % hist_m;
            double dot = 0.0, bcoef;
            for (i = 0; i < N; ++i) dot += Y[(size_t)idx * N + i] * gn[i];
            bcoef = rho[idx] * dot;
            for (i = 0; i < N; ++i)
                gn[i] += S[(size_t)idx * N + i] * (al[j] - bcoef);
        }
        for (i = 0; i < N; ++i) gn[i] = -gn[i];
        for (i = 0; i < N; ++i) gd += g[i] * gn[i];
        if (!(gd < 0.0)) {
            double g2 = 0.0;
            for (i = 0; i < N; ++i) { gn[i] = -g[i]; g2 += g[i] * g[i]; }
            gd = -g2;
            head = 0; hist = 0;
        }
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
                    Et = fq_p4_eval(c, zn, qv, mu, C, scale, wdir, &mt, &ft);
                    have_grad = isfinite(Et);
                } else {
                    Et = fq_p4_eval(c, zn, NULL, mu, C, scale, wdir, &mt, &ft);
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
                if (verbose) fprintf(stderr, "fq: P4 line search failed it=%d E=%.6g gn=%.3g\n", it, E, gnorm);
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
                En = fq_p4_eval(c, zn, gn, mu, C, scale, wdir, &mind, &flips);
            }
            {
                double sy = 0.0;
                for (i = 0; i < N; ++i) {
                    double ds = zn[i] - z[i];
                    double dy = gn[i] - g[i];
                    sy += ds * dy;
                    qv[i] = dy;
                }
                if (sy > 1e-16 * (1.0 + fabs(sy))) {
                    int idx = head;
                    for (i = 0; i < N; ++i) {
                        S[(size_t)idx * N + i] = zn[i] - z[i];
                        Y[(size_t)idx * N + i] = qv[i];
                    }
                    rho[idx] = 1.0 / sy;
                    head = (head + 1) % hist_m;
                    if (hist < hist_m) ++hist;
                }
                memcpy(z, zn, N * sizeof(double));
                memcpy(g, gn, N * sizeof(double));
                E = En;
            }
        }
    }
    if (verbose) fprintf(stderr, "fq: P4 done it=%d E=%.6g flips=%zu mindet=%.5g\n", it, E, flips, mind);
    if (E_out) *E_out = E;
    if (mindet_out) *mindet_out = mind;
    if (flips_out) *flips_out = flips;
    free(g); free(gn); free(zn); free(qv);
    free(S); free(Y); free(rho); free(al);
}

typedef struct {
    int valid;
    int forced;
    int nflips;
    double sumdet;
    double rawmin;
} fq_p4_cand_stats;

/* Choose integer seam translations t in the cycle-constraint nullspace. A
 * candidate is ranked by forced triangles first (all-pinned folds or
 * coincident pins), then direct injectivity, then total signed area: for a
 * fixed transition the summed signed area is invariant under the continuous
 * Phase-4 variables, so a positive large sumdet is a necessary area budget
 * for an injective map. */
#define FQ_P4_MAX_CAND 64

/* Seam translations of a closed torus.
 *
 * With all seam rotations zero, u and v are functions with two integer periods
 * each, and these four numbers alone fix the number and the shape of the grid
 * cells. Rounding them from a map that ignores the seams can shrink the grid to a
 * few cells. Fitting them to the field does not work either: both fields turn
 * once around the hole, in opposite directions on the two halves of the torus, so
 * its best fit has almost no periods.
 *
 * The surface itself fixes them up to a rotation. With harmonic 1-forms h_j of
 * integer periods and M_ij = <h_i, h_j>, u and v with periods n_u and n_v have the
 * Dirichlet energy n_u^T M n_u + n_v^T M n_v, which is at least twice the area of
 * the grid, with equality for a conformal map. The candidates are ranked by this
 * excess, by the deviation from the area that the quad size asks for, and by the
 * angle to the field, averaged with its 90 degree symmetry so it needs no periods.
 *
 * On success the best translations are in ptx and pty, all candidates, best first,
 * in alt_tx and alt_ty, and `lscm` becomes the harmonic map with the best periods.
 * n_alt stays 0 when this does not apply; the caller then uses the general search. */
#define FQ_TORUS_MAX_CAND 16

typedef struct {
    double cost;
    int n[4]; /* periods of u, then of v */
} fq_torus_cand;

int geomlib_fq_p4_penalty_continue(const geomlib_trimesh *cut,
                                  const geomlib_uv_coords *lscm,
                                  const fq_seam_pair *pairs, size_t np,
                                  const double *ttx, const double *tty,
                                  const int32_t *metric_cones,
                                  const uint32_t *orig, size_t norig,
                                  double **out_wx, double **out_wy)
{
    size_t V = cut->vertex_count, T = cut->triangle_count, v, t, pi;
    int *vvar = NULL;
    int8_t *vm = NULL;
    double *vox = NULL, *voy = NULL, *fx = NULL, *fy = NULL;
    double *uvx = NULL, *uvy = NULL;
    double *t00 = NULL, *t01 = NULL, *t10 = NULL, *t11 = NULL, *tarea = NULL;
    double *z = NULL, *wx = NULL, *wy = NULL, *ang = NULL, *oang = NULL;
    double *oa = NULL, *ctar_x = NULL, *ctar_y = NULL;
    fq_p4_ctx ctx;
    double E = 0.0, mind = 0.0, scale = 1.0, lam = 0.0, maxres = 0.0;
    double angw = getenv("FQ_CONT_ANGW") ? strtod(getenv("FQ_CONT_ANGW"), NULL) : 1000.0;
    double conew = getenv("FQ_CONT_CONEW") ? strtod(getenv("FQ_CONT_CONEW"), NULL) : 1000.0;
    int maxit = getenv("FQ_CONT_MAXIT") ? atoi(getenv("FQ_CONT_MAXIT")) : 450;
    double lamstep = getenv("FQ_CONT_LAMSTEP") ? strtod(getenv("FQ_CONT_LAMSTEP"), NULL) : 10.0;
    size_t flips = 0;
    int stage, verbose = getenv("FQ_DEBUG") != NULL;
    int conv = 0, wmcount = 0;

    memset(&ctx, 0, sizeof(ctx));
    *out_wx = NULL;
    *out_wy = NULL;
    vvar = (int *)malloc((V ? V : 1) * sizeof(int));
    vm = (int8_t *)calloc(V ? V : 1, 1);
    vox = (double *)calloc(V ? V : 1, sizeof(double));
    voy = (double *)calloc(V ? V : 1, sizeof(double));
    fx = (double *)calloc(V ? V : 1, sizeof(double));
    fy = (double *)calloc(V ? V : 1, sizeof(double));
    uvx = (double *)malloc((V ? V : 1) * sizeof(double));
    uvy = (double *)malloc((V ? V : 1) * sizeof(double));
    t00 = (double *)calloc(T ? T : 1, sizeof(double));
    t01 = (double *)calloc(T ? T : 1, sizeof(double));
    t10 = (double *)calloc(T ? T : 1, sizeof(double));
    t11 = (double *)calloc(T ? T : 1, sizeof(double));
    tarea = (double *)calloc(T ? T : 1, sizeof(double));
    z = (double *)calloc(V ? 2 * V : 1, sizeof(double));
    oa = (double *)calloc(norig ? norig : 1, sizeof(double));
    ctar_x = (double *)calloc(V ? V : 1, sizeof(double));
    ctar_y = (double *)calloc(V ? V : 1, sizeof(double));
    if (!vvar || !vm || !vox || !voy || !fx || !fy || !uvx || !uvy ||
        !t00 || !t01 || !t10 || !t11 || !tarea || !z || !oa ||
        !ctar_x || !ctar_y)
        goto cleanup;
    for (v = 0; v < V; ++v) {
        vvar[v] = (int)v;
        z[2 * v] = (double)lscm->uvs[v].x;
        z[2 * v + 1] = (double)lscm->uvs[v].y;
    }
    for (t = 0; t < T; ++t) {
        uint32_t i0 = cut->indices[3 * t];
        uint32_t i1 = cut->indices[3 * t + 1];
        uint32_t i2 = cut->indices[3 * t + 2];
        geomlib_vec3 p0 = cut->vertices[i0];
        geomlib_vec3 p1 = cut->vertices[i1];
        geomlib_vec3 p2 = cut->vertices[i2];
        geomlib_vec3 e1 = geomlib_vec3_sub(p1, p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(p2, p0);
        geomlib_vec3 nn = geomlib_vec3_cross(e1, e2);
        double nl = geomlib_vec3_length(nn);
        double l1 = geomlib_vec3_length(e1);
        double q2x, q2y, detp;
        if (nl < 1e-20 || l1 < 1e-20) continue;
        nn = geomlib_vec3_mul(nn, 1.0 / nl);
        e1 = geomlib_vec3_mul(e1, 1.0 / l1);
        {
            geomlib_vec3 e2n = geomlib_vec3_cross(nn, e1);
            q2x = geomlib_vec3_dot(e2, e1);
            q2y = geomlib_vec3_dot(e2, e2n);
        }
        detp = l1 * q2y;
        if (fabs(detp) < 1e-20) continue;
        t00[t] = q2y / detp;
        t01[t] = -q2x / detp;
        t10[t] = 0.0;
        t11[t] = l1 / detp;
        tarea[t] = 0.5 * fabs(detp);
    }
    ctx.cut = cut;
    ctx.V = V;
    ctx.T = T;
    ctx.nvar = V;
    ctx.vvar = vvar;
    ctx.vm = vm;
    ctx.vox = vox;
    ctx.voy = voy;
    ctx.fx = fx;
    ctx.fy = fy;
    ctx.uvx = uvx;
    ctx.uvy = uvy;
    ctx.t00 = t00;
    ctx.t01 = t01;
    ctx.t10 = t10;
    ctx.t11 = t11;
    ctx.tarea = tarea;
    ctx.pen_pairs = pairs;
    ctx.pen_np = np;
    ctx.pen_tx = ttx;
    ctx.pen_ty = tty;
    ctx.penw = 0.0;
    ctx.orig = orig;
    ctx.norig = norig;
    ctx.metric_cones = metric_cones;
    ctx.angw = angw;
    ctx.oang = oa;
    ctx.cone_w = 0.0;
    ctx.ctar_x = ctar_x;
    ctx.ctar_y = ctar_y;

    E = fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, 1.0, 1.0, &mind, &flips);
    {
        double *pos = (double *)malloc((T ? T : 1) * sizeof(double));
        size_t nc = 0;
        if (pos) {
            for (t = 0; t < T; ++t) {
                uint32_t a = cut->indices[3 * t], b = cut->indices[3 * t + 1], c = cut->indices[3 * t + 2];
                double dd;
                if (tarea[t] <= 0.0) continue;
                dd = (uvx[b] - uvx[a]) * (uvy[c] - uvy[a]) -
                     (uvx[c] - uvx[a]) * (uvy[b] - uvy[a]);
                if (dd > 0.0) pos[nc++] = dd;
            }
            if (nc > 0) {
                size_t mid = nc / 2, ii, jj;
                for (ii = 1; ii < nc; ++ii) {
                    double key = pos[ii];
                    jj = ii;
                    while (jj > 0 && pos[jj - 1] > key) {
                        pos[jj] = pos[jj - 1];
                        --jj;
                    }
                    pos[jj] = key;
                }
                scale = (nc & 1) ? pos[mid] : 0.5 * (pos[mid - 1] + pos[mid]);
                if (!(scale > 1e-12)) scale = 1.0;
            }
            free(pos);
        }
    }
    if (verbose)
        fprintf(stderr, "fq: CONT pen init flips=%zu mind=%.4g scale=%.4g\n",
                flips, mind, scale);
    for (stage = 0; stage < 24 && flips == 0; ++stage) {
        lam = stage == 0 ? 0.0 : (stage == 1 ? 1e-3 : lam * lamstep);
        ctx.penw = lam;
        fq_p4_lbfgs(&ctx, z, 1.0, 0.0, scale, 1.0, maxit, 1e-9,
                    getenv("FQ_CONT_VERBOSE") != NULL, &E, &mind, &flips);
        E = fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, scale, 1.0, &mind, &flips);
        maxres = 0.0;
        for (pi = 0; pi < np; ++pi) {
            const fq_seam_pair *pp = &pairs[pi];
            int k = ((pp->k % 4) + 4) % 4;
            double a0x = uvx[pp->a0], a0y = uvy[pp->a0];
            double b0x = uvx[pp->b0], b0y = uvy[pp->b0];
            double dx, dy, rr;
            fq_rot_vec(k, &a0x, &a0y);
            fq_rot_vec(k, &b0x, &b0y);
            dx = uvx[pp->a1] - (a0x + ttx[pi]);
            dy = uvy[pp->a1] - (a0y + tty[pi]);
            rr = hypot(dx, dy);
            if (rr > maxres) maxres = rr;
            dx = uvx[pp->b1] - (b0x + ttx[pi]);
            dy = uvy[pp->b1] - (b0y + tty[pi]);
            rr = hypot(dx, dy);
            if (rr > maxres) maxres = rr;
        }
        if (verbose)
            fprintf(stderr, "fq: CONT pen stage=%d lam=%.3g flips=%zu mind=%.4g E=%.5g maxres=%.4g\n",
                stage, lam, flips, mind, E, maxres);
        if (maxres < 2e-7) {
            conv = 1;
            break;
        }
        if (!isfinite(E)) break;
    }
    if (conv && conew > 0.0 && orig && metric_cones && flips == 0) {
        double lam2 = 0.0, maxcdev = 0.0;
        int stage2, conv2 = 0;
        for (v = 0; v < V; ++v) {
            uint32_t ov = orig[v];
            if ((size_t)ov >= norig || metric_cones[ov] == 0) continue;
            ctar_x[v] = 0.5 * floor(2.0 * uvx[v] + 0.5);
            ctar_y[v] = 0.5 * floor(2.0 * uvy[v] + 0.5);
        }
        for (stage2 = 0; stage2 < 20 && flips == 0; ++stage2) {
            lam2 = stage2 == 0 ? 1.0 : lam2 * lamstep;
            ctx.penw = lam2;
            ctx.cone_w = conew * lam2;
            fq_p4_lbfgs(&ctx, z, 1.0, 0.0, scale, 1.0, maxit, 1e-9,
                        getenv("FQ_CONT_VERBOSE") != NULL, &E, &mind, &flips);
            E = fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, scale, 1.0, &mind, &flips);
            maxres = 0.0;
            for (pi = 0; pi < np; ++pi) {
                const fq_seam_pair *pp = &pairs[pi];
                int k = ((pp->k % 4) + 4) % 4;
                double a0x = uvx[pp->a0], a0y = uvy[pp->a0];
                double b0x = uvx[pp->b0], b0y = uvy[pp->b0];
                double dx, dy, rr;
                fq_rot_vec(k, &a0x, &a0y);
                fq_rot_vec(k, &b0x, &b0y);
                dx = uvx[pp->a1] - (a0x + ttx[pi]);
                dy = uvy[pp->a1] - (a0y + tty[pi]);
                rr = hypot(dx, dy);
                if (rr > maxres) maxres = rr;
                dx = uvx[pp->b1] - (b0x + ttx[pi]);
                dy = uvy[pp->b1] - (b0y + tty[pi]);
                rr = hypot(dx, dy);
                if (rr > maxres) maxres = rr;
            }
            maxcdev = 0.0;
            for (v = 0; v < V; ++v) {
                uint32_t ov = orig[v];
                double dc;
                if ((size_t)ov >= norig || metric_cones[ov] == 0) continue;
                dc = hypot(uvx[v] - ctar_x[v], uvy[v] - ctar_y[v]);
                if (dc > maxcdev) maxcdev = dc;
            }
            if (verbose)
            fprintf(stderr, "fq: CONT pen2 stage=%d lam=%.3g flips=%zu mind=%.4g E=%.5g maxres=%.4g maxcdev=%.4g\n",
                    stage2, lam2, flips, mind, E, maxres, maxcdev);
            if (maxres < 2e-7 && maxcdev < 1e-6) {
                conv2 = 1;
                break;
            }
            if (!isfinite(E)) break;
        }
        if (verbose)
            fprintf(stderr, "fq: CONT pen2 converged=%d\n", conv2);
    }
    wx = (double *)malloc((V ? V : 1) * sizeof(double));
    wy = (double *)malloc((V ? V : 1) * sizeof(double));
    ang = (double *)calloc(V ? V : 1, sizeof(double));
    oang = (double *)calloc(norig ? norig : 1, sizeof(double));
    if (wx && wy && ang && oang) {
        for (v = 0; v < V; ++v) {
            wx[v] = uvx[v];
            wy[v] = uvy[v];
        }
        for (t = 0; t < T; ++t) {
            uint32_t iv[3];
            double p[3][2];
            int m;
            for (m = 0; m < 3; ++m) iv[m] = cut->indices[3 * t + (size_t)m];
            for (m = 0; m < 3; ++m) { p[m][0] = wx[iv[m]]; p[m][1] = wy[iv[m]]; }
            for (m = 0; m < 3; ++m) {
                double ax = p[(m + 1) % 3][0] - p[m][0];
                double ay = p[(m + 1) % 3][1] - p[m][1];
                double bx = p[(m + 2) % 3][0] - p[m][0];
                double by = p[(m + 2) % 3][1] - p[m][1];
                double a = atan2(fabs(ax * by - ay * bx), ax * bx + ay * by);
                if (!isfinite(a)) a = 0.0;
                ang[iv[m]] += a;
            }
        }
        for (v = 0; v < V; ++v)
            if (orig && (size_t)orig[v] < norig) oang[orig[v]] += ang[v];
        for (v = 0; v < norig; ++v) {
            double units = oang[v] / (0.5 * 3.14159265358979323846);
            double expected = metric_cones ? 4.0 - metric_cones[v] : 5.0;
            if (units > expected + 0.5 ||
                (metric_cones && units < expected - 0.5)) {
                ++wmcount;
                if (verbose)
                    fprintf(stderr, "fq: CONT pen mismatch vertex=%zu units=%.4g target=%.4g\n",
                            v, units, expected);
            }
        }
        if (verbose) {
            double maxdev = 0.0, sumdev = 0.0;
            size_t ndev = 0, dv;
            for (dv = 0; dv < norig; ++dv) {
                double units = oang[dv] / (0.5 * 3.14159265358979323846);
                double expected = metric_cones ? 4.0 - metric_cones[dv] : 5.0;
                double dd = fabs(units - expected);
                if (dd > maxdev) maxdev = dd;
                sumdev += dd;
                ++ndev;
            }
            if (verbose) {
                fprintf(stderr, "fq: CONT pen angle_dev max=%.4g mean=%.4g\n",
                        maxdev, ndev ? sumdev / (double)ndev : 0.0);
                fprintf(stderr, "fq: CONT pen converged=%d winding_mismatches=%d\n",
                        conv, wmcount);
            }
        }
        if (conv && wmcount == 0 && orig && metric_cones) {
            size_t cv;
            for (cv = 0; cv < V; ++cv) {
                uint32_t ov = orig[cv];
                if ((size_t)ov >= norig || metric_cones[ov] == 0) continue;
                wx[cv] = 0.5 * floor(2.0 * wx[cv] + 0.5);
                wy[cv] = 0.5 * floor(2.0 * wy[cv] + 0.5);
            }
        }
        if (verbose && orig && metric_cones) {
            size_t cv;
            double maxcf = 0.0;
            size_t ncv = 0, cbad = 0;
            for (cv = 0; cv < V; ++cv) {
                uint32_t ov = orig[cv];
                double df, dfi;
                if ((size_t)ov >= norig || metric_cones[ov] == 0) continue;
                ++ncv;
                df = fmax(fabs(2.0 * wx[cv] - floor(2.0 * wx[cv] + 0.5)),
                          fabs(2.0 * wy[cv] - floor(2.0 * wy[cv] + 0.5)));
                dfi = fmax(fabs(wx[cv] - floor(wx[cv] + 0.5)),
                           fabs(wy[cv] - floor(wy[cv] + 0.5)));
                if (df > maxcf) maxcf = df;
                if (dfi > 0.05) ++cbad;
            }
            fprintf(stderr, "fq: CONT pen cone_Udev=%.4g cone_copies=%zu off_int=%zu\n",
                    maxcf, ncv, cbad);
        }
        if (verbose && orig && metric_cones) {
            double *cang = (double *)calloc(V ? V : 1, sizeof(double));
            if (cang) {
                size_t t, cv;
                double maxcu = 0.0, maxru = 0.0;
                size_t over4 = 0;
                for (t = 0; t < T; ++t) {
                    uint32_t vv[3];
                    int kk;
                    vv[0] = cut->indices[3 * t];
                    vv[1] = cut->indices[3 * t + 1];
                    vv[2] = cut->indices[3 * t + 2];
                    for (kk = 0; kk < 3; ++kk) {
                        uint32_t va = vv[(kk + 1) % 3], vb = vv[(kk + 2) % 3];
                        double ax = wx[va] - wx[vv[kk]], ay = wy[va] - wy[vv[kk]];
                        double bx = wx[vb] - wx[vv[kk]], by = wy[vb] - wy[vv[kk]];
                        cang[vv[kk]] += atan2(ax * by - ay * bx, ax * bx + ay * by);
                    }
                }
                for (cv = 0; cv < V; ++cv) {
                    uint32_t ov = orig[cv];
                    double units = cang[cv] / (0.5 * 3.14159265358979323846);
                    if ((size_t)ov >= norig) continue;
                    if (metric_cones[ov] != 0) {
                        if (units > maxcu) maxcu = units;
                        if (units > 4.05) ++over4;
                    } else if (units > maxru) maxru = units;
                }
                fprintf(stderr, "fq: CONT pen copy_ang max_cone=%.5g max_reg=%.5g cone_over4=%zu\n",
                        maxcu, maxru, over4);
                free(cang);
            }
        }
        if (conv && wmcount == 0 && orig) {
            geomlib_vec3 *pbv = NULL;
            uint32_t *pbq = NULL;
            size_t pbn = 0, pbqn = 0;
            int prc = geomlib_fq_pb_extract(cut, wx, wy, pairs, np, -2,
                                    &pbv, &pbn, &pbq, &pbqn);
            if (verbose)
                fprintf(stderr, "fq: CONT pen PB rc=%d V=%zu Q=%zu\n", prc, pbn, pbqn);
            free(pbv);
            free(pbq);
            if (prc == GEOMLIB_MESH_SUCCESS) {
                *out_wx = wx;
                *out_wy = wy;
                wx = wy = NULL;
            }
        }
    }
cleanup:
    free(vvar); free(vm); free(vox); free(voy); free(fx); free(fy);
    free(uvx); free(uvy); free(t00); free(t01); free(t10); free(t11);
    free(tarea); free(z); free(wx); free(wy); free(ang); free(oang); free(oa);
    free(ctar_x); free(ctar_y);
    return (*out_wx && *out_wy) ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
}

static int fq_double_cmp(const void *pa, const void *pb)
{
    double a = *(const double *)pa, b = *(const double *)pb;
    return a < b ? -1 : a > b;
}

int geomlib_fq_unfold(const geomlib_trimesh *cut, size_t nvar, const int *var, const int *rot,
                      const double *off, double *uv, size_t *folds)
{
    size_t V = cut->vertex_count, T = cut->triangle_count, v, t, npos = 0, flips = 0;
    double *buf = (double *)calloc(6 * V + 6 * T, sizeof(double));
    double *z = (double *)calloc(nvar ? 2 * nvar : 1, sizeof(double)), *pos;
    int8_t *vm = (int8_t *)malloc(V ? V : 1);
    int *vvar = (int *)malloc((V ? V : 1) * sizeof(int));
    double E, mind = 0.0, scale = 1.0, margin = 0.05, last = -1.0;
    int st, verbose = getenv("FQ_DEBUG") != NULL;
    fq_p4_ctx c;
    if (!buf || !z || !vm || !vvar) {
        free(buf); free(z); free(vm); free(vvar);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    memset(&c, 0, sizeof(c));
    c.cut = cut; c.V = V; c.T = T; c.nvar = nvar;
    c.vvar = vvar; c.vm = vm;
    c.vox = buf; c.voy = buf + V; c.fx = buf + 2 * V; c.fy = buf + 3 * V;
    c.uvx = buf + 4 * V; c.uvy = buf + 5 * V;
    c.t00 = buf + 6 * V; c.t01 = c.t00 + T; c.t10 = c.t01 + T; c.t11 = c.t10 + T;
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
        c.t00[t] = fr[0]; c.t01[t] = fr[1]; c.t10[t] = fr[2]; c.t11[t] = fr[3];
        c.tarea[t] = area;
    }
    if (npos) {
        qsort(pos, npos, sizeof(double), fq_double_cmp);
        if (pos[npos / 2] > 1e-12) scale = pos[npos / 2];
    }
    E = fq_p4_eval(&c, z, NULL, 0.0, 0.0, scale, 1.0, &mind, &flips);
    for (st = 0; st < 40 && flips > 0 && nvar > 0; ++st) {
        double dn = mind / scale, C = fmax(-dn + margin * fmax(0.01, fabs(dn)), 1e-4);
        double e0 = E, m0 = mind;
        fq_p4_lbfgs(&c, z, 1.0, C, scale, 1.0, 600, 1e-9, verbose, &E, &mind, &flips);
        if (margin == 1e-4 && C == last && E == e0 && mind == m0) break;
        last = C;
        margin = fmax(0.5 * margin, 1e-4);
    }
    fq_p4_uv(&c, z);
    for (v = 0; v < V; ++v) { uv[2 * v] = c.uvx[v]; uv[2 * v + 1] = c.uvy[v]; }
    *folds = geomlib_fq_count_folds(cut, uv);
    free(buf); free(z); free(vm); free(vvar);
    return GEOMLIB_MESH_SUCCESS;
}
