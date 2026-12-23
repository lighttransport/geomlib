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

void geomlib_fq_xf_apply(fq_xform f, double px, double py, double *ox, double *oy) {
    double rx, ry;
    switch (f.m & 3) {
        case 0: rx = px; ry = py; break;
        case 1: rx = -py; ry = px; break;
        case 2: rx = -px; ry = -py; break;
        default: rx = py; ry = -px; break;
    }
    *ox = rx + f.x; *oy = ry + f.y;
}

static fq_xform fq_xf_compose(fq_xform outer, fq_xform inner) {
    fq_xform r;
    double tx, ty;
    r.m = (outer.m + inner.m) & 3;
    switch (outer.m & 3) {
        case 0: tx = inner.x; ty = inner.y; break;
        case 1: tx = -inner.y; ty = inner.x; break;
        case 2: tx = -inner.x; ty = -inner.y; break;
        default: tx = inner.y; ty = -inner.x; break;
    }
    r.x = tx + outer.x; r.y = ty + outer.y;
    return r;
}

fq_xform geomlib_fq_xf_inv(fq_xform f) {
    fq_xform r;
    double tx, ty;
    r.m = (4 - (f.m & 3)) & 3;
    switch (r.m) {
        case 0: tx = f.x; ty = f.y; break;
        case 1: tx = -f.y; ty = f.x; break;
        case 2: tx = -f.x; ty = -f.y; break;
        default: tx = f.y; ty = -f.x; break;
    }
    r.x = -tx; r.y = -ty;
    return r;
}

void geomlib_fq_rot_matrix(int m, double *a, double *b, double *c, double *d) {
    switch (m & 3) {
        case 0: *a = 1; *b = 0; *c = 0; *d = 1; break;
        case 1: *a = 0; *b = -1; *c = 1; *d = 0; break;
        case 2: *a = -1; *b = 0; *c = 0; *d = -1; break;
        default: *a = 0; *b = 1; *c = -1; *d = 0; break;
    }
}

int geomlib_fq_dsu_find(int *parent, fq_xform *topar, int x, fq_xform *out) {
    if (parent[x] == x) { out->m = 0; out->x = 0.0; out->y = 0.0; return x; }
    {
        fq_xform fp;
        int r = geomlib_fq_dsu_find(parent, topar, parent[x], &fp);
        /* fp maps root -> parent[x]; topar[x] maps parent[x] -> x.
         * Compose in that order: x = topar[x](fp(root)). */
        *out = fq_xf_compose(topar[x], fp);
        parent[x] = r; topar[x] = *out;
        return r;
    }
}

void geomlib_fq_dsu_build(const fq_seam_pair *pairs, size_t np, const int *sidx,
                         const double *ptx, const double *pty,
                         int *parent, fq_xform *topar, size_t nsvert,
                         uint8_t *is_tree) {
    size_t s0, ii;
    int e;
    for (s0 = 0; s0 < nsvert; ++s0) {
        parent[s0] = (int)s0;
        topar[s0].m = 0; topar[s0].x = 0.0; topar[s0].y = 0.0;
    }
    for (ii = 0; ii < np; ++ii) {
        const fq_seam_pair *p = &pairs[ii];
        int k = ((p->k % 4) + 4) % 4;
        for (e = 0; e < 2; ++e) {
            uint32_t yv = e == 0 ? p->a0 : p->b0;
            uint32_t xv = e == 0 ? p->a1 : p->b1;
            int xi = sidx[xv], yi = sidx[yv];
            fq_xform F, fx, fy;
            int rx, ry;
            F.m = k; F.x = ptx[ii]; F.y = pty[ii];
            rx = geomlib_fq_dsu_find(parent, topar, xi, &fx);
            ry = geomlib_fq_dsu_find(parent, topar, yi, &fy);
            if (rx != ry) {
                fq_xform H = fq_xf_compose(geomlib_fq_xf_inv(fx), fq_xf_compose(F, fy));
                parent[rx] = ry; topar[rx] = H;
                if (is_tree) is_tree[2 * ii + (size_t)e] = 1;
            }
        }
    }
}

void geomlib_fq_dsu_constraint_xforms(const fq_seam_pair *pairs, const int *sidx, size_t ii, int e,
                                     const double *ptx, const double *pty,
                                     int *parent, fq_xform *topar,
                                     fq_xform *fxo, fq_xform *fyo, fq_xform *reqo,
                                     int *rxo, int *ryo) {
    const fq_seam_pair *p = &pairs[ii];
    int k = ((p->k % 4) + 4) % 4;
    uint32_t yv = e == 0 ? p->a0 : p->b0;
    uint32_t xv = e == 0 ? p->a1 : p->b1;
    fq_xform F;
    F.m = k; F.x = ptx[ii]; F.y = pty[ii];
    *rxo = geomlib_fq_dsu_find(parent, topar, sidx[xv], fxo);
    *ryo = geomlib_fq_dsu_find(parent, topar, sidx[yv], fyo);
    *reqo = fq_xf_compose(F, *fyo);
}

double geomlib_fq_seam_residual(const geomlib_uv_coords *uv, const fq_seam_pair *pairs, size_t np) {
    double maxr = 0.0; size_t i;
    for (i=0;i<np;++i) {
        const fq_seam_pair *p=&pairs[i]; int k=((p->k%4)+4)%4;
        double ax=uv->uvs[p->a0].x,ay=uv->uvs[p->a0].y,bx=uv->uvs[p->b0].x,by=uv->uvs[p->b0].y;
        double a1x=uv->uvs[p->a1].x,a1y=uv->uvs[p->a1].y,b1x=uv->uvs[p->b1].x,b1y=uv->uvs[p->b1].y,rax,ray,rbx,rby,tx,ty;
        switch(k){case 0:rax=ax;ray=ay;rbx=bx;rby=by;break;case 1:rax=-ay;ray=ax;rbx=-by;rby=bx;break;case 2:rax=-ax;ray=-ay;rbx=-bx;rby=-by;break;default:rax=ay;ray=-ax;rbx=by;rby=-bx;break;}
        tx=floor((a1x-rax)+0.5); ty=floor((a1y-ray)+0.5);
        { double r = hypot(a1x-(rax+tx), a1y-(ray+ty)) + hypot(b1x-(rbx+tx), b1y-(rby+ty)); if (r>maxr) maxr=r; }
    }
    return maxr;
}

size_t geomlib_fq_uv_flip_count(const geomlib_uv_coords *uv, const geomlib_trimesh *cut) {
    size_t f, flips=0;
    for (f=0; f<cut->triangle_count; ++f) {
        uint32_t i0=cut->indices[3*f+0], i1=cut->indices[3*f+1], i2=cut->indices[3*f+2];
        double x0=uv->uvs[i0].x, y0=uv->uvs[i0].y;
        double x1=uv->uvs[i1].x, y1=uv->uvs[i1].y;
        double x2=uv->uvs[i2].x, y2=uv->uvs[i2].y;
        double a=(x1-x0)*(y2-y0)-(x2-x0)*(y1-y0);
        if (a < 0.0) flips++;
    }
    return flips;
}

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

static int fq_p4_ns_find(int *par, int8_t *sgn, int x, int *sout)
{
    int r = x, s = 1;
    while (par[r] != r) {
        s *= (int)sgn[r];
        r = par[r];
    }
    {
        int cur = x;
        int cur_to_root = s;
        while (par[cur] != cur) {
            int nxt = par[cur];
            int sg = (int)sgn[cur];
            par[cur] = r;
            sgn[cur] = (int8_t)cur_to_root;
            cur_to_root /= sg;
            cur = nxt;
        }
    }
    *sout = s;
    return r;
}

/* Integer nullspace basis of a sparse row matrix A (nrow x nvar). Rows with
 * one or two +-1 entries are eliminated with a signed union-find; the small
 * remaining dense system is reduced by Gauss-Jordan. The constraint matrices
 * here are network-like, so the reduced nullspace basis is integral with
 * entries in {-1,0,1}. */
static int fq_p4_nullspace(const double *A, size_t nrow, size_t nvar,
                           int **B_out, int *dim_out)
{
    int *par = NULL, *sz = NULL, *root_of = NULL, *vsign = NULL;
    int *free_idx = NULL, *freecols = NULL, *pivrow = NULL;
    int8_t *sgn = NULL;
    uint8_t *fixed = NULL, *handled = NULL, *ispiv = NULL;
    double *M = NULL, *y = NULL;
    int *yint = NULL, *B = NULL;
    size_t r, c, j, m = 0, effr = 0, rank = 0;
    int dim = 0;

    *B_out = NULL;
    *dim_out = 0;
    if (nvar == 0) return GEOMLIB_MESH_SUCCESS;
    par = (int *)malloc(nvar * sizeof(int));
    sz = (int *)malloc(nvar * sizeof(int));
    root_of = (int *)malloc(nvar * sizeof(int));
    vsign = (int *)malloc(nvar * sizeof(int));
    free_idx = (int *)malloc(nvar * sizeof(int));
    freecols = (int *)malloc(nvar * sizeof(int));
    pivrow = (int *)malloc(nvar * sizeof(int));
    sgn = (int8_t *)malloc(nvar * sizeof(int8_t));
    fixed = (uint8_t *)calloc(nvar, 1);
    handled = (uint8_t *)calloc(nrow ? nrow : 1, 1);
    if (!par || !sz || !root_of || !vsign || !free_idx || !freecols ||
        !pivrow || !sgn || !fixed || !handled) {
        free(par); free(sz); free(root_of); free(vsign); free(free_idx);
        free(freecols); free(pivrow); free(sgn); free(fixed); free(handled);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (j = 0; j < nvar; ++j) {
        par[j] = (int)j; sz[j] = 1; sgn[j] = 1; free_idx[j] = -1; pivrow[j] = -1;
    }
    /* First pass: rows with <= 2 nonzero entries. */
    for (r = 0; r < nrow; ++r) {
        int cols[2], vals[2], nz = 0, ok = 1;
        for (c = 0; c < nvar; ++c) {
            double v = A[r * nvar + c];
            if (fabs(v) < 1e-7) continue;
            if (nz >= 2) { ok = 0; break; }
            {
                long av = lround(v);
                if (fabs(v - (double)av) > 1e-6 || av == 0 || av < -1 || av > 1) { ok = 0; break; }
                cols[nz] = (int)c;
                vals[nz] = (int)av;
                ++nz;
            }
        }
        if (!ok) continue;
        handled[r] = 1;
        if (nz == 0) continue;
        if (nz == 1) {
            int s1, r1 = fq_p4_ns_find(par, sgn, cols[0], &s1);
            fixed[r1] = 1;
        } else {
            int s1, s2, r1 = fq_p4_ns_find(par, sgn, cols[0], &s1);
            int r2 = fq_p4_ns_find(par, sgn, cols[1], &s2);
            if (r1 == r2) {
                if (vals[0] * s1 + vals[1] * s2 != 0) fixed[r1] = 1;
            } else {
                int ratio = -(vals[1] * s2) / (vals[0] * s1);
                if (sz[r1] <= sz[r2]) {
                    par[r1] = r2; sgn[r1] = (int8_t)ratio;
                    sz[r2] += sz[r1];
                    if (fixed[r1]) fixed[r2] = 1;
                } else {
                    par[r2] = r1; sgn[r2] = (int8_t)ratio;
                    sz[r1] += sz[r2];
                    if (fixed[r2]) fixed[r1] = 1;
                }
            }
        }
    }
    for (j = 0; j < nvar; ++j) {
        int rs;
        int rr = fq_p4_ns_find(par, sgn, (int)j, &rs);
        root_of[j] = rr;
        vsign[j] = rs;
    }
    for (j = 0; j < nvar; ++j) {
        if (root_of[j] == (int)j && !fixed[j]) {
            free_idx[j] = (int)m;
            ++m;
        }
    }
    if (m == 0) {
        free(par); free(sz); free(root_of); free(vsign); free(free_idx);
        free(freecols); free(pivrow); free(sgn); free(fixed); free(handled);
        return GEOMLIB_MESH_SUCCESS;
    }
    M = (double *)calloc((nrow ? nrow : 1) * m, sizeof(double));
    if (!M) {
        free(par); free(sz); free(root_of); free(vsign); free(free_idx);
        free(freecols); free(pivrow); free(sgn); free(fixed); free(handled);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    /* Second pass: substitute the remaining rows into dense reduced matrix. */
    for (r = 0; r < nrow; ++r) {
        int any = 0;
        if (handled[r]) continue;
        for (c = 0; c < nvar; ++c) {
            double v = A[r * nvar + c];
            int av, rs, rr, fi;
            if (fabs(v) < 1e-7) continue;
            av = (int)lround(v);
            if (fabs(v - (double)av) > 1e-5 || av == 0) continue;
            rr = fq_p4_ns_find(par, sgn, (int)c, &rs);
            if (fixed[rr]) continue;
            fi = free_idx[rr];
            if (fi < 0) continue;
            M[effr * m + (size_t)fi] += (double)(av * rs);
            any = 1;
        }
        if (any) ++effr;
    }
    /* Gauss-Jordan RREF of the reduced rows. */
    for (c = 0; c < m && rank < effr; ++c) {
        size_t piv = rank, rr2, cc2;
        double bestv = fabs(M[rank * m + c]);
        for (rr2 = rank + 1; rr2 < effr; ++rr2) {
            double v = fabs(M[rr2 * m + c]);
            if (v > bestv) { bestv = v; piv = rr2; }
        }
        if (bestv < 1e-8) continue;
        if (piv != rank) {
            for (cc2 = 0; cc2 < m; ++cc2) {
                double tmp = M[rank * m + cc2];
                M[rank * m + cc2] = M[piv * m + cc2];
                M[piv * m + cc2] = tmp;
            }
        }
        {
            double pv = M[rank * m + c];
            for (cc2 = 0; cc2 < m; ++cc2) M[rank * m + cc2] /= pv;
        }
        for (rr2 = 0; rr2 < effr; ++rr2) {
            double f;
            if (rr2 == rank) continue;
            f = M[rr2 * m + c];
            if (f == 0.0) continue;
            for (cc2 = 0; cc2 < m; ++cc2)
                M[rr2 * m + cc2] -= f * M[rank * m + cc2];
        }
        pivrow[c] = (int)rank;
        ++rank;
    }
    {
        size_t nfree = 0;
        ispiv = (uint8_t *)calloc(m, 1);
        y = (double *)malloc(m * sizeof(double));
        yint = (int *)malloc(m * sizeof(int));
        if (!ispiv || !y || !yint) {
            free(ispiv); free(y); free(yint);
            free(M); free(par); free(sz); free(root_of); free(vsign);
            free(free_idx); free(freecols); free(pivrow); free(sgn);
            free(fixed); free(handled);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (c = 0; c < m; ++c) if (pivrow[c] >= 0) ispiv[c] = 1;
        for (c = 0; c < m; ++c) if (!ispiv[c]) freecols[nfree++] = (int)c;
        dim = (int)nfree;
        B = (int *)calloc((nfree ? nfree : 1) * nvar, sizeof(int));
        if (!B) {
            free(ispiv); free(y); free(yint);
            free(M); free(par); free(sz); free(root_of); free(vsign);
            free(free_idx); free(freecols); free(pivrow); free(sgn);
            free(fixed); free(handled);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (j = 0; j < nfree; ++j) {
            int fcol = freecols[j], den = 1, k2;
            for (c = 0; c < m; ++c) {
                if ((int)c == fcol) y[c] = 1.0;
                else if (pivrow[c] >= 0) y[c] = -M[(size_t)pivrow[c] * m + (size_t)fcol];
                else y[c] = 0.0;
            }
            for (den = 1; den <= 24; ++den) {
                int ok = 1;
                for (c = 0; c < m; ++c) {
                    double z = y[c] * (double)den;
                    if (fabs(z - (double)lround(z)) > 1e-5) { ok = 0; break; }
                }
                if (ok) break;
            }
            if (den > 24) den = 1;
            for (c = 0; c < m; ++c) yint[c] = (int)lround(y[c] * (double)den);
            for (k2 = 0; k2 < (int)nvar; ++k2) {
                int fi = free_idx[root_of[k2]];
                int val = (fi >= 0) ? yint[fi] : 0;
                B[j * nvar + (size_t)k2] = vsign[k2] * val;
            }
        }
        free(ispiv); free(y); free(yint);
    }
    free(M); free(par); free(sz); free(root_of); free(vsign);
    free(free_idx); free(freecols); free(pivrow); free(sgn);
    free(fixed); free(handled);
    *B_out = B;
    *dim_out = dim;
    return GEOMLIB_MESH_SUCCESS;
}

static void fq_p4_cand_eval(const geomlib_trimesh *cut,
                            const geomlib_uv_coords *lscm,
                            const fq_seam_pair *pairs, size_t np,
                            const int *sidx, const uint32_t *sverts,
                            size_t nsvert,
                            const double *tx, const double *ty,
                            int *parent, fq_xform *topar,
                            fq_xform *storoot, int *sroot,
                            uint8_t *pin_seen, double *pinx, double *piny,
                            double *xv, double *yv, uint8_t *ispin,
                            fq_p4_cand_stats *st)
{
    size_t V = cut->vertex_count, T = cut->triangle_count;
    size_t s, ii, v, tt;
    int e;

    memset(st, 0, sizeof(*st));
    st->valid = 1;
    memset(pin_seen, 0, nsvert ? nsvert : 1);
    geomlib_fq_dsu_build(pairs, np, sidx, tx, ty, parent, topar, nsvert, NULL);
    for (s = 0; s < nsvert; ++s)
        sroot[s] = geomlib_fq_dsu_find(parent, topar, (int)s, &storoot[s]);
    for (ii = 0; ii < np; ++ii) {
        for (e = 0; e < 2; ++e) {
            fq_xform fx, fy, req;
            int rx, ry;
            geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii, e, tx, ty,
                                     parent, topar, &fx, &fy, &req, &rx, &ry);
            if (fx.m != req.m) {
                double a1, b1, c1, d1, a2, b2, c2, d2, det, rhsx, rhsy, ux, uy;
                geomlib_fq_rot_matrix(fx.m, &a1, &b1, &c1, &d1);
                geomlib_fq_rot_matrix(req.m, &a2, &b2, &c2, &d2);
                a1 -= a2; b1 -= b2; c1 -= c2; d1 -= d2;
                rhsx = req.x - fx.x; rhsy = req.y - fx.y;
                det = a1 * d1 - b1 * c1;
                if (fabs(det) < 1e-12) { st->valid = 0; return; }
                ux = (rhsx * d1 - rhsy * b1) / det;
                uy = (a1 * rhsy - c1 * rhsx) / det;
                if (pin_seen[rx]) {
                    if (fabs(pinx[rx] - ux) > 1e-6 || fabs(piny[rx] - uy) > 1e-6) {
                        st->valid = 0;
                        return;
                    }
                } else {
                    pin_seen[rx] = 1;
                    pinx[rx] = ux; piny[rx] = uy;
                }
            } else {
                if (fabs(fx.x - req.x) > 1e-5 || fabs(fx.y - req.y) > 1e-5) {
                    st->valid = 0;
                    return;
                }
            }
        }
    }
    for (v = 0; v < V; ++v) {
        int si = sidx[v];
        if (si >= 0) {
            int r = sroot[si];
            if (pin_seen[r]) {
                ispin[v] = 1;
                geomlib_fq_xf_apply(storoot[si], pinx[r], piny[r], &xv[v], &yv[v]);
            } else {
                ispin[v] = 0;
                geomlib_fq_xf_apply(storoot[si],
                            (double)lscm->uvs[sverts[r]].x,
                            (double)lscm->uvs[sverts[r]].y,
                            &xv[v], &yv[v]);
            }
        } else {
            ispin[v] = 0;
            xv[v] = (double)lscm->uvs[v].x;
            yv[v] = (double)lscm->uvs[v].y;
        }
    }
    st->rawmin = 1e300;
    for (tt = 0; tt < T; ++tt) {
        uint32_t a = cut->indices[3 * tt], b = cut->indices[3 * tt + 1], cv = cut->indices[3 * tt + 2];
        double det = (xv[b] - xv[a]) * (yv[cv] - yv[a]) -
                     (xv[cv] - xv[a]) * (yv[b] - yv[a]);
        int forced = 0;
        if (det <= 0.0) ++st->nflips;
        if (det < st->rawmin) st->rawmin = det;
        st->sumdet += det;
        if (ispin[a] && ispin[b] &&
            fabs(xv[a] - xv[b]) < 1e-6 && fabs(yv[a] - yv[b]) < 1e-6) forced = 1;
        if (ispin[a] && ispin[cv] &&
            fabs(xv[a] - xv[cv]) < 1e-6 && fabs(yv[a] - yv[cv]) < 1e-6) forced = 1;
        if (ispin[b] && ispin[cv] &&
            fabs(xv[b] - xv[cv]) < 1e-6 && fabs(yv[b] - yv[cv]) < 1e-6) forced = 1;
        if (ispin[a] && ispin[b] && ispin[cv] && det <= 1e-12) forced = 1;
        if (forced) ++st->forced;
    }
}

static int fq_p4_cand_better(const fq_p4_cand_stats *a, const fq_p4_cand_stats *b)
{
    int az, bz;
    if (!a->valid) return 0;
    if (!b->valid) return 1;
    if (a->forced != b->forced) return a->forced < b->forced;
    az = (a->nflips == 0);
    bz = (b->nflips == 0);
    if (az != bz) return az > bz;
    if (fabs(a->sumdet - b->sumdet) > 1e-9) return a->sumdet > b->sumdet;
    if (a->nflips != b->nflips) return a->nflips < b->nflips;
    return 0;
}
/* Choose integer seam translations t in the cycle-constraint nullspace. A
 * candidate is ranked by forced triangles first (all-pinned folds or
 * coincident pins), then direct injectivity, then total signed area: for a
 * fixed transition the summed signed area is invariant under the continuous
 * Phase-4 variables, so a positive large sumdet is a necessary area budget
 * for an injective map. */
#define FQ_P4_MAX_CAND 64

int geomlib_fq_p4_choose_transitions(const geomlib_trimesh *cut,
                                    const geomlib_uv_coords *lscm,
                                    const fq_seam_pair *pairs, size_t np,
                                    const int *sidx, const uint32_t *sverts,
                                    size_t nsvert,
                                    double *ptx, double *pty,
                                    double **alt_tx_out, double **alt_ty_out,
                                    int *n_alt_out)
{
    size_t V = cut->vertex_count;
    int *parent = NULL, *sroot = NULL;
    fq_xform *topar = NULL, *storoot = NULL;
    uint8_t *pin_seen = NULL, *ispin = NULL;
    double *pinx = NULL, *piny = NULL, *xv = NULL, *yv = NULL;
    fq_p4_cand_stats base_st, best_st;
    int verbose = getenv("FQ_DEBUG") != NULL;
    int do_search;

    if (alt_tx_out) *alt_tx_out = NULL;
    if (alt_ty_out) *alt_ty_out = NULL;
    if (n_alt_out) *n_alt_out = 0;
    if (nsvert == 0 || np == 0) return GEOMLIB_MESH_SUCCESS;
    parent = (int *)malloc(nsvert * sizeof(int));
    sroot = (int *)malloc(nsvert * sizeof(int));
    topar = (fq_xform *)malloc(nsvert * sizeof(fq_xform));
    storoot = (fq_xform *)malloc(nsvert * sizeof(fq_xform));
    pin_seen = (uint8_t *)calloc(nsvert, 1);
    pinx = (double *)calloc(nsvert, sizeof(double));
    piny = (double *)calloc(nsvert, sizeof(double));
    xv = (double *)malloc((V ? V : 1) * sizeof(double));
    yv = (double *)malloc((V ? V : 1) * sizeof(double));
    ispin = (uint8_t *)calloc(V ? V : 1, 1);
    if (!parent || !sroot || !topar || !storoot || !pin_seen || !pinx ||
        !piny || !xv || !yv || !ispin) {
        free(parent); free(sroot); free(topar); free(storoot); free(pin_seen);
        free(pinx); free(piny); free(xv); free(yv); free(ispin);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    fq_p4_cand_eval(cut, lscm, pairs, np, sidx, sverts, nsvert, ptx, pty,
                    parent, topar, storoot, sroot, pin_seen, pinx, piny,
                    xv, yv, ispin, &base_st);
    if (verbose)
        fprintf(stderr, "fq: P4 trans base valid=%d forced=%d flips=%d sumdet=%.4g min=%.4g\n",
                base_st.valid, base_st.forced, base_st.nflips, base_st.sumdet, base_st.rawmin);
    do_search = !base_st.valid || base_st.forced > 0 ||
                base_st.sumdet <= 1e-9 ||
                (base_st.nflips > 0 && cut->triangle_count <= 512) ||
                getenv("FQ_CONT_TRY") != NULL;
    if (do_search) {
        size_t nvar = 2 * np;
        uint8_t *is_tree = NULL;
        int *row_pair = NULL, *row_end = NULL;
        double *Dbase = NULL, *A = NULL;
        int *B = NULL, *cvec = NULL;
        fq_p4_cand_stats *top_st = NULL;
        int *top_c = NULL;
        int ntop = 0;
        double *alt_tx = NULL, *alt_ty = NULL;
        double *base_tx = NULL, *base_ty = NULL, *trial_tx = NULL, *trial_ty = NULL;
        int dim = 0, ncon = 0, rc;
        size_t ii, vv, r0;
        int e;
        base_tx = (double *)malloc(np * sizeof(double));
        base_ty = (double *)malloc(np * sizeof(double));
        trial_tx = (double *)malloc(np * sizeof(double));
        trial_ty = (double *)malloc(np * sizeof(double));
        is_tree = (uint8_t *)calloc(2 * np, 1);
        row_pair = (int *)malloc(2 * np * sizeof(int));
        row_end = (int *)malloc(2 * np * sizeof(int));
        if (!base_tx || !base_ty || !trial_tx || !trial_ty || !is_tree || !row_pair || !row_end) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto search_cleanup;
        }
        memcpy(base_tx, ptx, np * sizeof(double));
        memcpy(base_ty, pty, np * sizeof(double));
        geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree);
        for (ii = 0; ii < np; ++ii) {
            for (e = 0; e < 2; ++e) {
                fq_xform fx, fy, req;
                int rx, ry;
                if (is_tree[2 * ii + (size_t)e]) continue;
                geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii, e, ptx, pty,
                                         parent, topar, &fx, &fy, &req, &rx, &ry);
                if (fx.m == req.m) {
                    row_pair[ncon] = (int)ii;
                    row_end[ncon] = e;
                    ++ncon;
                }
            }
        }
        Dbase = (double *)calloc(2 * (ncon ? (size_t)ncon : 1), sizeof(double));
        if (!Dbase) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto search_cleanup;
        }
        for (r0 = 0; r0 < (size_t)ncon; ++r0) {
            fq_xform fx, fy, req;
            int rx, ry;
            geomlib_fq_dsu_constraint_xforms(pairs, sidx, (size_t)row_pair[r0], row_end[r0],
                                     ptx, pty, parent, topar, &fx, &fy, &req, &rx, &ry);
            Dbase[2 * r0] = fx.x - req.x;
            Dbase[2 * r0 + 1] = fx.y - req.y;
        }
        if (ncon > 0) {
            A = (double *)calloc((size_t)(2 * ncon) * nvar, sizeof(double));
            if (!A) {
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto search_cleanup;
            }
            for (vv = 0; vv < nvar; ++vv) {
                size_t jj = vv / 2;
                int cc = (int)(vv % 2);
                double bx = ptx[jj], by = pty[jj];
                if (cc == 0) ptx[jj] = bx + 1.0; else pty[jj] = by + 1.0;
                geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                for (r0 = 0; r0 < (size_t)ncon; ++r0) {
                    fq_xform fx, fy, req;
                    int rx, ry;
                    geomlib_fq_dsu_constraint_xforms(pairs, sidx, (size_t)row_pair[r0], row_end[r0],
                                             ptx, pty, parent, topar, &fx, &fy, &req, &rx, &ry);
                    A[(2 * r0) * nvar + vv] = (fx.x - req.x) - Dbase[2 * r0];
                    A[(2 * r0 + 1) * nvar + vv] = (fx.y - req.y) - Dbase[2 * r0 + 1];
                }
                ptx[jj] = bx; pty[jj] = by;
            }
        }
        rc = fq_p4_nullspace(A, 2 * (size_t)ncon, nvar, &B, &dim);
        if (rc != GEOMLIB_MESH_SUCCESS) goto search_cleanup;
        if (verbose)
            fprintf(stderr, "fq: P4 nullspace nvar=%zu ncon=%d dim=%d\n",
                    nvar, ncon, dim);
        if (dim > 0) {
            /* Project the metric-UV initial translations onto the integer
             * translation-cycle nullspace. Rounding each pair independently can
             * put base_tx/base_ty off the cycle lattice (odd parity defects);
             * then every sampled offset stays infeasible and no candidate is
             * accepted. Solve the dim x dim normal equations for the nullspace
             * coordinates, round once to integers, and evaluate from the
             * resulting feasible frame. */
            {
                size_t j, q, k;
                double *gram = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
                double *rhs = (double *)calloc((size_t)dim, sizeof(double));
                double *coef = (double *)calloc((size_t)dim, sizeof(double));
                double *tf = (double *)calloc(nvar, sizeof(double));
                int proj_ok = gram && rhs && coef && tf;
                if (proj_ok) {
                    for (k = 0; k < nvar; ++k)
                        tf[k] = (k & 1) == 0 ? ptx[k / 2] : pty[k / 2];
                    for (j = 0; j < (size_t)dim; ++j) {
                        const int *bj = B + j * nvar;
                        for (k = 0; k < nvar; ++k)
                            if (bj[k]) rhs[j] += (double)bj[k] * tf[k];
                        for (q = 0; q < (size_t)dim; ++q) {
                            const int *bq = B + q * nvar;
                            double h = 0.0;
                            for (k = 0; k < nvar; ++k)
                                if (bj[k] && bq[k]) h += (double)bj[k] * (double)bq[k];
                            gram[j * (size_t)dim + q] = h;
                        }
                    }
                    for (j = 0; j < (size_t)dim; ++j) {
                        size_t piv = j, r;
                        double best = fabs(gram[j * (size_t)dim + j]);
                        for (r = j + 1; r < (size_t)dim; ++r) {
                            double v = fabs(gram[r * (size_t)dim + j]);
                            if (v > best) { best = v; piv = r; }
                        }
                        if (best < 1e-12) { proj_ok = 0; break; }
                        if (piv != j) {
                            double tmp;
                            for (q = 0; q < (size_t)dim; ++q) {
                                tmp = gram[j * (size_t)dim + q];
                                gram[j * (size_t)dim + q] = gram[piv * (size_t)dim + q];
                                gram[piv * (size_t)dim + q] = tmp;
                            }
                            tmp = rhs[j]; rhs[j] = rhs[piv]; rhs[piv] = tmp;
                        }
                        {
                            double diag = gram[j * (size_t)dim + j];
                            for (q = j; q < (size_t)dim; ++q) gram[j * (size_t)dim + q] /= diag;
                            rhs[j] /= diag;
                        }
                        for (r = 0; r < (size_t)dim; ++r) {
                            double f;
                            if (r == j) continue;
                            f = gram[r * (size_t)dim + j];
                            if (f == 0.0) continue;
                            for (q = j; q < (size_t)dim; ++q)
                                gram[r * (size_t)dim + q] -= f * gram[j * (size_t)dim + q];
                            rhs[r] -= f * rhs[j];
                        }
                    }
                }
                if (proj_ok) {
                    for (j = 0; j < (size_t)dim; ++j)
                        coef[j] = floor(rhs[j] + 0.5);
                    memset(tf, 0, nvar * sizeof(double));
                    for (j = 0; j < (size_t)dim; ++j) {
                        const int *bj = B + j * nvar;
                        double cj = coef[j];
                        if (cj == 0.0) continue;
                        for (k = 0; k < nvar; ++k)
                            if (bj[k]) tf[k] += cj * (double)bj[k];
                    }
                    for (k = 0; k < nvar; ++k) {
                        if ((k & 1) == 0) ptx[k / 2] = tf[k];
                        else pty[k / 2] = tf[k];
                    }
                    memcpy(base_tx, ptx, np * sizeof(double));
                    memcpy(base_ty, pty, np * sizeof(double));
                    fq_p4_cand_eval(cut, lscm, pairs, np, sidx, sverts, nsvert,
                                    ptx, pty, parent, topar, storoot, sroot,
                                    pin_seen, pinx, piny, xv, yv, ispin, &base_st);
                    if (verbose)
                        fprintf(stderr, "fq: P4 projected base valid=%d forced=%d flips=%d sumdet=%.4g min=%.4g\n",
                                base_st.valid, base_st.forced, base_st.nflips,
                                base_st.sumdet, base_st.rawmin);
                }
                free(gram); free(rhs); free(coef); free(tf);
            }
            /* Deterministic transition sampling budget. The small cube cases
             * are cheap; 16x8-torus-sized meshes get enough samples to find a
             * feasible candidate in the first few slots, while large meshes
             * use a smaller budget to bound the search cost. */
            size_t N = (cut->triangle_count <= 32) ? 20000
                     : (cut->triangle_count <= 512 ? 4000 : 1000);
            size_t it, j;
            uint64_t rng_state = 0x9e3779b97f4a7c15ULL;
            cvec = (int *)malloc((size_t)dim * sizeof(int));
            top_c = (int *)calloc((size_t)FQ_P4_MAX_CAND * (size_t)dim, sizeof(int));
            top_st = (fq_p4_cand_stats *)calloc((size_t)FQ_P4_MAX_CAND, sizeof(fq_p4_cand_stats));
            if (!cvec || !top_c || !top_st) {
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto search_cleanup;
            }
            best_st = base_st;
            for (it = 0; it < N; ++it) {
                fq_p4_cand_stats cs;
                int changed = 0, ins = -1;
                for (j = 0; j < (size_t)dim; ++j) {
                    uint64_t x = rng_state;
                    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
                    rng_state = x;
                    cvec[j] = (int)((x * 2685821657736338717ULL) % 5ULL) - 2;
                }
                memcpy(trial_tx, base_tx, np * sizeof(double));
                memcpy(trial_ty, base_ty, np * sizeof(double));
                for (j = 0; j < (size_t)dim; ++j) {
                    int ck = cvec[j];
                    size_t k2;
                    if (ck == 0) continue;
                    changed = 1;
                    for (k2 = 0; k2 < nvar; ++k2) {
                        int bv = B[j * nvar + k2];
                        if (bv == 0) continue;
                        if ((k2 & 1) == 0) trial_tx[k2 / 2] += (double)(ck * bv);
                        else trial_ty[k2 / 2] += (double)(ck * bv);
                    }
                }
                if (!changed) continue;
                fq_p4_cand_eval(cut, lscm, pairs, np, sidx, sverts, nsvert,
                                trial_tx, trial_ty, parent, topar, storoot, sroot,
                                pin_seen, pinx, piny, xv, yv, ispin, &cs);
                if (fq_p4_cand_better(&cs, &best_st)) best_st = cs;
                if (!cs.valid) continue;
                if (ntop < FQ_P4_MAX_CAND) ins = ntop++;
                else if (fq_p4_cand_better(&cs, &top_st[FQ_P4_MAX_CAND - 1]))
                    ins = FQ_P4_MAX_CAND - 1;
                if (ins >= 0) {
                    while (ins > 0 && fq_p4_cand_better(&cs, &top_st[ins - 1])) {
                        top_st[ins] = top_st[ins - 1];
                        memcpy(top_c + (size_t)ins * (size_t)dim,
                               top_c + (size_t)(ins - 1) * (size_t)dim,
                               (size_t)dim * sizeof(int));
                        --ins;
                    }
                    top_st[ins] = cs;
                    memcpy(top_c + (size_t)ins * (size_t)dim, cvec,
                           (size_t)dim * sizeof(int));
                }
            }
            if (ntop > 0) {
                int ci;
                alt_tx = (double *)malloc((size_t)ntop * np * sizeof(double));
                alt_ty = (double *)malloc((size_t)ntop * np * sizeof(double));
                if (!alt_tx || !alt_ty) {
                    free(alt_tx); free(alt_ty);
                    rc = GEOMLIB_MESH_ERROR_MEMORY;
                    goto search_cleanup;
                }
                for (ci = 0; ci < ntop; ++ci) {
                    double *ctx = alt_tx + (size_t)ci * np;
                    double *cty = alt_ty + (size_t)ci * np;
                    memcpy(ctx, base_tx, np * sizeof(double));
                    memcpy(cty, base_ty, np * sizeof(double));
                    for (j = 0; j < (size_t)dim; ++j) {
                        int ck = top_c[(size_t)ci * (size_t)dim + j];
                        size_t k2;
                        if (ck == 0) continue;
                        for (k2 = 0; k2 < nvar; ++k2) {
                            int bv = B[j * nvar + k2];
                            if (bv == 0) continue;
                            if ((k2 & 1) == 0) ctx[k2 / 2] += (double)(ck * bv);
                            else cty[k2 / 2] += (double)(ck * bv);
                        }
                    }
                }
                memcpy(ptx, alt_tx, np * sizeof(double));
                memcpy(pty, alt_ty, np * sizeof(double));
                if (verbose)
                    fprintf(stderr, "fq: P4 trans search N=%zu ntop=%d best valid=%d forced=%d flips=%d sumdet=%.4g min=%.4g\n",
                            N, ntop, top_st[0].valid, top_st[0].forced, top_st[0].nflips,
                            top_st[0].sumdet, top_st[0].rawmin);
                if (alt_tx_out) *alt_tx_out = alt_tx; else free(alt_tx);
                if (alt_ty_out) *alt_ty_out = alt_ty; else free(alt_ty);
                if (n_alt_out) *n_alt_out = ntop;
                alt_tx = NULL; alt_ty = NULL;
            }
        }
        rc = GEOMLIB_MESH_SUCCESS;
search_cleanup:
        free(base_tx); free(base_ty); free(trial_tx); free(trial_ty);
        free(is_tree); free(row_pair); free(row_end); free(Dbase); free(A);
        free(B); free(cvec); free(top_c); free(top_st);
        if (rc != GEOMLIB_MESH_SUCCESS) {
            free(parent); free(sroot); free(topar); free(storoot); free(pin_seen);
            free(pinx); free(piny); free(xv); free(yv); free(ispin);
            return rc;
        }
    }
    free(parent); free(sroot); free(topar); free(storoot); free(pin_seen);
    free(pinx); free(piny); free(xv); free(yv); free(ispin);
    return GEOMLIB_MESH_SUCCESS;
}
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

static int fq_torus_cand_cmp(const void *pa, const void *pb)
{
    const fq_torus_cand *a = (const fq_torus_cand *)pa, *b = (const fq_torus_cand *)pb;
    int i;
    if (a->cost != b->cost) return a->cost < b->cost ? -1 : 1;
    for (i = 0; i < 4; ++i)
        if (a->n[i] != b->n[i]) return a->n[i] < b->n[i] ? -1 : 1;
    return 0;
}

int geomlib_fq_p4_torus_translations(const geomlib_trimesh *cut, const geomlib_trimesh *work,
                                    const uint32_t *orig, const float *beta, double quad,
                                    geomlib_uv_coords *lscm,
                                    const fq_seam_pair *pairs, size_t np,
                                    const int *sidx, size_t nsvert,
                                    double *ptx, double *pty,
                                    double **alt_tx, double **alt_ty, int *n_alt)
{
    const size_t V = cut->vertex_count, T = cut->triangle_count, W = work->vertex_count;
    double *A = NULL, *w = NULL, *b = NULL, *shift = NULL, *form = NULL, *tx = NULL, *zero = NULL;
    int *B = NULL, *parent = NULL;
    fq_xform *topar = NULL, fx, fy, req;
    uint8_t *is_tree = NULL;
    fq_torus_cand best[FQ_TORUS_MAX_CAND + 1];
    double M[2][2] = {{0, 0}, {0, 0}}, det, root, want = 0.0, wedge = 0.0, area = 0.0;
    double align_re = 0.0, align_im = 0.0, align, side, len2;
    int dim = 0, ncand = 0, a, a2, e, rx, ry, x, y, xmax, ymax, finer, rc;
    size_t i, j, t, row = 0;

    *n_alt = 0;
    for (i = 0; i < np; ++i)
        if (pairs[i].k & 3) return GEOMLIB_MESH_SUCCESS;
    if (np == 0 || W < 2 || work->triangle_count != T || np > SIZE_MAX / (16 * np))
        return GEOMLIB_MESH_SUCCESS;
    for (i = 0; i < 3 * T; ++i)
        if (orig[cut->indices[i]] != work->indices[i]) return GEOMLIB_MESH_SUCCESS;

    A = (double *)calloc(2 * np * np, sizeof(double));
    tx = (double *)calloc(np, sizeof(double));
    zero = (double *)calloc(np, sizeof(double));
    parent = (int *)malloc((nsvert + 1) * sizeof(int));
    topar = (fq_xform *)malloc((nsvert + 1) * sizeof(fq_xform));
    is_tree = (uint8_t *)calloc(2 * np, 1);
    w = (double *)malloc(3 * T * sizeof(double));
    b = (double *)malloc(W * sizeof(double));
    shift = (double *)calloc(2 * V, sizeof(double));
    form = (double *)malloc(2 * W * sizeof(double));
    if (!A || !tx || !zero || !parent || !topar || !is_tree || !w || !b || !shift || !form) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }

    /* Integer basis of the translations that close up around every vertex. */
    geomlib_fq_dsu_build(pairs, np, sidx, zero, zero, parent, topar, nsvert, is_tree);
    for (j = 0; j < np; ++j) {
        tx[j] = 1.0;
        geomlib_fq_dsu_build(pairs, np, sidx, tx, zero, parent, topar, nsvert, NULL);
        for (i = 0, row = 0; i < np; ++i)
            for (e = 0; e < 2; ++e) {
                if (is_tree[2 * i + (size_t)e]) continue;
                geomlib_fq_dsu_constraint_xforms(pairs, sidx, i, e, tx, zero, parent, topar,
                                         &fx, &fy, &req, &rx, &ry);
                A[row * np + j] = fx.x - req.x;
                ++row;
            }
        tx[j] = 0.0;
    }
    rc = fq_p4_nullspace(A, row, np, &B, &dim);
    if (rc != GEOMLIB_MESH_SUCCESS || dim != 2) goto done;

    /* shift[a][v]: how far the copies of a vertex lie apart for period a. */
    for (a = 0; a < 2; ++a) {
        for (i = 0; i < np; ++i) tx[i] = (double)B[(size_t)a * np + i];
        geomlib_fq_dsu_build(pairs, np, sidx, tx, zero, parent, topar, nsvert, NULL);
        for (i = 0; i < V; ++i)
            if (sidx[i] >= 0) {
                geomlib_fq_dsu_find(parent, topar, sidx[i], &fx);
                shift[(size_t)a * V + i] = fx.x;
            }
    }

    /* Half cotangents of the angles at corners 0, 1 and 2, and the wanted area. */
    for (t = 0; t < T; ++t) {
        const uint32_t *c = &cut->indices[3 * t];
        geomlib_vec3 p0 = cut->vertices[c[0]];
        geomlib_vec3 e1 = geomlib_vec3_sub(cut->vertices[c[1]], p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(cut->vertices[c[2]], p0);
        double d11 = geomlib_vec3_dot(e1, e1), d12 = geomlib_vec3_dot(e1, e2);
        double d22 = geomlib_vec3_dot(e2, e2);
        double twice = geomlib_vec3_length(geomlib_vec3_cross(e1, e2));
        if (!(twice > 1e-20)) goto done;
        w[t] = 0.5 * d12 / twice;
        w[T + t] = 0.5 * (d11 - d12) / twice;
        w[2 * T + t] = 0.5 * (d22 - d12) / twice;
        area += 0.5 * twice;
    }
    /* Every unit cell becomes 2x2 quads. */
    want = 0.25 * area / (quad * quad);
    if (!(want > 0.0) || !(want < 1e6)) goto done;

    /* Harmonic representative of each period. */
    for (a = 0; a < 2; ++a) {
        const double *s = shift + (size_t)a * V;
        memset(b, 0, W * sizeof(double));
        for (t = 0; t < T; ++t)
            for (e = 0; e < 3; ++e) {
                uint32_t p = cut->indices[3 * t + (size_t)(e + 1) % 3];
                uint32_t q = cut->indices[3 * t + (size_t)(e + 2) % 3];
                double flux = w[(size_t)e * T + t] * (s[q] - s[p]);
                b[orig[p]] += flux;
                b[orig[q]] -= flux;
            }
        if (geomlib_fq_vs_solve_direct(work, w, w + T, w + 2 * T, b, form + (size_t)a * W) !=
            GEOMLIB_SPARSE_SUCCESS) goto done;
    }
#define FQ_TORUS_FORM(a, c) (shift[(size_t)(a) * V + (c)] + form[(size_t)(a) * W + orig[c]])
    for (t = 0; t < T; ++t) {
        const uint32_t *c = &cut->indices[3 * t];
        double h[2][3];
        for (a = 0; a < 2; ++a)
            for (e = 0; e < 3; ++e) h[a][e] = FQ_TORUS_FORM(a, c[e]);
        for (a = 0; a < 2; ++a)
            for (a2 = 0; a2 < 2; ++a2)
                for (e = 0; e < 3; ++e)
                    M[a][a2] += w[(size_t)e * T + t] * (h[a][(e + 2) % 3] - h[a][(e + 1) % 3]) *
                                (h[a2][(e + 2) % 3] - h[a2][(e + 1) % 3]);
        wedge += 0.5 * ((h[0][1] - h[0][0]) * (h[1][2] - h[1][0]) -
                        (h[0][2] - h[0][0]) * (h[1][1] - h[1][0]));
    }
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
    if (!(M[0][0] > 0.0) || !(det > 1e-12 * M[0][0] * M[1][1]) || !(fabs(wedge) > 1e-6)) goto done;
    root = sqrt(det);
    side = wedge > 0.0 ? 1.0 : -1.0;

    /* Mean direction of the field against the gradient of the first form. */
    for (t = 0; t < T; ++t) {
        const uint32_t *c = &cut->indices[3 * t];
        geomlib_vec3 p0 = cut->vertices[c[0]];
        geomlib_vec3 e1 = geomlib_vec3_sub(cut->vertices[c[1]], p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(cut->vertices[c[2]], p0);
        double l1 = geomlib_vec3_length(e1), qx, qy, h1, h2, angle, size;
        if (!(l1 > 0.0)) continue;
        qx = geomlib_vec3_dot(e1, e2) / l1;
        qy = geomlib_vec3_length(geomlib_vec3_cross(e1, e2)) / l1;
        h1 = FQ_TORUS_FORM(0, c[1]) - FQ_TORUS_FORM(0, c[0]);
        h2 = FQ_TORUS_FORM(0, c[2]) - FQ_TORUS_FORM(0, c[0]);
        angle = 4.0 * (beta[t] - atan2(h2 * l1 - h1 * qx, h1 * qy));
        size = 0.5 * l1 * qy;
        align_re += size * cos(angle);
        align_im += size * sin(angle);
    }
    align = hypot(align_re, align_im) / area; /* 1: the field has one direction */

    /* n_u of about the right length, and n_v near the vector that completes it to a
     * square. In the coordinates X = (M00 x + M01 y) / sqrt(M00) and
     * Y = det y / sqrt(M00) the energy is the squared length and X points along the
     * gradient of the first form. A torus too thin for quads of the wanted size
     * gets smaller ones. */
    for (finer = 0; finer < 4 && !ncand; ++finer, want *= 2.0) {
        xmax = (int)ceil(1.2 * sqrt(want * M[1][1] / det));
        ymax = (int)ceil(1.2 * sqrt(want * M[0][0] / det));
        for (x = -xmax; x <= xmax; ++x)
            for (y = -ymax; y <= ymax; ++y) {
                double X = (M[0][0] * x + M[0][1] * y) / sqrt(M[0][0]);
                double Y = side * root * y / sqrt(M[0][0]);
                double vx, vy, phi, turn;
                int dx, dy;
                len2 = X * X + Y * Y;
                if (len2 < 0.5 * want - 1.0 || len2 > 1.44 * want + 1.0 || len2 <= 0.0) continue;
                phi = atan2(Y, X);
                turn = align - (align_re * cos(4.0 * phi) + align_im * sin(4.0 * phi)) / area;
                /* (-Y, X) scaled to the wanted area, back in period coordinates. */
                vy = side * (X * want / len2) * sqrt(M[0][0]) / root;
                vx = ((-Y * want / len2) * sqrt(M[0][0]) - M[0][1] * vy) / M[0][0];
                for (dx = 0; dx < 2; ++dx)
                    for (dy = 0; dy < 2; ++dy) {
                        fq_torus_cand c;
                        double got, energy, off;
                        int k;
                        c.n[0] = x; c.n[1] = y;
                        c.n[2] = (int)floor(vx) + dx; c.n[3] = (int)floor(vy) + dy;
                        got = wedge * ((double)x * c.n[3] - (double)y * c.n[2]);
                        if (got < 0.5 * want || got > 2.0 * want) continue;
                        /* A loop of one cell, two quads, would use edges twice. */
                        k = (int)fabs(floor((double)x * c.n[3] - (double)y * c.n[2] + 0.5));
                        if (k < 1 || (x % k == 0 && y % k == 0) || (c.n[2] % k == 0 && c.n[3] % k == 0)) continue;
                        energy = len2 + M[0][0] * c.n[2] * c.n[2] + 2.0 * M[0][1] * c.n[2] * c.n[3] +
                                 M[1][1] * c.n[3] * c.n[3];
                        off = log(got / want);
                        c.cost = (0.5 * energy / got - 1.0) + off * off + 0.25 * turn;
                        for (k = ncand; k > 0 && fq_torus_cand_cmp(&c, &best[k - 1]) < 0; --k)
                            best[k] = best[k - 1];
                        best[k] = c;
                        if (ncand < FQ_TORUS_MAX_CAND) ++ncand;
                    }
            }
    }
    if (!ncand) goto done;

    *alt_tx = (double *)malloc((size_t)ncand * np * sizeof(double));
    *alt_ty = (double *)malloc((size_t)ncand * np * sizeof(double));
    if (!*alt_tx || !*alt_ty) {
        free(*alt_tx); free(*alt_ty);
        *alt_tx = *alt_ty = NULL;
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (j = 0; j < (size_t)ncand; ++j)
        for (i = 0; i < np; ++i) {
            (*alt_tx)[j * np + i] = (double)best[j].n[0] * B[i] + (double)best[j].n[1] * B[np + i];
            (*alt_ty)[j * np + i] = (double)best[j].n[2] * B[i] + (double)best[j].n[3] * B[np + i];
        }
    memcpy(ptx, *alt_tx, np * sizeof(double));
    memcpy(pty, *alt_ty, np * sizeof(double));
    /* The offset keeps grid points off the mesh edges of symmetric inputs. */
    for (i = 0; i < V; ++i) {
        double h0 = FQ_TORUS_FORM(0, i), h1 = FQ_TORUS_FORM(1, i);
        lscm->uvs[i].x = (float)(best[0].n[0] * h0 + best[0].n[1] * h1 + 0.1370);
        lscm->uvs[i].y = (float)(best[0].n[2] * h0 + best[0].n[3] * h1 + 0.2110);
    }
#undef FQ_TORUS_FORM
    *n_alt = ncand;
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: torus translations u=(%d,%d) v=(%d,%d) cells=%.0f wanted=%.1f cost=%.4f align=%.2f flips=%zu\n",
                best[0].n[0], best[0].n[1], best[0].n[2], best[0].n[3],
                wedge * ((double)best[0].n[0] * best[0].n[3] - (double)best[0].n[1] * best[0].n[2]),
                want, best[0].cost, align, geomlib_fq_uv_flip_count(lscm, cut));

done:
    free(A); free(tx); free(zero); free(parent); free(topar); free(is_tree);
    free(w); free(b); free(shift); free(form); free(B);
    return rc;
}

int geomlib_fq_p4_init_candidate(const geomlib_trimesh *cut,
                                const geomlib_uv_coords *lscm,
                                const geomlib_trimesh *work,
                                const int32_t *cones,
                                const uint32_t *orig,
                                const fq_seam_pair *pairs, size_t np,
                                const int *sidx, const uint32_t *sverts,
                                size_t nsvert, int pin0, int pin1,
                                const double *ptx, const double *pty,
                                int *parent, fq_xform *topar,
                                fq_xform *storoot, int *sroot,
                                int *rcnt, double *repx, double *repy,
                                uint8_t *rpin, uint8_t *cone_rep,
                                uint8_t *pin_kind,
                                double *wx, double *wy)
{
    size_t V = cut->vertex_count, s, i, ii;
    int e;
    int *pin_node = NULL;
    double *pin_vx = NULL, *pin_vy = NULL;
    size_t npin = 0;

    if (!nsvert) return GEOMLIB_MESH_SUCCESS;
    memset(rcnt, 0, nsvert * sizeof(int));
    memset(repx, 0, nsvert * sizeof(double));
    memset(repy, 0, nsvert * sizeof(double));
    memset(rpin, 0, nsvert);
    memset(cone_rep, 0, nsvert);
    memset(pin_kind, 0, nsvert);
    pin_node = (int *)malloc(nsvert * sizeof(int));
    pin_vx = (double *)malloc(nsvert * sizeof(double));
    pin_vy = (double *)malloc(nsvert * sizeof(double));
    if (!pin_node || !pin_vx || !pin_vy) {
        free(pin_node); free(pin_vx); free(pin_vy);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
    for (ii = 0; ii < np; ++ii) {
        for (e = 0; e < 2; ++e) {
            fq_xform fx, fy, req;
            int rx, ry;
            geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii, e, ptx, pty,
                                     parent, topar, &fx, &fy, &req, &rx, &ry);
            if (fx.m != req.m && npin < nsvert) {
                double a1, b1, c1, d1, a2, b2, c2, d2, det, rhsx, rhsy, ux, uy;
                geomlib_fq_rot_matrix(fx.m, &a1, &b1, &c1, &d1);
                geomlib_fq_rot_matrix(req.m, &a2, &b2, &c2, &d2);
                a1 -= a2; b1 -= b2; c1 -= c2; d1 -= d2;
                rhsx = req.x - fx.x; rhsy = req.y - fx.y;
                det = a1 * d1 - b1 * c1;
                if (fabs(det) > 1e-12) {
                    ux = (rhsx * d1 - rhsy * b1) / det;
                    uy = (a1 * rhsy - c1 * rhsx) / det;
                    pin_node[npin] = rx;
                    pin_vx[npin] = ux; pin_vy[npin] = uy;
                    ++npin;
                }
            }
        }
    }
    for (s = 0; s < nsvert; ++s) {
        double vx, vy;
        sroot[s] = geomlib_fq_dsu_find(parent, topar, (int)s, &storoot[s]);
        geomlib_fq_xf_apply(geomlib_fq_xf_inv(storoot[s]),
                    (double)lscm->uvs[sverts[s]].x,
                    (double)lscm->uvs[sverts[s]].y, &vx, &vy);
        rcnt[sroot[s]]++;
    }
    for (s = 0; s < nsvert; ++s)
        if (rcnt[s] > 0) {
            repx[s] = (double)lscm->uvs[sverts[s]].x;
            repy[s] = (double)lscm->uvs[sverts[s]].y;
        }
    for (s = 0; s < npin; ++s) {
        int nd = pin_node[s];
        int r = sroot[nd];
        double vx, vy;
        geomlib_fq_xf_apply(geomlib_fq_xf_inv(storoot[nd]), pin_vx[s], pin_vy[s], &vx, &vy);
        repx[r] = vx; repy[r] = vy; rpin[r] = 1;
        pin_kind[r] = 1;
    }
    if (cones) {
        for (s = 0; s < nsvert; ++s) {
            uint32_t ov = orig[sverts[s]];
            if (ov < work->vertex_count && cones[ov] != 0) {
                int r = sroot[s];
                if (!rpin[r]) {
                    repx[r] = floor(repx[r] + 0.5);
                    repy[r] = floor(repy[r] + 0.5);
                    rpin[r] = 1;
                    cone_rep[r] = 1;
                }
            }
        }
    }
    {
        uint32_t anchors[2];
        int ai;
        anchors[0] = (uint32_t)pin0;
        anchors[1] = (uint32_t)pin1;
        for (ai = 0; ai < 2; ++ai) {
            uint32_t av = anchors[ai];
            if ((size_t)av < V && sidx[av] >= 0) {
                int sidxa = sidx[av];
                int r = sroot[sidxa];
                if (!rpin[r]) {
                    double vx, vy;
                    geomlib_fq_xf_apply(geomlib_fq_xf_inv(storoot[sidxa]),
                                (double)lscm->uvs[av].x,
                                (double)lscm->uvs[av].y, &vx, &vy);
                    repx[r] = vx; repy[r] = vy; rpin[r] = 1;
                }
            }
        }
    }
    for (i = 0; i < V; ++i) {
        wx[i] = (double)lscm->uvs[i].x;
        wy[i] = (double)lscm->uvs[i].y;
    }
    for (s = 0; s < nsvert; ++s) {
        double ox, oy;
        geomlib_fq_xf_apply(storoot[s], repx[sroot[s]], repy[sroot[s]], &ox, &oy);
        wx[sverts[s]] = ox; wy[sverts[s]] = oy;
    }
    free(pin_node); free(pin_vx); free(pin_vy);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_fq_p4_reduced_solve(const geomlib_trimesh *cut, size_t nsvert,
                               const int *sidx, const uint32_t *sverts,
                               const int *sroot, const fq_xform *storoot,
                               const uint8_t *rpin, const uint8_t *pin_kind,
                               const uint32_t *orig, size_t norig,
                               double *repx, double *repy,
                               double *wx, double *wy,
                               const int32_t *metric_cones, int *winding_mismatch)
{
    size_t V = cut->vertex_count, T = cut->triangle_count;
    size_t v, t, s;
    int *root_var = NULL, *vvar = NULL;
    int8_t *vm = NULL;
    double *vox = NULL, *voy = NULL, *fx = NULL, *fy = NULL;
    double *z = NULL, *uvx = NULL, *uvy = NULL;
    double *t00 = NULL, *t01 = NULL, *t10 = NULL, *t11 = NULL, *tarea = NULL;
    uint8_t *pin_mask = NULL;
    double *pin_tx = NULL, *pin_ty = NULL;
    fq_p4_ctx ctx;
    size_t nvar = 0;
    int verbose = getenv("FQ_DEBUG") != NULL;
    double E = 1e300, mind = 0.0;
    size_t flips = 0;
    int ok = 0;

    memset(&ctx, 0, sizeof(ctx));
    root_var = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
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
    if (!root_var || !vvar || !vm || !vox || !voy || !fx || !fy ||
        !uvx || !uvy || !t00 || !t01 || !t10 || !t11 || !tarea)
        goto cleanup;

    size_t npin = 0;
    if (winding_mismatch) *winding_mismatch = 0;
    for (s = 0; s < nsvert; ++s) root_var[s] = -1;
    for (s = 0; s < nsvert; ++s) {
        int r = sroot[s];
        int fixed = rpin[r] != 0 && (!pin_kind || pin_kind[r] == 1);
        if (!fixed && root_var[r] < 0) root_var[r] = (int)nvar++;
        if (verbose && fixed && (size_t)r == s)
            fprintf(stderr, "fq: P4 fixed root=%d kind=%d pin=%d\n", r, (int)(pin_kind ? pin_kind[r] : 0), (int)rpin[r]);
    }
    for (v = 0; v < V; ++v) {
        if (sidx[v] >= 0) {
            int sl = sidx[v];
            int r = sroot[sl];
            if (root_var[r] >= 0) {
                vvar[v] = root_var[r];
                vm[v] = (int8_t)(storoot[sl].m & 3);
                vox[v] = storoot[sl].x;
                voy[v] = storoot[sl].y;
            } else {
                vvar[v] = -1;
                geomlib_fq_xf_apply(storoot[sl], repx[r], repy[r], &fx[v], &fy[v]);
            }
        } else {
            vvar[v] = (int)nvar++;
            vm[v] = 0;
            vox[v] = 0.0;
            voy[v] = 0.0;
        }
    }
    z = (double *)calloc((nvar ? 2 * nvar : 1), sizeof(double));
    if (!z) goto cleanup;
    for (s = 0; s < nsvert; ++s) {
        if (root_var[s] >= 0) {
            size_t rv = (size_t)root_var[s];
            z[2 * rv] = repx[s];
            z[2 * rv + 1] = repy[s];
        }
    }
    for (v = 0; v < V; ++v) {
        if (sidx[v] < 0 && vvar[v] >= 0) {
            size_t vi = (size_t)vvar[v];
            z[2 * vi] = wx[v];
            z[2 * vi + 1] = wy[v];
        }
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
    ctx.cut = cut; ctx.V = V; ctx.T = T; ctx.nvar = nvar;
    ctx.vvar = vvar; ctx.vm = vm;
    ctx.vox = vox; ctx.voy = voy;
    ctx.fx = fx; ctx.fy = fy;
    ctx.uvx = uvx; ctx.uvy = uvy;
    ctx.t00 = t00; ctx.t01 = t01; ctx.t10 = t10; ctx.t11 = t11;
    ctx.tarea = tarea;
    ctx.pin_mask = pin_mask; ctx.pin_tx = pin_tx; ctx.pin_ty = pin_ty;
    ctx.pinw = 0.0;

    E = fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, 1.0, 1.0, &mind, &flips);
    {
        size_t flips_start = flips;
        if (verbose) {
            double md = 0.0;
            size_t nfree_r = 0, nfix_r = 0, nseam = 0, nint = 0;
            for (s = 0; s < nsvert; ++s) {
                if (sroot[s] == (int)s) {
                    if (root_var[s] >= 0) ++nfree_r; else ++nfix_r;
                }
                if (sidx[sverts[s]] >= 0) ++nseam;
            }
            for (v = 0; v < V; ++v) if (sidx[v] < 0) ++nint;
            fq_p4_uv(&ctx, z);
            for (v = 0; v < V; ++v) {
                double dd = fabs(uvx[v] - wx[v]) + fabs(uvy[v] - wy[v]);
                if (dd > md) md = dd;
            }
            fprintf(stderr, "fq: P4 map nvar=%zu free_r=%zu fix_r=%zu nseam=%zu nint=%zu uvdx=%.3g\n",
                    nvar, nfree_r, nfix_r, nseam, nint, md);
            for (s = 0; s < nsvert; ++s) {
                int r;
                if (sroot[s] != (int)s) continue;
                r = (int)s;
                fprintf(stderr, "fq: P4 root=%d %s%d:", r, root_var[r] >= 0 ? "free" : "fixed", (int)(pin_kind ? pin_kind[r] : 0));
                {
                    size_t s9;
                    for (s9 = 0; s9 < nsvert; ++s9)
                        if (sroot[s9] == r) fprintf(stderr, " %u", sverts[s9]);
                }
                fprintf(stderr, "\n");
            }
        }
        if (verbose)
            fprintf(stderr, "fq: P4 reduced nvar=%zu flips_start=%zu mindet=%.5g\n",
                    nvar, flips, mind);
        double wdir = 1.0, scale = 1.0;
        if (nvar > 0) {
            double mu = 1.0, margin = 0.05, previous_C = -1.0;
            int st, maxst = 40;
            if (flips > 0)
                fq_p4_lbfgs(&ctx, z, 0.0, 0.0, 1.0, wdir, 2000, 1e-3, verbose,
                            &E, &mind, &flips);
            {
                size_t t9, nc = 0;
                double *pos = (double *)malloc((T ? T : 1) * sizeof(double));
                if (pos) {
                    fq_p4_uv(&ctx, z);
                    for (t9 = 0; t9 < T; ++t9) {
                        uint32_t a9, b9, c9;
                        double dd;
                        if (tarea[t9] <= 0.0) continue;
                        a9 = cut->indices[3 * t9];
                        b9 = cut->indices[3 * t9 + 1];
                        c9 = cut->indices[3 * t9 + 2];
                        dd = (uvx[b9] - uvx[a9]) * (uvy[c9] - uvy[a9]) -
                             (uvx[c9] - uvx[a9]) * (uvy[b9] - uvy[a9]);
                        if (dd > 0.0) pos[nc++] = dd;
                    }
                    if (nc > 0) {
                        size_t mid = nc / 2, ii, jj;
                        /* quickselect-free insertion sort is fine for <= ~4000 */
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
            for (st = 0; st < maxst && flips > 0; ++st) {
                double dn = mind / scale;
                double C = -dn + margin * fmax(0.01, fabs(dn));
                double previous_E = E, previous_min = mind;
                if (C <= 0.0) C = fmax(C, 1e-4);
                fq_p4_lbfgs(&ctx, z, mu, C, scale, wdir, 600, 1e-9, verbose,
                            &E, &mind, &flips);
                if (verbose)
                    fprintf(stderr, "fq: P4 bar%d C=%.4g mu=%.3g flips=%zu mindet=%.4g E=%.6g\n",
                            st, C, mu, flips, mind, E);
                /* Once the margin reaches its floor, an unchanged solve
                 * would repeat the same barrier problem. */
                if (margin == 1e-4 && C == previous_C &&
                    E == previous_E && mind == previous_min) break;
                previous_C = C;
                margin *= 0.5;
                if (margin < 1e-4) margin = 1e-4;
            }
        }
        if (flips == 0 && orig && norig > 0) {
            double *ang = (double *)calloc(V ? V : 1, sizeof(double));
            double *oang = (double *)calloc(norig, sizeof(double));
            uint8_t *odone = (uint8_t *)calloc(norig, 1);
            int *root_done = NULL;
            /* A retry must pass the angle check even under memory pressure. */
            if (winding_mismatch) *winding_mismatch = 1;
            if (ang && oang && odone) {
                uint32_t *olist = (uint32_t *)malloc((V ? V : 1) * sizeof(uint32_t));
                root_done = (int *)calloc(nsvert ? nsvert : 1, sizeof(int));
                if (olist && root_done) {
                    size_t t9, v9;
                    if (winding_mismatch) *winding_mismatch = 0;
                    fq_p4_uv(&ctx, z);
                    for (t9 = 0; t9 < T; ++t9) {
                        uint32_t iv[3];
                        double p[3][2];
                        int m;
                        for (m = 0; m < 3; ++m) {
                            iv[m] = cut->indices[3 * t9 + (size_t)m];
                            p[m][0] = uvx[iv[m]];
                            p[m][1] = uvy[iv[m]];
                        }
                        for (m = 0; m < 3; ++m) {
                            double ax = p[(m + 1) % 3][0] - p[m][0];
                            double ay = p[(m + 1) % 3][1] - p[m][1];
                            double bx = p[(m + 2) % 3][0] - p[m][0];
                            double by = p[(m + 2) % 3][1] - p[m][1];
                            double cr = ax * by - ay * bx;
                            double dt = ax * bx + ay * by;
                            double a = atan2(fabs(cr), dt);
                            if (!isfinite(a)) a = 0.0;
                            ang[iv[m]] += a;
                        }
                    }
                    for (v9 = 0; v9 < V; ++v9) {
                        uint32_t ov = orig[v9];
                        if ((size_t)ov >= norig) continue;
                        oang[ov] += ang[v9];
                        if (sidx[v9] >= 0 && pin_mask && pin_mask[v9]) {
                            int r9 = sroot[sidx[v9]];
                            if (r9 >= 0 && (size_t)r9 < nsvert) root_done[r9] = 1;
                        }
                    }
                    for (v9 = 0; v9 < V; ++v9) {
                        uint32_t ov = orig[v9];
                        double units, defect;
                        if ((size_t)ov >= norig || odone[ov]) continue;
                        odone[ov] = 1;
                        units = oang[ov] / (0.5 * 3.14159265358979323846);
                        defect = 4.0 - units;
                        /* A full turn can move from a cone to a regular
                         * vertex while the total angle stays unchanged. */
                        if (winding_mismatch) {
                            double expected = metric_cones ? 4.0 - metric_cones[ov] : 5.0;
                            if (units > expected + 0.5 ||
                                (metric_cones && units < expected - 0.5)) {
                                *winding_mismatch = 1;
                                if (verbose)
                                    fprintf(stderr, "fq: winding mismatch vertex=%u quarter_turns=%.4g target=%.4g cone=%d\n",
                                            ov, units, expected,
                                            metric_cones ? metric_cones[ov] : 0);
                                break;
                            }
                            continue;
                        }
                        if (!(defect < -1.5)) continue;
                        {
                            size_t nlist = 0, li;
                            for (li = 0; li < V; ++li)
                                if (orig[li] == ov) olist[nlist++] = (uint32_t)li;
                            for (li = 0; li < nlist; ++li) {
                                size_t vv = (size_t)olist[li];
                                if (sidx[vv] >= 0) {
                                    int r9 = sroot[sidx[vv]];
                                    if (r9 >= 0 && (size_t)r9 < nsvert) {
                                        if (root_done[r9]) continue;
                                        root_done[r9] = 1;
                                    } else continue;
                                } else if (pin_mask && pin_mask[vv]) {
                                    continue;
                                }
                                if (!pin_mask) {
                                    pin_mask = (uint8_t *)calloc(V ? V : 1, 1);
                                    pin_tx = (double *)calloc(V ? V : 1, sizeof(double));
                                    pin_ty = (double *)calloc(V ? V : 1, sizeof(double));
                                }
                                if (!pin_mask || !pin_tx || !pin_ty) break;
                                if (pin_mask[vv]) continue;
                                pin_mask[vv] = 1;
                                pin_tx[vv] = floor(uvx[vv] * 2.0 + 0.5) * 0.5;
                                pin_ty[vv] = floor(uvy[vv] * 2.0 + 0.5) * 0.5;
                                ++npin;
                                if (verbose)
                                    fprintf(stderr,
                                            "fq: PB branch-pin v=%zu defect=%.3g uv=(%.4f,%.4f)->(%.3f,%.3f)\n",
                                            vv, defect, uvx[vv], uvy[vv],
                                            pin_tx[vv], pin_ty[vv]);
                            }
                        }
                    }
                }
                free(olist);
            }
            free(ang);
            free(oang);
            free(odone);
            free(root_done);
            ctx.pin_mask = pin_mask;
            ctx.pin_tx = pin_tx;
            ctx.pin_ty = pin_ty;
        }
        if (npin > 0 && flips == 0) {
            int sidx_st;
            double pw = 1e-4;
            double smu = 1e-3;
            for (sidx_st = 0; sidx_st < 14; ++sidx_st) {
                ctx.pinw = pw;
                fq_p4_lbfgs(&ctx, z, smu, 0.0, scale, wdir, 800, 1e-9, verbose,
                            &E, &mind, &flips);
                if (verbose)
                    fprintf(stderr, "fq: P4 snap stage=%d pw=%.3g flips=%zu mindet=%.5g E=%.6g\n",
                            sidx_st, pw, flips, mind, E);
                if (flips > 0) break;
                pw *= 8.0;
            }
            if (flips == 0) {
                size_t pv;
                for (pv = 0; pv < V; ++pv) {
                    if (!pin_mask[pv]) continue;
                    if (vvar[pv] >= 0) {
                        size_t vi = (size_t)vvar[pv];
                        double lx = pin_tx[pv] - vox[pv];
                        double ly = pin_ty[pv] - voy[pv];
                        fq_rot_vec((4 - (int)vm[pv]) & 3, &lx, &ly);
                        z[2 * vi] = lx;
                        z[2 * vi + 1] = ly;
                    }
                }
                fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, 1.0, wdir, &mind, &flips);
                if (verbose)
                    fprintf(stderr, "fq: P4 snap final flips=%zu mindet=%.5g\n", flips, mind);
            }
            ctx.pinw = 0.0;
        }
        if (verbose)
            fprintf(stderr, "fq: P4 reduced flips %zu -> %zu mindet=%.5g E=%.6g\n",
                    flips_start, flips, mind, E);
    }
    for (s = 0; s < nsvert; ++s) {
        if (root_var[s] >= 0) {
            size_t rv = (size_t)root_var[s];
            repx[s] = z[2 * rv];
            repy[s] = z[2 * rv + 1];
        }
    }
    for (v = 0; v < V; ++v) {
        if (sidx[v] < 0 && vvar[v] >= 0) {
            size_t vi = (size_t)vvar[v];
            wx[v] = z[2 * vi];
            wy[v] = z[2 * vi + 1];
        }
    }
    for (s = 0; s < nsvert; ++s) {
        uint32_t sv = sverts[s];
        double ox, oy;
        geomlib_fq_xf_apply(storoot[s], repx[sroot[s]], repy[sroot[s]], &ox, &oy);
        wx[sv] = ox;
        wy[sv] = oy;
    }
    ok = 1;
cleanup:
    free(root_var); free(vvar); free(vm);
    free(vox); free(voy); free(fx); free(fy);
    free(z); free(uvx); free(uvy);
    free(t00); free(t01); free(t10); free(t11); free(tarea);
    free(pin_mask); free(pin_tx); free(pin_ty);
    return ok ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_MEMORY;
}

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
