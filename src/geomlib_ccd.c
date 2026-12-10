/*
 * geomlib - continuous collision detection.
 *
 * Clean-room implementation from:
 *  - X. Provot, "Collision and self-collision handling in cloth model
 *    dedicated to design garments", GI 1997 (coplanarity cubic).
 *  - B. Wang, Z. Ferguson, T. Schneider, X. Jiang, M. Attene, D. Panozzo,
 *    "A Large-scale Benchmark and an Inclusion-based Algorithm for Continuous
 *    Collision Detection", ACM TOG 2021 (multilinear inclusion functions,
 *    conservative box subdivision ordered by time).
 *  - B. Mirtich, "Impulse-based dynamic simulation of rigid body systems",
 *    PhD thesis 1996; X. Zhang, S. Redon, M. Lee, Y. J. Kim, "Continuous
 *    collision detection for articulated models using Taylor models and
 *    temporal culling", SIGGRAPH 2007 (conservative advancement bound).
 */
#include "geomlib/geomlib_ccd.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef geomlib_vec3d v3;

static v3 mk(double x, double y, double z) { v3 r; r.x = x; r.y = y; r.z = z; return r; }
static v3 add(v3 a, v3 b) { return mk(a.x + b.x, a.y + b.y, a.z + b.z); }
static v3 sub(v3 a, v3 b) { return mk(a.x - b.x, a.y - b.y, a.z - b.z); }
static v3 scl(v3 a, double s) { return mk(a.x * s, a.y * s, a.z * s); }
static double dot(v3 a, v3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static v3 crs(v3 a, v3 b) { return mk(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
static double len(v3 a) { return sqrt(dot(a, a)); }

void geomlib_ccd_options_default(geomlib_ccd_options *opt) {
    if (!opt) return;
    opt->thickness = 0.0;
    opt->time_tolerance = 1e-6;
    opt->distance_tolerance = 1e-6;
    opt->max_iterations = 1000000;
}

static geomlib_ccd_options resolve_opts(const geomlib_ccd_options *o) {
    geomlib_ccd_options r;
    geomlib_ccd_options_default(&r);
    if (o) {
        if (o->thickness > 0.0) r.thickness = o->thickness;
        if (o->time_tolerance > 0.0) r.time_tolerance = o->time_tolerance;
        if (o->distance_tolerance > 0.0) r.distance_tolerance = o->distance_tolerance;
        if (o->max_iterations > 0) r.max_iterations = o->max_iterations;
    }
    return r;
}

/* ------------------------------------------------------------------------ */
/* Coplanarity cubic in Bernstein form                                       */
/* ------------------------------------------------------------------------ */

static double det3(v3 a, v3 b, v3 c) { return dot(a, crs(b, c)); }

int geomlib_ccd_coplanarity_intervals(const geomlib_vec3d x0[4], const geomlib_vec3d x1[4],
                                      double tol, double (*iv)[2], int max_iv) {
    double bz[4] = {0, 0, 0, 0}, L = 0.0, eps;
    v3 e[2][3];
    int s, i, n = 0;
    struct { double lo, hi, c[4]; } stk[128];
    int sp = 0;
    if (!x0 || !x1 || !iv || max_iv <= 0) return GEOMLIB_CCD_ERROR_INVALID;
    if (!(tol > 0.0)) tol = 1e-6;
    for (s = 0; s < 2; ++s)
        for (i = 0; i < 3; ++i) {
            const v3 *x = s ? x1 : x0;
            e[s][i] = sub(x[i + 1], x[0]);
            if (len(e[s][i]) > L) L = len(e[s][i]);
        }
    /* Bernstein coefficient k = mean of det over assignments with k ones. */
    for (s = 0; s < 8; ++s) {
        int s0 = s & 1, s1 = (s >> 1) & 1, s2 = (s >> 2) & 1, k = s0 + s1 + s2;
        static const double cnt[4] = {1, 3, 3, 1};
        bz[k] += det3(e[s0][0], e[s1][1], e[s2][2]) / cnt[k];
    }
    eps = 1e-12 * L * L * L + DBL_MIN;
    stk[0].lo = 0.0; stk[0].hi = 1.0;
    memcpy(stk[0].c, bz, sizeof(bz));
    sp = 1;
    while (sp > 0) {
        double lo, hi, c[4];
        int pos = 0, neg = 0, small = 1;
        --sp;
        lo = stk[sp].lo; hi = stk[sp].hi;
        memcpy(c, stk[sp].c, sizeof(c));
        for (i = 0; i < 4; ++i) {
            if (c[i] > eps) pos = 1;
            else if (c[i] < -eps) neg = 1;
            if (fabs(c[i]) > eps) small = 0;
        }
        if ((pos && !neg && c[0] > eps && c[1] > eps && c[2] > eps && c[3] > eps) ||
            (neg && !pos && c[0] < -eps && c[1] < -eps && c[2] < -eps && c[3] < -eps))
            continue; /* strictly one sign: no root */
        if (small || hi - lo <= tol || sp + 2 > 128) {
            if (n > 0 && iv[n - 1][1] >= lo) {
                if (hi > iv[n - 1][1]) iv[n - 1][1] = hi;
            } else if (n < max_iv) {
                iv[n][0] = lo; iv[n][1] = hi; ++n;
            } else {
                iv[n - 1][1] = hi;
            }
            continue;
        }
        {
            /* de Casteljau at 1/2 */
            double a01 = 0.5 * (c[0] + c[1]), a12 = 0.5 * (c[1] + c[2]), a23 = 0.5 * (c[2] + c[3]);
            double b012 = 0.5 * (a01 + a12), b123 = 0.5 * (a12 + a23), m = 0.5 * (b012 + b123);
            double mid = 0.5 * (lo + hi);
            /* push right then left so left is processed first */
            stk[sp].lo = mid; stk[sp].hi = hi;
            stk[sp].c[0] = m; stk[sp].c[1] = b123; stk[sp].c[2] = a23; stk[sp].c[3] = c[3];
            ++sp;
            stk[sp].lo = lo; stk[sp].hi = mid;
            stk[sp].c[0] = c[0]; stk[sp].c[1] = a01; stk[sp].c[2] = b012; stk[sp].c[3] = m;
            ++sp;
        }
    }
    return n;
}

/* ------------------------------------------------------------------------ */
/* Inclusion-based root finding over (t, u, v)                               */
/* ------------------------------------------------------------------------ */

typedef struct { double t0, t1, u0, u1, v0, v1; int depth; } box;

typedef struct {
    box *a;
    size_t n, cap;
} heap;

static int box_before(const box *x, const box *y) {
    return x->t0 < y->t0 || (x->t0 == y->t0 && x->depth > y->depth);
}

static int heap_push(heap *h, box b) {
    size_t i;
    if (h->n == h->cap) {
        size_t nc = h->cap ? h->cap * 2 : 64;
        box *na = (box *)realloc(h->a, nc * sizeof(box));
        if (!na) return 0;
        h->a = na;
        h->cap = nc;
    }
    i = h->n++;
    h->a[i] = b;
    while (i > 0) {
        size_t p = (i - 1) / 2;
        if (!box_before(&h->a[i], &h->a[p])) break;
        { box t = h->a[i]; h->a[i] = h->a[p]; h->a[p] = t; }
        i = p;
    }
    return 1;
}

static box heap_pop(heap *h) {
    box top = h->a[0];
    size_t i = 0;
    h->a[0] = h->a[--h->n];
    for (;;) {
        size_t l = 2 * i + 1, r = l + 1, m = i;
        if (l < h->n && box_before(&h->a[l], &h->a[m])) m = l;
        if (r < h->n && box_before(&h->a[r], &h->a[m])) m = r;
        if (m == i) break;
        { box t = h->a[i]; h->a[i] = h->a[m]; h->a[m] = t; }
        i = m;
    }
    return top;
}

typedef struct {
    v3 x0[4], d[4]; /* x(t) = x0 + t d */
    int ee;         /* 0: vertex-face, 1: edge-edge */
} prim;

static v3 prim_F(const prim *P, double t, double u, double v) {
    v3 x[4];
    int i;
    for (i = 0; i < 4; ++i) x[i] = add(P->x0[i], scl(P->d[i], t));
    if (!P->ee) /* p - (a + u(b-a) + v(c-a)) */
        return sub(sub(sub(x[0], x[1]), scl(sub(x[2], x[1]), u)), scl(sub(x[3], x[1]), v));
    /* (a0 + u(a1-a0)) - (b0 + v(b1-b0)) */
    return sub(add(x[0], scl(sub(x[1], x[0]), u)), add(x[2], scl(sub(x[3], x[2]), v)));
}

/* Does the range of F over the box meet the cube [-r, r]^3? F is multilinear
 * in (t, u, v), so the 8 corners give its exact range. */
static int box_may_hit(const prim *P, const box *b, double r) {
    double lo[3] = {DBL_MAX, DBL_MAX, DBL_MAX}, hi[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    int c, k;
    for (c = 0; c < 8; ++c) {
        v3 f = prim_F(P, (c & 1) ? b->t1 : b->t0, (c & 2) ? b->u1 : b->u0, (c & 4) ? b->v1 : b->v0);
        double fv[3];
        fv[0] = f.x; fv[1] = f.y; fv[2] = f.z;
        for (k = 0; k < 3; ++k) {
            if (fv[k] < lo[k]) lo[k] = fv[k];
            if (fv[k] > hi[k]) hi[k] = fv[k];
        }
    }
    for (k = 0; k < 3; ++k)
        if (lo[k] > r || hi[k] < -r) return 0;
    return 1;
}

/* Certificate: a point of the (u, v) domain at time t1 within the cube,
 * which proves a contact exists no later than t1. Projected onto the
 * triangle domain for vertex-face. */
static int certified(const prim *P, const box *b, double r) {
    double u = 0.5 * (b->u0 + b->u1), v = 0.5 * (b->v0 + b->v1);
    v3 f;
    if (!P->ee && u + v > 1.0) { double s = 1.0 / (u + v); u *= s; v *= s; }
    f = prim_F(P, b->t1, u, v);
    return fabs(f.x) <= r && fabs(f.y) <= r && fabs(f.z) <= r;
}

/* Earliest root of |F|_inf <= thickness for t in the given intervals, no later
 * than t_max. Returns 1/0/error. */
static int inclusion_toi(const v3 x0[4], const v3 x1[4], int ee, const geomlib_ccd_options *opt,
                         double t_max, double *toi) {
    prim P;
    heap h;
    double iv[16][2], scale = 0.0, eps, r, Lu = 0.0, Lv = 0.0, Lt = 0.0;
    int niv, i, s, result = GEOMLIB_CCD_NO_HIT;
    long it = 0;
    P.ee = ee;
    for (i = 0; i < 4; ++i) {
        P.x0[i] = x0[i];
        P.d[i] = sub(x1[i], x0[i]);
        scale = fmax(scale, fmax(fabs(x0[i].x), fmax(fabs(x0[i].y), fabs(x0[i].z))));
        scale = fmax(scale, fmax(fabs(x1[i].x), fmax(fabs(x1[i].y), fabs(x1[i].z))));
    }
    for (s = 0; s < 2; ++s) {
        const v3 *x = s ? x1 : x0;
        if (!ee) {
            Lu = fmax(Lu, len(sub(x[2], x[1])));
            Lv = fmax(Lv, len(sub(x[3], x[1])));
        } else {
            Lu = fmax(Lu, len(sub(x[1], x[0])));
            Lv = fmax(Lv, len(sub(x[3], x[2])));
        }
    }
    for (i = 0; i < 4; ++i)
        for (s = 0; s < 4; ++s) Lt = fmax(Lt, len(sub(P.d[i], P.d[s])));
    Lt = 3.0 * Lt; /* bound on |dF/dt| over the unit (u, v) domain */
    eps = 1e-13 * (scale + 1.0) * 4.0;
    r = opt->thickness + eps;
    if (opt->thickness > 0.0) {
        niv = 1;
        iv[0][0] = 0.0; iv[0][1] = 1.0;
    } else {
        niv = geomlib_ccd_coplanarity_intervals(x0, x1, opt->time_tolerance, iv, 16);
        if (niv <= 0) return GEOMLIB_CCD_NO_HIT;
    }
    h.a = NULL; h.n = 0; h.cap = 0;
    for (i = 0; i < niv; ++i) {
        box b;
        if (iv[i][0] > t_max) break;
        b.t0 = iv[i][0]; b.t1 = iv[i][1];
        b.u0 = 0; b.u1 = 1; b.v0 = 0; b.v1 = 1; b.depth = 0;
        if (!heap_push(&h, b)) { free(h.a); return GEOMLIB_CCD_ERROR_MEMORY; }
    }
    while (h.n > 0) {
        box b = heap_pop(&h), c0, c1;
        double wt, cu, cv, ct;
        int cert, res;
        if (b.t0 > t_max) break;
        if (!ee && b.u0 + b.v0 > 1.0) continue;
        if (!box_may_hit(&P, &b, r)) continue;
        if (++it > opt->max_iterations) { *toi = b.t0; result = GEOMLIB_CCD_HIT; break; }
        wt = b.t1 - b.t0;
        ct = wt * Lt;
        cu = (b.u1 - b.u0) * Lu;
        cv = (b.v1 - b.v0) * Lv;
        cert = certified(&P, &b, opt->thickness + opt->distance_tolerance);
        res = cu <= opt->distance_tolerance && cv <= opt->distance_tolerance;
        if (wt <= opt->time_tolerance && (cert || res)) {
            *toi = b.t0;
            result = GEOMLIB_CCD_HIT;
            break;
        }
        c0 = b; c1 = b;
        c0.depth = c1.depth = b.depth + 1;
        /* A certified box contains a contact no later than its t1, so only
         * its time span matters: refine t. Otherwise split the dimension with
         * the largest effect on F (time if (u, v) is already resolved). */
        if (wt > opt->time_tolerance && (cert || res || (ct >= cu && ct >= cv))) {
            double m = 0.5 * (b.t0 + b.t1);
            c0.t1 = m; c1.t0 = m;
        } else if (cu >= cv) {
            double m = 0.5 * (b.u0 + b.u1);
            c0.u1 = m; c1.u0 = m;
        } else {
            double m = 0.5 * (b.v0 + b.v1);
            c0.v1 = m; c1.v0 = m;
        }
        if (!heap_push(&h, c0) || !heap_push(&h, c1)) { free(h.a); return GEOMLIB_CCD_ERROR_MEMORY; }
    }
    free(h.a);
    return result;
}

int geomlib_ccd_vertex_face(const geomlib_vec3d x0[4], const geomlib_vec3d x1[4],
                            const geomlib_ccd_options *opt, double *toi) {
    geomlib_ccd_options o;
    if (!x0 || !x1 || !toi) return GEOMLIB_CCD_ERROR_INVALID;
    o = resolve_opts(opt);
    return inclusion_toi(x0, x1, 0, &o, 1.0, toi);
}

int geomlib_ccd_edge_edge(const geomlib_vec3d x0[4], const geomlib_vec3d x1[4],
                          const geomlib_ccd_options *opt, double *toi) {
    geomlib_ccd_options o;
    if (!x0 || !x1 || !toi) return GEOMLIB_CCD_ERROR_INVALID;
    o = resolve_opts(opt);
    return inclusion_toi(x0, x1, 1, &o, 1.0, toi);
}

/* ------------------------------------------------------------------------ */
/* Mesh vs mesh                                                              */
/* ------------------------------------------------------------------------ */

typedef struct { double lo[3], hi[3]; uint32_t tri; int mesh; } sbox;

static int sbox_cmp(const void *a, const void *b) {
    double x = ((const sbox *)a)->lo[0], y = ((const sbox *)b)->lo[0];
    return x < y ? -1 : (x > y ? 1 : 0);
}

static void swept_box(sbox *s, const v3 *p0, const v3 *p1, const uint32_t *t, double pad) {
    int i, k;
    for (k = 0; k < 3; ++k) { s->lo[k] = DBL_MAX; s->hi[k] = -DBL_MAX; }
    for (i = 0; i < 3; ++i) {
        v3 q[2];
        int j;
        q[0] = p0[t[i]]; q[1] = p1[t[i]];
        for (j = 0; j < 2; ++j) {
            double c[3];
            c[0] = q[j].x; c[1] = q[j].y; c[2] = q[j].z;
            for (k = 0; k < 3; ++k) {
                if (c[k] - pad < s->lo[k]) s->lo[k] = c[k] - pad;
                if (c[k] + pad > s->hi[k]) s->hi[k] = c[k] + pad;
            }
        }
    }
}

typedef struct {
    const v3 *a0, *a1, *b0, *b1;
    const uint32_t *ta, *tb;
    geomlib_ccd_options opt;
    double best;
    int found;
    geomlib_ccd_mesh_hit hit;
    int err;
} mesh_ctx;

static void try_prim(mesh_ctx *c, const v3 x0[4], const v3 x1[4], int ee, geomlib_ccd_mesh_hit *cand) {
    double t;
    int r = inclusion_toi(x0, x1, ee, &c->opt, c->best, &t);
    if (r < 0) { c->err = r; return; }
    if (r == GEOMLIB_CCD_HIT && (!c->found || t < c->best)) {
        c->found = 1;
        c->best = t;
        c->hit = *cand;
        c->hit.toi = t;
    }
}

static void narrow(mesh_ctx *c, uint32_t ia, uint32_t ib) {
    const uint32_t *A = c->ta + 3 * (size_t)ia, *B = c->tb + 3 * (size_t)ib;
    v3 x0[4], x1[4];
    geomlib_ccd_mesh_hit h;
    int i, j;
    memset(&h, 0, sizeof(h));
    h.tri_a = ia; h.tri_b = ib;
    for (i = 0; i < 3; ++i) { /* vertex of A vs triangle B */
        x0[0] = c->a0[A[i]]; x1[0] = c->a1[A[i]];
        for (j = 0; j < 3; ++j) { x0[j + 1] = c->b0[B[j]]; x1[j + 1] = c->b1[B[j]]; }
        h.type = GEOMLIB_CCD_VF_A_ON_B; h.a[0] = h.a[1] = A[i]; h.b[0] = h.b[1] = 0;
        try_prim(c, x0, x1, 0, &h);
    }
    for (i = 0; i < 3; ++i) { /* vertex of B vs triangle A */
        x0[0] = c->b0[B[i]]; x1[0] = c->b1[B[i]];
        for (j = 0; j < 3; ++j) { x0[j + 1] = c->a0[A[j]]; x1[j + 1] = c->a1[A[j]]; }
        h.type = GEOMLIB_CCD_VF_B_ON_A; h.b[0] = h.b[1] = B[i]; h.a[0] = h.a[1] = 0;
        try_prim(c, x0, x1, 0, &h);
    }
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j) {
            uint32_t a0 = A[i], a1 = A[(i + 1) % 3], b0 = B[j], b1 = B[(j + 1) % 3];
            x0[0] = c->a0[a0]; x0[1] = c->a0[a1]; x0[2] = c->b0[b0]; x0[3] = c->b0[b1];
            x1[0] = c->a1[a0]; x1[1] = c->a1[a1]; x1[2] = c->b1[b0]; x1[3] = c->b1[b1];
            h.type = GEOMLIB_CCD_EE; h.a[0] = a0; h.a[1] = a1; h.b[0] = b0; h.b[1] = b1;
            try_prim(c, x0, x1, 1, &h);
        }
}

static int tris_valid(const uint32_t *t, size_t nt, size_t nv) {
    size_t i;
    for (i = 0; i < 3 * nt; ++i)
        if (t[i] >= nv) return 0;
    return 1;
}

int geomlib_ccd_mesh_mesh(const geomlib_vec3d *a_t0, const geomlib_vec3d *a_t1, size_t nva,
                          const uint32_t *a_tris, size_t nta,
                          const geomlib_vec3d *b_t0, const geomlib_vec3d *b_t1, size_t nvb,
                          const uint32_t *b_tris, size_t ntb,
                          const geomlib_ccd_options *opt, geomlib_ccd_mesh_hit *hit) {
    mesh_ctx c;
    sbox *boxes;
    size_t n, i, j;
    double pad;
    if ((nta && (!a_t0 || !a_t1 || !a_tris)) || (ntb && (!b_t0 || !b_t1 || !b_tris)))
        return GEOMLIB_CCD_ERROR_INVALID;
    if (!tris_valid(a_tris, nta, nva) || !tris_valid(b_tris, ntb, nvb)) return GEOMLIB_CCD_ERROR_INVALID;
    if (nta == 0 || ntb == 0) return GEOMLIB_CCD_NO_HIT;
    memset(&c, 0, sizeof(c));
    c.a0 = a_t0; c.a1 = a_t1; c.b0 = b_t0; c.b1 = b_t1; c.ta = a_tris; c.tb = b_tris;
    c.opt = resolve_opts(opt);
    c.best = 1.0;
    n = nta + ntb;
    boxes = (sbox *)malloc(n * sizeof(sbox));
    if (!boxes) return GEOMLIB_CCD_ERROR_MEMORY;
    pad = 0.5 * c.opt.thickness + 1e-12;
    for (i = 0; i < nta; ++i) {
        swept_box(&boxes[i], a_t0, a_t1, a_tris + 3 * i, pad);
        boxes[i].tri = (uint32_t)i; boxes[i].mesh = 0;
    }
    for (i = 0; i < ntb; ++i) {
        swept_box(&boxes[nta + i], b_t0, b_t1, b_tris + 3 * i, pad);
        boxes[nta + i].tri = (uint32_t)i; boxes[nta + i].mesh = 1;
    }
    qsort(boxes, n, sizeof(sbox), sbox_cmp);
    /* Sort and sweep along x; pad by thickness/2 on each side. */
    for (i = 0; i < n && !c.err; ++i)
        for (j = i + 1; j < n && boxes[j].lo[0] <= boxes[i].hi[0]; ++j) {
            const sbox *p = &boxes[i], *q = &boxes[j];
            if (p->mesh == q->mesh) continue;
            if (p->lo[1] > q->hi[1] || q->lo[1] > p->hi[1] || p->lo[2] > q->hi[2] || q->lo[2] > p->hi[2]) continue;
            if (p->mesh == 0) narrow(&c, p->tri, q->tri);
            else narrow(&c, q->tri, p->tri);
            if (c.err) break;
        }
    free(boxes);
    if (c.err) return c.err;
    if (!c.found) return GEOMLIB_CCD_NO_HIT;
    if (hit) *hit = c.hit;
    return GEOMLIB_CCD_HIT;
}

/* ------------------------------------------------------------------------ */
/* Conservative advancement                                                  */
/* ------------------------------------------------------------------------ */

static void axis_angle_matrix(v3 w, double t, double R[9]) {
    double ang = len(w) * t, c, s, C, x, y, z;
    if (ang <= 0.0) {
        memset(R, 0, 9 * sizeof(double));
        R[0] = R[4] = R[8] = 1.0;
        return;
    }
    x = w.x / len(w); y = w.y / len(w); z = w.z / len(w);
    c = cos(ang); s = sin(ang); C = 1.0 - c;
    R[0] = c + x * x * C;     R[1] = x * y * C - z * s; R[2] = x * z * C + y * s;
    R[3] = y * x * C + z * s; R[4] = c + y * y * C;     R[5] = y * z * C - x * s;
    R[6] = z * x * C - y * s; R[7] = z * y * C + x * s; R[8] = c + z * z * C;
}

void geomlib_ccd_shape_at(const geomlib_gjk_shape *s, const geomlib_ccd_motion *m, double t,
                          geomlib_gjk_shape *out) {
    double R[9], N[9];
    int i, j, k;
    if (!s || !out) return;
    *out = *s;
    if (!m) return;
    axis_angle_matrix(m->angular, t, R);
    for (i = 0; i < 3; ++i)
        for (j = 0; j < 3; ++j) {
            double acc = 0.0;
            for (k = 0; k < 3; ++k) acc += R[3 * i + k] * s->rot[3 * k + j];
            N[3 * i + j] = acc;
        }
    memcpy(out->rot, N, sizeof(N));
    out->pos = add(s->pos, scl(m->linear, t));
}

int geomlib_ccd_conservative_advancement(const geomlib_gjk_shape *a, const geomlib_ccd_motion *ma,
                                         const geomlib_gjk_shape *b, const geomlib_ccd_motion *mb,
                                         const geomlib_ccd_options *opt, double *toi,
                                         geomlib_gjk_result *contact) {
    geomlib_ccd_options o;
    geomlib_ccd_motion zero;
    double t = 0.0, wa, wb;
    long it;
    if (!a || !b || !toi) return GEOMLIB_CCD_ERROR_INVALID;
    o = resolve_opts(opt);
    memset(&zero, 0, sizeof(zero));
    if (!ma) ma = &zero;
    if (!mb) mb = &zero;
    wa = len(ma->angular);
    wb = len(mb->angular);
    for (it = 0; it < o.max_iterations && it < 100000; ++it) {
        geomlib_gjk_shape sa, sb;
        geomlib_gjk_result r;
        double mu, gap;
        int rc;
        geomlib_ccd_shape_at(a, ma, t, &sa);
        geomlib_ccd_shape_at(b, mb, t, &sb);
        rc = geomlib_gjk_distance(&sa, &sb, &r);
        if (rc == GEOMLIB_GJK_ERROR_INVALID) return GEOMLIB_CCD_ERROR_INVALID;
        gap = r.signed_distance - o.thickness;
        if (r.intersecting || gap <= o.distance_tolerance) {
            *toi = t;
            if (contact) *contact = r;
            return GEOMLIB_CCD_HIT;
        }
        mu = dot(sub(ma->linear, mb->linear), r.normal) + wa * a->bound_radius + wb * b->bound_radius;
        if (mu <= 0.0) return GEOMLIB_CCD_NO_HIT;
        t += gap / mu;
        if (t > 1.0) return GEOMLIB_CCD_NO_HIT;
    }
    *toi = t; /* budget exhausted: conservative */
    return GEOMLIB_CCD_HIT;
}
