/*
 * geomlib - GJK distance / EPA penetration depth / box contact manifold.
 *
 * Clean-room implementation from:
 *  - E. G. Gilbert, D. W. Johnson, S. S. Keerthi, "A fast procedure for
 *    computing the distance between complex objects in three-dimensional
 *    space", IEEE J. Robotics and Automation 4(2), 1988.
 *  - M. Montanari, N. Petrinic, E. Barbieri, "Improving the GJK algorithm for
 *    faster and more reliable distance queries between convex objects",
 *    ACM TOG 36(3), 2017 (termination criteria).
 *  - G. van den Bergen, "Proximity queries and penetration depth computation
 *    on 3D game objects", GDC 2001 (EPA).
 */
#include "geomlib/geomlib_gjk.h"

#include <float.h>
#include <math.h>
#include <string.h>

typedef geomlib_vec3d v3;

static v3 mk(double x, double y, double z) { v3 r; r.x = x; r.y = y; r.z = z; return r; }
static v3 add(v3 a, v3 b) { return mk(a.x + b.x, a.y + b.y, a.z + b.z); }
static v3 sub(v3 a, v3 b) { return mk(a.x - b.x, a.y - b.y, a.z - b.z); }
static v3 scl(v3 a, double s) { return mk(a.x * s, a.y * s, a.z * s); }
static double dot(v3 a, v3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static v3 crs(v3 a, v3 b) { return mk(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
static double len(v3 a) { return sqrt(dot(a, a)); }

/* ------------------------------------------------------------------------ */
/* shapes                                                                    */
/* ------------------------------------------------------------------------ */

static void shape_reset(geomlib_gjk_shape *s) {
    memset(s, 0, sizeof(*s));
    s->rot[0] = s->rot[4] = s->rot[8] = 1.0;
}

void geomlib_gjk_shape_custom(geomlib_gjk_shape *s, geomlib_gjk_support_fn fn, const void *user,
                              double radius, double bound_radius) {
    if (!s) return;
    shape_reset(s);
    s->type = GEOMLIB_GJK_SHAPE_CUSTOM;
    s->support = fn;
    s->user = user;
    s->radius = radius > 0.0 ? radius : 0.0;
    s->bound_radius = bound_radius;
}

void geomlib_gjk_shape_points(geomlib_gjk_shape *s, const geomlib_vec3d *points, size_t count) {
    size_t i;
    double m = 0.0;
    if (!s) return;
    shape_reset(s);
    s->type = GEOMLIB_GJK_SHAPE_POINTS;
    s->points = points;
    s->point_count = count;
    for (i = 0; points && i < count; ++i) {
        double l = len(points[i]);
        if (l > m) m = l;
    }
    s->bound_radius = m;
}

void geomlib_gjk_shape_sphere(geomlib_gjk_shape *s, double radius) {
    if (!s) return;
    shape_reset(s);
    s->type = GEOMLIB_GJK_SHAPE_SPHERE;
    s->radius = radius > 0.0 ? radius : 0.0;
    s->bound_radius = s->radius;
}

void geomlib_gjk_shape_capsule(geomlib_gjk_shape *s, geomlib_vec3d p0, geomlib_vec3d p1, double radius) {
    double l0, l1;
    if (!s) return;
    shape_reset(s);
    s->type = GEOMLIB_GJK_SHAPE_CAPSULE;
    s->p0 = p0;
    s->p1 = p1;
    s->radius = radius > 0.0 ? radius : 0.0;
    l0 = len(p0);
    l1 = len(p1);
    s->bound_radius = (l0 > l1 ? l0 : l1) + s->radius;
}

void geomlib_gjk_shape_box(geomlib_gjk_shape *s, geomlib_vec3d h) {
    if (!s) return;
    shape_reset(s);
    s->type = GEOMLIB_GJK_SHAPE_BOX;
    s->p0 = mk(fabs(h.x), fabs(h.y), fabs(h.z));
    s->bound_radius = len(s->p0);
}

void geomlib_gjk_shape_set_pose_matrix(geomlib_gjk_shape *s, const double rot[9], geomlib_vec3d pos) {
    if (!s || !rot) return;
    memcpy(s->rot, rot, sizeof(s->rot));
    s->pos = pos;
}

void geomlib_gjk_shape_set_pose(geomlib_gjk_shape *s, geomlib_quat q, geomlib_vec3d pos) {
    double n = sqrt(q.w * q.w + q.x * q.x + q.y * q.y + q.z * q.z);
    double w, x, y, z, r[9];
    if (!s) return;
    if (n <= 0.0) { w = 1.0; x = y = z = 0.0; }
    else { w = q.w / n; x = q.x / n; y = q.y / n; z = q.z / n; }
    r[0] = 1 - 2 * (y * y + z * z); r[1] = 2 * (x * y - w * z);     r[2] = 2 * (x * z + w * y);
    r[3] = 2 * (x * y + w * z);     r[4] = 1 - 2 * (x * x + z * z); r[5] = 2 * (y * z - w * x);
    r[6] = 2 * (x * z - w * y);     r[7] = 2 * (y * z + w * x);     r[8] = 1 - 2 * (x * x + y * y);
    geomlib_gjk_shape_set_pose_matrix(s, r, pos);
}

static v3 rot_mul(const double *r, v3 v) {
    return mk(r[0] * v.x + r[1] * v.y + r[2] * v.z, r[3] * v.x + r[4] * v.y + r[5] * v.z,
              r[6] * v.x + r[7] * v.y + r[8] * v.z);
}
static v3 rot_tmul(const double *r, v3 v) {
    return mk(r[0] * v.x + r[3] * v.y + r[6] * v.z, r[1] * v.x + r[4] * v.y + r[7] * v.z,
              r[2] * v.x + r[5] * v.y + r[8] * v.z);
}

/* World-space support of the core (no radius). */
static v3 core_support(const geomlib_gjk_shape *s, v3 d) {
    v3 l = rot_tmul(s->rot, d), p = mk(0, 0, 0);
    switch (s->type) {
    case GEOMLIB_GJK_SHAPE_POINTS: {
        size_t i, bi = 0;
        double best = -DBL_MAX;
        for (i = 0; i < s->point_count; ++i) {
            double v = dot(s->points[i], l);
            if (v > best) { best = v; bi = i; }
        }
        if (s->point_count) p = s->points[bi];
        break;
    }
    case GEOMLIB_GJK_SHAPE_SPHERE: break;
    case GEOMLIB_GJK_SHAPE_CAPSULE: p = dot(s->p0, l) >= dot(s->p1, l) ? s->p0 : s->p1; break;
    case GEOMLIB_GJK_SHAPE_BOX:
        p = mk(l.x >= 0 ? s->p0.x : -s->p0.x, l.y >= 0 ? s->p0.y : -s->p0.y,
               l.z >= 0 ? s->p0.z : -s->p0.z);
        break;
    default:
        if (s->support) p = s->support(s->user, l);
        break;
    }
    return add(rot_mul(s->rot, p), s->pos);
}

geomlib_vec3d geomlib_gjk_support(const geomlib_gjk_shape *s, geomlib_vec3d dir) {
    v3 p;
    double l;
    if (!s) return mk(0, 0, 0);
    p = core_support(s, dir);
    l = len(dir);
    if (s->radius > 0.0 && l > 0.0) p = add(p, scl(dir, s->radius / l));
    return p;
}

static int shape_valid(const geomlib_gjk_shape *s) {
    if (!s) return 0;
    if (s->type == GEOMLIB_GJK_SHAPE_POINTS) return s->points && s->point_count > 0;
    if (s->type == GEOMLIB_GJK_SHAPE_CUSTOM) return s->support != NULL;
    return 1;
}

/* ------------------------------------------------------------------------ */
/* GJK                                                                       */
/* ------------------------------------------------------------------------ */

typedef struct {
    v3 w[4], a[4], b[4];
    int n;
} simplex;

/* Solve the symmetric k x k system G x = r (k <= 3) with partial pivoting.
 * Returns 0 when (numerically) singular relative to `scale`. */
static int solve_small(int k, double G[3][3], double r[3], double x[3], double scale) {
    int i, j, c;
    for (c = 0; c < k; ++c) {
        int p = c;
        for (i = c + 1; i < k; ++i)
            if (fabs(G[i][c]) > fabs(G[p][c])) p = i;
        if (fabs(G[p][c]) <= 1e-13 * scale) return 0;
        if (p != c) {
            for (j = 0; j < k; ++j) { double t = G[c][j]; G[c][j] = G[p][j]; G[p][j] = t; }
            { double t = r[c]; r[c] = r[p]; r[p] = t; }
        }
        for (i = c + 1; i < k; ++i) {
            double f = G[i][c] / G[c][c];
            for (j = c; j < k; ++j) G[i][j] -= f * G[c][j];
            r[i] -= f * r[c];
        }
    }
    for (i = k - 1; i >= 0; --i) {
        double s = r[i];
        for (j = i + 1; j < k; ++j) s -= G[i][j] * x[j];
        x[i] = s / G[i][i];
    }
    return 1;
}

/* Johnson's sub-distance: over all faces of the simplex, keep the closest
 * affine projection of the origin whose barycentric coordinates are all
 * non-negative. Reduces the simplex to that face and returns v. */
static v3 subdistance(simplex *s, double lambda_out[4]) {
    int n = s->n, mask, best_mask = 1, best_k = 5;
    double best = DBL_MAX, best_l[4] = {1, 0, 0, 0}, scale = 0.0;
    int i;
    for (i = 0; i < n; ++i) {
        double d = dot(s->w[i], s->w[i]);
        if (d > scale) scale = d;
    }
    if (scale <= 0.0) scale = 1.0;
    for (mask = 1; mask < (1 << n); ++mask) {
        int idx[4], k = 0, ok = 1;
        double lam[4];
        v3 p;
        double d2;
        for (i = 0; i < n; ++i)
            if (mask & (1 << i)) idx[k++] = i;
        if (k == 1) {
            lam[0] = 1.0;
        } else {
            double G[3][3], r[3], mu[3], sum = 0.0;
            int x, y;
            v3 q0 = s->w[idx[0]], e[3];
            for (x = 1; x < k; ++x) e[x - 1] = sub(s->w[idx[x]], q0);
            for (x = 0; x < k - 1; ++x) {
                for (y = 0; y < k - 1; ++y) G[x][y] = dot(e[x], e[y]);
                r[x] = -dot(e[x], q0);
            }
            if (!solve_small(k - 1, G, r, mu, scale)) continue;
            for (x = 0; x < k - 1; ++x) { lam[x + 1] = mu[x]; sum += mu[x]; }
            lam[0] = 1.0 - sum;
            for (x = 0; x < k; ++x)
                if (lam[x] < -1e-12) ok = 0;
            if (!ok) continue;
        }
        p = mk(0, 0, 0);
        for (i = 0; i < k; ++i) p = add(p, scl(s->w[idx[i]], lam[i]));
        d2 = dot(p, p);
        if (d2 < best - 1e-15 * scale || (d2 <= best + 1e-15 * scale && k < best_k)) {
            best = d2 < best ? d2 : best;
            best_mask = mask;
            best_k = k;
            for (i = 0; i < 4; ++i) best_l[i] = i < k ? lam[i] : 0.0;
        }
    }
    {
        simplex t;
        int k = 0;
        v3 v = mk(0, 0, 0);
        for (i = 0; i < n; ++i)
            if (best_mask & (1 << i)) {
                double l = best_l[k] < 0.0 ? 0.0 : best_l[k];
                t.w[k] = s->w[i]; t.a[k] = s->a[i]; t.b[k] = s->b[i];
                lambda_out[k] = l;
                v = add(v, scl(s->w[i], l));
                ++k;
            }
        t.n = k;
        *s = t;
        return v;
    }
}

typedef struct {
    simplex s;
    double lam[4];
    v3 v;
    int overlap;
    int iterations;
    int converged;
} gjk_state;

static void gjk_core(const geomlib_gjk_shape *A, const geomlib_gjk_shape *B, gjk_state *g) {
    v3 d = sub(B->pos, A->pos);
    double scale, prev = DBL_MAX;
    int it;
    if (dot(d, d) <= 0.0) d = mk(1, 0, 0);
    g->s.a[0] = core_support(A, scl(d, -1.0));
    g->s.b[0] = core_support(B, d);
    g->s.w[0] = sub(g->s.a[0], g->s.b[0]);
    g->s.n = 1;
    g->lam[0] = 1.0;
    g->v = g->s.w[0];
    g->overlap = 0;
    g->converged = 0;
    scale = dot(g->v, g->v);
    for (it = 0; it < 128; ++it) {
        v3 a, b, w, nd;
        double vv = dot(g->v, g->v);
        int i, dup = 0;
        g->iterations = it + 1;
        if (vv <= 1e-24 * (scale > 1.0 ? scale : 1.0)) { g->overlap = 1; g->converged = 1; return; }
        nd = scl(g->v, -1.0);
        a = core_support(A, nd);
        b = core_support(B, g->v);
        w = sub(a, b);
        if (dot(w, w) > scale) scale = dot(w, w);
        /* Termination: relative duality gap (Montanari et al. 2017). */
        if (vv - dot(g->v, w) <= 1e-12 * vv + 1e-30) { g->converged = 1; return; }
        for (i = 0; i < g->s.n; ++i)
            if (dot(sub(w, g->s.w[i]), sub(w, g->s.w[i])) <= 1e-26 * scale) dup = 1;
        if (dup) { g->converged = 1; return; }
        g->s.w[g->s.n] = w; g->s.a[g->s.n] = a; g->s.b[g->s.n] = b;
        g->s.n++;
        g->v = subdistance(&g->s, g->lam);
        if (g->s.n == 4) { g->overlap = 1; g->converged = 1; return; }
        vv = dot(g->v, g->v);
        if (vv >= prev) { g->converged = 1; return; } /* no progress */
        prev = vv;
    }
}

static void fill_separated(const geomlib_gjk_shape *A, const geomlib_gjk_shape *B, const gjk_state *g,
                           geomlib_gjk_result *out) {
    v3 pa = mk(0, 0, 0), pb = mk(0, 0, 0), n;
    double d = len(g->v), sd;
    int i;
    for (i = 0; i < g->s.n; ++i) {
        pa = add(pa, scl(g->s.a[i], g->lam[i]));
        pb = add(pb, scl(g->s.b[i], g->lam[i]));
    }
    n = d > 0.0 ? scl(g->v, -1.0 / d) : mk(0, 0, 1);
    sd = d - A->radius - B->radius;
    out->point_a = add(pa, scl(n, A->radius));
    out->point_b = sub(pb, scl(n, B->radius));
    out->normal = n;
    out->signed_distance = sd;
    out->distance = sd > 0.0 ? sd : 0.0;
    out->depth = sd < 0.0 ? -sd : 0.0;
    out->intersecting = sd <= 0.0;
    out->iterations = g->iterations;
}

int geomlib_gjk_distance(const geomlib_gjk_shape *a, const geomlib_gjk_shape *b, geomlib_gjk_result *out) {
    gjk_state g;
    if (!shape_valid(a) || !shape_valid(b) || !out) return GEOMLIB_GJK_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    gjk_core(a, b, &g);
    if (g.overlap) {
        out->intersecting = 1;
        out->normal = mk(0, 0, 1);
        out->iterations = g.iterations;
        {
            v3 pa = mk(0, 0, 0), pb = mk(0, 0, 0);
            int i;
            for (i = 0; i < g.s.n; ++i) {
                pa = add(pa, scl(g.s.a[i], g.lam[i]));
                pb = add(pb, scl(g.s.b[i], g.lam[i]));
            }
            out->point_a = pa;
            out->point_b = pb;
        }
        return GEOMLIB_GJK_SUCCESS;
    }
    fill_separated(a, b, &g, out);
    return g.converged ? GEOMLIB_GJK_SUCCESS : GEOMLIB_GJK_ERROR_NO_CONVERGENCE;
}

int geomlib_gjk_intersect(const geomlib_gjk_shape *a, const geomlib_gjk_shape *b) {
    geomlib_gjk_result r;
    if (geomlib_gjk_distance(a, b, &r) == GEOMLIB_GJK_ERROR_INVALID) return 0;
    return r.intersecting;
}

/* ------------------------------------------------------------------------ */
/* EPA                                                                       */
/* ------------------------------------------------------------------------ */

#define EPA_MAX_V 160
#define EPA_MAX_F 640
#define EPA_MAX_E 256

typedef struct { int v[3]; v3 n; double d; int alive; } epa_face;

typedef struct {
    v3 w[EPA_MAX_V], a[EPA_MAX_V], b[EPA_MAX_V];
    int nv;
    epa_face f[EPA_MAX_F];
    int nf;
    v3 interior;
} epa_poly;

static int epa_add_face(epa_poly *P, int i, int j, int k) {
    epa_face *f;
    v3 n;
    double l;
    if (P->nf >= EPA_MAX_F) return 0;
    n = crs(sub(P->w[j], P->w[i]), sub(P->w[k], P->w[i]));
    l = len(n);
    if (l <= 0.0) return 1; /* degenerate sliver, skip */
    n = scl(n, 1.0 / l);
    if (dot(n, sub(P->w[i], P->interior)) < 0.0) { int t = j; j = k; k = t; n = scl(n, -1.0); }
    f = &P->f[P->nf++];
    f->v[0] = i; f->v[1] = j; f->v[2] = k;
    f->n = n;
    f->d = dot(n, P->w[i]);
    f->alive = 1;
    return 1;
}

static int epa_push(epa_poly *P, const geomlib_gjk_shape *A, const geomlib_gjk_shape *B, v3 d) {
    if (P->nv >= EPA_MAX_V) return -1;
    P->a[P->nv] = core_support(A, d);
    P->b[P->nv] = core_support(B, scl(d, -1.0));
    P->w[P->nv] = sub(P->a[P->nv], P->b[P->nv]);
    return P->nv++;
}

/* Returns 1 with depth/normal/witness if EPA succeeded, 0 for a degenerate
 * (touching) configuration. */
static int epa(const geomlib_gjk_shape *A, const geomlib_gjk_shape *B, const gjk_state *g,
               double *depth, v3 *normal, v3 *pa, v3 *pb) {
    static const double dirs[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    epa_poly *P;
    epa_poly storage;
    double scale = 0.0, tol;
    int i, it;
    P = &storage;
    P->nv = 0;
    P->nf = 0;
    for (i = 0; i < g->s.n; ++i) {
        P->w[i] = g->s.w[i]; P->a[i] = g->s.a[i]; P->b[i] = g->s.b[i];
        P->nv++;
    }
    /* Inflate a lower-dimensional simplex to a tetrahedron. */
    for (i = 0; i < 6; ++i) {
        v3 d = mk(dirs[i][0], dirs[i][1], dirs[i][2]);
        v3 x = sub(core_support(A, d), core_support(B, scl(d, -1.0)));
        if (len(x) > scale) scale = len(x);
    }
    if (scale <= 0.0) return 0;
    tol = 1e-10 * scale;
    if (P->nv == 1) {
        for (i = 0; i < 6 && P->nv == 1; ++i) {
            int id = epa_push(P, A, B, mk(dirs[i][0], dirs[i][1], dirs[i][2]));
            if (len(sub(P->w[id], P->w[0])) <= tol) P->nv--;
        }
        if (P->nv == 1) return 0;
    }
    if (P->nv == 2) {
        v3 e = sub(P->w[1], P->w[0]), ax, u, w;
        double el = len(e);
        e = scl(e, 1.0 / el);
        ax = fabs(e.x) < 0.57 ? mk(1, 0, 0) : (fabs(e.y) < 0.57 ? mk(0, 1, 0) : mk(0, 0, 1));
        u = crs(e, ax); u = scl(u, 1.0 / len(u));
        w = crs(e, u);
        for (i = 0; i < 6 && P->nv == 2; ++i) {
            double ang = i * 1.0471975511965976;
            v3 d = add(scl(u, cos(ang)), scl(w, sin(ang)));
            int id = epa_push(P, A, B, d);
            if (len(crs(sub(P->w[id], P->w[0]), e)) <= tol) P->nv--;
        }
        if (P->nv == 2) return 0;
    }
    if (P->nv == 3) {
        v3 n = crs(sub(P->w[1], P->w[0]), sub(P->w[2], P->w[0]));
        double nl = len(n), d1, d2;
        int i1, i2;
        if (nl <= 0.0) return 0;
        n = scl(n, 1.0 / nl);
        i1 = epa_push(P, A, B, n);
        d1 = fabs(dot(n, sub(P->w[i1], P->w[0])));
        i2 = epa_push(P, A, B, scl(n, -1.0));
        d2 = fabs(dot(n, sub(P->w[i2], P->w[0])));
        if (d2 > d1) {
            P->w[3] = P->w[4]; P->a[3] = P->a[4]; P->b[3] = P->b[4];
            d1 = d2;
        }
        P->nv = 4;
        if (d1 <= tol) return 0;
    }
    {
        double vol = dot(sub(P->w[1], P->w[0]), crs(sub(P->w[2], P->w[0]), sub(P->w[3], P->w[0])));
        if (fabs(vol) <= 1e-12 * scale * scale * scale) return 0;
    }
    P->interior = scl(add(add(P->w[0], P->w[1]), add(P->w[2], P->w[3])), 0.25);
    epa_add_face(P, 0, 1, 2);
    epa_add_face(P, 0, 1, 3);
    epa_add_face(P, 0, 2, 3);
    epa_add_face(P, 1, 2, 3);

    for (it = 0; it < 256; ++it) {
        int bi = -1, nid, ne = 0, k;
        double bd = DBL_MAX;
        int edges[EPA_MAX_E][2];
        epa_face *f;
        for (i = 0; i < P->nf; ++i)
            if (P->f[i].alive && P->f[i].d < bd) { bd = P->f[i].d; bi = i; }
        if (bi < 0) return 0;
        f = &P->f[bi];
        if (P->nv >= EPA_MAX_V) break;
        nid = epa_push(P, A, B, f->n);
        if (nid < 0 || dot(f->n, P->w[nid]) - f->d <= 1e-9 * scale) {
            if (nid >= 0) P->nv--;
            break;
        }
        for (i = 0; i < P->nf; ++i) {
            epa_face *g2 = &P->f[i];
            if (!g2->alive) continue;
            if (dot(g2->n, sub(P->w[nid], P->w[g2->v[0]])) > 1e-12 * scale) {
                g2->alive = 0;
                for (k = 0; k < 3; ++k) {
                    int e0 = g2->v[k], e1 = g2->v[(k + 1) % 3], m, found = -1;
                    for (m = 0; m < ne; ++m)
                        if (edges[m][0] == e1 && edges[m][1] == e0) { found = m; break; }
                    if (found >= 0) {
                        edges[found][0] = edges[ne - 1][0];
                        edges[found][1] = edges[ne - 1][1];
                        --ne;
                    } else if (ne < EPA_MAX_E) {
                        edges[ne][0] = e0; edges[ne][1] = e1; ++ne;
                    }
                }
            }
        }
        if (ne == 0) { P->nv--; break; }
        /* Compact dead faces to keep room. */
        {
            int w2 = 0;
            for (i = 0; i < P->nf; ++i)
                if (P->f[i].alive) P->f[w2++] = P->f[i];
            P->nf = w2;
        }
        for (k = 0; k < ne; ++k)
            if (!epa_add_face(P, edges[k][0], edges[k][1], nid)) break;
        if (k < ne) break;
    }
    {
        int bi = -1;
        double bd = DBL_MAX, l0, l1, l2;
        v3 p, e0, e1, e2;
        double d00, d01, d11, d20, d21, den;
        epa_face *f;
        for (i = 0; i < P->nf; ++i)
            if (P->f[i].alive && P->f[i].d < bd) { bd = P->f[i].d; bi = i; }
        if (bi < 0) return 0;
        f = &P->f[bi];
        p = scl(f->n, f->d);
        e0 = sub(P->w[f->v[1]], P->w[f->v[0]]);
        e1 = sub(P->w[f->v[2]], P->w[f->v[0]]);
        e2 = sub(p, P->w[f->v[0]]);
        d00 = dot(e0, e0); d01 = dot(e0, e1); d11 = dot(e1, e1);
        d20 = dot(e2, e0); d21 = dot(e2, e1);
        den = d00 * d11 - d01 * d01;
        if (den == 0.0) { l1 = l2 = 0.0; }
        else { l1 = (d11 * d20 - d01 * d21) / den; l2 = (d00 * d21 - d01 * d20) / den; }
        l0 = 1.0 - l1 - l2;
        *pa = add(add(scl(P->a[f->v[0]], l0), scl(P->a[f->v[1]], l1)), scl(P->a[f->v[2]], l2));
        *pb = add(add(scl(P->b[f->v[0]], l0), scl(P->b[f->v[1]], l1)), scl(P->b[f->v[2]], l2));
        *depth = f->d > 0.0 ? f->d : 0.0;
        *normal = f->n;
    }
    return 1;
}

int geomlib_gjk_penetration(const geomlib_gjk_shape *a, const geomlib_gjk_shape *b, geomlib_gjk_result *out) {
    gjk_state g;
    double depth;
    v3 n, pa, pb;
    if (!shape_valid(a) || !shape_valid(b) || !out) return GEOMLIB_GJK_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    gjk_core(a, b, &g);
    if (!g.overlap) {
        fill_separated(a, b, &g, out);
        return g.converged ? GEOMLIB_GJK_SUCCESS : GEOMLIB_GJK_ERROR_NO_CONVERGENCE;
    }
    if (!epa(a, b, &g, &depth, &n, &pa, &pb)) {
        /* Touching or coincident cores: zero core depth. */
        v3 c = sub(b->pos, a->pos);
        double cl = len(c);
        int i;
        n = cl > 0.0 ? scl(c, 1.0 / cl) : mk(0, 0, 1);
        depth = 0.0;
        pa = mk(0, 0, 0);
        pb = mk(0, 0, 0);
        for (i = 0; i < g.s.n; ++i) {
            pa = add(pa, scl(g.s.a[i], g.lam[i]));
            pb = add(pb, scl(g.s.b[i], g.lam[i]));
        }
    }
    depth += a->radius + b->radius;
    out->point_a = add(pa, scl(n, a->radius));
    out->point_b = sub(pb, scl(n, b->radius));
    out->normal = n;
    out->depth = depth;
    out->distance = 0.0;
    out->signed_distance = -depth;
    out->intersecting = 1;
    out->iterations = g.iterations;
    return GEOMLIB_GJK_SUCCESS;
}

/* ------------------------------------------------------------------------ */
/* Box-box manifold (reference/incident face clipping)                      */
/* ------------------------------------------------------------------------ */

static v3 box_axis(const geomlib_gjk_shape *s, int i) { return mk(s->rot[i], s->rot[3 + i], s->rot[6 + i]); }
static double box_h(const geomlib_gjk_shape *s, int i) { return i == 0 ? s->p0.x : (i == 1 ? s->p0.y : s->p0.z); }

/* Face of box s whose outward normal is most aligned with d. */
static void best_face(const geomlib_gjk_shape *s, v3 d, int *axis, double *sign, double *align) {
    int i;
    *align = -1.0;
    for (i = 0; i < 3; ++i) {
        double c = dot(box_axis(s, i), d);
        if (fabs(c) > *align) { *align = fabs(c); *axis = i; *sign = c >= 0 ? 1.0 : -1.0; }
    }
}

static int clip_poly(const v3 *in, int n, v3 pn, double off, v3 *out) {
    int i, m = 0;
    for (i = 0; i < n; ++i) {
        v3 p = in[i], q = in[(i + 1) % n];
        double dp = dot(pn, p) - off, dq = dot(pn, q) - off;
        if (dp <= 0.0) out[m++] = p;
        if ((dp < 0.0 && dq > 0.0) || (dp > 0.0 && dq < 0.0)) {
            double t = dp / (dp - dq);
            out[m++] = add(p, scl(sub(q, p), t));
        }
    }
    return m;
}

int geomlib_gjk_box_manifold(const geomlib_gjk_shape *a, const geomlib_gjk_shape *b, double tolerance,
                             geomlib_gjk_contact out[4]) {
    geomlib_gjk_result r;
    const geomlib_gjk_shape *R, *I;
    int ra = 0, ia = 0, i, np, k, flip;
    double rs = 1.0, is = 1.0, al_a, al_b;
    v3 n, nR, cR, poly[16], tmp[16], pts[16];
    double dep[16];
    if (!a || !b || !out || a->type != GEOMLIB_GJK_SHAPE_BOX || b->type != GEOMLIB_GJK_SHAPE_BOX)
        return GEOMLIB_GJK_ERROR_INVALID;
    if (tolerance < 0.0) tolerance = 0.0;
    if (geomlib_gjk_penetration(a, b, &r) == GEOMLIB_GJK_ERROR_INVALID) return GEOMLIB_GJK_ERROR_INVALID;
    if (r.signed_distance > tolerance) return 0;
    n = r.normal;
    best_face(a, n, &ra, &rs, &al_a);
    best_face(b, scl(n, -1.0), &ia, &is, &al_b);
    flip = al_b > al_a + 1e-3;
    if (flip) { R = b; I = a; n = scl(n, -1.0); best_face(R, n, &ra, &rs, &al_a); best_face(I, scl(n, -1.0), &ia, &is, &al_b); }
    else { R = a; I = b; }
    nR = scl(box_axis(R, ra), rs);
    cR = add(R->pos, scl(nR, box_h(R, ra)));
    {
        int u = (ia + 1) % 3, v = (ia + 2) % 3;
        v3 nI = scl(box_axis(I, ia), is), cI = add(I->pos, scl(nI, box_h(I, ia)));
        v3 U = scl(box_axis(I, u), box_h(I, u)), V = scl(box_axis(I, v), box_h(I, v));
        poly[0] = add(add(cI, U), V);
        poly[1] = add(sub(cI, U), V);
        poly[2] = sub(sub(cI, U), V);
        poly[3] = sub(add(cI, U), V);
        np = 4;
    }
    for (k = 1; k <= 2 && np > 0; ++k) {
        int ax = (ra + k) % 3;
        v3 e = box_axis(R, ax);
        double h = box_h(R, ax), c = dot(e, R->pos);
        np = clip_poly(poly, np, e, c + h, tmp);
        np = clip_poly(tmp, np, scl(e, -1.0), -c + h, poly);
    }
    k = 0;
    for (i = 0; i < np; ++i) {
        double d = dot(nR, sub(cR, poly[i]));
        if (d >= -tolerance) { pts[k] = add(poly[i], scl(nR, 0.5 * d)); dep[k] = d; ++k; }
    }
    np = k;
    if (np > 4) {
        int sel[4], j, best;
        double bv, s2 = 0.0;
        best = 0;
        for (i = 1; i < np; ++i) if (dep[i] > dep[best]) best = i;
        sel[0] = best;
        bv = -1.0;
        for (i = 0; i < np; ++i) { double d = dot(sub(pts[i], pts[sel[0]]), sub(pts[i], pts[sel[0]])); if (d > bv) { bv = d; sel[1] = i; } }
        bv = -1.0;
        for (i = 0; i < np; ++i) {
            double s = dot(crs(sub(pts[sel[1]], pts[sel[0]]), sub(pts[i], pts[sel[0]])), nR);
            if (fabs(s) > bv) { bv = fabs(s); sel[2] = i; s2 = s; }
        }
        bv = 0.0; sel[3] = -1;
        for (i = 0; i < np; ++i) {
            double s = dot(crs(sub(pts[sel[1]], pts[sel[0]]), sub(pts[i], pts[sel[0]])), nR);
            s = s2 >= 0 ? -s : s;
            if (s > bv) { bv = s; sel[3] = i; }
        }
        k = sel[3] >= 0 ? 4 : 3;
        {
            v3 p2[4]; double d2[4];
            for (j = 0; j < k; ++j) { p2[j] = pts[sel[j]]; d2[j] = dep[sel[j]]; }
            for (j = 0; j < k; ++j) { pts[j] = p2[j]; dep[j] = d2[j]; }
        }
        np = k;
    }
    for (i = 0; i < np; ++i) {
        out[i].point = pts[i];
        out[i].normal = flip ? scl(n, -1.0) : n;
        out[i].depth = dep[i];
    }
    return np;
}
