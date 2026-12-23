/*
 * geomlib - Field-aligned quadrangulation: exact unit-cell pullback of the
 * integer grid onto the cut mesh.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

typedef struct fq_pb_cell {
    int32_t ix, iy;
    uint32_t tri;
} fq_pb_cell;

typedef struct fq_pb_seg {
    int32_t x0, y0, x1, y1;
    uint32_t tri;
} fq_pb_seg;

typedef struct fq_pb_pt {
    int32_t x, y;
    uint32_t tri;
} fq_pb_pt;

typedef struct fq_pb_xf {
    int32_t k, tx, ty;
} fq_pb_xf;

typedef struct fq_pb_he {
    uint32_t a, b, tri;
} fq_pb_he;

typedef struct fq_pb_seam {
    uint32_t ka, kb;
    uint32_t a2, b2;
    fq_pb_xf g;
} fq_pb_seam;

typedef struct fq_pb_adj {
    uint32_t to;
    int32_t k, tx, ty;
    int32_t next;
} fq_pb_adj;

typedef struct fq_pb_outedge {
    uint32_t lo, hi;
    uint8_t dir;
} fq_pb_outedge;

static double fq_pb_cross(double ax, double ay, double bx, double by)
{
    return ax * by - ay * bx;
}

static int32_t fq_pb_rot_i(int32_t k, int32_t x, int32_t y, int32_t *rx, int32_t *ry)
{
    switch (((k % 4) + 4) % 4) {
        case 0: *rx = x; *ry = y; break;
        case 1: *rx = -y; *ry = x; break;
        case 2: *rx = -x; *ry = -y; break;
        default: *rx = y; *ry = -x; break;
    }
    return 0;
}

static fq_pb_xf fq_pb_compose(fq_pb_xf g2, fq_pb_xf g1)
{
    fq_pb_xf r;
    int32_t rx, ry;
    int32_t k2 = ((g2.k % 4) + 4) % 4;
    fq_pb_rot_i(k2, g1.tx, g1.ty, &rx, &ry);
    r.k = (k2 + ((g1.k % 4) + 4) % 4) & 3;
    r.tx = rx + g2.tx;
    r.ty = ry + g2.ty;
    return r;
}

static fq_pb_xf fq_pb_inv(fq_pb_xf g)
{
    fq_pb_xf r;
    int32_t ik = (4 - (((g.k % 4) + 4) % 4)) & 3;
    int32_t rx, ry;
    fq_pb_rot_i(ik, g.tx, g.ty, &rx, &ry);
    r.k = ik;
    r.tx = -rx;
    r.ty = -ry;
    return r;
}

static void fq_pb_map_pt(fq_pb_xf g, int32_t x, int32_t y, int32_t *ox, int32_t *oy)
{
    int32_t rx, ry;
    fq_pb_rot_i(g.k, x, y, &rx, &ry);
    *ox = rx + g.tx;
    *oy = ry + g.ty;
}

static void fq_pb_tf_cell(fq_pb_xf g, int32_t ix, int32_t iy, int32_t *ox, int32_t *oy)
{
    int32_t cx[4], cy[4];
    int j;
    int32_t minx = INT32_MAX, miny = INT32_MAX;
    fq_pb_map_pt(g, ix, iy, &cx[0], &cy[0]);
    fq_pb_map_pt(g, ix + 1, iy, &cx[1], &cy[1]);
    fq_pb_map_pt(g, ix, iy + 1, &cx[2], &cy[2]);
    fq_pb_map_pt(g, ix + 1, iy + 1, &cx[3], &cy[3]);
    for (j = 0; j < 4; ++j) {
        if (cx[j] < minx) minx = cx[j];
        if (cy[j] < miny) miny = cy[j];
    }
    *ox = minx;
    *oy = miny;
}

static void fq_pb_tf_seg(fq_pb_xf g, const fq_pb_seg *s, int32_t *x0, int32_t *y0,
                         int32_t *x1, int32_t *y1)
{
    int32_t ax, ay, bx, by;
    fq_pb_map_pt(g, s->x0, s->y0, &ax, &ay);
    fq_pb_map_pt(g, s->x1, s->y1, &bx, &by);
    if (bx < ax || (bx == ax && by < ay)) {
        int32_t t;
        t = ax; ax = bx; bx = t;
        t = ay; ay = by; by = t;
    }
    *x0 = ax; *y0 = ay; *x1 = bx; *y1 = by;
}

static double fq_pb_clip_area(int32_t ix, int32_t iy, double p[3][2])
{
    double poly[16][2], out[16][2];
    int n = 4, m, i;
    double det = fq_pb_cross(p[1][0] - p[0][0], p[1][1] - p[0][1],
                             p[2][0] - p[0][0], p[2][1] - p[0][1]);
    double sign = det >= 0.0 ? 1.0 : -1.0;
    double area = 0.0;
    poly[0][0] = (double)ix; poly[0][1] = (double)iy;
    poly[1][0] = (double)(ix + 1); poly[1][1] = (double)iy;
    poly[2][0] = (double)(ix + 1); poly[2][1] = (double)(iy + 1);
    poly[3][0] = (double)ix; poly[3][1] = (double)(iy + 1);
    for (m = 0; m < 3; ++m) {
        int32_t m2 = (int32_t)((m + 1) % 3);
        double ex = p[m2][0] - p[m][0];
        double ey = p[m2][1] - p[m][1];
        int no = 0;
        if (n < 1) return 0.0;
        for (i = 0; i < n; ++i) {
            int i2 = (i + 1) % n;
            double pcx = poly[i][0], pcy = poly[i][1];
            double pnx = poly[i2][0], pny = poly[i2][1];
            double fc = sign * fq_pb_cross(ex, ey, pcx - p[m][0], pcy - p[m][1]);
            double fn = sign * fq_pb_cross(ex, ey, pnx - p[m][0], pny - p[m][1]);
            if (fc >= -1e-12) {
                if (no < 16) { out[no][0] = pcx; out[no][1] = pcy; ++no; }
            }
            if ((fc > 1e-12 && fn < -1e-12) || (fc < -1e-12 && fn > 1e-12)) {
                double t = fc / (fc - fn);
                if (no < 16) {
                    out[no][0] = pcx + t * (pnx - pcx);
                    out[no][1] = pcy + t * (pny - pcy);
                    ++no;
                }
            }
        }
        n = no;
        for (i = 0; i < n; ++i) { poly[i][0] = out[i][0]; poly[i][1] = out[i][1]; }
    }
    if (n < 3) return 0.0;
    for (i = 0; i < n; ++i) {
        int i2 = (i + 1) % n;
        area += poly[i][0] * poly[i2][1] - poly[i2][0] * poly[i][1];
    }
    return 0.5 * fabs(area);
}

static int fq_pb_clip_seg(double px, double py, double qx, double qy,
                          double p[3][2])
{
    double det = fq_pb_cross(p[1][0] - p[0][0], p[1][1] - p[0][1],
                             p[2][0] - p[0][0], p[2][1] - p[0][1]);
    double sign = det >= 0.0 ? 1.0 : -1.0;
    double t0 = 0.0, t1 = 1.0;
    double dx = qx - px, dy = qy - py;
    int m;
    for (m = 0; m < 3; ++m) {
        int m2 = (m + 1) % 3;
        double ex = p[m2][0] - p[m][0];
        double ey = p[m2][1] - p[m][1];
        double a = sign * fq_pb_cross(ex, ey, dx, dy);
        double b = sign * fq_pb_cross(ex, ey, px - p[m][0], py - p[m][1]);
        if (fabs(a) < 1e-15) {
            if (b < -1e-10) return 0;
        } else if (a > 0.0) {
            double t = -b / a;
            if (t > t0) t0 = t;
        } else {
            double t = -b / a;
            if (t < t1) t1 = t;
        }
        if (t0 > t1 + 1e-12) return 0;
    }
    if (t0 < 0.0) t0 = 0.0;
    if (t1 > 1.0) t1 = 1.0;
    return (t1 - t0) >= 1e-12;
}

static int fq_pb_point_in_tri(double x, double y, double p[3][2])
{
    double det = fq_pb_cross(p[1][0] - p[0][0], p[1][1] - p[0][1],
                             p[2][0] - p[0][0], p[2][1] - p[0][1]);
    double sign = det >= 0.0 ? 1.0 : -1.0;
    int m;
    for (m = 0; m < 3; ++m) {
        int m2 = (m + 1) % 3;
        double v = sign * fq_pb_cross(p[m2][0] - p[m][0], p[m2][1] - p[m][1],
                                      x - p[m][0], y - p[m][1]);
        if (v < -1e-7) return 0;
    }
    return 1;
}

static double fq_pb_point_seg_dist(double px, double py, double ax, double ay,
                                   double bx, double by)
{
    double dx = bx - ax, dy = by - ay;
    double l2 = dx * dx + dy * dy;
    double t, qx, qy;
    if (l2 < 1e-30) {
        qx = px - ax; qy = py - ay;
        return sqrt(qx * qx + qy * qy);
    }
    t = ((px - ax) * dx + (py - ay) * dy) / l2;
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    qx = px - (ax + t * dx);
    qy = py - (ay + t * dy);
    return sqrt(qx * qx + qy * qy);
}

static double fq_pb_seg_seg_dist(double ax, double ay, double bx, double by,
                                 double cx, double cy, double dx, double dy)
{
    double o1 = fq_pb_cross(bx - ax, by - ay, cx - ax, cy - ay);
    double o2 = fq_pb_cross(bx - ax, by - ay, dx - ax, dy - ay);
    double o3 = fq_pb_cross(dx - cx, dy - cy, ax - cx, ay - cy);
    double o4 = fq_pb_cross(dx - cx, dy - cy, bx - cx, by - cy);
    double d1, d2, d3, d4;
    if (o1 * o2 <= 1e-18 && o3 * o4 <= 1e-18) return 0.0;
    d1 = fq_pb_point_seg_dist(ax, ay, cx, cy, dx, dy);
    d2 = fq_pb_point_seg_dist(bx, by, cx, cy, dx, dy);
    d3 = fq_pb_point_seg_dist(cx, cy, ax, ay, bx, by);
    d4 = fq_pb_point_seg_dist(dx, dy, ax, ay, bx, by);
    {
        double m = d1;
        if (d2 < m) m = d2;
        if (d3 < m) m = d3;
        if (d4 < m) m = d4;
        return m;
    }
}

static int fq_pb_seg_cell_interior(double ax, double ay, double bx, double by,
                                   int32_t ix, int32_t iy)
{
    double xmin = (double)ix, ymin = (double)iy;
    double xmax = (double)(ix + 1), ymax = (double)(iy + 1);
    double dx = bx - ax, dy = by - ay;
    double lo = 0.0, hi = 1.0;
    double t1, t2, mid;
    if (fabs(dx) < 1e-15) {
        if (ax <= xmin + 1e-9 || ax >= xmax - 1e-9) return 0;
    } else {
        t1 = (xmin - ax) / dx; t2 = (xmax - ax) / dx;
        if (t1 > t2) { double t = t1; t1 = t2; t2 = t; }
        if (t1 > lo) lo = t1;
        if (t2 < hi) hi = t2;
        if (lo > hi - 1e-9) return 0;
    }
    if (fabs(dy) < 1e-15) {
        if (ay <= ymin + 1e-9 || ay >= ymax - 1e-9) return 0;
    } else {
        t1 = (ymin - ay) / dy; t2 = (ymax - ay) / dy;
        if (t1 > t2) { double t = t1; t1 = t2; t2 = t; }
        if (t1 > lo) lo = t1;
        if (t2 < hi) hi = t2;
        if (lo > hi - 1e-9) return 0;
    }
    if (lo < 0.0) lo = 0.0;
    if (hi > 1.0) hi = 1.0;
    if (hi - lo <= 1e-9) return 0;
    mid = 0.5 * (lo + hi);
    {
        double mx = ax + mid * dx, my = ay + mid * dy;
        return mx > xmin + 1e-9 && mx < xmax - 1e-9 &&
               my > ymin + 1e-9 && my < ymax - 1e-9;
    }
}

static int fq_pb_he_cmp(const void *pa, const void *pb)
{
    const fq_pb_he *x = (const fq_pb_he *)pa;
    const fq_pb_he *y = (const fq_pb_he *)pb;
    uint32_t xlo = x->a < x->b ? x->a : x->b;
    uint32_t xhi = x->a < x->b ? x->b : x->a;
    uint32_t ylo = y->a < y->b ? y->a : y->b;
    uint32_t yhi = y->a < y->b ? y->b : y->a;
    if (xlo != ylo) return xlo < ylo ? -1 : 1;
    if (xhi != yhi) return xhi < yhi ? -1 : 1;
    if (x->tri != y->tri) return x->tri < y->tri ? -1 : 1;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    return 0;
}

static int fq_pb_outedge_cmp(const void *pa, const void *pb)
{
    const fq_pb_outedge *x = (const fq_pb_outedge *)pa;
    const fq_pb_outedge *y = (const fq_pb_outedge *)pb;
    if (x->lo != y->lo) return x->lo < y->lo ? -1 : 1;
    if (x->hi != y->hi) return x->hi < y->hi ? -1 : 1;
    if (x->dir != y->dir) return x->dir < y->dir ? -1 : 1;
    return 0;
}

static size_t fq_pb_dsu_find(size_t *par, size_t x)
{
    size_t r = x;
    while (par[r] != r) r = par[r];
    while (par[x] != r) {
        size_t nx = par[x];
        par[x] = r;
        x = nx;
    }
    return r;
}

static int fq_pb_dsu_union(size_t *par, size_t a, size_t b)
{
    size_t ra = fq_pb_dsu_find(par, a);
    size_t rb = fq_pb_dsu_find(par, b);
    if (ra == rb) return 0;
    par[rb] = ra;
    return 1;
}

static size_t fq_pb_find_cell(const fq_pb_cell *a, const size_t *start,
                              uint32_t tri, int32_t ix, int32_t iy)
{
    size_t i, e = start[tri + 1];
    for (i = start[tri]; i < e; ++i) {
        if (a[i].ix == ix && a[i].iy == iy) return i;
    }
    return SIZE_MAX;
}

static size_t fq_pb_find_seg(const fq_pb_seg *a, const size_t *start,
                             uint32_t tri, int32_t x0, int32_t y0,
                             int32_t x1, int32_t y1)
{
    size_t i, e = start[tri + 1];
    for (i = start[tri]; i < e; ++i) {
        if (a[i].x0 == x0 && a[i].y0 == y0 &&
            a[i].x1 == x1 && a[i].y1 == y1) return i;
    }
    return SIZE_MAX;
}

static size_t fq_pb_find_pt(const fq_pb_pt *a, const size_t *start,
                            uint32_t tri, int32_t x, int32_t y)
{
    size_t i, e = start[tri + 1];
    for (i = start[tri]; i < e; ++i) {
        if (a[i].x == x && a[i].y == y) return i;
    }
    return SIZE_MAX;
}

static int fq_pb_add_adj(fq_pb_adj **arr, size_t *n, size_t *cap,
                         int32_t *head, uint32_t from, uint32_t to, fq_pb_xf g)
{
    if (*n >= *cap) {
        size_t nc = *cap ? *cap * 2 : 1024;
        fq_pb_adj *na = (fq_pb_adj *)realloc(*arr, nc * sizeof(fq_pb_adj));
        if (!na) return 0;
        *arr = na;
        *cap = nc;
    }
    (*arr)[*n].to = to;
    (*arr)[*n].k = g.k;
    (*arr)[*n].tx = g.tx;
    (*arr)[*n].ty = g.ty;
    (*arr)[*n].next = head[from];
    head[from] = (int32_t)(*n);
    ++(*n);
    return 1;
}

static size_t fq_pb_find_seam(const fq_pb_seam *s, size_t ns,
                              uint32_t a, uint32_t b, fq_pb_xf *g,
                              uint32_t *a2, uint32_t *b2)
{
    size_t i;
    for (i = 0; i < ns; ++i) {
        if (s[i].ka == a && s[i].kb == b) {
            *g = s[i].g;
            *a2 = s[i].a2;
            *b2 = s[i].b2;
            return i;
        }
    }
    return SIZE_MAX;
}

static geomlib_vec3 fq_pb_lift(const geomlib_trimesh *cut, const double *U,
                               const fq_pb_pt *pt)
{
    uint32_t t = pt->tri;
    uint32_t v0 = cut->indices[3 * (size_t)t];
    uint32_t v1 = cut->indices[3 * (size_t)t + 1];
    uint32_t v2 = cut->indices[3 * (size_t)t + 2];
    double ax = U[2 * (size_t)v0], ay = U[2 * (size_t)v0 + 1];
    double bx = U[2 * (size_t)v1], by = U[2 * (size_t)v1 + 1];
    double cx = U[2 * (size_t)v2], cy = U[2 * (size_t)v2 + 1];
    double px = (double)pt->x, py = (double)pt->y;
    double d = fq_pb_cross(bx - ax, by - ay, cx - ax, cy - ay);
    double w0, w1, w2, sw;
    geomlib_vec3 r;
    if (fabs(d) < 1e-30) return cut->vertices[v0];
    w0 = fq_pb_cross(bx - px, by - py, cx - px, cy - py) / d;
    w1 = fq_pb_cross(cx - px, cy - py, ax - px, ay - py) / d;
    w2 = 1.0 - w0 - w1;
    if (w0 < 0.0) w0 = 0.0;
    if (w1 < 0.0) w1 = 0.0;
    if (w2 < 0.0) w2 = 0.0;
    sw = w0 + w1 + w2;
    if (sw <= 1e-20) { w0 = 1.0; w1 = w2 = 0.0; sw = 1.0; }
    w0 /= sw; w1 /= sw; w2 /= sw;
    r = geomlib_vec3_add(
        geomlib_vec3_add(geomlib_vec3_mul(cut->vertices[v0], (float)w0),
                         geomlib_vec3_mul(cut->vertices[v1], (float)w1)),
        geomlib_vec3_mul(cut->vertices[v2], (float)w2));
    return r;
}

int geomlib_fq_pb_extract(const geomlib_trimesh *cut,
                         const double *u, const double *v,
                         const fq_seam_pair *pairs, size_t np,
                         long long expected_chi, size_t expected_loops,
                         geomlib_vec3 **out_verts, size_t *out_nverts,
                         uint32_t **out_quads, size_t *out_nquads)
{
    size_t V = cut->vertex_count, T = cut->triangle_count;
    double *U = NULL;
    fq_pb_cell *cells = NULL;
    fq_pb_seg *segs = NULL;
    fq_pb_pt *pts = NULL;
    size_t nf = 0, nseg = 0, npt = 0;
    size_t capf = T * 4 + 16, capseg = T * 16 + 16, cappt = T * 8 + 16;
    size_t *fc_start = NULL, *seg_start = NULL, *pt_start = NULL;
    fq_pb_he *hes = NULL;
    fq_pb_seam *seams = NULL;
    size_t ns = 0;
    fq_map dmap = {0};
    size_t *fpar = NULL, *epar = NULL, *vpar = NULL;
    int32_t *fhead = NULL;
    fq_pb_adj *adj = NULL;
    size_t nadj = 0, cadj = 0;
    size_t *froot = NULL, *first = NULL, *tail = NULL, *nextp = NULL;
    int32_t *fk = NULL, *ftx = NULL, *fty = NULL;
    uint8_t *fvis = NULL;
    uint32_t *queue = NULL;
    uint32_t *vmap = NULL;
    geomlib_vec3 *overts = NULL;
    uint32_t *oquads = NULL;
    size_t nverts = 0, nquads = 0;
    size_t badface = 0, bad_dup = 0, incon = 0, seam_miss = 0, missing = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    int accepted = 0;

    (void)V;
    if (!cut || !u || !v || T == 0 || (np > 0 && !pairs))
        return GEOMLIB_MESH_ERROR_INVALID;
    U = (double *)malloc((V ? 2 * V : 1) * sizeof(double));
    cells = (fq_pb_cell *)malloc(capf * sizeof(fq_pb_cell));
    segs = (fq_pb_seg *)malloc(capseg * sizeof(fq_pb_seg));
    pts = (fq_pb_pt *)malloc(cappt * sizeof(fq_pb_pt));
    fc_start = (size_t *)malloc((T + 1) * sizeof(size_t));
    seg_start = (size_t *)malloc((T + 1) * sizeof(size_t));
    pt_start = (size_t *)malloc((T + 1) * sizeof(size_t));
    if (!U || !cells || !segs || !pts || !fc_start || !seg_start || !pt_start)
        goto cleanup;
    for (size_t i = 0; i < V; ++i) {
        U[2 * i] = 2.0 * u[i];
        U[2 * i + 1] = 2.0 * v[i];
    }
    for (size_t t = 0; t < T; ++t) {
        uint32_t iv[3];
        double P[3][2];
        double lo0d, lo1d, hi0d, hi1d;
        int32_t lo0, lo1, hi0, hi1, ix, iy;
        iv[0] = cut->indices[3 * t];
        iv[1] = cut->indices[3 * t + 1];
        iv[2] = cut->indices[3 * t + 2];
        for (int m = 0; m < 3; ++m) {
            P[m][0] = U[2 * (size_t)iv[m]];
            P[m][1] = U[2 * (size_t)iv[m] + 1];
        }
        fc_start[t] = nf;
        seg_start[t] = nseg;
        pt_start[t] = npt;
        lo0d = P[0][0] < P[1][0] ? P[0][0] : P[1][0];
        if (P[2][0] < lo0d) lo0d = P[2][0];
        hi0d = P[0][0] > P[1][0] ? P[0][0] : P[1][0];
        if (P[2][0] > hi0d) hi0d = P[2][0];
        lo1d = P[0][1] < P[1][1] ? P[0][1] : P[1][1];
        if (P[2][1] < lo1d) lo1d = P[2][1];
        hi1d = P[0][1] > P[1][1] ? P[0][1] : P[1][1];
        if (P[2][1] > hi1d) hi1d = P[2][1];
        lo0 = (int32_t)floor(lo0d) - 1;
        lo1 = (int32_t)floor(lo1d) - 1;
        hi0 = (int32_t)ceil(hi0d) + 1;
        hi1 = (int32_t)ceil(hi1d) + 1;
        if ((double)hi0 - (double)lo0 > 10000.0 || (double)hi1 - (double)lo1 > 10000.0)
            continue;
        for (ix = lo0; ix <= hi0; ++ix) {
            for (iy = lo1; iy <= hi1; ++iy) {
                double a = fq_pb_clip_area(ix, iy, P);
                if (a > 1e-14) {
                    if (nf >= capf) {
                        size_t nc = capf * 2;
                        fq_pb_cell *na = (fq_pb_cell *)realloc(cells, nc * sizeof(fq_pb_cell));
                        if (!na) goto cleanup;
                        cells = na; capf = nc;
                    }
                    cells[nf].ix = ix; cells[nf].iy = iy; cells[nf].tri = (uint32_t)t;
                    ++nf;
                }
            }
        }
        for (iy = lo1; iy <= hi1; ++iy) {
            for (ix = lo0; ix <= hi0; ++ix) {
                if (fq_pb_clip_seg((double)ix, (double)iy, (double)ix, (double)(iy + 1), P)) {
                    if (nseg >= capseg) {
                        size_t nc = capseg * 2;
                        fq_pb_seg *na = (fq_pb_seg *)realloc(segs, nc * sizeof(fq_pb_seg));
                        if (!na) goto cleanup;
                        segs = na; capseg = nc;
                    }
                    segs[nseg].x0 = ix; segs[nseg].y0 = iy;
                    segs[nseg].x1 = ix; segs[nseg].y1 = iy + 1;
                    segs[nseg].tri = (uint32_t)t;
                    ++nseg;
                }
            }
        }
        for (iy = lo1; iy <= hi1; ++iy) {
            for (ix = lo0; ix <= hi0; ++ix) {
                if (fq_pb_clip_seg((double)ix, (double)iy, (double)(ix + 1), (double)iy, P)) {
                    if (nseg >= capseg) {
                        size_t nc = capseg * 2;
                        fq_pb_seg *na = (fq_pb_seg *)realloc(segs, nc * sizeof(fq_pb_seg));
                        if (!na) goto cleanup;
                        segs = na; capseg = nc;
                    }
                    segs[nseg].x0 = ix; segs[nseg].y0 = iy;
                    segs[nseg].x1 = ix + 1; segs[nseg].y1 = iy;
                    segs[nseg].tri = (uint32_t)t;
                    ++nseg;
                }
            }
        }
        for (ix = lo0; ix <= hi0; ++ix) {
            for (iy = lo1; iy <= hi1; ++iy) {
                if (fq_pb_point_in_tri((double)ix, (double)iy, P)) {
                    if (npt >= cappt) {
                        size_t nc = cappt * 2;
                        fq_pb_pt *na = (fq_pb_pt *)realloc(pts, nc * sizeof(fq_pb_pt));
                        if (!na) goto cleanup;
                        pts = na; cappt = nc;
                    }
                    pts[npt].x = ix; pts[npt].y = iy; pts[npt].tri = (uint32_t)t;
                    ++npt;
                }
            }
        }
    }
    fc_start[T] = nf;
    seg_start[T] = nseg;
    pt_start[T] = npt;

    fpar = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    epar = (size_t *)malloc((nseg ? nseg : 1) * sizeof(size_t));
    vpar = (size_t *)malloc((npt ? npt : 1) * sizeof(size_t));
    fhead = (int32_t *)malloc((nf ? nf : 1) * sizeof(int32_t));
    if (!fpar || !epar || !vpar || !fhead) goto cleanup;
    for (size_t i = 0; i < nf; ++i) { fpar[i] = i; fhead[i] = -1; }
    for (size_t i = 0; i < nseg; ++i) epar[i] = i;
    for (size_t i = 0; i < npt; ++i) vpar[i] = i;

    hes = (fq_pb_he *)malloc((T ? 3 * T : 1) * sizeof(fq_pb_he));
    seams = (fq_pb_seam *)malloc((np ? 2 * np : 1) * sizeof(fq_pb_seam));
    if (!hes || !seams) goto cleanup;
    for (size_t t = 0; t < T; ++t) {
        for (int m = 0; m < 3; ++m) {
            fq_pb_he *h = &hes[3 * t + (size_t)m];
            h->a = cut->indices[3 * t + (size_t)m];
            h->b = cut->indices[3 * t + (size_t)((m + 1) % 3)];
            h->tri = (uint32_t)t;
        }
    }
    qsort(hes, 3 * T, sizeof(fq_pb_he), fq_pb_he_cmp);
    if (geomlib_fq_map_init(&dmap, 3 * T * 2 + 16, 1) != GEOMLIB_MESH_SUCCESS) goto cleanup;
    for (size_t h = 0; h < 3 * T; ++h) {
        uint64_t dk = ((uint64_t)hes[h].a << 32) | (uint64_t)hes[h].b;
        int created = 0;
        size_t slot = geomlib_fq_map_slot(&dmap, dk, &created);
        if (slot == SIZE_MAX) goto cleanup;
        dmap.val[slot] = (uint32_t)h;
    }
    for (size_t pi = 0; pi < np; ++pi) {
        const fq_seam_pair *p = &pairs[pi];
        int k = ((p->k % 4) + 4) % 4;
        double m0x = 0.5 * (U[2 * (size_t)p->a0] + U[2 * (size_t)p->b0]);
        double m0y = 0.5 * (U[2 * (size_t)p->a0 + 1] + U[2 * (size_t)p->b0 + 1]);
        double m1x = 0.5 * (U[2 * (size_t)p->a1] + U[2 * (size_t)p->b1]);
        double m1y = 0.5 * (U[2 * (size_t)p->a1 + 1] + U[2 * (size_t)p->b1 + 1]);
        double r0x, r0y;
        int32_t tx, ty;
        fq_pb_xf g, ig;
        switch (k) {
            case 0: r0x = m0x; r0y = m0y; break;
            case 1: r0x = -m0y; r0y = m0x; break;
            case 2: r0x = -m0x; r0y = -m0y; break;
            default: r0x = m0y; r0y = -m0x; break;
        }
        tx = (int32_t)llround(m1x - r0x);
        ty = (int32_t)llround(m1y - r0y);
        g.k = k; g.tx = tx; g.ty = ty;
        ig = fq_pb_inv(g);
        seams[2 * pi].ka = p->a0; seams[2 * pi].kb = p->b0;
        seams[2 * pi].a2 = p->b1; seams[2 * pi].b2 = p->a1;
        seams[2 * pi].g = g;
        seams[2 * pi + 1].ka = p->b1; seams[2 * pi + 1].kb = p->a1;
        seams[2 * pi + 1].a2 = p->a0; seams[2 * pi + 1].b2 = p->b0;
        seams[2 * pi + 1].g = ig;
    }
    ns = 2 * np;

    for (size_t hi = 0; hi < 3 * T; ) {
        size_t hj = hi + 1;
        uint32_t alo = hes[hi].a < hes[hi].b ? hes[hi].a : hes[hi].b;
        uint32_t ahi = hes[hi].a < hes[hi].b ? hes[hi].b : hes[hi].a;
        uint32_t t1, t2;
        fq_pb_xf g12, g21;
        double eax, eay, ebx, eby;
        while (hj < 3 * T) {
            uint32_t blo = hes[hj].a < hes[hj].b ? hes[hj].a : hes[hj].b;
            uint32_t bhi = hes[hj].a < hes[hj].b ? hes[hj].b : hes[hj].a;
            if (blo != alo || bhi != ahi) break;
            ++hj;
        }
        if (hj - hi == 2) {
            t1 = hes[hi].tri;
            t2 = hes[hi + 1].tri;
            if (t1 == t2) { hi = hj; continue; }
            g12.k = 0; g12.tx = 0; g12.ty = 0;
            g21 = g12;
            eax = U[2 * (size_t)alo]; eay = U[2 * (size_t)alo + 1];
            ebx = U[2 * (size_t)ahi]; eby = U[2 * (size_t)ahi + 1];
        } else if (hj - hi == 1) {
            fq_pb_he *h = &hes[hi];
            fq_pb_xf g;
            uint32_t a2 = 0, b2 = 0;
            uint64_t dk;
            size_t slot, h2;
            if (fq_pb_find_seam(seams, ns, h->a, h->b, &g, &a2, &b2) == SIZE_MAX) {
                hi = hj;
                continue;
            }
            dk = ((uint64_t)a2 << 32) | (uint64_t)b2;
            slot = geomlib_fq_map_find(&dmap, dk);
            if (slot == SIZE_MAX) { seam_miss++; hi = hj; continue; }
            h2 = (size_t)dmap.val[slot];
            t1 = h->tri;
            t2 = hes[h2].tri;
            if (t1 == t2) { seam_miss++; hi = hj; continue; }
            g12 = g;
            g21 = fq_pb_inv(g);
            eax = U[2 * (size_t)h->a]; eay = U[2 * (size_t)h->a + 1];
            ebx = U[2 * (size_t)h->b]; eby = U[2 * (size_t)h->b + 1];
        } else {
            hi = hj;
            continue;
        }
        /* Face pieces meeting the shared edge. */
        for (size_t p1 = fc_start[t1]; p1 < fc_start[t1 + 1]; ++p1) {
            int32_t cix, ciy;
            size_t p2;
            if (!fq_pb_seg_cell_interior(eax, eay, ebx, eby, cells[p1].ix, cells[p1].iy))
                continue;
            fq_pb_tf_cell(g12, cells[p1].ix, cells[p1].iy, &cix, &ciy);
            p2 = fq_pb_find_cell(cells, fc_start, t2, cix, ciy);
            if (p2 != SIZE_MAX) {
                fq_pb_dsu_union(fpar, p1, p2);
                if (!fq_pb_add_adj(&adj, &nadj, &cadj, fhead, (uint32_t)p1, (uint32_t)p2, g12) ||
                    !fq_pb_add_adj(&adj, &nadj, &cadj, fhead, (uint32_t)p2, (uint32_t)p1, g21))
                    goto cleanup;
            }
        }
        /* Edge pieces on the shared edge. */
        for (size_t s1 = seg_start[t1]; s1 < seg_start[t1 + 1]; ++s1) {
            double ax = (double)segs[s1].x0, ay = (double)segs[s1].y0;
            double bx = (double)segs[s1].x1, by = (double)segs[s1].y1;
            int32_t x0, y0, x1, y1;
            size_t s2;
            if (fq_pb_seg_seg_dist(ax, ay, bx, by, eax, eay, ebx, eby) >= 1e-6) continue;
            fq_pb_tf_seg(g12, &segs[s1], &x0, &y0, &x1, &y1);
            s2 = fq_pb_find_seg(segs, seg_start, t2, x0, y0, x1, y1);
            if (s2 != SIZE_MAX) fq_pb_dsu_union(epar, s1, s2);
        }
        /* Vertex pieces on the shared edge. */
        for (size_t p1 = pt_start[t1]; p1 < pt_start[t1 + 1]; ++p1) {
            double px = (double)pts[p1].x, py = (double)pts[p1].y;
            int32_t qx, qy;
            size_t p2;
            if (fq_pb_point_seg_dist(px, py, eax, eay, ebx, eby) >= 1e-6) continue;
            fq_pb_map_pt(g12, pts[p1].x, pts[p1].y, &qx, &qy);
            p2 = fq_pb_find_pt(pts, pt_start, t2, qx, qy);
            if (p2 != SIZE_MAX) fq_pb_dsu_union(vpar, p1, p2);
        }
        hi = hj;
    }
    free(hes); hes = NULL;
    free(seams); seams = NULL;
    geomlib_fq_map_free(&dmap);

    froot = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    first = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    tail = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    nextp = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    fk = (int32_t *)calloc(nf ? nf : 1, sizeof(int32_t));
    ftx = (int32_t *)calloc(nf ? nf : 1, sizeof(int32_t));
    fty = (int32_t *)calloc(nf ? nf : 1, sizeof(int32_t));
    fvis = (uint8_t *)calloc(nf ? nf : 1, 1);
    queue = (uint32_t *)malloc((nf ? nf : 1) * sizeof(uint32_t));
    vmap = (uint32_t *)malloc((npt ? npt : 1) * sizeof(uint32_t));
    overts = (geomlib_vec3 *)malloc((npt ? npt : 1) * sizeof(geomlib_vec3));
    oquads = (uint32_t *)malloc((nf ? 4 * nf : 1) * sizeof(uint32_t));
    if (!froot || !first || !tail || !nextp || !fk || !ftx || !fty ||
        !fvis || !queue || !vmap || !overts || !oquads) goto cleanup;
    for (size_t i = 0; i < npt; ++i) vmap[i] = UINT32_MAX;
    for (size_t i = 0; i < nf; ++i) {
        first[i] = SIZE_MAX;
        tail[i] = SIZE_MAX;
        nextp[i] = SIZE_MAX;
    }
    for (size_t i = 0; i < nf; ++i) {
        size_t r = fq_pb_dsu_find(fpar, i);
        froot[i] = r;
        if (first[r] == SIZE_MAX) {
            first[r] = tail[r] = i;
        } else {
            nextp[tail[r]] = i;
            tail[r] = i;
        }
    }
    for (size_t r = 0; r < nf; ++r) {
        size_t rep;
        size_t qh = 0, qt = 0;
        int32_t rcx, rcy;
        if (first[r] == SIZE_MAX) continue;
        rep = first[r];
        fvis[rep] = 1;
        fk[rep] = 0; ftx[rep] = 0; fty[rep] = 0;
        queue[qt++] = (uint32_t)rep;
        while (qh < qt) {
            uint32_t pc = queue[qh++];
            int32_t a;
            for (a = fhead[pc]; a >= 0; a = adj[a].next) {
                uint32_t nb = adj[a].to;
                fq_pb_xf gpc, gab, gnb;
                if (froot[nb] != r) continue;
                gpc.k = fk[pc]; gpc.tx = ftx[pc]; gpc.ty = fty[pc];
                gab.k = adj[a].k; gab.tx = adj[a].tx; gab.ty = adj[a].ty;
                gnb = fq_pb_compose(gab, gpc);
                if (!fvis[nb]) {
                    fvis[nb] = 1;
                    fk[nb] = gnb.k; ftx[nb] = gnb.tx; fty[nb] = gnb.ty;
                    queue[qt++] = nb;
                } else if (fk[nb] != gnb.k || ftx[nb] != gnb.tx || fty[nb] != gnb.ty) {
                    ++incon;
                }
            }
        }
        rcx = cells[rep].ix;
        rcy = cells[rep].iy;
        {
            static const int32_t offx[4] = {0, 1, 1, 0};
            static const int32_t offy[4] = {0, 0, 1, 1};
            size_t croot[4] = {0, 0, 0, 0};
            size_t cpid[4] = {SIZE_MAX, SIZE_MAX, SIZE_MAX, SIZE_MAX};
            int bad = 0;
            uint32_t qid[4];
            for (int j = 0; j < 4; ++j) {
                int found = 0;
                size_t pc;
                int32_t apx = rcx + offx[j], apy = rcy + offy[j];
                for (pc = first[r]; pc != SIZE_MAX; pc = nextp[pc]) {
                    fq_pb_xf f;
                    int32_t lx, ly;
                    size_t id, vr;
                    f.k = fk[pc]; f.tx = ftx[pc]; f.ty = fty[pc];
                    fq_pb_map_pt(f, apx, apy, &lx, &ly);
                    id = fq_pb_find_pt(pts, pt_start, cells[pc].tri, lx, ly);
                    if (id == SIZE_MAX) continue;
                    vr = fq_pb_dsu_find(vpar, id);
                    if (!found) {
                        found = 1;
                        croot[j] = vr;
                        cpid[j] = id;
                    } else if (croot[j] != vr) {
                        bad = 1;
                        break;
                    }
                }
                if (!found || bad) {
                    ++missing;
                    bad = 1;
                    break;
                }
            }
            if (bad) { ++badface; continue; }
            if (croot[0] == croot[1] || croot[0] == croot[2] ||
                croot[0] == croot[3] || croot[1] == croot[2] ||
                croot[1] == croot[3] || croot[2] == croot[3]) {
                ++badface;
                ++bad_dup;
                continue;
            }
            for (int j = 0; j < 4; ++j) {
                size_t rv = croot[j];
                if (vmap[rv] == UINT32_MAX) {
                    overts[nverts] = fq_pb_lift(cut, U, &pts[cpid[j]]);
                    vmap[rv] = (uint32_t)nverts;
                    ++nverts;
                }
                qid[j] = vmap[rv];
            }
            for (int j = 0; j < 4; ++j) oquads[4 * nquads + (size_t)j] = qid[j];
            ++nquads;
        }
    }
    {
        fq_pb_outedge *edges;
        size_t bnd = 0, nm = 0, ori_bad = 0, ne = 0;
        long long chi;
        size_t loops = 0, rim = 0;
        uint32_t *up;
        int pass;
        edges = (fq_pb_outedge *)malloc((nquads ? 4 * nquads : 1) * sizeof(fq_pb_outedge));
        up = (uint32_t *)malloc((nverts ? nverts : 1) * sizeof(uint32_t));
        if (!edges || !up) { free(edges); free(up); goto cleanup; }
        for (size_t i = 0; i < nverts; ++i) up[i] = UINT32_MAX;
        for (size_t q = 0; q < nquads; ++q) {
            for (int m = 0; m < 4; ++m) {
                uint32_t va = oquads[4 * q + (size_t)m];
                uint32_t vb = oquads[4 * q + (size_t)((m + 1) % 4)];
                fq_pb_outedge *e = &edges[4 * q + (size_t)m];
                e->lo = va < vb ? va : vb;
                e->hi = va < vb ? vb : va;
                e->dir = (uint8_t)(va == e->lo ? 0 : 1);
            }
        }
        qsort(edges, 4 * nquads, sizeof(fq_pb_outedge), fq_pb_outedge_cmp);
        for (size_t i = 0; i < 4 * nquads; ) {
            size_t j = i + 1;
            while (j < 4 * nquads && edges[j].lo == edges[i].lo && edges[j].hi == edges[i].hi) ++j;
            ++ne;
            if (j - i == 1) {
                /* Count the boundary loops: groups of joined edges, as many vertices as edges. */
                uint32_t e[2];
                int m;
                e[0] = edges[i].lo; e[1] = edges[i].hi;
                ++bnd;
                for (m = 0; m < 2; ++m) {
                    if (up[e[m]] == UINT32_MAX) { up[e[m]] = e[m]; ++loops; ++rim; }
                    while (up[e[m]] != e[m]) e[m] = up[e[m]];
                }
                if (e[0] != e[1]) { up[e[0]] = e[1]; --loops; }
            }
            else if (j - i > 2) ++nm;
            else if (edges[i].dir == edges[i + 1].dir) ++ori_bad;
            i = j;
        }
        chi = (long long)nverts - (long long)ne + (long long)nquads;
        if (getenv("FQ_DEBUG"))
            fprintf(stderr,
                    "fq: PB V=%zu E=%zu F=%zu chi=%lld badface=%zu(dup=%zu miss=%zu) bnd=%zu nm=%zu ori_bad=%zu incon=%zu seam_miss=%zu\n",
                    nverts, ne, nquads, chi, badface, bad_dup, missing, bnd, nm,
                    ori_bad, incon, seam_miss);
        pass = badface == 0 && loops == expected_loops && rim == bnd && nm == 0 && ori_bad == 0 &&
               nquads > 0 && chi == expected_chi;
        free(edges);
        free(up);
        if (pass) {
            *out_verts = overts; *out_nverts = nverts;
            *out_quads = oquads; *out_nquads = nquads;
            overts = NULL; oquads = NULL;
            accepted = 1;
        }
    }
    rc = accepted ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
cleanup:
    free(U); free(cells); free(segs); free(pts);
    free(fc_start); free(seg_start); free(pt_start);
    free(hes); free(seams); geomlib_fq_map_free(&dmap);
    free(fpar); free(epar); free(vpar); free(fhead); free(adj);
    free(froot); free(first); free(tail); free(nextp);
    free(fk); free(ftx); free(fty); free(fvis); free(queue); free(vmap);
    free(overts); free(oquads);
    return rc;
}
