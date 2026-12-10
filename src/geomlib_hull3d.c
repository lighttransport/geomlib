/*
 * geomlib - Robust 3D convex hull (Quickhull, Barber/Dobkin/Huhdanpaa 1996)
 *
 * Faces are triangles (a,b,c) wound so that (b-a)x(c-a) points outward; a point
 * p is strictly outside face f iff orient3d(a,b,c,p) > 0 (exact). Each pending
 * point sits in the outside set of one face. The furthest point of an outside
 * set (float distance, used only as a heuristic) is the next apex; its
 * strictly-visible faces are found by BFS over face adjacency, the horizon is
 * the boundary of that connected region, and a cone of new faces is stitched
 * in. Points of the deleted faces are re-assigned to new faces exactly.
 */
#include "geomlib/geomlib_hull3d.h"
#include "geomlib/geomlib_predicates.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------------
 * Exact sign predicates (local).
 *
 * geomlib_pred_orient3d / geomlib_pred_insphere round the coordinate
 * differences and the lifted term |p|^2 to double before their exact stage,
 * so they are exact only when those intermediates are representable. These
 * local versions use a floating-point filter with a conservative forward
 * error bound and fall back to Shewchuk-style expansion arithmetic
 * (TWO-SUM / TWO-PRODUCT via fma, GROW- and SCALE-EXPANSION with zero
 * elimination; Shewchuk, DCG 1997) whose result is exact for any finite
 * double input.
 * ------------------------------------------------------------------------- */
#define XP_EPS (DBL_EPSILON * 0.5)

static void xp_two_sum(double a, double b, double *x, double *y)
{
    double s = a + b, bv = s - a, av = s - bv;
    *x = s;
    *y = (a - av) + (b - bv);
}

/* in-place safe: h may alias e */
static int xp_grow(const double *e, int n, double b, double *h)
{
    double q = b, hh;
    int k = 0;
    for (int i = 0; i < n; i++) {
        xp_two_sum(q, e[i], &q, &hh);
        if (hh != 0.0) h[k++] = hh;
    }
    if (q != 0.0 || k == 0) h[k++] = q;
    return k;
}

/* h (capacity n+m) = e + f; h may alias e */
static int xp_sum(const double *e, int n, const double *f, int m, double *h)
{
    if (h != e) memmove(h, e, (size_t)n * sizeof(double));
    for (int j = 0; j < m; j++) n = xp_grow(h, n, f[j], h);
    return n;
}

/* h (capacity 2n) = b * e */
static int xp_scale(const double *e, int n, double b, double *h)
{
    double q = e[0] * b, hh = fma(e[0], b, -q);
    int k = 0;
    if (hh != 0.0) h[k++] = hh;
    for (int i = 1; i < n; i++) {
        double p1 = e[i] * b, p0 = fma(e[i], b, -p1), s;
        xp_two_sum(q, p0, &s, &hh);
        if (hh != 0.0) h[k++] = hh;
        xp_two_sum(p1, s, &q, &hh);
        if (hh != 0.0) h[k++] = hh;
    }
    if (q != 0.0 || k == 0) h[k++] = q;
    return k;
}

/* returns malloc'd e*f (length in *len), NULL on allocation failure */
static double *xp_mul(const double *e, int n, const double *f, int m, int *len)
{
    double *h = (double *)malloc((size_t)(2 * n * m + 1) * sizeof(double));
    double *t = (double *)malloc((size_t)(2 * n) * sizeof(double));
    if (!h || !t) { free(h); free(t); return NULL; }
    int k = 1;
    h[0] = 0.0;
    for (int j = 0; j < m; j++) {
        int tn = xp_scale(e, n, f[j], t);
        k = xp_sum(h, k, t, tn, h);
    }
    free(t);
    *len = k;
    return h;
}

static int xp_sign(const double *e, int n)
{
    for (int i = n - 1; i >= 0; i--)
        if (e[i] != 0.0) return e[i] > 0.0 ? 1 : -1;
    return 0;
}

/* exact 3x3 determinant of rows of 2-component expansions r[row][col][2];
 * returns malloc'd expansion */
static double *xp_det3(const double r[3][3][2], int *len)
{
    double *acc = NULL;
    int an = 0;
    static const int perm[3][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1}};
    for (int t = 0; t < 3 && (t == 0 || acc); t++) {
        int j = perm[t][0], k = perm[t][1], l = perm[t][2];
        int n1, n2;
        double *p1 = xp_mul(r[1][k], 2, r[2][l], 2, &n1);
        double *p2 = xp_mul(r[1][l], 2, r[2][k], 2, &n2);
        double *minor = (double *)malloc((size_t)(n1 + n2) * sizeof(double));
        double *term = NULL;
        int mn = 0, tn = 0;
        if (p1 && p2 && minor) {
            for (int i = 0; i < n2; i++) p2[i] = -p2[i];
            mn = xp_sum(p1, n1, p2, n2, minor);
            term = xp_mul(minor, mn, r[0][j], 2, &tn);
        }
        double *nacc = term ? (double *)malloc((size_t)(an + tn) * sizeof(double)) : NULL;
        if (nacc) an = xp_sum(acc ? acc : nacc, acc ? an : 0, term, tn, nacc);
        free(p1); free(p2); free(minor); free(term); free(acc);
        acc = nacc;
    }
    *len = an;
    return acc;
}

static void xp_diff(double a, double b, double out[2])
{
    xp_two_sum(a, -b, &out[1], &out[0]);
}

/* Exact sign of det[b-a, c-a, d-a]; matches geomlib_pred_orient3d. */
static int xp_orient3d(const geomlib_vec3 *pa, const geomlib_vec3 *pb, const geomlib_vec3 *pc,
                       const geomlib_vec3 *pd)
{
    const double ax = pa->x, ay = pa->y, az = pa->z;
    double bx = pb->x - ax, by = pb->y - ay, bz = pb->z - az;
    double cx = pc->x - ax, cy = pc->y - ay, cz = pc->z - az;
    double dx = pd->x - ax, dy = pd->y - ay, dz = pd->z - az;
    double m0 = cy * dz - cz * dy, m1 = cz * dx - cx * dz, m2 = cx * dy - cy * dx;
    double det = bx * m0 + by * m1 + bz * m2;
    double perm = fabs(bx) * (fabs(cy * dz) + fabs(cz * dy)) +
                  fabs(by) * (fabs(cz * dx) + fabs(cx * dz)) +
                  fabs(bz) * (fabs(cx * dy) + fabs(cy * dx));
    if (fabs(det) > 16.0 * XP_EPS * perm) return det > 0.0 ? 1 : -1;
    double r[3][3][2];
    const geomlib_vec3 *q[3] = {pb, pc, pd};
    for (int i = 0; i < 3; i++) {
        xp_diff(q[i]->x, ax, r[i][0]);
        xp_diff(q[i]->y, ay, r[i][1]);
        xp_diff(q[i]->z, az, r[i][2]);
    }
    int n;
    double *e = xp_det3((const double(*)[3][2])r, &n);
    if (!e) return det > 0.0 ? 1 : (det < 0.0 ? -1 : 0);
    int s = xp_sign(e, n);
    free(e);
    return s;
}

typedef struct h3_face {
    uint32_t v[3];
    int32_t nb[3];   /* neighbour across edge v[j] -> v[(j+1)%3] */
    int32_t head;    /* first outside point, -1 if none */
    int alive;
    int visible;     /* scratch mark */
} h3_face;

typedef struct h3_ctx {
    const geomlib_vec3 *p;
    size_t n;
    h3_face *faces;
    size_t face_count, face_cap;
    int32_t *next;   /* outside-set linked list per point */
} h3_ctx;

static int h3_orient(const h3_ctx *c, uint32_t a, uint32_t b, uint32_t d, uint32_t e)
{
    return xp_orient3d(&c->p[a], &c->p[b], &c->p[d], &c->p[e]);
}

static int h3_same(const geomlib_vec3 *a, const geomlib_vec3 *b)
{
    return a->x == b->x && a->y == b->y && a->z == b->z;
}

static int h3_collinear(const geomlib_vec3 *a, const geomlib_vec3 *b, const geomlib_vec3 *c)
{
    return geomlib_pred_orient2d(a->x, a->y, b->x, b->y, c->x, c->y) == 0 &&
           geomlib_pred_orient2d(a->y, a->z, b->y, b->z, c->y, c->z) == 0 &&
           geomlib_pred_orient2d(a->z, a->x, b->z, b->x, c->z, c->x) == 0;
}

static double h3_dist(const h3_ctx *c, const h3_face *f, uint32_t i)
{
    const geomlib_vec3 *a = &c->p[f->v[0]], *b = &c->p[f->v[1]], *d = &c->p[f->v[2]];
    double ux = (double)b->x - a->x, uy = (double)b->y - a->y, uz = (double)b->z - a->z;
    double vx = (double)d->x - a->x, vy = (double)d->y - a->y, vz = (double)d->z - a->z;
    double nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
    double len = sqrt(nx * nx + ny * ny + nz * nz);
    double w = nx * ((double)c->p[i].x - a->x) + ny * ((double)c->p[i].y - a->y) +
               nz * ((double)c->p[i].z - a->z);
    return len > 0.0 ? w / len : w;
}

static int32_t h3_new_face(h3_ctx *c, uint32_t a, uint32_t b, uint32_t d)
{
    if (c->face_count == c->face_cap) {
        size_t cap = c->face_cap ? c->face_cap * 2 : 64;
        h3_face *g = (h3_face *)realloc(c->faces, cap * sizeof(*g));
        if (!g) return -1;
        c->faces = g;
        c->face_cap = cap;
    }
    h3_face *f = &c->faces[c->face_count];
    f->v[0] = a; f->v[1] = b; f->v[2] = d;
    f->nb[0] = f->nb[1] = f->nb[2] = -1;
    f->head = -1;
    f->alive = 1;
    f->visible = 0;
    return (int32_t)c->face_count++;
}

/* Put point i into the outside set of the first face in [first,last) that sees
 * it strictly; drop it if none does. */
static void h3_assign(h3_ctx *c, uint32_t i, const int32_t *cand, size_t m)
{
    for (size_t k = 0; k < m; k++) {
        h3_face *f = &c->faces[cand[k]];
        if (h3_orient(c, f->v[0], f->v[1], f->v[2], i) > 0) {
            c->next[i] = f->head;
            f->head = (int32_t)i;
            return;
        }
    }
}

void geomlib_hull3d_init(geomlib_hull3d *hull)
{
    if (!hull) return;
    memset(hull, 0, sizeof(*hull));
}

void geomlib_hull3d_free(geomlib_hull3d *hull)
{
    if (!hull) return;
    geomlib_trimesh_free(&hull->mesh);
    free(hull->input_index);
    memset(hull, 0, sizeof(*hull));
}

int geomlib_hull3d_compute(const geomlib_vec3 *points, size_t count, geomlib_hull3d *hull)
{
    if (!hull) return GEOMLIB_HULL3D_ERROR_INVALID;
    geomlib_hull3d_free(hull);
    if (!points || count < 4 || count > (size_t)INT32_MAX)
        return GEOMLIB_HULL3D_ERROR_INVALID;
    for (size_t i = 0; i < count; i++)
        if (!isfinite(points[i].x) || !isfinite(points[i].y) || !isfinite(points[i].z))
            return GEOMLIB_HULL3D_ERROR_INVALID;

    /* Initial simplex: extreme points by float heuristics, validated exactly. */
    size_t i0 = 0, i1 = SIZE_MAX, i2 = SIZE_MAX, i3 = SIZE_MAX;
    for (size_t i = 1; i < count; i++)
        if (points[i].x < points[i0].x) i0 = i;
    double best = -1.0;
    for (size_t i = 0; i < count; i++) {
        if (h3_same(&points[i], &points[i0])) continue;
        double dx = (double)points[i].x - points[i0].x, dy = (double)points[i].y - points[i0].y,
               dz = (double)points[i].z - points[i0].z;
        double d = dx * dx + dy * dy + dz * dz;
        if (d > best) { best = d; i1 = i; }
    }
    if (i1 == SIZE_MAX) { hull->degeneracy = GEOMLIB_HULL3D_DEGEN_POINT; return GEOMLIB_HULL3D_ERROR_DEGENERATE; }
    best = -1.0;
    {
        double ux = (double)points[i1].x - points[i0].x, uy = (double)points[i1].y - points[i0].y,
               uz = (double)points[i1].z - points[i0].z;
        for (size_t i = 0; i < count; i++) {
            if (h3_collinear(&points[i0], &points[i1], &points[i])) continue;
            double dx = (double)points[i].x - points[i0].x, dy = (double)points[i].y - points[i0].y,
                   dz = (double)points[i].z - points[i0].z;
            double cx = uy * dz - uz * dy, cy = uz * dx - ux * dz, cz = ux * dy - uy * dx;
            double d = cx * cx + cy * cy + cz * cz;
            if (d > best) { best = d; i2 = i; }
        }
    }
    if (i2 == SIZE_MAX) { hull->degeneracy = GEOMLIB_HULL3D_DEGEN_COLLINEAR; return GEOMLIB_HULL3D_ERROR_DEGENERATE; }

    h3_ctx c;
    memset(&c, 0, sizeof(c));
    c.p = points;
    c.n = count;
    best = -1.0;
    int s3 = 0;
    {
        h3_face tmp = {{(uint32_t)i0, (uint32_t)i1, (uint32_t)i2}, {0, 0, 0}, -1, 1, 0};
        for (size_t i = 0; i < count; i++) {
            int s = h3_orient(&c, (uint32_t)i0, (uint32_t)i1, (uint32_t)i2, (uint32_t)i);
            if (!s) continue;
            double d = fabs(h3_dist(&c, &tmp, (uint32_t)i));
            if (d > best) { best = d; i3 = i; s3 = s; }
        }
    }
    if (i3 == SIZE_MAX) { hull->degeneracy = GEOMLIB_HULL3D_DEGEN_PLANAR; return GEOMLIB_HULL3D_ERROR_DEGENERATE; }
    hull->degeneracy = GEOMLIB_HULL3D_DEGEN_NONE;

    int status = GEOMLIB_HULL3D_ERROR_MEMORY;
    int32_t *stack = NULL, *newf = NULL, *start = NULL, *horizon = NULL;
    size_t stack_cap = 0, newf_cap = 0, hor_cap = 0;
    c.next = (int32_t *)malloc(count * sizeof(*c.next));
    start = (int32_t *)malloc(count * sizeof(*start));
    if (!c.next || !start) goto done;
    for (size_t i = 0; i < count; i++) start[i] = -1;

    {
        /* Tetrahedron with outward faces. If orient(i0,i1,i2,i3) > 0, i3 is on
         * the outward side of (i0,i1,i2), so that face must be flipped. */
        uint32_t a = (uint32_t)i0, b = (uint32_t)i1, d = (uint32_t)i2, e = (uint32_t)i3;
        if (s3 > 0) { uint32_t t = a; a = b; b = t; }
        /* now orient(a,b,d,e) < 0: e is inside of face (a,b,d) */
        uint32_t tri[4][3] = {{a, b, d}, {a, e, b}, {b, e, d}, {d, e, a}};
        int32_t id[4];
        for (int k = 0; k < 4; k++) {
            id[k] = h3_new_face(&c, tri[k][0], tri[k][1], tri[k][2]);
            if (id[k] < 0) goto done;
        }
        /* link by brute-force edge matching */
        for (int k = 0; k < 4; k++)
            for (int j = 0; j < 3; j++) {
                uint32_t u = c.faces[id[k]].v[j], w = c.faces[id[k]].v[(j + 1) % 3];
                for (int m = 0; m < 4; m++)
                    for (int q = 0; q < 3; q++)
                        if (c.faces[id[m]].v[q] == w && c.faces[id[m]].v[(q + 1) % 3] == u)
                            c.faces[id[k]].nb[j] = id[m];
            }
        for (size_t i = 0; i < count; i++) {
            if (i == i0 || i == i1 || i == i2 || i == i3) continue;
            h3_assign(&c, (uint32_t)i, id, 4);
        }
    }

    for (size_t fi = 0; fi < c.face_count; fi++) {
        if (!c.faces[fi].alive || c.faces[fi].head < 0) continue;
        /* pick furthest point of the outside set */
        uint32_t apex = (uint32_t)c.faces[fi].head;
        double far = -1.0;
        for (int32_t q = c.faces[fi].head; q >= 0; q = c.next[q]) {
            double d = h3_dist(&c, &c.faces[fi], (uint32_t)q);
            if (d > far) { far = d; apex = (uint32_t)q; }
        }
        /* BFS of strictly visible faces */
        size_t sp = 0, vis_count = 0;
        if (stack_cap < 16) {
            int32_t *g = (int32_t *)realloc(stack, 16 * sizeof(*g));
            if (!g) goto done;
            stack = g; stack_cap = 16;
        }


        stack[sp++] = (int32_t)fi;
        c.faces[fi].visible = 1;
        size_t hcount = 0;
        while (vis_count < sp) {
            int32_t f = stack[vis_count++];
            for (int j = 0; j < 3; j++) {
                int32_t g = c.faces[f].nb[j];
                if (c.faces[g].visible) continue;
                h3_face *G = &c.faces[g];
                if (h3_orient(&c, G->v[0], G->v[1], G->v[2], apex) > 0) {
                    if (sp == stack_cap) {
                        int32_t *gg = (int32_t *)realloc(stack, 2 * stack_cap * sizeof(*gg));
                        if (!gg) goto done;
                        stack = gg; stack_cap *= 2;
                    }
                    G->visible = 1;
                    stack[sp++] = g;
                }
            }
        }
        /* horizon edges: (face, edge index) pairs with non-visible neighbour */
        for (size_t k = 0; k < sp; k++)
            for (int j = 0; j < 3; j++) {
                if (c.faces[c.faces[stack[k]].nb[j]].visible) continue;
                if (hcount + 2 > hor_cap) {
                    size_t cap = hor_cap ? hor_cap * 2 : 64;
                    int32_t *g = (int32_t *)realloc(horizon, cap * sizeof(*g));
                    if (!g) goto done;
                    horizon = g; hor_cap = cap;
                }
                horizon[hcount++] = stack[k];
                horizon[hcount++] = j;
            }
        size_t nnew = hcount / 2;
        if (nnew > newf_cap) {
            int32_t *g = (int32_t *)realloc(newf, nnew * sizeof(*g));
            if (!g) goto done;
            newf = g; newf_cap = nnew;
        }
        for (size_t h = 0; h < nnew; h++) {
            int32_t f = horizon[2 * h];
            int j = horizon[2 * h + 1];
            uint32_t a = c.faces[f].v[j], b = c.faces[f].v[(j + 1) % 3];
            int32_t out = c.faces[f].nb[j];
            int32_t id = h3_new_face(&c, a, b, apex);
            if (id < 0) goto done;
            newf[h] = id;
            c.faces[id].nb[0] = out;
            for (int q = 0; q < 3; q++)
                if (c.faces[out].nb[q] == f) c.faces[out].nb[q] = id;
            start[a] = id;
        }
        for (size_t h = 0; h < nnew; h++) {
            h3_face *F = &c.faces[newf[h]];
            int32_t g = start[F->v[1]];   /* face (b, x, apex) shares edge b-apex */
            F->nb[1] = g;
            c.faces[g].nb[2] = newf[h];
        }
        for (size_t h = 0; h < nnew; h++) start[c.faces[newf[h]].v[0]] = -1;
        /* retire visible faces and redistribute their points */
        for (size_t k = 0; k < sp; k++) {
            h3_face *V = &c.faces[stack[k]];
            V->alive = 0;
            int32_t q = V->head;
            V->head = -1;
            while (q >= 0) {
                int32_t nx = c.next[q];
                if ((uint32_t)q != apex) h3_assign(&c, (uint32_t)q, newf, nnew);
                q = nx;
            }
        }
        /* the loop index only moves forward; restart scanning is unnecessary
         * because new faces are appended after fi, and fi itself is dead. */
    }

    {
        size_t nf = 0;
        for (size_t f = 0; f < c.face_count; f++) nf += c.faces[f].alive ? 1 : 0;
        int32_t *remap = start; /* reuse: all -1 */
        size_t nv = 0;
        for (size_t f = 0; f < c.face_count; f++) {
            if (!c.faces[f].alive) continue;
            for (int j = 0; j < 3; j++)
                if (remap[c.faces[f].v[j]] < 0) remap[c.faces[f].v[j]] = (int32_t)nv++;
        }
        if (geomlib_trimesh_init(&hull->mesh, nv, nf) != GEOMLIB_MESH_SUCCESS) goto done;
        hull->input_index = (uint32_t *)malloc(nv * sizeof(uint32_t));
        if (!hull->input_index) goto done;
        for (size_t i = 0; i < count; i++)
            if (remap[i] >= 0) hull->input_index[remap[i]] = (uint32_t)i;
        for (size_t i = 0; i < nv; i++)
            if (geomlib_trimesh_add_vertex(&hull->mesh, points[hull->input_index[i]], NULL, NULL) !=
                GEOMLIB_MESH_SUCCESS) goto done;
        for (size_t f = 0; f < c.face_count; f++) {
            if (!c.faces[f].alive) continue;
            if (geomlib_trimesh_add_triangle(&hull->mesh, (uint32_t)remap[c.faces[f].v[0]],
                                             (uint32_t)remap[c.faces[f].v[1]],
                                             (uint32_t)remap[c.faces[f].v[2]]) != GEOMLIB_MESH_SUCCESS)
                goto done;
        }
        status = GEOMLIB_HULL3D_SUCCESS;
    }

done:
    if (status != GEOMLIB_HULL3D_SUCCESS) {
        int deg = hull->degeneracy;
        geomlib_hull3d_free(hull);
        hull->degeneracy = deg;
    }
    free(c.faces);
    free(c.next);
    free(start);
    free(stack);
    free(newf);
    free(horizon);
    return status;
}
