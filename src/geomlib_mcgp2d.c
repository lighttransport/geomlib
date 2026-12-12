/* 2D grid-free Monte Carlo PDE solver (walk on circles / Walk on Stars).
 * See include/geomlib/geomlib_mcgp2d.h and docs/contracts/mcgp2d.md. */
#include "geomlib/geomlib_mcgp2d.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_random.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MC2_PI 3.14159265358979323846

/* ---------------------------------------------------------------------------
 * Modified Bessel functions: Abramowitz & Stegun 9.8.1-9.8.8.
 * ------------------------------------------------------------------------- */

double geomlib_bessel_i0(double x) {
    double ax = fabs(x);
    if (ax < 3.75) {
        double t = x / 3.75, y = t * t;
        return 1.0 + y * (3.5156229 + y * (3.0899424 + y * (1.2067492 +
               y * (0.2659732 + y * (0.0360768 + y * 0.0045813)))));
    } else {
        double y = 3.75 / ax;
        return (exp(ax) / sqrt(ax)) *
               (0.39894228 + y * (0.01328592 + y * (0.00225319 + y * (-0.00157565 +
                y * (0.00916281 + y * (-0.02057706 + y * (0.02635537 +
                y * (-0.01647633 + y * 0.00392377))))))));
    }
}

double geomlib_bessel_i1(double x) {
    double ax = fabs(x), r;
    if (ax < 3.75) {
        double t = x / 3.75, y = t * t;
        r = ax * (0.5 + y * (0.87890594 + y * (0.51498869 + y * (0.15084934 +
            y * (0.02658733 + y * (0.00301532 + y * 0.00032411))))));
    } else {
        double y = 3.75 / ax;
        r = 0.02282967 + y * (-0.02895312 + y * (0.01787654 - y * 0.00420059));
        r = 0.39894228 + y * (-0.03988024 + y * (-0.00362018 + y * (0.00163801 +
            y * (-0.01031555 + y * r))));
        r *= exp(ax) / sqrt(ax);
    }
    return x < 0.0 ? -r : r;
}

double geomlib_bessel_k0(double x) {
    if (x <= 2.0) {
        double y = x * x / 4.0;
        return (-log(x / 2.0) * geomlib_bessel_i0(x)) +
               (-0.57721566 + y * (0.42278420 + y * (0.23069756 + y * (0.03488590 +
                y * (0.00262698 + y * (0.00010750 + y * 0.0000074))))));
    } else {
        double y = 2.0 / x;
        return (exp(-x) / sqrt(x)) *
               (1.25331414 + y * (-0.07832358 + y * (0.02189568 + y * (-0.01062446 +
                y * (0.00587872 + y * (-0.00251540 + y * 0.00053208))))));
    }
}

double geomlib_bessel_k1(double x) {
    if (x <= 2.0) {
        double y = x * x / 4.0;
        return (log(x / 2.0) * geomlib_bessel_i1(x)) +
               (1.0 / x) * (1.0 + y * (0.15443144 + y * (-0.67278579 + y * (-0.18156897 +
                y * (-0.01919402 + y * (-0.00110404 + y * (-0.00004686)))))));
    } else {
        double y = 2.0 / x;
        return (exp(-x) / sqrt(x)) *
               (1.25331414 + y * (0.23498619 + y * (-0.03655620 + y * (0.01504268 +
                y * (-0.00780353 + y * (0.00325614 + y * (-0.00068245)))))));
    }
}

/* ---------------------------------------------------------------------------
 * Segment BVH (binary, median split on the longer centroid axis).
 * ------------------------------------------------------------------------- */

typedef struct seg_node {
    float lo[2], hi[2];
    uint32_t left;  /* child index, or first segment when count > 0 */
    uint32_t count; /* > 0: leaf */
} seg_node;

typedef struct seg_set {
    geomlib_vec2 *a, *b; /* endpoints, in BVH order */
    uint32_t *orig;      /* original segment index */
    size_t n;
    seg_node *nodes;
    size_t node_count;
    double total_length;
    double *cdf; /* cumulative length, for flux sampling */
} seg_set;

#define SEG_LEAF 4
#define SEG_STACK 64

static void seg_bounds(const seg_set *s, size_t b, size_t e, seg_node *nd) {
    size_t i;
    nd->lo[0] = nd->lo[1] = FLT_MAX;
    nd->hi[0] = nd->hi[1] = -FLT_MAX;
    for (i = b; i < e; ++i) {
        float xs[2] = {s->a[i].x, s->b[i].x}, ys[2] = {s->a[i].y, s->b[i].y};
        int k;
        for (k = 0; k < 2; ++k) {
            if (xs[k] < nd->lo[0]) nd->lo[0] = xs[k];
            if (xs[k] > nd->hi[0]) nd->hi[0] = xs[k];
            if (ys[k] < nd->lo[1]) nd->lo[1] = ys[k];
            if (ys[k] > nd->hi[1]) nd->hi[1] = ys[k];
        }
    }
}

typedef struct seg_key {
    float key;
    uint32_t idx;
} seg_key;

static int seg_key_cmp(const void *pa, const void *pb) {
    const seg_key *x = (const seg_key *)pa, *y = (const seg_key *)pb;
    if (x->key != y->key) return x->key < y->key ? -1 : 1;
    return (x->idx > y->idx) - (x->idx < y->idx);
}

static int seg_build(seg_set *s) {
    size_t cap = s->n * 2 + 1, sp = 0;
    size_t stack[SEG_STACK * 2];
    seg_key *keys = (seg_key *)malloc(s->n * sizeof(seg_key));
    geomlib_vec2 *ta = (geomlib_vec2 *)malloc(s->n * sizeof(geomlib_vec2));
    geomlib_vec2 *tb = (geomlib_vec2 *)malloc(s->n * sizeof(geomlib_vec2));
    uint32_t *to = (uint32_t *)malloc(s->n * sizeof(uint32_t));
    s->nodes = (seg_node *)malloc(cap * sizeof(seg_node));
    if (!keys || !ta || !tb || !to || !s->nodes) {
        free(keys); free(ta); free(tb); free(to);
        return 0;
    }
    s->node_count = 1;
    s->nodes[0].left = 0;
    s->nodes[0].count = (uint32_t)s->n;
    stack[sp++] = 0;
    while (sp) {
        size_t id = stack[--sp], b, e, mid, i;
        seg_node *nd = &s->nodes[id];
        int axis;
        b = nd->left;
        e = b + nd->count;
        seg_bounds(s, b, e, nd);
        if (e - b <= SEG_LEAF || sp + 2 > SEG_STACK * 2) continue;
        axis = (nd->hi[0] - nd->lo[0]) >= (nd->hi[1] - nd->lo[1]) ? 0 : 1;
        for (i = b; i < e; ++i) {
            keys[i - b].key = axis == 0 ? s->a[i].x + s->b[i].x : s->a[i].y + s->b[i].y;
            keys[i - b].idx = (uint32_t)i;
        }
        qsort(keys, e - b, sizeof(seg_key), seg_key_cmp);
        for (i = b; i < e; ++i) {
            uint32_t k = keys[i - b].idx;
            ta[i] = s->a[k];
            tb[i] = s->b[k];
            to[i] = s->orig[k];
        }
        memcpy(s->a + b, ta + b, (e - b) * sizeof(geomlib_vec2));
        memcpy(s->b + b, tb + b, (e - b) * sizeof(geomlib_vec2));
        memcpy(s->orig + b, to + b, (e - b) * sizeof(uint32_t));
        mid = b + (e - b) / 2;
        {
            size_t l = s->node_count, r = s->node_count + 1;
            s->node_count += 2;
            s->nodes[l].left = (uint32_t)b;
            s->nodes[l].count = (uint32_t)(mid - b);
            s->nodes[r].left = (uint32_t)mid;
            s->nodes[r].count = (uint32_t)(e - mid);
            nd = &s->nodes[id];
            nd->left = (uint32_t)l;
            nd->count = 0;
            stack[sp++] = l;
            stack[sp++] = r;
        }
    }
    free(keys); free(ta); free(tb); free(to);
    return 1;
}

static float box_d2(const seg_node *nd, geomlib_vec2 p) {
    float dx = 0.0f, dy = 0.0f;
    if (p.x < nd->lo[0]) dx = nd->lo[0] - p.x; else if (p.x > nd->hi[0]) dx = p.x - nd->hi[0];
    if (p.y < nd->lo[1]) dy = nd->lo[1] - p.y; else if (p.y > nd->hi[1]) dy = p.y - nd->hi[1];
    return dx * dx + dy * dy;
}

static float point_seg_d2(geomlib_vec2 p, geomlib_vec2 a, geomlib_vec2 b, geomlib_vec2 *q) {
    float ex = b.x - a.x, ey = b.y - a.y, l2 = ex * ex + ey * ey, t = 0.0f, dx, dy;
    if (l2 > 0.0f) {
        t = ((p.x - a.x) * ex + (p.y - a.y) * ey) / l2;
        t = t < 0.0f ? 0.0f : (t > 1.0f ? 1.0f : t);
    }
    q->x = a.x + t * ex;
    q->y = a.y + t * ey;
    dx = p.x - q->x;
    dy = p.y - q->y;
    return dx * dx + dy * dy;
}

/* Nearest segment point (recursing rather than dropping on stack overflow). */
static void seg_closest_from(const seg_set *s, uint32_t root, geomlib_vec2 p, float *best,
                             geomlib_vec2 *bq, uint32_t *bseg) {
    uint32_t stack[SEG_STACK];
    int sp = 0;
    stack[sp++] = root;
    while (sp) {
        const seg_node *nd = &s->nodes[stack[--sp]];
        if (box_d2(nd, p) >= *best) continue;
        if (nd->count) {
            uint32_t i;
            for (i = nd->left; i < nd->left + nd->count; ++i) {
                geomlib_vec2 q;
                float d2 = point_seg_d2(p, s->a[i], s->b[i], &q);
                if (d2 < *best) { *best = d2; *bq = q; *bseg = i; }
            }
        } else {
            uint32_t l = nd->left, r = nd->left + 1, near_c, far_c;
            float dl = box_d2(&s->nodes[l], p), dr = box_d2(&s->nodes[r], p);
            near_c = dl <= dr ? l : r;
            far_c = dl <= dr ? r : l;
            if (sp + 2 > SEG_STACK) {
                seg_closest_from(s, far_c, p, best, bq, bseg);
                seg_closest_from(s, near_c, p, best, bq, bseg);
                continue;
            }
            stack[sp++] = far_c;
            stack[sp++] = near_c;
        }
    }
}

static float seg_closest(const seg_set *s, geomlib_vec2 p, geomlib_vec2 *q) {
    float best = FLT_MAX;
    geomlib_vec2 bq = p;
    uint32_t bs = 0;
    if (!s->n) return FLT_MAX;
    seg_closest_from(s, 0, p, &best, &bq, &bs);
    if (q) *q = bq;
    return sqrtf(best);
}

/* First hit of o + t d, t in (tmin, tmax); returns t or FLT_MAX. */
static float seg_ray(const seg_set *s, geomlib_vec2 o, geomlib_vec2 d, float tmin, float tmax,
                     uint32_t *hit_seg, float *hit_u) {
    uint32_t stack[SEG_STACK];
    int sp = 0;
    float best = tmax;
    int found = 0;
    float inv[2];
    if (!s->n) return FLT_MAX;
    inv[0] = d.x != 0.0f ? 1.0f / d.x : 1e30f;
    inv[1] = d.y != 0.0f ? 1.0f / d.y : 1e30f;
    stack[sp++] = 0;
    while (sp) {
        const seg_node *nd = &s->nodes[stack[--sp]];
        float t0x = (nd->lo[0] - o.x) * inv[0], t1x = (nd->hi[0] - o.x) * inv[0];
        float t0y = (nd->lo[1] - o.y) * inv[1], t1y = (nd->hi[1] - o.y) * inv[1];
        float tn = fmaxf(fminf(t0x, t1x), fminf(t0y, t1y));
        float tf = fminf(fmaxf(t0x, t1x), fmaxf(t0y, t1y));
        if (tf < tn || tf < tmin || tn > best) continue;
        if (nd->count) {
            uint32_t i;
            for (i = nd->left; i < nd->left + nd->count; ++i) {
                float ex = s->b[i].x - s->a[i].x, ey = s->b[i].y - s->a[i].y;
                float den = d.x * ey - d.y * ex;
                float wx = s->a[i].x - o.x, wy = s->a[i].y - o.y, t, u;
                if (den == 0.0f) continue;
                t = (wx * ey - wy * ex) / den;
                u = (wx * d.y - wy * d.x) / den;
                /* Slightly inclusive so a ray through a vertex shared by two
                 * segments cannot slip between them by rounding. */
                if (t > tmin && t < best && u >= -1e-5f && u <= 1.0f + 1e-5f) {
                    best = t;
                    *hit_seg = i;
                    if (hit_u) *hit_u = u < 0.0f ? 0.0f : (u > 1.0f ? 1.0f : u);
                    found = 1;
                }
            }
        } else {
            /* Median splits halve every node, so depth <= log2(n) + 1 and the
             * stack (64) cannot overflow. */
            stack[sp++] = nd->left;
            stack[sp++] = nd->left + 1;
        }
    }
    return found ? best : FLT_MAX;
}

static int seg_set_init(seg_set *s, const geomlib_vec2 *v, size_t nv, const uint32_t *idx, size_t n) {
    size_t i;
    memset(s, 0, sizeof(*s));
    if (!n) return 1;
    s->a = (geomlib_vec2 *)malloc(n * sizeof(geomlib_vec2));
    s->b = (geomlib_vec2 *)malloc(n * sizeof(geomlib_vec2));
    s->orig = (uint32_t *)malloc(n * sizeof(uint32_t));
    s->cdf = (double *)malloc(n * sizeof(double));
    if (!s->a || !s->b || !s->orig || !s->cdf) return 0;
    for (i = 0; i < n; ++i) {
        if (idx[2 * i] >= nv || idx[2 * i + 1] >= nv) return -1;
        s->a[i] = v[idx[2 * i]];
        s->b[i] = v[idx[2 * i + 1]];
        if (!isfinite(s->a[i].x) || !isfinite(s->a[i].y) || !isfinite(s->b[i].x) ||
            !isfinite(s->b[i].y))
            return -1;
        s->orig[i] = (uint32_t)i;
    }
    s->n = n;
    if (!seg_build(s)) return 0;
    for (i = 0; i < n; ++i) {
        double ex = (double)s->b[i].x - s->a[i].x, ey = (double)s->b[i].y - s->a[i].y;
        s->total_length += sqrt(ex * ex + ey * ey);
        s->cdf[i] = s->total_length;
    }
    return 1;
}

static void seg_set_free(seg_set *s) {
    free(s->a); free(s->b); free(s->orig); free(s->nodes); free(s->cdf);
    memset(s, 0, sizeof(*s));
}

/* ---------------------------------------------------------------------------
 * Scene
 * ------------------------------------------------------------------------- */

struct geomlib_mcgp2d_scene {
    seg_set dir, neu;
    /* Neumann polyline vertices with their incident segment directions, for
     * the silhouette test: n_in = 0 marks an endpoint. */
    geomlib_vec2 *nvert;
    geomlib_vec2 *e_in, *e_out; /* incoming / outgoing segment vectors */
    uint8_t *deg_in, *deg_out;
    size_t nvert_count;
    /* Vertex BVH (zero-length segments; orig = vertex id) with, per node, a
     * cone over the incident segments' normals: axis (2), half-angle; and a
     * flag for always-silhouette vertices (endpoints, non-manifold). */
    seg_set vset;
    float *vcone;
    uint8_t *vend;
    float diag;
};

static int vertex_used(const geomlib_mcgp2d_scene *s, size_t i) {
    return s->deg_in[i] + s->deg_out[i] > 0;
}

static int vertex_always_sil(const geomlib_mcgp2d_scene *s, size_t i) {
    return s->deg_in[i] != 1 || s->deg_out[i] != 1;
}

/* Angle between two directions; atan2 stays accurate near 0 and pi, where
 * acos loses about sqrt(eps) and would make the cones too tight. */
static float ang2(float ax, float ay, float bx, float by) {
    double c = (double)ax * by - (double)ay * bx, d = (double)ax * bx + (double)ay * by;
    return (float)atan2(fabs(c), d);
}

static int build_vertex_tree(geomlib_mcgp2d_scene *s) {
    size_t i, used = 0, k;
    uint32_t *pairs;
    geomlib_vec2 *pts;
    int ok;
    for (i = 0; i < s->nvert_count; ++i) used += vertex_used(s, i) != 0;
    if (!used) return 1;
    pairs = (uint32_t *)malloc(2 * used * sizeof(uint32_t));
    pts = (geomlib_vec2 *)malloc(used * sizeof(geomlib_vec2));
    if (!pairs || !pts) { free(pairs); free(pts); return 0; }
    for (i = 0, k = 0; i < s->nvert_count; ++i)
        if (vertex_used(s, i)) {
            pts[k] = s->nvert[i];
            pairs[2 * k] = pairs[2 * k + 1] = (uint32_t)k;
            ++k;
        }
    ok = seg_set_init(&s->vset, pts, used, pairs, used) == 1;
    free(pairs);
    free(pts);
    if (!ok) return 0;
    /* orig indexes the compacted list; map it back to vertex ids. */
    {
        uint32_t *map = (uint32_t *)malloc(used * sizeof(uint32_t));
        if (!map) return 0;
        for (i = 0, k = 0; i < s->nvert_count; ++i)
            if (vertex_used(s, i)) map[k++] = (uint32_t)i;
        for (i = 0; i < used; ++i) s->vset.orig[i] = map[s->vset.orig[i]];
        free(map);
    }
    s->vcone = (float *)malloc(3 * s->vset.node_count * sizeof(float));
    s->vend = (uint8_t *)malloc(s->vset.node_count);
    if (!s->vcone || !s->vend) return 0;
    /* Children always follow their parent, so a reverse sweep is bottom-up. */
    for (k = s->vset.node_count; k-- > 0;) {
        const seg_node *nd = &s->vset.nodes[k];
        float *c = s->vcone + 3 * k, sx = 0.0f, sy = 0.0f, len, cone = 0.0f;
        uint8_t end = 0;
        if (nd->count) {
            uint32_t j;
            for (j = nd->left; j < nd->left + nd->count; ++j) {
                uint32_t v = s->vset.orig[j];
                if (vertex_always_sil(s, v)) { end = 1; continue; }
                {
                    geomlib_vec2 e[2];
                    int q;
                    e[0] = s->e_in[v];
                    e[1] = s->e_out[v];
                    for (q = 0; q < 2; ++q) {
                        float l = sqrtf(e[q].x * e[q].x + e[q].y * e[q].y);
                        if (l > 0.0f) { sx += e[q].y / l; sy += -e[q].x / l; }
                    }
                }
            }
            len = sqrtf(sx * sx + sy * sy);
            if (len > 1e-6f) {
                c[0] = sx / len;
                c[1] = sy / len;
                for (j = nd->left; j < nd->left + nd->count; ++j) {
                    uint32_t v = s->vset.orig[j];
                    geomlib_vec2 e[2];
                    int q;
                    if (vertex_always_sil(s, v)) continue;
                    e[0] = s->e_in[v];
                    e[1] = s->e_out[v];
                    for (q = 0; q < 2; ++q) {
                        float l = sqrtf(e[q].x * e[q].x + e[q].y * e[q].y), a;
                        if (!(l > 0.0f)) { cone = 4.0f; continue; }
                        a = ang2(c[0], c[1], e[q].y / l, -e[q].x / l);
                        if (a > cone) cone = a;
                    }
                }
            } else {
                c[0] = 1.0f; c[1] = 0.0f;
                cone = 4.0f;
            }
        } else {
            const float *cl = s->vcone + 3 * nd->left, *cr = s->vcone + 3 * (nd->left + 1);
            end = s->vend[nd->left] | s->vend[nd->left + 1];
            sx = cl[0] + cr[0];
            sy = cl[1] + cr[1];
            len = sqrtf(sx * sx + sy * sy);
            if (cl[2] > 3.14159f || cr[2] > 3.14159f || !(len > 1e-6f)) {
                c[0] = 1.0f; c[1] = 0.0f;
                cone = 4.0f;
            } else {
                float a, b;
                c[0] = sx / len;
                c[1] = sy / len;
                a = ang2(c[0], c[1], cl[0], cl[1]) + cl[2];
                b = ang2(c[0], c[1], cr[0], cr[1]) + cr[2];
                cone = a > b ? a : b;
            }
        }
        c[2] = cone;
        s->vend[k] = end;
    }
    return 1;
}

geomlib_mcgp2d_scene *geomlib_mcgp2d_scene_create(const geomlib_vec2 *dv, size_t ndv,
                                                  const uint32_t *ds, size_t nds,
                                                  const geomlib_vec2 *nv, size_t nnv,
                                                  const uint32_t *ns, size_t nns) {
    geomlib_mcgp2d_scene *s;
    float lo[2] = {FLT_MAX, FLT_MAX}, hi[2] = {-FLT_MAX, -FLT_MAX};
    size_t i;
    if (!dv || !ds || !nds || (nns && (!nv || !ns))) return NULL;
    s = (geomlib_mcgp2d_scene *)calloc(1, sizeof(*s));
    if (!s) return NULL;
    if (seg_set_init(&s->dir, dv, ndv, ds, nds) != 1 ||
        seg_set_init(&s->neu, nv, nnv, ns, nns) != 1) {
        geomlib_mcgp2d_scene_free(s);
        return NULL;
    }
    if (nns) {
        s->nvert_count = nnv;
        s->nvert = (geomlib_vec2 *)malloc(nnv * sizeof(geomlib_vec2));
        s->e_in = (geomlib_vec2 *)calloc(nnv, sizeof(geomlib_vec2));
        s->e_out = (geomlib_vec2 *)calloc(nnv, sizeof(geomlib_vec2));
        s->deg_in = (uint8_t *)calloc(nnv, 1);
        s->deg_out = (uint8_t *)calloc(nnv, 1);
        if (!s->nvert || !s->e_in || !s->e_out || !s->deg_in || !s->deg_out) {
            geomlib_mcgp2d_scene_free(s);
            return NULL;
        }
        memcpy(s->nvert, nv, nnv * sizeof(geomlib_vec2));
        for (i = 0; i < nns; ++i) {
            uint32_t a = ns[2 * i], b = ns[2 * i + 1];
            geomlib_vec2 e = {nv[b].x - nv[a].x, nv[b].y - nv[a].y};
            s->e_out[a] = e;
            s->e_in[b] = e;
            if (s->deg_out[a] < 255) s->deg_out[a]++;
            if (s->deg_in[b] < 255) s->deg_in[b]++;
        }
        if (!build_vertex_tree(s)) {
            geomlib_mcgp2d_scene_free(s);
            return NULL;
        }
    }
    for (i = 0; i < s->dir.n; ++i) {
        geomlib_vec2 p[2] = {s->dir.a[i], s->dir.b[i]};
        int k;
        for (k = 0; k < 2; ++k) {
            if (p[k].x < lo[0]) lo[0] = p[k].x;
            if (p[k].x > hi[0]) hi[0] = p[k].x;
            if (p[k].y < lo[1]) lo[1] = p[k].y;
            if (p[k].y > hi[1]) hi[1] = p[k].y;
        }
    }
    for (i = 0; i < s->neu.n; ++i) {
        geomlib_vec2 p[2] = {s->neu.a[i], s->neu.b[i]};
        int k;
        for (k = 0; k < 2; ++k) {
            if (p[k].x < lo[0]) lo[0] = p[k].x;
            if (p[k].x > hi[0]) hi[0] = p[k].x;
            if (p[k].y < lo[1]) lo[1] = p[k].y;
            if (p[k].y > hi[1]) hi[1] = p[k].y;
        }
    }
    s->diag = sqrtf((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]));
    if (!(s->diag > 0.0f)) s->diag = 1.0f;
    return s;
}

void geomlib_mcgp2d_scene_free(geomlib_mcgp2d_scene *s) {
    if (!s) return;
    seg_set_free(&s->dir);
    seg_set_free(&s->neu);
    free(s->nvert); free(s->e_in); free(s->e_out); free(s->deg_in); free(s->deg_out);
    seg_set_free(&s->vset);
    free(s->vcone); free(s->vend);
    free(s);
}

float geomlib_mcgp2d_dirichlet_distance(const geomlib_mcgp2d_scene *s, geomlib_vec2 x) {
    return s ? seg_closest(&s->dir, x, NULL) : FLT_MAX;
}

static float cross2(geomlib_vec2 a, geomlib_vec2 b) { return a.x * b.y - a.y * b.x; }

static int vertex_is_sil(const geomlib_mcgp2d_scene *s, uint32_t v, geomlib_vec2 x) {
    geomlib_vec2 r = {x.x - s->nvert[v].x, x.y - s->nvert[v].y};
    float si, so;
    if (vertex_always_sil(s, v)) return 1;
    si = cross2(s->e_in[v], r);
    so = cross2(s->e_out[v], r);
    return (si > 0.0f) != (so > 0.0f);
}

/* No vertex under node k can be a silhouette from x: all incident segment
 * normals see x strictly from one side. */
static int vcone_prunes(const geomlib_mcgp2d_scene *s, uint32_t k, geomlib_vec2 x, float d2box) {
    const seg_node *nd = &s->vset.nodes[k];
    const float *c = s->vcone + 3 * k;
    float cx, cy, hx, hy, rb, vx, vy, vl, phi, alpha, margin;
    if (s->vend[k] || c[2] >= 1.5707963f || d2box <= 0.0f) return 0;
    hx = 0.5f * (nd->hi[0] - nd->lo[0]);
    hy = 0.5f * (nd->hi[1] - nd->lo[1]);
    cx = nd->lo[0] + hx;
    cy = nd->lo[1] + hy;
    rb = sqrtf(hx * hx + hy * hy);
    vx = x.x - cx;
    vy = x.y - cy;
    vl = sqrtf(vx * vx + vy * vy);
    if (vl <= rb) return 0;
    phi = asinf(rb / vl);
    alpha = ang2(c[0], c[1], vx / vl, vy / vl);
    if (alpha + c[2] + phi < 1.5707963f) margin = 1.5707963f - (alpha + c[2] + phi);
    else if (alpha - c[2] - phi > 1.5707963f) margin = alpha - c[2] - phi - 1.5707963f;
    else return 0;
    /* Slack for float rounding in the cone, view-cone and sign tests. */
    return margin > 1e-3f && sqrtf(d2box) * sinf(margin) > 1e-6f * s->diag;
}

static void sil_from(const geomlib_mcgp2d_scene *s, uint32_t root, geomlib_vec2 x, float *best) {
    uint32_t stack[SEG_STACK];
    int sp = 0;
    stack[sp++] = root;
    while (sp) {
        uint32_t k = stack[--sp];
        const seg_node *nd = &s->vset.nodes[k];
        float d2 = box_d2(nd, x);
        if (d2 >= *best || vcone_prunes(s, k, x, d2)) continue;
        if (nd->count) {
            uint32_t j;
            for (j = nd->left; j < nd->left + nd->count; ++j) {
                float dx = x.x - s->vset.a[j].x, dy = x.y - s->vset.a[j].y, e2 = dx * dx + dy * dy;
                if (e2 < *best && vertex_is_sil(s, s->vset.orig[j], x)) *best = e2;
            }
        } else {
            uint32_t l = nd->left, r = nd->left + 1;
            float dl = box_d2(&s->vset.nodes[l], x), dr = box_d2(&s->vset.nodes[r], x);
            uint32_t nearc = dl <= dr ? l : r, farc = dl <= dr ? r : l;
            if (sp + 2 > SEG_STACK) {
                sil_from(s, nearc, x, best);
                sil_from(s, farc, x, best);
                continue;
            }
            stack[sp++] = farc;
            stack[sp++] = nearc;
        }
    }
}

float geomlib_mcgp2d_silhouette_distance(const geomlib_mcgp2d_scene *s, geomlib_vec2 x) {
    float best = FLT_MAX;
    if (!s || !s->vset.n) return FLT_MAX;
    if (s->vset.n <= 1024) {
        /* Small polylines: a linear scan beats the tree. */
        size_t j;
        for (j = 0; j < s->vset.n; ++j) {
            float dx = x.x - s->vset.a[j].x, dy = x.y - s->vset.a[j].y, e2 = dx * dx + dy * dy;
            if (e2 < best && vertex_is_sil(s, s->vset.orig[j], x)) best = e2;
        }
        return best < FLT_MAX ? sqrtf(best) : FLT_MAX;
    }
    sil_from(s, 0, x, &best);
    return best < FLT_MAX ? sqrtf(best) : FLT_MAX;
}

/* ---------------------------------------------------------------------------
 * Walk
 * ------------------------------------------------------------------------- */

typedef struct mc2_ctx {
    const geomlib_mcgp2d_scene *s;
    const geomlib_mcgp2d_problem *pb;
    const geomlib_mcgp_params *pr;
    double lam;
    float eps;
} mc2_ctx;

/* 1 / I0(λR): weight of a screened circle step. */
static double screen_circle(double lam, double R) {
    double z = lam * R;
    if (z < 1e-8) return 1.0;
    if (z > 700.0) return 0.0;
    return 1.0 / geomlib_bessel_i0(z);
}

/* Weight of a step that stops on a Neumann segment at distance t < R. */
static double screen_hit(double lam, double t, double R) {
    double zr = lam * R, zt = lam * t;
    if (zr < 1e-8) return 1.0;
    if (zr > 700.0 || zt <= 0.0) return zt <= 0.0 ? 1.0 : 0.0;
    return zt * (geomlib_bessel_k1(zt) +
                 geomlib_bessel_k0(zr) * geomlib_bessel_i1(zt) / geomlib_bessel_i0(zr));
}

/* Disk Green's function at the centre, 2π-normalized away: 2π G(r). */
static double green2(double lam, double r, double R) {
    if (r <= 0.0 || r >= R) return 0.0;
    if (lam * R < 1e-8) return log(R / r);
    if (lam * R > 700.0) return geomlib_bessel_k0(lam * r);
    return geomlib_bessel_k0(lam * r) -
           geomlib_bessel_k0(lam * R) * geomlib_bessel_i0(lam * r) / geomlib_bessel_i0(lam * R);
}

/* r/R with density 4 u ln(1/u) on (0,1) (the Laplace disk Green's function
 * times r), by rejection from the uniform density (bound 4/e). */
static float sample_green_radius2(geomlib_pcg32 *rng) {
    for (;;) {
        float u = geomlib_pcg32_nextf(rng);
        float a = geomlib_pcg32_nextf(rng);
        if (u > 0.0f && a * (4.0f / 2.718281828f) <= 4.0f * u * -logf(u)) return u;
    }
}

static geomlib_vec2 sample_dir2(geomlib_pcg32 *rng, const geomlib_vec2 *outward) {
    float th = (float)(2.0 * MC2_PI) * geomlib_pcg32_nextf(rng);
    geomlib_vec2 d = {cosf(th), sinf(th)};
    if (outward && d.x * outward->x + d.y * outward->y > 0.0f) {
        d.x = -d.x;
        d.y = -d.y;
    }
    return d;
}

static geomlib_vec2 seg_normal(const seg_set *n, uint32_t i) {
    float ex = n->b[i].x - n->a[i].x, ey = n->b[i].y - n->a[i].y, l = sqrtf(ex * ex + ey * ey);
    geomlib_vec2 r = {0.0f, 0.0f};
    if (l > 0.0f) { r.x = ey / l; r.y = -ex / l; }
    return r;
}

static double walk2(const mc2_ctx *c, geomlib_vec2 x, geomlib_pcg32 *rng) {
    const geomlib_mcgp2d_scene *s = c->s;
    const geomlib_mcgp2d_problem *pb = c->pb;
    const float tmin = 1e-6f * s->diag;
    double acc = 0.0, w = 1.0;
    int on_n = 0;
    geomlib_vec2 n = {0.0f, 0.0f}, pd = x;
    uint32_t step;
    for (step = 0; step < c->pr->max_steps; ++step) {
        const geomlib_vec2 *outw = on_n ? &n : NULL;
        float R, dD = seg_closest(&s->dir, x, &pd);
        if (dD < c->eps) return acc + w * pb->dirichlet(pd, pb->user);
        R = dD;
        if (s->neu.n) {
            float dS = geomlib_mcgp2d_silhouette_distance(s, x);
            if (dS < R) R = dS;
            if (R < c->eps) R = c->eps;
        }
        if (pb->source) {
            float r = sample_green_radius2(rng) * R;
            geomlib_vec2 d = sample_dir2(rng, outw);
            uint32_t hs;
            if (!s->neu.n || seg_ray(&s->neu, x, d, tmin, r, &hs, NULL) == FLT_MAX) {
                geomlib_vec2 y = {x.x + d.x * r, x.y + d.y * r};
                double ratio = green2(c->lam, r, R) / log((double)R / r);
                acc += w * ((double)R * R / 4.0) * ratio * pb->source(y, pb->user);
            }
        }
        if (pb->neumann && s->neu.n && s->neu.total_length > 0.0) {
            /* One length sample of the Neumann boundary. */
            double u = geomlib_pcg32_nextd(rng) * s->neu.total_length;
            size_t lo = 0, hi = s->neu.n - 1;
            while (lo < hi) {
                size_t mid = (lo + hi) / 2;
                if (s->neu.cdf[mid] < u) lo = mid + 1; else hi = mid;
            }
            {
                float tt = geomlib_pcg32_nextf(rng);
                geomlib_vec2 z = {s->neu.a[lo].x + tt * (s->neu.b[lo].x - s->neu.a[lo].x),
                                  s->neu.a[lo].y + tt * (s->neu.b[lo].y - s->neu.a[lo].y)};
                geomlib_vec2 dz = {z.x - x.x, z.y - x.y};
                float dist = sqrtf(dz.x * dz.x + dz.y * dz.y);
                if (dist < R && dist > 1e-6f * s->diag) {
                    geomlib_vec2 dir = {dz.x / dist, dz.y / dist};
                    uint32_t hs;
                    int front = !on_n || dir.x * n.x + dir.y * n.y <= 1e-4f;
                    if (front && seg_ray(&s->neu, x, dir, tmin, dist * (1.0f - 1e-4f), &hs, NULL) == FLT_MAX) {
                        double a = on_n ? 2.0 : 1.0;
                        acc += w * a * s->neu.total_length * green2(c->lam, dist, R) / (2.0 * MC2_PI) *
                               pb->neumann(z, seg_normal(&s->neu, (uint32_t)lo), pb->user);
                    }
                }
            }
        }
        {
            geomlib_vec2 d = sample_dir2(rng, outw);
            uint32_t hs = 0;
            float hu = 0.0f;
            /* Cast slightly past R: a Neumann segment at distance exactly R
             * (tangent to the circle) must count as a hit, or rounding can
             * land the walk just outside the domain. */
            const float rcast = R * (1.0f + 1e-4f);
            float t = s->neu.n ? seg_ray(&s->neu, x, d, tmin, rcast, &hs, &hu) : FLT_MAX;
            if (t < rcast) {
                if (t > R) t = R;
                w *= screen_hit(c->lam, t, R);
                /* Land exactly on the segment, never on its far side. */
                x.x = s->neu.a[hs].x + hu * (s->neu.b[hs].x - s->neu.a[hs].x);
                x.y = s->neu.a[hs].y + hu * (s->neu.b[hs].y - s->neu.a[hs].y);
                n = seg_normal(&s->neu, hs);
                on_n = 1;
            } else {
                w *= screen_circle(c->lam, R);
                x.x += d.x * R;
                x.y += d.y * R;
                on_n = 0;
            }
        }
        if (w < 1e-12) return acc;
    }
    seg_closest(&s->dir, x, &pd);
    return acc + w * pb->dirichlet(pd, pb->user);
}

typedef struct solve2_job {
    mc2_ctx c;
    const geomlib_vec2 *pts;
    float *val, *se;
} solve2_job;

static void solve2_range(size_t b, size_t e, unsigned tid, void *u) {
    solve2_job *j = (solve2_job *)u;
    size_t i;
    (void)tid;
    for (i = b; i < e; ++i) {
        geomlib_pcg32 rng;
        double sum = 0.0, sum2 = 0.0, nw = (double)j->c.pr->walks;
        uint32_t k;
        geomlib_pcg32_init(&rng, j->c.pr->seed, (uint64_t)i);
        for (k = 0; k < j->c.pr->walks; ++k) {
            double v = walk2(&j->c, j->pts[i], &rng);
            sum += v;
            sum2 += v * v;
        }
        j->val[i] = (float)(sum / nw);
        if (j->se) {
            double var = nw > 1.0 ? (sum2 - sum * sum / nw) / (nw - 1.0) : 0.0;
            j->se[i] = (float)sqrt(var > 0.0 ? var / nw : 0.0);
        }
    }
}

int geomlib_mcgp2d_solve(const geomlib_mcgp2d_scene *s, const geomlib_mcgp2d_problem *pb,
                         const geomlib_mcgp_params *pr, const geomlib_vec2 *pts, size_t n,
                         float *values, float *se) {
    solve2_job j;
    if (!s || !pb || !pr || !pb->dirichlet || !(pb->screening >= 0.0f) || !pr->walks ||
        (n && (!pts || !values)))
        return GEOMLIB_MCGP_ERROR_INVALID;
    j.c.s = s;
    j.c.pb = pb;
    j.c.pr = pr;
    j.c.lam = sqrt((double)pb->screening);
    j.c.eps = pr->epsilon > 0.0f ? pr->epsilon : 1e-3f * s->diag;
    j.pts = pts;
    j.val = values;
    j.se = se;
    geomlib_parallel_for(n, 1, pr->num_threads, solve2_range, &j);
    return GEOMLIB_MCGP_SUCCESS;
}

/* ---------------------------------------------------------------------------
 * Gradient
 * ------------------------------------------------------------------------- */

/* Screened over Laplace ratio of the disk gradient kernel at the centre:
 * λ[K1(λr) − K1(λR) I1(λr)/I1(λR)] / (1/r − r/R²). */
static double grad_kernel_ratio2(double lam, double r, double R) {
    double k0 = 1.0 / r - r / (R * R), zr = lam * R, zt = lam * r, ks;
    if (zr < 1e-6 || !(k0 > 0.0)) return 1.0;
    if (zr > 700.0) ks = lam * geomlib_bessel_k1(zt);
    else ks = lam * (geomlib_bessel_k1(zt) -
                     geomlib_bessel_k1(zr) * geomlib_bessel_i1(zt) / geomlib_bessel_i1(zr));
    return ks / k0;
}

typedef struct grad2_job {
    mc2_ctx c;
    const geomlib_vec2 *pts;
    geomlib_vec2 *grad;
} grad2_job;

static void grad2_range(size_t b, size_t e, unsigned tid, void *u) {
    grad2_job *j = (grad2_job *)u;
    const geomlib_mcgp2d_scene *s = j->c.s;
    const geomlib_mcgp2d_problem *pb = j->c.pb;
    const double lam = j->c.lam;
    size_t i;
    (void)tid;
    for (i = b; i < e; ++i) {
        geomlib_pcg32 rng;
        geomlib_vec2 x = j->pts[i];
        double g[2] = {0.0, 0.0}, cdisk;
        float R = seg_closest(&s->dir, x, NULL);
        uint32_t k;
        if (s->neu.n) {
            float dn = seg_closest(&s->neu, x, NULL);
            if (dn < R) R = dn;
        }
        R *= 0.99f;
        if (lam > 0.0 && lam * R > 600.0) R = (float)(600.0 / lam);
        geomlib_pcg32_init(&rng, j->c.pr->seed, (uint64_t)i);
        if (!(R > j->c.eps)) {
            j->grad[i].x = j->grad[i].y = 0.0f;
            continue;
        }
        cdisk = lam * R < 1e-6 ? 2.0 / R : lam / geomlib_bessel_i1(lam * R);
        for (k = 0; k < j->c.pr->walks; ++k) {
            geomlib_vec2 w = sample_dir2(&rng, NULL);
            geomlib_vec2 xp = {x.x + R * w.x, x.y + R * w.y}, xm = {x.x - R * w.x, x.y - R * w.y};
            /* Antithetic pair on a shared stream (correlated paths). */
            geomlib_pcg32 r2 = rng;
            double up = walk2(&j->c, xp, &rng), um = walk2(&j->c, xm, &r2);
            double a = 0.5 * cdisk * (up - um);
            g[0] += a * w.x;
            g[1] += a * w.y;
            if (pb->source) {
                float t;
                geomlib_vec2 d = sample_dir2(&rng, NULL);
                double wt, f;
                do {
                    t = geomlib_pcg32_nextf(&rng);
                } while (geomlib_pcg32_nextf(&rng) > 1.0f - t * t || t <= 0.0f);
                wt = (2.0 / 3.0) * R * grad_kernel_ratio2(lam, (double)t * R, R);
                {
                    geomlib_vec2 y = {x.x + d.x * t * R, x.y + d.y * t * R};
                    f = pb->source(y, pb->user);
                }
                g[0] += wt * f * d.x;
                g[1] += wt * f * d.y;
            }
        }
        j->grad[i].x = (float)(g[0] / j->c.pr->walks);
        j->grad[i].y = (float)(g[1] / j->c.pr->walks);
    }
}

int geomlib_mcgp2d_solve_gradient(const geomlib_mcgp2d_scene *s, const geomlib_mcgp2d_problem *pb,
                                  const geomlib_mcgp_params *pr, const geomlib_vec2 *pts, size_t n,
                                  geomlib_vec2 *grad) {
    grad2_job j;
    if (!s || !pb || !pr || !pb->dirichlet || !(pb->screening >= 0.0f) || !pr->walks ||
        (n && (!pts || !grad)))
        return GEOMLIB_MCGP_ERROR_INVALID;
    j.c.s = s;
    j.c.pb = pb;
    j.c.pr = pr;
    j.c.lam = sqrt((double)pb->screening);
    j.c.eps = pr->epsilon > 0.0f ? pr->epsilon : 1e-3f * s->diag;
    j.pts = pts;
    j.grad = grad;
    geomlib_parallel_for(n, 1, pr->num_threads, grad2_range, &j);
    return GEOMLIB_MCGP_SUCCESS;
}

/* ---------------------------------------------------------------------------
 * 2D Boundary Value Cache (BVC): cache boundary samples and evaluate u at
 * many points without repeated walks. Mirrors the 3D BVC structure with 2D
 * Green's functions (G_0 = ln(R/r)/(2π) for Laplace, G_λ = K₀(λr)/(2π) for
 * screened).
 * ------------------------------------------------------------------------- */

typedef struct bh2_node {
    double c[2], rad;
    double lo[2], hi[2];
    double s, ps[2];
    double du[2], dn[2];
    double mdu[4], mdn[4], qs[4];
    double err_bound;
    uint32_t first, count, left, right;
    uint8_t has_neu;
} bh2_node;

struct geomlib_mcgp2d_bvc {
    const geomlib_mcgp2d_scene *scene;
    const geomlib_mcgp2d_problem *problem;
    double lam;
    geomlib_vec2 *pos, *nrm;
    float *u, *q;
    double *w;
    uint8_t *dir;
    size_t n;
    geomlib_vec2 *vpos;
    double *vwf;
    size_t nv;
    bh2_node *nodes;
    size_t nnodes;
    double *it_p, *it_s, *it_du, *it_dn;
    uint8_t *it_neu;
    float *it_u;
    size_t nit;
};

#define BH2_LEAF 8

static void bh2_moments(struct geomlib_mcgp2d_bvc *c, uint32_t id);

static uint32_t bh2_node_build(struct geomlib_mcgp2d_bvc *c, const double *p, uint32_t *idx,
                               uint32_t first, uint32_t count) {
    uint32_t id = (uint32_t)c->nnodes++, i;
    bh2_node *nd = &c->nodes[id];
    int k;
    memset(nd, 0, sizeof(*nd));
    for (k = 0; k < 2; ++k) { nd->lo[k] = DBL_MAX; nd->hi[k] = -DBL_MAX; }
    for (i = first; i < first + count; ++i)
        for (k = 0; k < 2; ++k) {
            double v = p[2 * idx[i] + k];
            nd->c[k] += v;
            if (v < nd->lo[k]) nd->lo[k] = v;
            if (v > nd->hi[k]) nd->hi[k] = v;
        }
    for (k = 0; k < 2; ++k) nd->c[k] /= count;
    nd->first = first;
    if (count <= BH2_LEAF) { nd->count = count; return id; }
    {
        int axis = (nd->hi[0] - nd->lo[0]) > (nd->hi[1] - nd->lo[1]) ? 0 : 1;
        double mid = 0.5 * (nd->lo[axis] + nd->hi[axis]);
        uint32_t i = first, j = first + count;
        while (i < j) {
            if (p[2 * idx[i] + axis] < mid) ++i;
            else { uint32_t t = idx[i]; idx[i] = idx[--j]; idx[j] = t; }
        }
        uint32_t nl = (uint32_t)(i - first);
        if (nl == 0 || nl == count) nl = count / 2;
        uint32_t l = bh2_node_build(c, p, idx, first, nl);
        uint32_t r = bh2_node_build(c, p, idx, first + nl, count - nl);
        c->nodes[id].left = l;
        c->nodes[id].right = r;
    }
    return id;
}

static void bh2_moments(struct geomlib_mcgp2d_bvc *c, uint32_t id) {
    bh2_node *nd = &c->nodes[id];
    uint32_t i, end;
    int k;
    if (!nd->count) {
        bh2_moments(c, nd->left);
        bh2_moments(c, nd->right);
    }
    end = nd->count ? nd->first + nd->count : 0;
    if (nd->count) {
        for (i = nd->first; i < end; ++i) {
            double r2 = 0.0;
            nd->s += c->it_s[i];
            double dl[2];
            int l;
            for (k = 0; k < 2; ++k) {
                double d = c->it_p[2 * i + k] - nd->c[k];
                dl[k] = d;
                nd->ps[k] += c->it_s[i] * d;
                nd->du[k] += c->it_du[2 * i + k];
                nd->dn[k] += c->it_dn[2 * i + k];
                r2 += d * d;
            }
            for (k = 0; k < 2; ++k)
                for (l = 0; l < 2; ++l) {
                    nd->mdu[2 * k + l] += c->it_du[2 * i + k] * dl[l];
                    nd->mdn[2 * k + l] += c->it_dn[2 * i + k] * dl[l];
                    nd->qs[2 * k + l] += c->it_s[i] * dl[k] * dl[l];
                }
            if (r2 > nd->rad * nd->rad) nd->rad = sqrt(r2);
            nd->has_neu |= c->it_neu[i];
        }
        {
            double err2 = 0.0;
            int j;
            for (j = 0; j < 4; ++j)
                err2 += nd->qs[j] * nd->qs[j] + nd->mdu[j] * nd->mdu[j] + nd->mdn[j] * nd->mdn[j];
            nd->err_bound = sqrt(err2);
        }
    } else {
        const bh2_node *ch[2];
        int q;
        ch[0] = &c->nodes[nd->left];
        ch[1] = &c->nodes[nd->right];
        for (q = 0; q < 2; ++q) {
            double off2 = 0.0, o[2];
            int l;
            for (k = 0; k < 2; ++k) o[k] = ch[q]->c[k] - nd->c[k];
            for (k = 0; k < 2; ++k)
                for (l = 0; l < 2; ++l) {
                    nd->mdu[2 * k + l] += ch[q]->mdu[2 * k + l] + ch[q]->du[k] * o[l];
                    nd->mdn[2 * k + l] += ch[q]->mdn[2 * k + l] + ch[q]->dn[k] * o[l];
                    nd->qs[2 * k + l] += ch[q]->qs[2 * k + l] + ch[q]->ps[k] * o[l] + o[k] * ch[q]->ps[l] +
                                         ch[q]->s * o[k] * o[l];
                }
            nd->s += ch[q]->s;
            for (k = 0; k < 2; ++k) {
                double d = ch[q]->c[k] - nd->c[k];
                nd->ps[k] += ch[q]->ps[k] + d * ch[q]->s;
                nd->du[k] += ch[q]->du[k];
                nd->dn[k] += ch[q]->dn[k];
                off2 += d * d;
            }
            if (sqrt(off2) + ch[q]->rad > nd->rad) nd->rad = sqrt(off2) + ch[q]->rad;
            nd->has_neu |= ch[q]->has_neu;
        }
        {
            double err2 = 0.0;
            int j;
            for (j = 0; j < 4; ++j)
                err2 += nd->qs[j] * nd->qs[j] + nd->mdu[j] * nd->mdu[j] + nd->mdn[j] * nd->mdn[j];
            nd->err_bound = sqrt(err2);
        }
    }
}

/* ---------------------------------------------------------------------------
 * Point-in-domain test (even-odd rule over both boundary sets, so segment
 * orientation does not matter).
 * ------------------------------------------------------------------------- */

static int seg_crossings(const seg_set *s, geomlib_vec2 p) {
    size_t i;
    int count = 0;
    for (i = 0; i < s->n; ++i) {
        geomlib_vec2 a = s->a[i], b = s->b[i];
        if ((a.y > p.y) != (b.y > p.y)) {
            float t = (p.y - a.y) / (b.y - a.y);
            if (p.x < a.x + t * (b.x - a.x)) ++count;
        }
    }
    return count;
}

static int scene_inside(const geomlib_mcgp2d_scene *s, geomlib_vec2 p) {
    return (seg_crossings(&s->dir, p) + seg_crossings(&s->neu, p)) & 1;
}

/* Sample boundary points on Dirichlet and Neumann segments. Samples lie on
 * the boundary; normals point outward (Dirichlet ones are oriented with the
 * inside test, Neumann ones come from the domain-on-the-left convention). */
static void bvc2d_sample_segments(geomlib_mcgp2d_bvc *c, const geomlib_mcgp2d_scene *sc,
                                  const seg_set *ss, int is_dir,
                                  size_t count, float offset, geomlib_pcg32 *rng) {
    size_t i, start = c->n;
    if (!count || !ss->n || ss->total_length <= 0.0) return;
    for (i = 0; i < count; ++i) {
        /* Stratified by arc length: one sample per equal-length stratum. */
        double u = ((double)i + geomlib_pcg32_nextd(rng)) * (ss->total_length / (double)count);
        size_t j;
        float t, len;
        geomlib_vec2 a, b, nrm, p;
        for (j = 0; j < ss->n && u > ss->cdf[j]; ++j) {}
        if (j >= ss->n) j = ss->n - 1;
        u = j > 0 ? u - ss->cdf[j - 1] : u;
        len = ss->cdf[j] - (j > 0 ? ss->cdf[j - 1] : 0.0);
        t = len > 0.0 ? (float)(u / len) : 0.5f;
        a = ss->a[j]; b = ss->b[j];
        p.x = a.x + t * (b.x - a.x);
        p.y = a.y + t * (b.y - a.y);
        nrm.x = b.y - a.y; nrm.y = -(b.x - a.x); /* outward: domain on the left */
        len = sqrtf(nrm.x * nrm.x + nrm.y * nrm.y);
        if (len > 0.0f) { nrm.x /= len; nrm.y /= len; }
        if (is_dir) {
            geomlib_vec2 pp = {p.x + offset * nrm.x, p.y + offset * nrm.y};
            geomlib_vec2 pm = {p.x - offset * nrm.x, p.y - offset * nrm.y};
            int in_p = scene_inside(sc, pp), in_m = scene_inside(sc, pm);
            if (in_p == in_m) continue; /* no clear interior side */
            if (in_p) { nrm.x = -nrm.x; nrm.y = -nrm.y; }
        }
        c->pos[c->n] = p;
        c->nrm[c->n] = nrm;
        c->dir[c->n] = (uint8_t)is_dir;
        ++c->n;
    }
    /* Samples are uniform by arc length: each represents L / kept. */
    for (i = start; i < c->n; ++i) c->w[i] = ss->total_length / (double)(c->n - start);
}

/* Distance from point to Neumann boundary. */
static float neumann2d_distance(const geomlib_mcgp2d_scene *s, geomlib_vec2 p) {
    return s->neu.n ? seg_closest(&s->neu, p, NULL) : FLT_MAX;
}

geomlib_mcgp2d_bvc *geomlib_mcgp2d_bvc_build_ex(const geomlib_mcgp2d_scene *scene,
                                               const geomlib_mcgp2d_problem *problem,
                                               const geomlib_mcgp_params *params,
                                               size_t samples, float offset,
                                               const geomlib_mcgp2d_bvc_opts *opts) {
    geomlib_mcgp2d_bvc *c;
    geomlib_pcg32 rng;
    geomlib_vec2 *probe = NULL;
    float *uval = NULL, *delta = NULL;
    double ld = 0.0, ln = 0.0;
    size_t i, nd, nn;
    int ok = 1;
    if (!scene || !problem || !params || !problem->dirichlet || !(problem->screening >= 0.0f) || !samples || !params->walks)
        return NULL;
    if (offset <= 0.0f) offset = 2e-2f * scene->diag;
    ld = scene->dir.total_length;
    ln = scene->neu.total_length;
    if (ld + ln <= 0.0) {
        return NULL;
    }
    nd = (size_t)((double)samples * ld / (ld + ln) + 0.5);
    if (nd < 1) nd = 1;
    nn = scene->neu.n && samples > nd ? samples - nd : 0;
    c = (geomlib_mcgp2d_bvc *)calloc(1, sizeof(*c));
    if (!c) return NULL;
    c->scene = scene;
    c->problem = problem;
    c->lam = sqrt((double)problem->screening);
    c->pos = (geomlib_vec2 *)malloc((nd + nn) * sizeof(geomlib_vec2));
    c->nrm = (geomlib_vec2 *)malloc((nd + nn) * sizeof(geomlib_vec2));
    c->u = (float *)malloc((nd + nn) * sizeof(float));
    c->q = (float *)malloc((nd + nn) * sizeof(float));
    c->w = (double *)malloc((nd + nn) * sizeof(double));
    c->dir = (uint8_t *)malloc(nd + nn);
    probe = (geomlib_vec2 *)malloc((nd + nn) * sizeof(geomlib_vec2));
    uval = (float *)malloc((nd + nn) * sizeof(float));
    if (!c->pos || !c->nrm || !c->u || !c->q || !c->w || !c->dir || !probe || !uval) {
        ok = 0;
        goto done;
    }
    geomlib_pcg32_init(&rng, params->seed ^ 0xB5C0FBCFEC4D3B2Full, 0x6A09E667F3BCC909ull);
    bvc2d_sample_segments(c, scene, &scene->dir, 1, nd, offset, &rng);
    if (nn) bvc2d_sample_segments(c, scene, &scene->neu, 0, nn, offset, &rng);

    /* Adaptive offset near Neumann edges: shrink offset to keep gradient ball clear. */
    if (scene->neu.n) {
        delta = (float *)malloc(c->n * sizeof(float));
        if (!delta) { ok = 0; goto done; }
        for (i = 0; i < c->n; ++i) {
            if (c->dir[i]) {
                float dN = neumann2d_distance(scene, c->pos[i]);
                delta[i] = offset < 0.5f * dN ? offset : 0.5f * dN;
            }
        }
    }
    /* Probes sit inside the domain, offset along the normal. The boundary
     * value is known exactly on Dirichlet samples, so q from a one-sided
     * difference: q = (g - u(x - δn)) / δ + O(δ). On Neumann samples both
     * q (given) and u (from the walk at the probe) are needed:
     * u(x) ≈ u(x - δn) + δ q. */
    {
        size_t k = 0;
        for (i = 0; i < c->n; ++i) {
            float d = (delta && c->dir[i]) ? delta[i] : offset;
            probe[k].x = c->pos[i].x - d * c->nrm[i].x;
            probe[k].y = c->pos[i].y - d * c->nrm[i].y;
            if (c->dir[i]) c->u[i] = problem->dirichlet(c->pos[i], problem->user);
            else c->q[i] = problem->neumann ? problem->neumann(c->pos[i], c->nrm[i], problem->user) : 0.0f;
            ++k;
        }
        if (k && !(opts && opts->exact_u && opts->exact_grad) &&
            geomlib_mcgp2d_solve(scene, problem, params, probe, k, uval, NULL) != GEOMLIB_MCGP_SUCCESS) {
            ok = 0;
            goto done;
        }
        k = 0;
        for (i = 0; i < c->n; ++i) {
            float d = (delta && c->dir[i]) ? delta[i] : offset;
            if (c->dir[i]) {
                if (!(opts && opts->exact_grad)) c->q[i] = (c->u[i] - uval[k]) / d;
            } else if (!(opts && opts->exact_u)) {
                c->u[i] = uval[k] + d * c->q[i];
            }
            ++k;
        }
    }

    /* Diagnostic overrides: exact boundary data instead of walk estimates. */
    if (opts && opts->exact_grad) {
        for (i = 0; i < c->n; ++i) {
            if (c->dir[i]) {
                geomlib_vec2 g = opts->exact_grad(c->pos[i], opts->user);
                c->q[i] = g.x * c->nrm[i].x + g.y * c->nrm[i].y;
            }
        }
    }
    if (opts && opts->exact_u) {
        for (i = 0; i < c->n; ++i)
            c->u[i] = opts->exact_u(c->pos[i], c->nrm[i], c->dir[i] ? 0 : 1, opts->user);
    }

    /* Source quadrature: 2D jittered grid. */
    if (problem->source) {
        float lo[2] = {FLT_MAX, FLT_MAX}, hi[2] = {-FLT_MAX, -FLT_MAX};
        double h, area;
        int32_t nx, ny, ix, iy;
        size_t cap, k = 0;
        for (i = 0; i < scene->dir.n; ++i) {
            if (scene->dir.a[i].x < lo[0]) lo[0] = scene->dir.a[i].x;
            if (scene->dir.a[i].x > hi[0]) hi[0] = scene->dir.a[i].x;
            if (scene->dir.a[i].y < lo[1]) lo[1] = scene->dir.a[i].y;
            if (scene->dir.a[i].y > hi[1]) hi[1] = scene->dir.a[i].y;
            if (scene->dir.b[i].x < lo[0]) lo[0] = scene->dir.b[i].x;
            if (scene->dir.b[i].x > hi[0]) hi[0] = scene->dir.b[i].x;
            if (scene->dir.b[i].y < lo[1]) lo[1] = scene->dir.b[i].y;
            if (scene->dir.b[i].y > hi[1]) hi[1] = scene->dir.b[i].y;
        }
        area = (double)(hi[0] - lo[0]) * (hi[1] - lo[1]);
        h = sqrt(area / (4.0 * (double)samples));
        nx = (int32_t)ceil((hi[0] - lo[0]) / h);
        ny = (int32_t)ceil((hi[1] - lo[1]) / h);
        cap = (size_t)nx * ny;
        c->vpos = (geomlib_vec2 *)malloc(cap * sizeof(geomlib_vec2));
        c->vwf = (double *)malloc(cap * sizeof(double));
        if (!c->vpos || !c->vwf) { ok = 0; goto done; }
        for (iy = 0; iy < ny; ++iy)
            for (ix = 0; ix < nx; ++ix) {
                geomlib_vec2 p;
                p.x = lo[0] + (float)((ix + geomlib_pcg32_nextd(&rng)) * h);
                p.y = lo[1] + (float)((iy + geomlib_pcg32_nextd(&rng)) * h);
                c->vpos[k] = p;
                c->vwf[k] = h * h * problem->source(p, problem->user);
                ++k;
            }
        c->nv = k;
    }
    if (ok && c->n > 0) {
        /* Build Barnes-Hut tree. */
        double *p = (double *)malloc(2 * c->n * sizeof(double));
        uint32_t *idx = (uint32_t *)malloc(c->n * sizeof(uint32_t));
        size_t max_nodes = 2 * c->n;
        if (!p || !idx) { free(p); free(idx); ok = 0; goto done; }
        for (i = 0; i < c->n; ++i) {
            p[2 * i] = c->pos[i].x;
            p[2 * i + 1] = c->pos[i].y;
            idx[i] = (uint32_t)i;
        }
        c->nodes = (bh2_node *)malloc(max_nodes * sizeof(bh2_node));
        if (!c->nodes) { free(p); free(idx); ok = 0; goto done; }
        c->nnodes = 0;
        bh2_node_build(c, p, idx, 0, (uint32_t)c->n);
        /* Allocate iteration arrays and copy data. */
        c->nit = c->n;
        c->it_p = (double *)malloc(2 * c->nit * sizeof(double));
        c->it_s = (double *)malloc(c->nit * sizeof(double));
        c->it_du = (double *)malloc(2 * c->nit * sizeof(double));
        c->it_dn = (double *)malloc(2 * c->nit * sizeof(double));
        c->it_neu = (uint8_t *)malloc(c->nit * sizeof(uint8_t));
        c->it_u = (float *)malloc(c->nit * sizeof(float));
        if (!c->it_p || !c->it_s || !c->it_du || !c->it_dn || !c->it_neu || !c->it_u) {
            free(p); free(idx); ok = 0; goto done;
        }
        for (i = 0; i < c->n; ++i) {
            size_t src = idx[i];
            double w = c->w[src];
            c->it_p[2 * i] = c->pos[src].x;
            c->it_p[2 * i + 1] = c->pos[src].y;
            c->it_s[i] = w * c->q[src];
            c->it_du[2 * i] = w * c->u[src] * c->nrm[src].x;
            c->it_du[2 * i + 1] = w * c->u[src] * c->nrm[src].y;
            c->it_dn[2 * i] = w * c->nrm[src].x;
            c->it_dn[2 * i + 1] = w * c->nrm[src].y;
            c->it_neu[i] = c->dir[src] ? 0 : 1;
            c->it_u[i] = c->u[src];
        }
        bh2_moments(c, 0);
        free(p);
        free(idx);
    }
done:
    free(probe);
    free(uval);
    free(delta);
    if (!ok) {
        geomlib_mcgp2d_bvc_free(c);
        return NULL;
    }
    return c;
}

geomlib_mcgp2d_bvc *geomlib_mcgp2d_bvc_build(const geomlib_mcgp2d_scene *scene,
                                             const geomlib_mcgp2d_problem *problem,
                                             const geomlib_mcgp_params *params,
                                             size_t samples, float offset) {
    return geomlib_mcgp2d_bvc_build_ex(scene, problem, params, samples, offset, NULL);
}

void geomlib_mcgp2d_bvc_free(geomlib_mcgp2d_bvc *cache) {
    if (!cache) return;
    free(cache->pos);
    free(cache->nrm);
    free(cache->u);
    free(cache->q);
    free(cache->w);
    free(cache->dir);
    free(cache->vpos);
    free(cache->vwf);
    free(cache->nodes);
    free(cache->it_p);
    free(cache->it_s);
    free(cache->it_du);
    free(cache->it_dn);
    free(cache->it_neu);
    free(cache->it_u);
    free(cache);
}

typedef struct bh2_acc {
    double single, dbl_u, dbl_1;
} bh2_acc;

/* 2D Green's function kernel evaluation.
 * G_0(r) = -ln(r)/(2π)
 * G_λ(r) = K0(λr)/(2π) for screened case
 * ∂G/∂n_y involves K1 Bessel function. */
static void bh2_eval_node(const geomlib_mcgp2d_bvc *c, uint32_t id, const double x[2], double theta2,
                          double lam, bh2_acc *a) {
    const double inv2pi = 1.0 / (2.0 * MC2_PI);
    const bh2_node *nd = &c->nodes[id];
    double d[2], r2;
    d[0] = x[0] - nd->c[0]; d[1] = x[1] - nd->c[1];
    r2 = d[0] * d[0] + d[1] * d[1];
    if (r2 <= 1e-20) {
        /* Query point is at or very near the centre; skip this node to avoid NaN. */
        if (!nd->count) {
            bh2_eval_node(c, nd->left, x, theta2, lam, a);
            bh2_eval_node(c, nd->right, x, theta2, lam, a);
        }
        return;
    }
    {
        double theta2_eff = theta2;
        if (nd->err_bound > 0.0) {
            double scale = 1.0 / (1.0 + nd->err_bound);
            theta2_eff = theta2 * scale * scale;
        }
        if (nd->rad * nd->rad < theta2_eff * r2) {
            /* Taylor expansion in y about the centre to second order.
             * 2D Green's function: G = k * K0(λr) for screened, G = k * (-ln r) for Laplace.
             * ∇_y G = d * F where F involves K1. */
            double r = sqrt(r2), r3 = r2 * r;
            double G, F, F0, H2, H20;
            double dQd = 0.0, dMd = 0.0, dNd = 0.0;
            int u_, v_;
            if (lam > 0.0) {
                /* Screened: G = K0(λr)/(2π), ∂G/∂r = -λ K1(λr)/(2π) */
                double lr = lam * r;
                G = inv2pi * geomlib_bessel_k0(lr);
                F = inv2pi * lam * geomlib_bessel_k1(lr) / r;
                F0 = inv2pi / r;
                /* Second derivative: H2 ≈ (λ²r² K0 + 3λr K1 + 3)/(2π r³) for large r */
                H2 = inv2pi * (lr * lr * geomlib_bessel_k0(lr) + 3.0 * lr * geomlib_bessel_k1(lr) + 3.0) / r3;
                H20 = 3.0 * inv2pi / r3;
            } else {
                /* Laplace: G = -ln(r)/(2π), ∂G/∂r = -1/(2πr) */
                G = -inv2pi * log(r);
                F = inv2pi / r2;
                F0 = inv2pi / r2;
                H2 = 2.0 * inv2pi / r3;
                H20 = 2.0 * inv2pi / r3;
            }
            for (u_ = 0; u_ < 2; ++u_)
                for (v_ = 0; v_ < 2; ++v_) {
                    dQd += d[u_] * nd->qs[2 * u_ + v_] * d[v_];
                    dMd += d[u_] * nd->mdu[2 * u_ + v_] * d[v_];
                    dNd += d[u_] * nd->mdn[2 * u_ + v_] * d[v_];
                }
            a->single += G * nd->s + F * (nd->ps[0] * d[0] + nd->ps[1] * d[1]) +
                         0.5 * (-F * (nd->qs[0] + nd->qs[3]) + H2 * dQd);
            a->dbl_u += F * (nd->du[0] * d[0] + nd->du[1] * d[1]) -
                        F * (nd->mdu[0] + nd->mdu[3]) + H2 * dMd;
            a->dbl_1 += F0 * (nd->dn[0] * d[0] + nd->dn[1] * d[1]) -
                        F0 * (nd->mdn[0] + nd->mdn[3]) + H20 * dNd;
            return;
        }
    }
    if (nd->count) {
        uint32_t i;
        for (i = nd->first; i < nd->first + nd->count; ++i) {
            double dx = x[0] - c->it_p[2 * i], dy = x[1] - c->it_p[2 * i + 1];
            double q2 = dx * dx + dy * dy, r, G, F, F0;
            if (q2 <= 0.0) continue;
            r = sqrt(q2);
            if (lam > 0.0) {
                double lr = lam * r;
                G = inv2pi * geomlib_bessel_k0(lr);
                F = inv2pi * lam * geomlib_bessel_k1(lr) / r;
                F0 = inv2pi / r;
            } else {
                G = -inv2pi * log(r);
                F = inv2pi / q2;
                F0 = inv2pi / q2;
            }
            a->single += G * c->it_s[i];
            a->dbl_u += F * (c->it_du[2 * i] * dx + c->it_du[2 * i + 1] * dy);
            a->dbl_1 += F0 * (c->it_dn[2 * i] * dx + c->it_dn[2 * i + 1] * dy);
        }
        return;
    }
    bh2_eval_node(c, nd->left, x, theta2, lam, a);
    bh2_eval_node(c, nd->right, x, theta2, lam, a);
}

/* Nearest Neumann sample (branch and bound on node bounds). */
static void bh2_nearest_neu(const geomlib_mcgp2d_bvc *c, uint32_t id, const double x[2], double *best, float *u) {
    const bh2_node *nd = &c->nodes[id];
    double d2 = 0.0;
    int k;
    if (!nd->has_neu) return;
    for (k = 0; k < 2; ++k) {
        double t = x[k] < nd->lo[k] ? nd->lo[k] - x[k] : (x[k] > nd->hi[k] ? x[k] - nd->hi[k] : 0.0);
        d2 += t * t;
    }
    if (d2 >= *best) return;
    if (nd->count) {
        uint32_t i;
        for (i = nd->first; i < nd->first + nd->count; ++i) {
            double dx = x[0] - c->it_p[2 * i], dy = x[1] - c->it_p[2 * i + 1];
            double q2 = dx * dx + dy * dy;
            if (c->it_neu[i] && q2 < *best) { *best = q2; *u = c->it_u[i]; }
        }
        return;
    }
    bh2_nearest_neu(c, nd->left, x, best, u);
    bh2_nearest_neu(c, nd->right, x, best, u);
}

int geomlib_mcgp2d_bvc_eval(const geomlib_mcgp2d_bvc *cache, const geomlib_vec2 *points, size_t n,
                            float *values, float theta) {
    size_t i;
    double theta2;
    if (!cache || !cache->nodes || !points || !values || !n) return GEOMLIB_MCGP_ERROR_INVALID;
    theta2 = (double)theta * theta;
    for (i = 0; i < n; ++i) {
        double x[2] = {points[i].x, points[i].y};
        bh2_acc a = {0.0, 0.0, 0.0};
        double best = DBL_MAX;
        float u_near = 0.0f;
        double cval;
        bh2_eval_node(cache, 0, x, theta2, cache->lam, &a);
        bh2_nearest_neu(cache, 0, x, &best, &u_near);
        /* Get boundary value for regularization. */
        {
            geomlib_vec2 p = {points[i].x, points[i].y};
            float dD = FLT_MAX;
            geomlib_vec2 cp;
            if (cache->scene->dir.n) {
                seg_closest(&cache->scene->dir, p, &cp);
                dD = sqrtf((p.x-cp.x)*(p.x-cp.x) + (p.y-cp.y)*(p.y-cp.y));
            }
            float dN = neumann2d_distance(cache->scene, p);
            if (dD <= dN) {
                cval = cache->problem->dirichlet(cp, cache->problem->user);
            } else {
                cval = u_near;
            }
        }
        /* Representation formula: u(x) = ∫ G q dy - ∫ ∂G/∂n u dy, exact for
         * interior points. For the Laplace kernel the double layer of the
         * normal is -1, so cval(1 + dbl_1) is a zero-mean control variate
         * (it also handles the jump near the boundary). The screened kernel
         * has 1 + ∫∂G/∂n = λ²∫G dA ≠ 0, so the correction is only valid
         * for λ = 0. */
        values[i] = (float)(a.single - a.dbl_u +
                           (cache->lam > 0.0 ? 0.0 : cval * (1.0 + a.dbl_1)));
        /* Add source contribution. */
        if (cache->nv && cache->vpos && cache->vwf) {
            size_t k;
            double src = 0.0;
            for (k = 0; k < cache->nv; ++k) {
                double dx = x[0] - cache->vpos[k].x, dy = x[1] - cache->vpos[k].y;
                double r = sqrt(dx * dx + dy * dy);
                double G;
                if (r <= 0.0) continue;
                if (cache->lam > 0.0) {
                    G = geomlib_bessel_k0(cache->lam * r) / (2.0 * MC2_PI);
                } else {
                    G = -log(r) / (2.0 * MC2_PI);
                }
                src += G * cache->vwf[k];
            }
            values[i] += (float)src;
        }
        /* Boundary correction: if near a Neumann sample, blend in its value. */
        if (best < DBL_MAX && best < 0.01 * cache->scene->diag * cache->scene->diag) {
            float w = (float)exp(-best / (0.001 * cache->scene->diag * cache->scene->diag));
            values[i] = w * u_near + (1.0f - w) * values[i];
        }
    }
    return GEOMLIB_MCGP_SUCCESS;
}

size_t geomlib_mcgp2d_bvc_samples(const geomlib_mcgp2d_bvc *cache, const geomlib_vec2 **pos,
                                  const geomlib_vec2 **nrm, const float **u, const float **q) {
    if (!cache) return 0;
    if (pos) *pos = cache->pos;
    if (nrm) *nrm = cache->nrm;
    if (u) *u = cache->u;
    if (q) *q = cache->q;
    return cache->n;
}


