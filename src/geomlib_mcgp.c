/* Grid-free Monte Carlo PDE solvers (Walk on Spheres / Walk on Stars).
 * See include/geomlib/geomlib_mcgp.h and docs/contracts/mcgp.md. */
#include "geomlib/geomlib_mcgp.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_bvh.h"
#include "geomlib/geomlib_fast_winding.h"
#include "geomlib/geomlib_montecarlo.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_random.h"

#define MCGP_PI 3.14159265358979323846
#define MCGP_EDGE_LEAF 4

/* ---------------------------------------------------------------------------
 * Silhouette edge tree over the Neumann mesh
 * ------------------------------------------------------------------------- */

typedef struct mcgp_edge {
    uint32_t v0, v1;
    int32_t f0, f1; /* f1 < 0: boundary or non-manifold edge (always silhouette) */
} mcgp_edge;

typedef struct mcgp_enode {
    float bmin[3], bmax[3];
    uint32_t start, count; /* leaf range when count > 0 */
    uint32_t left, right;  /* children when count == 0 */
} mcgp_enode;

struct geomlib_mcgp_scene {
    const geomlib_trimesh *dmesh;
    const geomlib_trimesh *nmesh;
    geomlib_bvh dbvh;
    geomlib_accel *nacc;
    geomlib_mesh_sample_distribution ndist;
    geomlib_vec3 *fnormal; /* unit Neumann face normals */
    mcgp_edge *edges;
    size_t edge_count;
    mcgp_enode *enodes;
    size_t enode_count;
    geomlib_winding_tree *dwind;
    geomlib_winding_tree *nwind;
    geomlib_vec3 bmin, bmax;
    float diag;
    float plane_tol;
};

geomlib_mcgp_params geomlib_mcgp_params_default(void) {
    geomlib_mcgp_params p;
    p.walks = 256;
    p.max_steps = 1024;
    p.epsilon = 0.0f;
    p.seed = 0x9E3779B97F4A7C15ull;
    p.num_threads = 0;
    return p;
}

typedef struct edge_key {
    uint32_t a, b;
    int32_t face;
} edge_key;

static int cmp_edge_key(const void *pa, const void *pb) {
    const edge_key *x = (const edge_key *)pa, *y = (const edge_key *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return (x->face > y->face) - (x->face < y->face);
}

static int build_edges(geomlib_mcgp_scene *s) {
    const geomlib_trimesh *m = s->nmesh;
    size_t nt = m->triangle_count, nk = 3 * nt, i, j;
    edge_key *keys = (edge_key *)malloc(nk * sizeof(edge_key));
    if (!keys) return -1;
    for (i = 0; i < nt; ++i) {
        for (j = 0; j < 3; ++j) {
            uint32_t a = m->indices[3 * i + j], b = m->indices[3 * i + (j + 1) % 3];
            keys[3 * i + j].a = a < b ? a : b;
            keys[3 * i + j].b = a < b ? b : a;
            keys[3 * i + j].face = (int32_t)i;
        }
    }
    qsort(keys, nk, sizeof(edge_key), cmp_edge_key);
    s->edges = (mcgp_edge *)malloc(nk * sizeof(mcgp_edge));
    if (!s->edges) { free(keys); return -1; }
    s->edge_count = 0;
    for (i = 0; i < nk;) {
        size_t k = i + 1;
        mcgp_edge e;
        while (k < nk && keys[k].a == keys[i].a && keys[k].b == keys[i].b) ++k;
        e.v0 = keys[i].a;
        e.v1 = keys[i].b;
        e.f0 = keys[i].face;
        e.f1 = (k - i == 2) ? keys[i + 1].face : -1;
        s->edges[s->edge_count++] = e;
        i = k;
    }
    free(keys);
    return 0;
}

static void edge_bounds(const geomlib_mcgp_scene *s, uint32_t e, float *lo, float *hi) {
    geomlib_vec3 a = s->nmesh->vertices[s->edges[e].v0];
    geomlib_vec3 b = s->nmesh->vertices[s->edges[e].v1];
    lo[0] = fminf(a.x, b.x); lo[1] = fminf(a.y, b.y); lo[2] = fminf(a.z, b.z);
    hi[0] = fmaxf(a.x, b.x); hi[1] = fmaxf(a.y, b.y); hi[2] = fmaxf(a.z, b.z);
}

static float edge_centroid(const geomlib_mcgp_scene *s, uint32_t e, int axis) {
    geomlib_vec3 a = s->nmesh->vertices[s->edges[e].v0];
    geomlib_vec3 b = s->nmesh->vertices[s->edges[e].v1];
    float ca = axis == 0 ? a.x : axis == 1 ? a.y : a.z;
    float cb = axis == 0 ? b.x : axis == 1 ? b.y : b.z;
    return 0.5f * (ca + cb);
}

typedef struct mcgp_keyed {
    float key;
    mcgp_edge e;
} mcgp_keyed;

static int cmp_keyed(const void *pa, const void *pb) {
    float x = ((const mcgp_keyed *)pa)->key, y = ((const mcgp_keyed *)pb)->key;
    return (x > y) - (x < y);
}

/* Partition of edges[start, start+count) around the median. */
static uint32_t build_enode(geomlib_mcgp_scene *s, uint32_t start, uint32_t count) {
    uint32_t id = (uint32_t)s->enode_count++, i;
    mcgp_enode *n = &s->enodes[id];
    float cmin[3] = {FLT_MAX, FLT_MAX, FLT_MAX}, cmax[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    int axis = 0, k;
    n->bmin[0] = n->bmin[1] = n->bmin[2] = FLT_MAX;
    n->bmax[0] = n->bmax[1] = n->bmax[2] = -FLT_MAX;
    for (i = start; i < start + count; ++i) {
        float lo[3], hi[3];
        edge_bounds(s, i, lo, hi);
        for (k = 0; k < 3; ++k) {
            float c = edge_centroid(s, i, k);
            if (lo[k] < n->bmin[k]) n->bmin[k] = lo[k];
            if (hi[k] > n->bmax[k]) n->bmax[k] = hi[k];
            if (c < cmin[k]) cmin[k] = c;
            if (c > cmax[k]) cmax[k] = c;
        }
    }
    if (count <= MCGP_EDGE_LEAF) {
        n->start = start;
        n->count = count;
        n->left = n->right = 0;
        return id;
    }
    for (k = 1; k < 3; ++k)
        if (cmax[k] - cmin[k] > cmax[axis] - cmin[axis]) axis = k;
    {
        /* Sort the range by centroid along the split axis; split at the median. */
        uint32_t mid = start + count / 2;
        mcgp_keyed *tmp = (mcgp_keyed *)malloc(count * sizeof(mcgp_keyed));
        if (tmp) {
            for (i = 0; i < count; ++i) {
                tmp[i].key = edge_centroid(s, start + i, axis);
                tmp[i].e = s->edges[start + i];
            }
            qsort(tmp, count, sizeof(mcgp_keyed), cmp_keyed);
            for (i = 0; i < count; ++i) s->edges[start + i] = tmp[i].e;
            free(tmp);
        }
        {
            uint32_t half = mid - start;
            uint32_t l = build_enode(s, start, half);
            uint32_t r = build_enode(s, mid, count - half);
            n = &s->enodes[id];
            n->start = 0;
            n->count = 0;
            n->left = l;
            n->right = r;
        }
    }
    return id;
}

static float box_dist2(const float *lo, const float *hi, geomlib_vec3 p) {
    float d = 0.0f, q[3];
    int k;
    q[0] = p.x; q[1] = p.y; q[2] = p.z;
    for (k = 0; k < 3; ++k) {
        float t = 0.0f;
        if (q[k] < lo[k]) t = lo[k] - q[k];
        else if (q[k] > hi[k]) t = q[k] - hi[k];
        d += t * t;
    }
    return d;
}

static float seg_dist2(geomlib_vec3 p, geomlib_vec3 a, geomlib_vec3 b) {
    geomlib_vec3 ab = geomlib_vec3_sub(b, a), ap = geomlib_vec3_sub(p, a);
    float l2 = geomlib_vec3_dot(ab, ab), t = 0.0f;
    geomlib_vec3 c;
    if (l2 > 0.0f) {
        t = geomlib_vec3_dot(ap, ab) / l2;
        if (t < 0.0f) t = 0.0f;
        if (t > 1.0f) t = 1.0f;
    }
    c = geomlib_vec3_add(a, geomlib_vec3_mul(ab, t));
    c = geomlib_vec3_sub(p, c);
    return geomlib_vec3_dot(c, c);
}

static int is_silhouette(const geomlib_mcgp_scene *s, const mcgp_edge *e, geomlib_vec3 x) {
    const geomlib_trimesh *m = s->nmesh;
    geomlib_vec3 n0, n1, p;
    float s0, s1, tol = s->plane_tol;
    if (e->f1 < 0) return 1;
    n0 = s->fnormal[e->f0];
    n1 = s->fnormal[e->f1];
    p = m->vertices[e->v0];
    s0 = geomlib_vec3_dot(n0, geomlib_vec3_sub(x, p));
    s1 = geomlib_vec3_dot(n1, geomlib_vec3_sub(x, p));
    if (fabsf(s0) < tol && fabsf(s1) < tol && geomlib_vec3_dot(n0, n1) > 0.99999f) return 0;
    /* Opposite facing, or one face seen edge-on: treat as silhouette. A false
     * positive only shrinks the star radius, which stays valid. */
    return (s0 <= tol && s1 >= -tol) || (s0 >= -tol && s1 <= tol);
}

float geomlib_mcgp_silhouette_distance(const geomlib_mcgp_scene *s, geomlib_vec3 x) {
    uint32_t stack[128];
    int sp = 0;
    float best2 = FLT_MAX;
    if (!s || !s->nmesh || s->enode_count == 0) return FLT_MAX;
    stack[sp++] = 0;
    while (sp > 0) {
        const mcgp_enode *n = &s->enodes[stack[--sp]];
        if (box_dist2(n->bmin, n->bmax, x) >= best2) continue;
        if (n->count > 0) {
            uint32_t i;
            for (i = n->start; i < n->start + n->count; ++i) {
                const mcgp_edge *e = &s->edges[i];
                float d2 = seg_dist2(x, s->nmesh->vertices[e->v0], s->nmesh->vertices[e->v1]);
                if (d2 < best2 && is_silhouette(s, e, x)) best2 = d2;
            }
        } else if (sp + 2 <= 128) {
            const mcgp_enode *l = &s->enodes[n->left], *r = &s->enodes[n->right];
            float dl = box_dist2(l->bmin, l->bmax, x), dr = box_dist2(r->bmin, r->bmax, x);
            /* Push the farther child first so the nearer one is popped next. */
            if (dl < dr) { stack[sp++] = n->right; stack[sp++] = n->left; }
            else { stack[sp++] = n->left; stack[sp++] = n->right; }
        }
    }
    return best2 == FLT_MAX ? FLT_MAX : sqrtf(best2);
}

/* ---------------------------------------------------------------------------
 * Scene
 * ------------------------------------------------------------------------- */

static void grow_bounds(geomlib_mcgp_scene *s, const geomlib_trimesh *m) {
    size_t i;
    for (i = 0; i < m->vertex_count; ++i) {
        geomlib_vec3 v = m->vertices[i];
        s->bmin.x = fminf(s->bmin.x, v.x); s->bmin.y = fminf(s->bmin.y, v.y);
        s->bmin.z = fminf(s->bmin.z, v.z); s->bmax.x = fmaxf(s->bmax.x, v.x);
        s->bmax.y = fmaxf(s->bmax.y, v.y); s->bmax.z = fmaxf(s->bmax.z, v.z);
    }
}

static int mesh_ok(const geomlib_trimesh *m) {
    return m && m->vertices && m->indices && m->triangle_count > 0 && m->vertex_count > 0;
}

geomlib_mcgp_scene *geomlib_mcgp_scene_create(const geomlib_trimesh *dirichlet,
                                              const geomlib_trimesh *neumann) {
    geomlib_mcgp_scene *s;
    if (!mesh_ok(dirichlet)) return NULL;
    if (neumann && !mesh_ok(neumann)) return NULL;
    s = (geomlib_mcgp_scene *)calloc(1, sizeof(*s));
    if (!s) return NULL;
    s->dmesh = dirichlet;
    s->nmesh = neumann;
    s->bmin = geomlib_vec3_create(FLT_MAX, FLT_MAX, FLT_MAX);
    s->bmax = geomlib_vec3_create(-FLT_MAX, -FLT_MAX, -FLT_MAX);
    grow_bounds(s, dirichlet);
    if (neumann) grow_bounds(s, neumann);
    s->diag = geomlib_vec3_length(geomlib_vec3_sub(s->bmax, s->bmin));
    s->plane_tol = 1e-6f * s->diag;
    if (geomlib_bvh_build(&s->dbvh, dirichlet, GEOMLIB_BVH_QUALITY_MEDIUM) != 0) {
        free(s);
        return NULL;
    }
    s->dwind = geomlib_winding_tree_build(dirichlet, 8);
    if (neumann) {
        size_t i;
        s->nacc = geomlib_accel_create(neumann, GEOMLIB_ACCEL_AUTO);
        s->nwind = geomlib_winding_tree_build(neumann, 8);
        s->fnormal = (geomlib_vec3 *)malloc(neumann->triangle_count * sizeof(geomlib_vec3));
        if (!s->nacc || !s->fnormal ||
            geomlib_mesh_build_sample_distribution(neumann, &s->ndist) != 0 ||
            build_edges(s) != 0) {
            geomlib_mcgp_scene_free(s);
            return NULL;
        }
        for (i = 0; i < neumann->triangle_count; ++i) {
            geomlib_vec3 a = neumann->vertices[neumann->indices[3 * i]];
            geomlib_vec3 b = neumann->vertices[neumann->indices[3 * i + 1]];
            geomlib_vec3 c = neumann->vertices[neumann->indices[3 * i + 2]];
            s->fnormal[i] = geomlib_vec3_normalize(
                geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a)));
        }
        s->enodes = (mcgp_enode *)malloc(2 * s->edge_count * sizeof(mcgp_enode) + sizeof(mcgp_enode));
        if (!s->enodes) {
            geomlib_mcgp_scene_free(s);
            return NULL;
        }
        build_enode(s, 0, (uint32_t)s->edge_count);
    }
    return s;
}

void geomlib_mcgp_scene_free(geomlib_mcgp_scene *s) {
    if (!s) return;
    geomlib_bvh_free(&s->dbvh);
    if (s->nacc) geomlib_accel_free(s->nacc);
    if (s->ndist.cdf || s->ndist.triangle_areas) geomlib_mesh_free_sample_distribution(&s->ndist);
    if (s->dwind) geomlib_winding_tree_free(s->dwind);
    if (s->nwind) geomlib_winding_tree_free(s->nwind);
    free(s->fnormal);
    free(s->edges);
    free(s->enodes);
    free(s);
}

float geomlib_mcgp_dirichlet_distance(const geomlib_mcgp_scene *s, geomlib_vec3 x) {
    geomlib_vec3 c;
    float d = FLT_MAX;
    if (!s || !geomlib_bvh_closest_point(&s->dbvh, x, &c, &d, NULL)) return FLT_MAX;
    return d;
}

/* Conservative distance to the Dirichlet boundary: best-first BVH search that
 * stops once the smallest unexplored node distance (a lower bound on the true
 * distance) reaches `ratio` times the best distance found. Any lower bound is a
 * valid empty-ball radius for a walk step, and this avoids exhaustive search
 * when many triangles are nearly equidistant (e.g. deep inside a sphere). */
#define MCGP_HEAP_CAP 256
static float dirichlet_lower_bound(const geomlib_mcgp_scene *s, geomlib_vec3 x, float ratio) {
    const geomlib_bvh *b = &s->dbvh;
    float hd[MCGP_HEAP_CAP];
    uint32_t hn[MCGP_HEAP_CAP];
    int size = 0;
    float best2 = FLT_MAX, r2 = ratio * ratio;
    float lo[3], hi[3];
#define MCGP_NODE_D2(idx, out)                                                    \
    do {                                                                          \
        const geomlib_aabb *bb = &b->nodes[idx].bounds;                           \
        lo[0] = bb->min.x; lo[1] = bb->min.y; lo[2] = bb->min.z;                  \
        hi[0] = bb->max.x; hi[1] = bb->max.y; hi[2] = bb->max.z;                  \
        out = box_dist2(lo, hi, x);                                               \
    } while (0)
    if (b->node_count == 0) return FLT_MAX;
    MCGP_NODE_D2(0, hd[0]);
    hn[0] = 0;
    size = 1;
    while (size > 0) {
        /* Pop min. */
        float d2 = hd[0];
        uint32_t ni = hn[0];
        const geomlib_bvh_node *n;
        int i = 0;
        --size;
        hd[0] = hd[size];
        hn[0] = hn[size];
        for (;;) {
            int l = 2 * i + 1, r = l + 1, m = i;
            if (l < size && hd[l] < hd[m]) m = l;
            if (r < size && hd[r] < hd[m]) m = r;
            if (m == i) break;
            { float td = hd[i]; uint32_t tn = hn[i]; hd[i] = hd[m]; hn[i] = hn[m]; hd[m] = td; hn[m] = tn; }
            i = m;
        }
        if (d2 >= best2) break;               /* exact */
        if (d2 >= r2 * best2) return sqrtf(d2); /* good enough lower bound */
        n = &b->nodes[ni];
        if (n->is_leaf) {
            uint32_t k;
            for (k = 0; k < n->data.leaf.primitive_count; ++k) {
                uint32_t p = b->primitive_indices[n->data.leaf.primitive_offset + k];
                const uint32_t *t = &b->mesh->indices[3 * p];
                geomlib_vec3 c = geomlib_closest_point_triangle(x, b->mesh->vertices[t[0]],
                                                                b->mesh->vertices[t[1]],
                                                                b->mesh->vertices[t[2]]);
                geomlib_vec3 dv = geomlib_vec3_sub(c, x);
                float e2 = geomlib_vec3_dot(dv, dv);
                if (e2 < best2) best2 = e2;
            }
        } else {
            uint32_t ch[2];
            int c;
            ch[0] = n->data.interior.left_child;
            ch[1] = n->data.interior.right_child;
            for (c = 0; c < 2; ++c) {
                float cd;
                MCGP_NODE_D2(ch[c], cd);
                if (cd >= best2) continue;
                if (size == MCGP_HEAP_CAP) {
                    /* Heap full: the smallest pending distance is a valid bound. */
                    float m = cd < hd[0] ? cd : hd[0];
                    return sqrtf(m < best2 ? m : best2);
                }
                i = size++;
                hd[i] = cd;
                hn[i] = ch[c];
                while (i > 0 && hd[(i - 1) / 2] > hd[i]) {
                    int p = (i - 1) / 2;
                    float td = hd[i]; uint32_t tn = hn[i];
                    hd[i] = hd[p]; hn[i] = hn[p]; hd[p] = td; hn[p] = tn;
                    i = p;
                }
            }
        }
    }
#undef MCGP_NODE_D2
    return best2 == FLT_MAX ? FLT_MAX : sqrtf(best2);
}

static float neumann_distance(const geomlib_mcgp_scene *s, geomlib_vec3 x) {
    geomlib_vec3 c;
    float d = FLT_MAX;
    if (!s->nacc || !geomlib_accel_closest_point(s->nacc, x, &c, &d, NULL)) return FLT_MAX;
    return d;
}

/* ---------------------------------------------------------------------------
 * Kernels
 * ------------------------------------------------------------------------- */

/* Uniform direction on the sphere, or on the hemisphere {dot(d, n) < 0}. */
static geomlib_vec3 sample_dir(geomlib_pcg32 *rng, const geomlib_vec3 *inward_of) {
    geomlib_vec3 d = geomlib_sample_sphere_uniform(rng);
    if (inward_of && geomlib_vec3_dot(d, *inward_of) > 0.0f) d = geomlib_vec3_mul(d, -1.0f);
    return d;
}

/* r/R distributed with pdf ∝ r²(1/r − 1/R): CDF 3t² − 2t³. */
static float sample_green_radius(geomlib_pcg32 *rng) {
    double u = geomlib_pcg32_nextf(rng);
    return (float)(0.5 - sin(asin(1.0 - 2.0 * u) / 3.0));
}

/* λR / sinh(λR): probability-weight of a screened sphere step. */
static double screen_sphere(double lam, double R) {
    double z = lam * R;
    if (z < 1e-6) return 1.0;
    if (z > 700.0) return 0.0;
    return z / sinh(z);
}

/* Weight of a screened step that stops at distance t < R on a boundary. */
static double screen_hit(double lam, double t, double R) {
    double sR;
    if (lam * R < 1e-6) return 1.0;
    if (lam * R > 700.0) return 0.0;
    sR = sinh(lam * R);
    return (lam * t * cosh(lam * (R - t)) + sinh(lam * (R - t))) / sR;
}

/* G_σ(r)/G_0(r) for the ball of radius R. */
static double screen_green_ratio(double lam, double r, double R) {
    double d = R - r;
    if (lam * R < 1e-6) return 1.0;
    if (lam * R > 700.0) return 0.0;
    if (d < 1e-9 * R) return screen_sphere(lam, R);
    return R * sinh(lam * d) / (d * sinh(lam * R));
}

/* Ball Green's function G_σ(r) with zero boundary value on |y−x| = R. */
static double green_ball(double lam, double r, double R) {
    double g0 = (1.0 / r - 1.0 / R) / (4.0 * MCGP_PI);
    return g0 * screen_green_ratio(lam, r, R);
}

/* ---------------------------------------------------------------------------
 * Walk
 * ------------------------------------------------------------------------- */

typedef struct mcgp_ctx {
    const geomlib_mcgp_scene *s;
    const geomlib_mcgp_problem *pb;
    const geomlib_mcgp_params *pr;
    double lam;
    float eps;
} mcgp_ctx;

/* Ray against the Neumann boundary: returns the hit distance (FLT_MAX if none
 * before tmax) and its outward unit normal. */
static float neumann_ray(const mcgp_ctx *c, geomlib_vec3 o, geomlib_vec3 d, float tmax,
                         geomlib_vec3 *pos, geomlib_vec3 *nrm) {
    geomlib_ray r;
    geomlib_ray_hit h;
    r.origin = o;
    r.direction = d;
    r.t_min = 1e-5f * c->s->diag;
    r.t_max = tmax;
    if (!geomlib_accel_trace_ray(c->s->nacc, &r, &h) || !h.hit || h.t > tmax) return FLT_MAX;
    *pos = h.position;
    *nrm = c->s->fnormal[h.primitive_id];
    return h.t;
}

static double walk(const mcgp_ctx *c, geomlib_vec3 x, geomlib_pcg32 *rng) {
    const geomlib_mcgp_scene *s = c->s;
    const geomlib_mcgp_problem *pb = c->pb;
    double acc = 0.0, w = 1.0;
    int on_n = 0;
    geomlib_vec3 n = geomlib_vec3_create(0, 0, 0), pd = x;
    uint32_t step;
    for (step = 0; step < c->pr->max_steps; ++step) {
        float dD, R;
        const geomlib_vec3 *inward = on_n ? &n : NULL;
        dD = dirichlet_lower_bound(s, x, 0.9f);
        if (dD < c->eps) {
            /* Exact query only for termination. */
            geomlib_bvh_closest_point(&s->dbvh, x, &pd, &dD, NULL);
            if (dD < c->eps) return acc + w * pb->dirichlet(pd, pb->user);
        }
        R = dD;
        if (s->nmesh) {
            float dS = geomlib_mcgp_silhouette_distance(s, x);
            if (dS < R) R = dS;
            if (R < c->eps) R = c->eps;
        }
        /* Source term. */
        if (pb->source) {
            float r = sample_green_radius(rng) * R;
            geomlib_vec3 d = sample_dir(rng, inward);
            int visible = 1;
            if (s->nmesh && r > 0.0f) {
                geomlib_vec3 hp, hn;
                visible = neumann_ray(c, x, d, r, &hp, &hn) == FLT_MAX;
            }
            if (visible) {
                geomlib_vec3 y = geomlib_vec3_add(x, geomlib_vec3_mul(d, r));
                acc += w * ((double)R * R / 6.0) * screen_green_ratio(c->lam, r, R) *
                       pb->source(y, pb->user);
            }
        }
        /* Neumann flux term: one area sample of the Neumann boundary. */
        if (pb->neumann && s->nmesh && s->ndist.total_area > 0.0f) {
            size_t tri = 0;
            geomlib_vec3 z = geomlib_sample_mesh_surface(s->nmesh, &s->ndist, rng, &tri);
            geomlib_vec3 dz = geomlib_vec3_sub(z, x);
            float dist = geomlib_vec3_length(dz);
            if (dist < R && dist > 1e-6f * s->diag) {
                geomlib_vec3 dir = geomlib_vec3_mul(dz, 1.0f / dist), hp, hn;
                int front = !on_n || geomlib_vec3_dot(dir, n) <= 1e-4f;
                if (front && neumann_ray(c, x, dir, dist * (1.0f - 1e-4f), &hp, &hn) == FLT_MAX) {
                    double a = on_n ? 2.0 : 1.0;
                    acc += w * a * s->ndist.total_area * green_ball(c->lam, dist, R) *
                           pb->neumann(z, s->fnormal[tri], pb->user);
                }
            }
        }
        /* Move. */
        {
            geomlib_vec3 d = sample_dir(rng, inward), hp, hn;
            float t = s->nmesh ? neumann_ray(c, x, d, R, &hp, &hn) : FLT_MAX;
            if (t < R) {
                w *= screen_hit(c->lam, t, R);
                x = hp;
                n = hn;
                on_n = 1;
            } else {
                w *= screen_sphere(c->lam, R);
                x = geomlib_vec3_add(x, geomlib_vec3_mul(d, R));
                on_n = 0;
            }
        }
        if (w < 1e-12) return acc;
    }
    geomlib_bvh_closest_point(&s->dbvh, x, &pd, NULL, NULL);
    return acc + w * pb->dirichlet(pd, pb->user);
}

static int ctx_init(mcgp_ctx *c, const geomlib_mcgp_scene *s, const geomlib_mcgp_problem *pb,
                    const geomlib_mcgp_params *pr) {
    if (!s || !pb || !pr || !pb->dirichlet || pb->screening < 0.0f || pr->walks == 0)
        return GEOMLIB_MCGP_ERROR_INVALID;
    c->s = s;
    c->pb = pb;
    c->pr = pr;
    c->lam = sqrt((double)pb->screening);
    c->eps = pr->epsilon > 0.0f ? pr->epsilon : 1e-3f * s->diag;
    return GEOMLIB_MCGP_SUCCESS;
}

/* ---------------------------------------------------------------------------
 * Batched solve
 * ------------------------------------------------------------------------- */

typedef struct solve_job {
    mcgp_ctx c;
    const geomlib_vec3 *pts;
    float *val;
    float *se;
    geomlib_vec3 *grad;
} solve_job;

static void solve_range(size_t b, size_t e, unsigned tid, void *u) {
    solve_job *j = (solve_job *)u;
    size_t i;
    (void)tid;
    for (i = b; i < e; ++i) {
        geomlib_pcg32 rng;
        double sum = 0.0, sum2 = 0.0, nw = (double)j->c.pr->walks;
        uint32_t k;
        geomlib_pcg32_init(&rng, j->c.pr->seed, (uint64_t)i);
        for (k = 0; k < j->c.pr->walks; ++k) {
            double v = walk(&j->c, j->pts[i], &rng);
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

int geomlib_mcgp_solve(const geomlib_mcgp_scene *s, const geomlib_mcgp_problem *pb,
                       const geomlib_mcgp_params *pr, const geomlib_vec3 *pts, size_t n,
                       float *values, float *stderr_out) {
    solve_job j;
    int rc = ctx_init(&j.c, s, pb, pr);
    if (rc != GEOMLIB_MCGP_SUCCESS) return rc;
    if (n > 0 && (!pts || !values)) return GEOMLIB_MCGP_ERROR_INVALID;
    j.pts = pts;
    j.val = values;
    j.se = stderr_out;
    j.grad = NULL;
    geomlib_parallel_for(n, 1, pr->num_threads, solve_range, &j);
    return GEOMLIB_MCGP_SUCCESS;
}

static void grad_range(size_t b, size_t e, unsigned tid, void *u) {
    solve_job *j = (solve_job *)u;
    const geomlib_mcgp_scene *s = j->c.s;
    size_t i;
    (void)tid;
    for (i = b; i < e; ++i) {
        geomlib_pcg32 rng;
        geomlib_vec3 x = j->pts[i];
        double g[3] = {0.0, 0.0, 0.0};
        float R = geomlib_mcgp_dirichlet_distance(s, x), dn = neumann_distance(s, x);
        uint32_t k;
        if (dn < R) R = dn;
        R *= 0.99f;
        geomlib_pcg32_init(&rng, j->c.pr->seed, (uint64_t)i);
        if (!(R > j->c.eps)) {
            j->grad[i] = geomlib_vec3_create(0, 0, 0);
            continue;
        }
        for (k = 0; k < j->c.pr->walks; ++k) {
            geomlib_vec3 nu = geomlib_sample_sphere_uniform(&rng);
            double up = walk(&j->c, geomlib_vec3_add(x, geomlib_vec3_mul(nu, R)), &rng);
            double um = walk(&j->c, geomlib_vec3_sub(x, geomlib_vec3_mul(nu, R)), &rng);
            double a = 1.5 * (up - um) / R;
            g[0] += a * nu.x;
            g[1] += a * nu.y;
            g[2] += a * nu.z;
            if (j->c.pb->source) {
                /* |y−x| with pdf ∝ 1 − (r/R)³ by rejection; weight 3R/4. */
                float r;
                geomlib_vec3 d = geomlib_sample_sphere_uniform(&rng);
                double f;
                do {
                    r = geomlib_pcg32_nextf(&rng);
                } while (geomlib_pcg32_nextf(&rng) > 1.0f - r * r * r);
                f = j->c.pb->source(geomlib_vec3_add(x, geomlib_vec3_mul(d, r * R)), j->c.pb->user);
                g[0] += 0.75 * R * f * d.x;
                g[1] += 0.75 * R * f * d.y;
                g[2] += 0.75 * R * f * d.z;
            }
        }
        j->grad[i] = geomlib_vec3_create((float)(g[0] / j->c.pr->walks),
                                         (float)(g[1] / j->c.pr->walks),
                                         (float)(g[2] / j->c.pr->walks));
    }
}

int geomlib_mcgp_solve_gradient(const geomlib_mcgp_scene *s, const geomlib_mcgp_problem *pb,
                                const geomlib_mcgp_params *pr, const geomlib_vec3 *pts, size_t n,
                                geomlib_vec3 *grads) {
    solve_job j;
    int rc = ctx_init(&j.c, s, pb, pr);
    if (rc != GEOMLIB_MCGP_SUCCESS) return rc;
    /* The ball mean-value gradient identity holds for σ = 0 only. */
    if (pb->screening != 0.0f) return GEOMLIB_MCGP_ERROR_INVALID;
    if (n > 0 && (!pts || !grads)) return GEOMLIB_MCGP_ERROR_INVALID;
    j.pts = pts;
    j.val = NULL;
    j.se = NULL;
    j.grad = grads;
    geomlib_parallel_for(n, 1, pr->num_threads, grad_range, &j);
    return GEOMLIB_MCGP_SUCCESS;
}

/* ---------------------------------------------------------------------------
 * Multi-resolution grid
 * ------------------------------------------------------------------------- */

typedef struct grid_build {
    const geomlib_mcgp_scene *s;
    geomlib_mcgp_grid *g;
    size_t cap;
    uint32_t levels;
    float band;
    int oom;
} grid_build;

static int inside(const geomlib_mcgp_scene *s, geomlib_vec3 p) {
    float w = s->dwind ? geomlib_fast_winding_number(s->dwind, p) : 0.0f;
    if (s->nwind) w += geomlib_fast_winding_number(s->nwind, p);
    return fabsf(w) > 0.5f;
}

static void grid_push(grid_build *gb, int32_t i, int32_t j, int32_t k, uint8_t lvl, geomlib_vec3 p) {
    geomlib_mcgp_grid *g = gb->g;
    if (g->count == gb->cap) {
        size_t nc = gb->cap ? 2 * gb->cap : 1024;
        int32_t *ijk = (int32_t *)realloc(g->ijk, 3 * nc * sizeof(int32_t));
        uint8_t *lv;
        geomlib_vec3 *pos;
        if (ijk) g->ijk = ijk;
        lv = (uint8_t *)realloc(g->level, nc);
        if (lv) g->level = lv;
        pos = (geomlib_vec3 *)realloc(g->position, nc * sizeof(geomlib_vec3));
        if (pos) g->position = pos;
        if (!ijk || !lv || !pos) { gb->oom = 1; return; }
        gb->cap = nc;
    }
    g->ijk[3 * g->count] = i;
    g->ijk[3 * g->count + 1] = j;
    g->ijk[3 * g->count + 2] = k;
    g->level[g->count] = lvl;
    g->position[g->count] = p;
    g->count++;
}

static void grid_cell(grid_build *gb, int32_t i, int32_t j, int32_t k, uint32_t lvl) {
    const geomlib_mcgp_scene *s = gb->s;
    float h = gb->g->cell / (float)(1u << lvl);
    geomlib_vec3 p = geomlib_vec3_create(gb->g->origin.x + (i + 0.5f) * h,
                                         gb->g->origin.y + (j + 0.5f) * h,
                                         gb->g->origin.z + (k + 0.5f) * h);
    float d = geomlib_mcgp_dirichlet_distance(s, p), dn = neumann_distance(s, p);
    if (gb->oom) return;
    if (dn < d) d = dn;
    if (lvl < gb->levels && d < gb->band * h) {
        int a, b, c;
        for (a = 0; a < 2; ++a)
            for (b = 0; b < 2; ++b)
                for (c = 0; c < 2; ++c) grid_cell(gb, 2 * i + a, 2 * j + b, 2 * k + c, lvl + 1);
        return;
    }
    /* Leaf cell: sampled at its centre when that lies inside the domain. */
    if (inside(s, p)) grid_push(gb, i, j, k, (uint8_t)lvl, p);
}

int geomlib_mcgp_solve_grid(const geomlib_mcgp_scene *s, const geomlib_mcgp_problem *pb,
                            const geomlib_mcgp_params *pr, float cell, uint32_t levels,
                            float refine_band, geomlib_mcgp_grid *out) {
    grid_build gb;
    int32_t nx, ny, nz, i, j, k;
    int rc;
    if (!s || !out || !(cell > 0.0f) || levels > 16) return GEOMLIB_MCGP_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    out->origin = s->bmin;
    out->cell = cell;
    nx = (int32_t)ceilf((s->bmax.x - s->bmin.x) / cell);
    ny = (int32_t)ceilf((s->bmax.y - s->bmin.y) / cell);
    nz = (int32_t)ceilf((s->bmax.z - s->bmin.z) / cell);
    if (nx < 1) nx = 1;
    if (ny < 1) ny = 1;
    if (nz < 1) nz = 1;
    gb.s = s;
    gb.g = out;
    gb.cap = 0;
    gb.levels = levels;
    gb.band = refine_band > 0.0f ? refine_band : 1.0f;
    gb.oom = 0;
    for (k = 0; k < nz && !gb.oom; ++k)
        for (j = 0; j < ny; ++j)
            for (i = 0; i < nx; ++i) grid_cell(&gb, i, j, k, 0);
    if (gb.oom) {
        geomlib_mcgp_grid_free(out);
        return GEOMLIB_MCGP_ERROR_MEMORY;
    }
    if (out->count == 0) return GEOMLIB_MCGP_SUCCESS;
    out->value = (float *)malloc(out->count * sizeof(float));
    out->stderr_value = (float *)malloc(out->count * sizeof(float));
    if (!out->value || !out->stderr_value) {
        geomlib_mcgp_grid_free(out);
        return GEOMLIB_MCGP_ERROR_MEMORY;
    }
    rc = geomlib_mcgp_solve(s, pb, pr, out->position, out->count, out->value, out->stderr_value);
    if (rc != GEOMLIB_MCGP_SUCCESS) geomlib_mcgp_grid_free(out);
    return rc;
}

void geomlib_mcgp_grid_free(geomlib_mcgp_grid *g) {
    if (!g) return;
    free(g->ijk);
    free(g->level);
    free(g->position);
    free(g->value);
    free(g->stderr_value);
    memset(g, 0, sizeof(*g));
}
