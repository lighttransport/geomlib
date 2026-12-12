/* Grid-free Monte Carlo PDE solvers (Walk on Spheres / Walk on Stars).
 * See include/geomlib/geomlib_mcgp.h and docs/contracts/mcgp.md. */
#include "geomlib/geomlib_mcgp.h"
#include "geomlib/geomlib_spatial_sort.h"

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

#if defined(GEOMLIB_HAVE_TINYVDB)
#include "tinyvdb_sparse.h"
#include "tinyvdb_sparse_tools.h"
#include "tinyvdb_sparse_tree.h"
#endif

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
    /* Normal cone of the faces adjacent to the node's edges: every normal is
     * within `cone` radians of `axis` (cone >= pi: unbounded). */
    float axis[3];
    float cone;
    uint32_t has_boundary; /* contains always-silhouette (boundary) edges */
} mcgp_enode;

struct geomlib_mcgp_scene {
    const geomlib_trimesh *dmesh;
    const geomlib_trimesh *nmesh;
    geomlib_bvh dbvh;
    geomlib_accel *nacc;
    geomlib_accel *dacc; /* lightrt closest point for the Dirichlet mesh, or NULL */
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

/* Angle between unit vectors; atan2(|a x b|, a.b) stays accurate near 0
 * and pi, where acos loses about sqrt(eps) and would make cones too tight. */
static float angle_between(const float *a, const float *b) {
    double cx = (double)a[1] * b[2] - (double)a[2] * b[1], cy = (double)a[2] * b[0] - (double)a[0] * b[2],
           cz = (double)a[0] * b[1] - (double)a[1] * b[0];
    double d = (double)a[0] * b[0] + (double)a[1] * b[1] + (double)a[2] * b[2];
    return (float)atan2(sqrt(cx * cx + cy * cy + cz * cz), d);
}

static void leaf_cone(const geomlib_mcgp_scene *s, mcgp_enode *n) {
    float sum[3] = {0.0f, 0.0f, 0.0f}, len, cone = 0.0f;
    uint32_t i;
    int k;
    n->has_boundary = 0;
    for (i = n->start; i < n->start + n->count; ++i) {
        const mcgp_edge *e = &s->edges[i];
        if (e->f1 < 0) { n->has_boundary = 1; continue; }
        for (k = 0; k < 3; ++k) {
            const geomlib_vec3 a = s->fnormal[e->f0], b = s->fnormal[e->f1];
            sum[k] += (k == 0 ? a.x : k == 1 ? a.y : a.z) + (k == 0 ? b.x : k == 1 ? b.y : b.z);
        }
    }
    len = sqrtf(sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]);
    if (!(len > 1e-6f)) {
        n->axis[0] = 1.0f; n->axis[1] = n->axis[2] = 0.0f;
        n->cone = 4.0f; /* > pi: unbounded */
        return;
    }
    for (k = 0; k < 3; ++k) n->axis[k] = sum[k] / len;
    for (i = n->start; i < n->start + n->count; ++i) {
        const mcgp_edge *e = &s->edges[i];
        float a[3], b[3], ta, tb;
        if (e->f1 < 0) continue;
        a[0] = s->fnormal[e->f0].x; a[1] = s->fnormal[e->f0].y; a[2] = s->fnormal[e->f0].z;
        b[0] = s->fnormal[e->f1].x; b[1] = s->fnormal[e->f1].y; b[2] = s->fnormal[e->f1].z;
        ta = angle_between(n->axis, a);
        tb = angle_between(n->axis, b);
        if (ta > cone) cone = ta;
        if (tb > cone) cone = tb;
    }
    n->cone = cone;
}

static void merge_cone(mcgp_enode *n, const mcgp_enode *l, const mcgp_enode *r) {
    float sum[3], len, cl, cr;
    int k;
    n->has_boundary = l->has_boundary | r->has_boundary;
    for (k = 0; k < 3; ++k) sum[k] = l->axis[k] + r->axis[k];
    len = sqrtf(sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]);
    if (l->cone > 3.14159f || r->cone > 3.14159f || !(len > 1e-6f)) {
        n->axis[0] = 1.0f; n->axis[1] = n->axis[2] = 0.0f;
        n->cone = 4.0f;
        return;
    }
    for (k = 0; k < 3; ++k) n->axis[k] = sum[k] / len;
    cl = angle_between(n->axis, l->axis) + l->cone;
    cr = angle_between(n->axis, r->axis) + r->cone;
    n->cone = cl > cr ? cl : cr;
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
        leaf_cone(s, n);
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
            merge_cone(n, &s->enodes[l], &s->enodes[r]);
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

/* True if no edge in node n can be a silhouette from x: every adjacent face
 * is seen strictly from the same side, with a margin above plane_tol. The
 * view directions x - p (p in the box) lie in a cone of half-angle phi about
 * x - c; the face normals in a cone of half-angle theta about the axis. */
static int cone_prunes(const geomlib_mcgp_scene *s, const mcgp_enode *n, geomlib_vec3 x, float d2box) {
    float c[3], v[3], vl, rb, phi, alpha, margin, ax[3];
    int k;
    if (n->has_boundary || n->cone >= 1.5707963f || d2box <= 0.0f) return 0;
    rb = 0.0f;
    for (k = 0; k < 3; ++k) {
        float h = 0.5f * (n->bmax[k] - n->bmin[k]);
        c[k] = n->bmin[k] + h;
        rb += h * h;
    }
    rb = sqrtf(rb);
    v[0] = x.x - c[0]; v[1] = x.y - c[1]; v[2] = x.z - c[2];
    vl = sqrtf(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    if (vl <= rb) return 0;
    phi = asinf(rb / vl);
    for (k = 0; k < 3; ++k) v[k] /= vl;
    ax[0] = n->axis[0]; ax[1] = n->axis[1]; ax[2] = n->axis[2];
    alpha = angle_between(ax, v);
    if (alpha + n->cone + phi < 1.5707963f) margin = 1.5707963f - (alpha + n->cone + phi);
    else if (alpha - n->cone - phi > 1.5707963f) margin = alpha - n->cone - phi - 1.5707963f;
    else return 0;
    /* |n . (x - p)| >= |x - p| sin(margin) >= sqrt(d2box) sin(margin); the
     * 1e-3 rad slack covers float rounding in the cones. */
    return margin > 1e-3f && sqrtf(d2box) * sinf(margin) > 2.0f * s->plane_tol;
}

static void silhouette_from(const geomlib_mcgp_scene *s, uint32_t root, geomlib_vec3 x, float *best2) {
    uint32_t stack[128];
    int sp = 0;
    stack[sp++] = root;
    while (sp > 0) {
        const mcgp_enode *n = &s->enodes[stack[--sp]];
        float d2 = box_dist2(n->bmin, n->bmax, x);
        if (d2 >= *best2 || cone_prunes(s, n, x, d2)) continue;
        if (n->count > 0) {
            uint32_t i;
            for (i = n->start; i < n->start + n->count; ++i) {
                const mcgp_edge *e = &s->edges[i];
                float e2 = seg_dist2(x, s->nmesh->vertices[e->v0], s->nmesh->vertices[e->v1]);
                if (e2 < *best2 && is_silhouette(s, e, x)) *best2 = e2;
            }
        } else {
            const mcgp_enode *l = &s->enodes[n->left], *r = &s->enodes[n->right];
            float dl = box_dist2(l->bmin, l->bmax, x), dr = box_dist2(r->bmin, r->bmax, x);
            uint32_t nearc = dl < dr ? n->left : n->right, farc = dl < dr ? n->right : n->left;
            if (sp + 2 > 128) {
                /* Never drop children: finish them recursively. */
                silhouette_from(s, nearc, x, best2);
                silhouette_from(s, farc, x, best2);
                continue;
            }
            stack[sp++] = farc;
            stack[sp++] = nearc;
        }
    }
}

float geomlib_mcgp_silhouette_distance(const geomlib_mcgp_scene *s, geomlib_vec3 x) {
    float best2 = FLT_MAX;
    if (!s || !s->nmesh || s->enode_count == 0) return FLT_MAX;
    silhouette_from(s, 0, x, &best2);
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
    if (geomlib_accel_has_lightrt())
        s->dacc = geomlib_accel_create(dirichlet, GEOMLIB_ACCEL_LIGHTRT);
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
    if (s->dacc) geomlib_accel_free(s->dacc);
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
        dD = s->dacc ? geomlib_accel_distance_lower_bound(s->dacc, x, 0.9f)
                     : geomlib_bvh_distance_lower_bound(&s->dbvh, x, 0.9f);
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
            /* Cast slightly past R: a Neumann face tangent to the sphere must
             * count as a hit, or rounding can land the walk just outside. */
            const float rcast = R * (1.0f + 1e-4f);
            float t = s->nmesh ? neumann_ray(c, x, d, rcast, &hp, &hn) : FLT_MAX;
            if (t < rcast) {
                if (t > R) t = R;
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

/* Modified spherical Bessel i1(z) = (z cosh z - sinh z) / z^2. */
static double bessel_i1(double z) {
    if (z < 1e-3) return z / 3.0 + z * z * z / 30.0;
    return (z * cosh(z) - sinh(z)) / (z * z);
}

/* Radial profile of the gradient kernel grad_x G(c, y) = k(r) (y - c)/r of
 * the screened ball Green's function at the ball centre. For lambda -> 0 it
 * reduces to (1/r^2 - r/R^3) / (4 pi). */
static double grad_kernel(double lam, double r, double R) {
    if (lam * R < 1e-6) return (1.0 / (r * r) - r / (R * R * R)) / (4.0 * MCGP_PI);
    {
        double free_r = exp(-lam * r) * (1.0 + lam * r) / (4.0 * MCGP_PI * r * r);
        double free_R = exp(-lam * R) * (1.0 + lam * R) / (4.0 * MCGP_PI * R * R);
        return free_r - free_R * bessel_i1(lam * r) / bessel_i1(lam * R);
    }
}

static void grad_range(size_t b, size_t e, unsigned tid, void *u) {
    solve_job *j = (solve_job *)u;
    const geomlib_mcgp_scene *s = j->c.s;
    const double lam = j->c.lam;
    size_t i;
    (void)tid;
    for (i = b; i < e; ++i) {
        geomlib_pcg32 rng;
        geomlib_vec3 x = j->pts[i];
        double g[3] = {0.0, 0.0, 0.0}, csph;
        float R = geomlib_mcgp_dirichlet_distance(s, x), dn = neumann_distance(s, x);
        uint32_t k;
        if (dn < R) R = dn;
        R *= 0.99f;
        /* Keep lambda*R in range for the hyperbolic functions. */
        if (lam > 0.0 && lam * R > 600.0) R = (float)(600.0 / lam);
        geomlib_pcg32_init(&rng, j->c.pr->seed, (uint64_t)i);
        if (!(R > j->c.eps)) {
            j->grad[i] = geomlib_vec3_create(0, 0, 0);
            continue;
        }
        /* grad u(x) = csph * E[u(x + R nu) nu]; csph = 3/R for Laplace. */
        csph = lam * R < 1e-6 ? 3.0 / R : lam / bessel_i1(lam * R);
        for (k = 0; k < j->c.pr->walks; ++k) {
            geomlib_vec3 nu = geomlib_sample_sphere_uniform(&rng);
            /* Antithetic pair on a shared random stream: the two walks
             * from x +- R nu make the same choices, so their paths stay
             * correlated and much of the walk noise cancels in up - um. */
            geomlib_pcg32 r2 = rng;
            double up = walk(&j->c, geomlib_vec3_add(x, geomlib_vec3_mul(nu, R)), &rng);
            double um = walk(&j->c, geomlib_vec3_sub(x, geomlib_vec3_mul(nu, R)), &r2);
            double a = 0.5 * csph * (up - um);
            g[0] += a * nu.x;
            g[1] += a * nu.y;
            g[2] += a * nu.z;
            if (j->c.pb->source) {
                /* |y - x| with pdf proportional to 1 - (r/R)^3 (the Laplace
                 * kernel times r^2) by rejection; weight 3R/4 * k_sigma/k_0. */
                float r;
                geomlib_vec3 d = geomlib_sample_sphere_uniform(&rng);
                double f, k0, w;
                do {
                    r = geomlib_pcg32_nextf(&rng);
                } while (geomlib_pcg32_nextf(&rng) > 1.0f - r * r * r || r <= 0.0f);
                k0 = grad_kernel(0.0, (double)r * R, R);
                w = 0.75 * R;
                if (lam > 0.0) w = k0 > 0.0 ? w * grad_kernel(lam, (double)r * R, R) / k0 : 0.0;
                f = j->c.pb->source(geomlib_vec3_add(x, geomlib_vec3_mul(d, r * R)), j->c.pb->user);
                g[0] += w * f * d.x;
                g[1] += w * f * d.y;
                g[2] += w * f * d.z;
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

/* ---------------------------------------------------------------------------
 * Boundary value caching
 * ------------------------------------------------------------------------- */

struct geomlib_mcgp_bvc {
    const geomlib_mcgp_scene *scene;
    const geomlib_mcgp_problem *problem; /* dirichlet callback for g(p) */
    double lam;
    /* Boundary samples: value u and normal derivative q (one of them known,
     * the other estimated), outward normal, quadrature weight. */
    size_t n;
    geomlib_vec3 *pos, *nrm;
    float *u, *q;
    double *w;
    uint8_t *dir; /* 1 = Dirichlet sample, 0 = Neumann */
    /* Volume samples of the source term: position and weight * f. */
    size_t nv;
    geomlib_vec3 *vpos;
    double *vwf;
    /* Barnes-Hut tree over all items (boundary then volume samples). Items
     * are reordered into tree order in the it_* arrays. */
    size_t nit;
    double *it_p;     /* 3 per item: position */
    double *it_s;     /* single-layer charge: w q (boundary) or h³ f (volume) */
    double *it_du;    /* 3: w u n */
    double *it_dn;    /* 3: w n */
    uint8_t *it_neu;  /* 1 for Neumann boundary samples */
    float *it_u;      /* cached u (for the nearest-Neumann value) */
    struct bh_node *nodes;
    size_t nnodes;
};

typedef struct bh_node {
    double c[3], rad;     /* expansion centre (geometric centroid), radius */
    double lo[3], hi[3];  /* bounds */
    double s, ps[3];      /* Σ s, Σ s (y - c) */
    double du[3], dn[3];  /* Σ w u n, Σ w n */
    double mdu[9], mdn[9], qs[9]; /* Σ w u n δᵀ, Σ w n δᵀ, Σ s δ δᵀ (δ = y − c, row-major) */
    double err_bound;     /* error bound for adaptive theta opening */
    uint32_t first, count, left, right; /* leaf if count > 0 */
    uint8_t has_neu;
} bh_node;

static int bh_build_tree(geomlib_mcgp_bvc *c);

/* Area CDF over triangles in Morton order, for stratified surface sampling. */
typedef struct strat_cdf {
    uint32_t *order;
    double *cdf; /* normalized cumulative area in `order` order */
    size_t n, cursor;
} strat_cdf;

static int strat_init(const geomlib_trimesh *m, strat_cdf *st) {
    size_t i, n = m->triangle_count;
    geomlib_vec3 *cen = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
    double acc = 0.0;
    memset(st, 0, sizeof(*st));
    if (n == 0) { free(cen); return -1; }
    st->order = (uint32_t *)malloc(n * sizeof(uint32_t));
    st->cdf = (double *)malloc(n * sizeof(double));
    if (!cen || !st->order || !st->cdf) { free(cen); free(st->order); free(st->cdf); return -1; }
    for (i = 0; i < n; ++i) {
        const uint32_t *t = m->indices + 3 * i;
        cen[i] = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(m->vertices[t[0]], m->vertices[t[1]]),
                                                   m->vertices[t[2]]), 1.0f / 3.0f);
    }
    if (geomlib_spatial_sort3(cen, n, st->order) != 0)
        for (i = 0; i < n; ++i) st->order[i] = (uint32_t)i;
    free(cen);
    for (i = 0; i < n; ++i) {
        const uint32_t *t = m->indices + 3 * st->order[i];
        geomlib_vec3 a = m->vertices[t[0]], b = m->vertices[t[1]], c = m->vertices[t[2]];
        acc += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a)));
        st->cdf[i] = acc;
    }
    for (i = 0; i < n; ++i) st->cdf[i] = acc > 0.0 ? st->cdf[i] / acc : (double)(i + 1) / (double)n;
    st->n = n;
    st->cursor = 0;
    return 0;
}

/* Triangle containing CDF position u; u must be non-decreasing across calls. */
static size_t strat_pick(strat_cdf *st, double u) {
    while (st->cursor + 1 < st->n && st->cdf[st->cursor] < u) ++st->cursor;
    return st->order[st->cursor];
}

static void strat_free(strat_cdf *st) {
    free(st->order);
    free(st->cdf);
}

/* Stratified samples of one boundary mesh into the cache (positions, normals,
 * weights, type); normals of Dirichlet samples are oriented outward by the
 * winding number, Neumann ones come from the (outward) face normals. Returns
 * the number kept. */
static size_t bvc_sample_mesh(geomlib_mcgp_bvc *c, const geomlib_trimesh *m, int is_dir, size_t count,
                              float offset, geomlib_pcg32 *rng) {
    const geomlib_mcgp_scene *s = c->scene;
    strat_cdf st;
    double area = 0.0;
    size_t i, kept = 0;
    if (!count || strat_init(m, &st) != 0) return 0;
    for (i = 0; i < m->triangle_count; ++i) {
        const uint32_t *t = m->indices + 3 * i;
        geomlib_vec3 a = m->vertices[t[0]], b = m->vertices[t[1]], cc = m->vertices[t[2]];
        area += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(cc, a)));
    }
    for (i = 0; i < count; ++i) {
        size_t tri = strat_pick(&st, ((double)i + geomlib_pcg32_nextd(rng)) / (double)count);
        const uint32_t *t3 = m->indices + 3 * tri;
        geomlib_vec3 y = geomlib_sample_triangle_uniform(m->vertices[t3[0]], m->vertices[t3[1]],
                                                         m->vertices[t3[2]], rng);
        geomlib_vec3 n;
        size_t k = c->n;
        if (is_dir) {
            int in_m, in_p;
            n = geomlib_vec3_normalize(geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[t3[1]], m->vertices[t3[0]]),
                                                          geomlib_vec3_sub(m->vertices[t3[2]], m->vertices[t3[0]])));
            in_m = inside(s, geomlib_vec3_sub(y, geomlib_vec3_mul(n, offset)));
            in_p = inside(s, geomlib_vec3_add(y, geomlib_vec3_mul(n, offset)));
            if (in_p && !in_m) n = geomlib_vec3_mul(n, -1.0f);
            else if (in_p == in_m) continue; /* no clear interior side */
        } else {
            n = s->fnormal[tri];
        }
        c->pos[k] = y;
        c->nrm[k] = n;
        c->w[k] = area / (double)count;
        c->dir[k] = (uint8_t)is_dir;
        c->n = k + 1;
        ++kept;
    }
    strat_free(&st);
    return kept;
}

/* Mean of `n` values with the given stride. */
static float bvc_mean(const float *v, uint32_t n, size_t stride) {
    float sum = 0.0f;
    uint32_t i;
    for (i = 0; i < n; ++i) sum += v[(size_t)i * stride];
    return sum / (float)n;
}

/* Median of `n` values with the given stride (n <= 64). Even counts average
 * the two middle values. */
static float bvc_median(const float *v, uint32_t n, size_t stride) {
    float buf[64];
    uint32_t i, j;
    for (i = 0; i < n; ++i) buf[i] = v[(size_t)i * stride];
    for (i = 1; i < n; ++i) {
        float t = buf[i];
        for (j = i; j > 0 && buf[j - 1] > t; --j) buf[j] = buf[j - 1];
        buf[j] = t;
    }
    return (n & 1) ? buf[n / 2] : 0.5f * (buf[n / 2 - 1] + buf[n / 2]);
}

static geomlib_mcgp_bvc *bvc_build_impl(const geomlib_mcgp_scene *s, const geomlib_mcgp_problem *pb,
                                        const geomlib_mcgp_params *pr, size_t samples, float offset,
                                        uint32_t groups) {
    geomlib_mcgp_bvc *c;
    geomlib_pcg32 rng;
    geomlib_vec3 *probe = NULL, *grad = NULL;
    float *uval = NULL, *delta = NULL;
    double ad = 0.0, an = 0.0;
    size_t i, nd, nn, nprobe_d = 0, nprobe_n = 0;
    int ok = 1;
    if (!s || !pb || !pr || !pb->dirichlet || !(pb->screening >= 0.0f) || !samples || !pr->walks)
        return NULL;
    /* groups = 0 selects the default: one group per 32 walks, at most 4.
     * Each group needs enough walks for its mean to be meaningful, and the
     * median needs a handful of groups; measured on the mixed cube, 4 groups
     * of 32 walks is the sweet spot at 128 walks, while 8-walk groups are
     * worse than no grouping. */
    if (groups == 0) {
        groups = pr->walks / 32;
        if (groups < 1) groups = 1;
        if (groups > 4) groups = 4;
    }
    if (groups > 64) groups = 64;
    if (offset <= 0.0f) offset = 2e-2f * s->diag;
    for (i = 0; i < s->dmesh->triangle_count; ++i) {
        const uint32_t *t = s->dmesh->indices + 3 * i;
        ad += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(
                        geomlib_vec3_sub(s->dmesh->vertices[t[1]], s->dmesh->vertices[t[0]]),
                        geomlib_vec3_sub(s->dmesh->vertices[t[2]], s->dmesh->vertices[t[0]])));
    }
    an = s->nmesh ? s->ndist.total_area : 0.0;
    nd = (size_t)((double)samples * ad / (ad + an) + 0.5);
    if (nd < 1) nd = 1;
    nn = s->nmesh && samples > nd ? samples - nd : 0;
    c = (geomlib_mcgp_bvc *)calloc(1, sizeof(*c));
    if (!c) return NULL;
    c->scene = s;
    c->problem = pb;
    c->lam = sqrt((double)pb->screening);
    c->pos = (geomlib_vec3 *)malloc((nd + nn) * sizeof(geomlib_vec3));
    c->nrm = (geomlib_vec3 *)malloc((nd + nn) * sizeof(geomlib_vec3));
    c->u = (float *)malloc((nd + nn) * sizeof(float));
    c->q = (float *)malloc((nd + nn) * sizeof(float));
    c->w = (double *)malloc((nd + nn) * sizeof(double));
    c->dir = (uint8_t *)malloc(nd + nn);
    probe = (geomlib_vec3 *)malloc((nd + nn) * sizeof(geomlib_vec3));
    grad = (geomlib_vec3 *)malloc((nd + nn) * sizeof(geomlib_vec3));
    uval = (float *)malloc((nd + nn) * sizeof(float));
    if (!c->pos || !c->nrm || !c->u || !c->q || !c->w || !c->dir || !probe || !grad || !uval) {
        ok = 0;
        goto done;
    }
    /* Sample positions on a dedicated stream so the walk streams stay (seed, i). */
    geomlib_pcg32_init(&rng, pr->seed ^ 0xB5C0FBCFEC4D3B2Full, 0x6A09E667F3BCC909ull);
    bvc_sample_mesh(c, s->dmesh, 1, nd, offset, &rng);
    if (nn) bvc_sample_mesh(c, s->nmesh, 0, nn, offset, &rng);

    /* Dirichlet: u = g known, q from the gradient at y - δn. Neumann: q = h
     * known, u(y) ≈ u(y - δn) + δ h from ordinary walks.
     *
     * Adaptive offset near Neumann edges: the uniform offset can place the
     * gradient probe inside the Neumann boundary, making q noisy. For each
     * Dirichlet sample, shrink the offset to delta_i = min(offset, 0.5 * d_N)
     * where d_N is the distance to the Neumann boundary. This keeps the
     * gradient ball clear of the Neumann face. */
    if (s->nmesh) {
        delta = (float *)malloc(c->n * sizeof(float));
        if (!delta) { ok = 0; goto done; }
        for (i = 0; i < c->n; ++i) {
            if (c->dir[i]) {
                float dN = neumann_distance(s, c->pos[i]);
                delta[i] = offset < 0.5f * dN ? offset : 0.5f * dN;
            }
        }
    }
    for (i = 0; i < c->n; ++i) {
        float d = offset;
        if (delta && c->dir[i]) d = delta[i];
        geomlib_vec3 pr_ = geomlib_vec3_sub(c->pos[i], geomlib_vec3_mul(c->nrm[i], d));
        if (c->dir[i]) {
            c->u[i] = pb->dirichlet(c->pos[i], pb->user);
            probe[nprobe_d++] = pr_;
        } else {
            c->q[i] = pb->neumann ? pb->neumann(c->pos[i], c->nrm[i], pb->user) : 0.0f;
        }
    }
    for (i = 0; i < c->n; ++i)
        if (!c->dir[i]) probe[nprobe_d + nprobe_n++] = geomlib_vec3_sub(c->pos[i], geomlib_vec3_mul(c->nrm[i], offset));
    if (nprobe_n && geomlib_mcgp_solve(s, pb, pr, probe + nprobe_d, nprobe_n, uval, NULL) != GEOMLIB_MCGP_SUCCESS) {
        ok = 0;
        goto done;
    }
    if (nprobe_d) {
        /* Richardson extrapolation q ≈ 2 q(δ) − q(2δ) removes the O(δ) bias of
         * probing the gradient inside the domain (−2(1−δ) instead of −2 for
         * u = 1 − |x|²). The second probe reuses the same streams, so the two
         * are correlated. Skipped where a Neumann face cuts the gradient ball:
         * there the ball is small, the probe noisy, and 2a − b amplifies it.
         * With groups > 1 the same total walk budget is split into `groups`
         * independent estimates whose median is taken: Dirichlet q errors
         * near Neumann edges are heavy-tailed, and the median rejects the
         * occasional outlier that a plain mean drags into the cache.
         *
         * Adaptive offset: use per-sample delta_i for the second probe and
         * Richardson check, so samples near Neumann edges use a smaller offset
         * that keeps the gradient ball clear of the Neumann boundary. */
        geomlib_vec3 *p2 = (geomlib_vec3 *)malloc(nprobe_d * sizeof(geomlib_vec3));
        geomlib_vec3 *g2 = (geomlib_vec3 *)malloc(nprobe_d * sizeof(geomlib_vec3));
        float *qg = (float *)malloc((size_t)groups * nprobe_d * sizeof(float));
        float *delta_d = (float *)malloc(nprobe_d * sizeof(float));
        size_t kd = 0;
        uint32_t g;
        for (i = 0; i < c->n; ++i)
            if (c->dir[i]) {
                float d = delta ? delta[i] : offset;
                delta_d[kd] = d;
                p2[kd++] = geomlib_vec3_sub(c->pos[i], geomlib_vec3_mul(c->nrm[i], 2.0f * d));
            }
        if (!p2 || !g2 || !qg || !delta_d) {
            free(p2); free(g2); free(qg); free(delta_d);
            ok = 0;
            goto done;
        }
        for (g = 0; g < groups; ++g) {
            geomlib_mcgp_params pg = *pr;
            if (groups > 1) {
                pg.walks = pr->walks / groups;
                if (!pg.walks) pg.walks = 1;
                pg.seed = pr->seed + (uint64_t)g * 0x9E3779B97F4A7C15ull;
            }
            if (geomlib_mcgp_solve_gradient(s, pb, &pg, probe, nprobe_d, grad) != GEOMLIB_MCGP_SUCCESS ||
                geomlib_mcgp_solve_gradient(s, pb, &pg, p2, nprobe_d, g2) != GEOMLIB_MCGP_SUCCESS) {
                free(p2); free(g2); free(qg); free(delta_d);
                ok = 0;
                goto done;
            }
            kd = 0;
            for (i = 0; i < c->n; ++i)
                if (c->dir[i]) {
                    float q1 = geomlib_vec3_dot(grad[kd], c->nrm[i]);
                    float d = delta_d[kd];
                    /* Skip Richardson if the offset had to be shrunk by more
                     * than 50%: the sample is so close to the Neumann edge
                     * that the gradient ball is heavily constrained and
                     * Richardson extrapolation amplifies noise. */
                    int can_richardson = !s->nmesh ||
                                         (neumann_distance(s, p2[kd]) >= 2.0f * d && d >= 0.5f * offset);
                    if (can_richardson)
                        q1 = 2.0f * q1 - geomlib_vec3_dot(g2[kd], c->nrm[i]);
                    qg[(size_t)g * nprobe_d + kd] = q1;
                    ++kd;
                }
        }
        kd = 0;
        for (i = 0; i < c->n; ++i)
            if (c->dir[i]) {
                /* Median only where the Neumann boundary cuts the gradient
                 * ball and makes q heavy-tailed; elsewhere the mean is
                 * unbiased and more accurate (median-of-means regressed the
                 * smooth-sphere error about 5x when applied everywhere). */
                float d = delta_d[kd];
                int robust = groups > 1 && s->nmesh &&
                             neumann_distance(s, c->pos[i]) < 4.0f * d;
                c->q[i] = robust ? bvc_median(&qg[kd], groups, nprobe_d)
                                 : bvc_mean(&qg[kd], groups, nprobe_d);
                ++kd;
            }
        free(p2); free(g2); free(qg); free(delta_d);
    }
    {
        size_t kn = 0;
        for (i = 0; i < c->n; ++i) {
            if (!c->dir[i]) c->u[i] = uval[kn++] + offset * c->q[i];
        }
    }

    /* Source: jittered-grid quadrature of the interior (one stratum per
     * cell, kept when inside). */
    if (pb->source) {
        geomlib_vec3 ext = geomlib_vec3_sub(s->bmax, s->bmin);
        /* 4 x samples cells: interior points cost no walks, and 4x halves the
         * volume-quadrature error of a Poisson test (16x gains nothing). */
        double h = cbrt((double)ext.x * ext.y * ext.z / (4.0 * (double)samples));
        int32_t nx = (int32_t)ceil(ext.x / h), ny = (int32_t)ceil(ext.y / h), nz = (int32_t)ceil(ext.z / h);
        size_t cap = (size_t)nx * ny * nz, k = 0;
        int32_t ix, iy, iz;
        c->vpos = (geomlib_vec3 *)malloc(cap * sizeof(geomlib_vec3));
        c->vwf = (double *)malloc(cap * sizeof(double));
        if (!c->vpos || !c->vwf) { ok = 0; goto done; }
        for (iz = 0; iz < nz; ++iz)
            for (iy = 0; iy < ny; ++iy)
                for (ix = 0; ix < nx; ++ix) {
                    geomlib_vec3 p = geomlib_vec3_create(
                        s->bmin.x + (float)((ix + geomlib_pcg32_nextd(&rng)) * h),
                        s->bmin.y + (float)((iy + geomlib_pcg32_nextd(&rng)) * h),
                        s->bmin.z + (float)((iz + geomlib_pcg32_nextd(&rng)) * h));
                    if (!inside(s, p)) continue;
                    c->vpos[k] = p;
                    c->vwf[k] = h * h * h * pb->source(p, pb->user);
                    ++k;
                }
        c->nv = k;
    }
    if (ok && bh_build_tree(c) != 0) ok = 0;
done:
    free(probe);
    free(grad);
    free(uval);
    free(delta);
    if (!ok) {
        geomlib_mcgp_bvc_free(c);
        return NULL;
    }
    return c;
}

geomlib_mcgp_bvc *geomlib_mcgp_bvc_build(const geomlib_mcgp_scene *s, const geomlib_mcgp_problem *pb,
                                         const geomlib_mcgp_params *pr, size_t samples, float offset) {
    /* One group (plain mean) by default: median-of-means is biased for the
     * skewed q estimator and did not improve the mixed-cube error measurably
     * (see geomlib_mcgp_bvc_build_ex). */
    return bvc_build_impl(s, pb, pr, samples, offset, 1);
}

geomlib_mcgp_bvc *geomlib_mcgp_bvc_build_ex(const geomlib_mcgp_scene *s, const geomlib_mcgp_problem *pb,
                                            const geomlib_mcgp_params *pr, size_t samples, float offset,
                                            uint32_t robust_groups) {
    return bvc_build_impl(s, pb, pr, samples, offset, robust_groups);
}

#define BH_LEAF 8

typedef struct bh_build {
    geomlib_mcgp_bvc *c;
    uint32_t *idx; /* item permutation */
    const double *p; /* unordered positions */
    size_t cap;
} bh_build;

static uint32_t bh_split(bh_build *b, uint32_t first, uint32_t count, int axis, double mid) {
    uint32_t i = first, j = first + count;
    while (i < j) {
        if (b->p[3 * b->idx[i] + axis] < mid) ++i;
        else { uint32_t t = b->idx[i]; b->idx[i] = b->idx[--j]; b->idx[j] = t; }
    }
    return i - first;
}

static uint32_t bh_node_build(bh_build *b, uint32_t first, uint32_t count) {
    geomlib_mcgp_bvc *c = b->c;
    uint32_t id = (uint32_t)c->nnodes++, i, nl;
    bh_node *nd = &c->nodes[id];
    int k, axis = 0;
    memset(nd, 0, sizeof(*nd));
    for (k = 0; k < 3; ++k) { nd->lo[k] = DBL_MAX; nd->hi[k] = -DBL_MAX; }
    for (i = first; i < first + count; ++i)
        for (k = 0; k < 3; ++k) {
            double v = b->p[3 * b->idx[i] + k];
            nd->c[k] += v;
            if (v < nd->lo[k]) nd->lo[k] = v;
            if (v > nd->hi[k]) nd->hi[k] = v;
        }
    for (k = 0; k < 3; ++k) nd->c[k] /= count;
    nd->first = first;
    if (count <= BH_LEAF) { nd->count = count; return id; }
    for (k = 1; k < 3; ++k)
        if (nd->hi[k] - nd->lo[k] > nd->hi[axis] - nd->lo[axis]) axis = k;
    nl = bh_split(b, first, count, axis, 0.5 * (nd->lo[axis] + nd->hi[axis]));
    if (nl == 0 || nl == count) nl = count / 2; /* coincident points */
    {
        uint32_t l = bh_node_build(b, first, nl), r = bh_node_build(b, first + nl, count - nl);
        c->nodes[id].left = l;
        c->nodes[id].right = r;
    }
    return id;
}

/* Moments after the items are in tree order. */
static void bh_moments(geomlib_mcgp_bvc *c, uint32_t id) {
    bh_node *nd = &c->nodes[id];
    uint32_t i, end;
    int k;
    if (!nd->count) {
        bh_moments(c, nd->left);
        bh_moments(c, nd->right);
    }
    end = nd->count ? nd->first + nd->count : 0;
    if (nd->count) {
        for (i = nd->first; i < end; ++i) {
            double r2 = 0.0;
            nd->s += c->it_s[i];
            double dl[3];
            int l;
            for (k = 0; k < 3; ++k) {
                double d = c->it_p[3 * i + k] - nd->c[k];
                dl[k] = d;
                nd->ps[k] += c->it_s[i] * d;
                nd->du[k] += c->it_du[3 * i + k];
                nd->dn[k] += c->it_dn[3 * i + k];
                r2 += d * d;
            }
            for (k = 0; k < 3; ++k)
                for (l = 0; l < 3; ++l) {
                    nd->mdu[3 * k + l] += c->it_du[3 * i + k] * dl[l];
                    nd->mdn[3 * k + l] += c->it_dn[3 * i + k] * dl[l];
                    nd->qs[3 * k + l] += c->it_s[i] * dl[k] * dl[l];
                }
            if (r2 > nd->rad * nd->rad) nd->rad = sqrt(r2);
            nd->has_neu |= c->it_neu[i];
        }
        /* Error bound: Frobenius norm of second-order moments estimates the
         * third-order remainder. Nodes with large moments need smaller theta. */
        {
            double err2 = 0.0;
            int j;
            for (j = 0; j < 9; ++j)
                err2 += nd->qs[j] * nd->qs[j] + nd->mdu[j] * nd->mdu[j] + nd->mdn[j] * nd->mdn[j];
            nd->err_bound = sqrt(err2);
        }
    } else {
        const bh_node *ch[2];
        int q;
        ch[0] = &c->nodes[nd->left];
        ch[1] = &c->nodes[nd->right];
        for (q = 0; q < 2; ++q) {
            double off2 = 0.0, o[3];
            int l;
            for (k = 0; k < 3; ++k) o[k] = ch[q]->c[k] - nd->c[k];
            /* δ = δ_child + o */
            for (k = 0; k < 3; ++k)
                for (l = 0; l < 3; ++l) {
                    nd->mdu[3 * k + l] += ch[q]->mdu[3 * k + l] + ch[q]->du[k] * o[l];
                    nd->mdn[3 * k + l] += ch[q]->mdn[3 * k + l] + ch[q]->dn[k] * o[l];
                    nd->qs[3 * k + l] += ch[q]->qs[3 * k + l] + ch[q]->ps[k] * o[l] + o[k] * ch[q]->ps[l] +
                                         ch[q]->s * o[k] * o[l];
                }
            nd->s += ch[q]->s;
            for (k = 0; k < 3; ++k) {
                double d = ch[q]->c[k] - nd->c[k];
                /* Σ s (y - c) = Σ s (y - c_child) + (c_child - c) Σ s */
                nd->ps[k] += ch[q]->ps[k] + d * ch[q]->s;
                nd->du[k] += ch[q]->du[k];
                nd->dn[k] += ch[q]->dn[k];
                off2 += d * d;
            }
            if (sqrt(off2) + ch[q]->rad > nd->rad) nd->rad = sqrt(off2) + ch[q]->rad;
            nd->has_neu |= ch[q]->has_neu;
        }
        /* Error bound: merge children's bounds with parallel-axis-style shift. */
        {
            double err2 = 0.0;
            int j;
            for (j = 0; j < 9; ++j)
                err2 += nd->qs[j] * nd->qs[j] + nd->mdu[j] * nd->mdu[j] + nd->mdn[j] * nd->mdn[j];
            nd->err_bound = sqrt(err2);
        }
    }
}

/* Gather boundary and volume items and build the tree. */
static int bh_build_tree(geomlib_mcgp_bvc *c) {
    size_t n = c->n + c->nv, i;
    bh_build b;
    double *p = NULL;
    int k;
    c->nit = n;
    if (!n) return 0;
    p = (double *)malloc(3 * n * sizeof(double));
    b.idx = (uint32_t *)malloc(n * sizeof(uint32_t));
    c->it_p = (double *)malloc(3 * n * sizeof(double));
    c->it_s = (double *)malloc(n * sizeof(double));
    c->it_du = (double *)malloc(3 * n * sizeof(double));
    c->it_dn = (double *)malloc(3 * n * sizeof(double));
    c->it_neu = (uint8_t *)malloc(n);
    c->it_u = (float *)malloc(n * sizeof(float));
    c->nodes = (bh_node *)malloc(2 * n * sizeof(bh_node));
    if (!p || !b.idx || !c->it_p || !c->it_s || !c->it_du || !c->it_dn || !c->it_neu || !c->it_u || !c->nodes) {
        free(p);
        free(b.idx);
        return -1;
    }
    for (i = 0; i < n; ++i) {
        geomlib_vec3 y = i < c->n ? c->pos[i] : c->vpos[i - c->n];
        p[3 * i] = y.x; p[3 * i + 1] = y.y; p[3 * i + 2] = y.z;
        b.idx[i] = (uint32_t)i;
    }
    b.c = c;
    b.p = p;
    c->nnodes = 0;
    bh_node_build(&b, 0, (uint32_t)n);
    for (i = 0; i < n; ++i) {
        size_t m = b.idx[i];
        for (k = 0; k < 3; ++k) c->it_p[3 * i + k] = p[3 * m + k];
        if (m < c->n) {
            double w = c->w[m], nn[3];
            nn[0] = c->nrm[m].x; nn[1] = c->nrm[m].y; nn[2] = c->nrm[m].z;
            c->it_s[i] = w * c->q[m];
            for (k = 0; k < 3; ++k) {
                c->it_du[3 * i + k] = w * c->u[m] * nn[k];
                c->it_dn[3 * i + k] = w * nn[k];
            }
            c->it_neu[i] = (uint8_t)!c->dir[m];
            c->it_u[i] = c->u[m];
        } else {
            c->it_s[i] = c->vwf[m - c->n];
            for (k = 0; k < 3; ++k) c->it_du[3 * i + k] = c->it_dn[3 * i + k] = 0.0;
            c->it_neu[i] = 0;
            c->it_u[i] = 0.0f;
        }
    }
    bh_moments(c, 0);
    free(p);
    free(b.idx);
    return 0;
}

typedef struct bh_acc {
    double single, dbl_u, dbl_1;
} bh_acc;

/* Kernel pieces at offset d = x − y (r = |d|): G = k e/r and the factor
 * F = k (1 + λr) e / r³, so ∂G_λ/∂n_y = (n·d) F and ∇_y G = d F. */
static void bh_eval_node(const geomlib_mcgp_bvc *c, uint32_t id, const double x[3], double theta2,
                         double lam, bh_acc *a) {
    const double k = 1.0 / (4.0 * MCGP_PI);
    const bh_node *nd = &c->nodes[id];
    double d[3], r2;
    d[0] = x[0] - nd->c[0]; d[1] = x[1] - nd->c[1]; d[2] = x[2] - nd->c[2];
    r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    /* Adaptive theta: scale down for nodes with large error bounds (curved
     * surfaces where double-layer remainders accumulate). The error bound
     * estimates the third-order remainder; larger bound -> smaller theta. */
    {
        double theta2_eff = theta2;
        if (nd->err_bound > 0.0) {
            double scale = 1.0 / (1.0 + nd->err_bound);
            theta2_eff = theta2 * scale * scale;
        }
        if (nd->rad * nd->rad < theta2_eff * r2) {
            /* Taylor expansion in y about the centre to second order. With
             * ∇_y G = d F and Hess_y G = −F I + H2 d dᵀ:
             *  Σ s G       ≈ G s + F (ps·d) + ½ (−F tr Q + H2 dᵀQd)
             *  Σ m·∇_y G   ≈ F (m·d) + (−F tr M + H2 dᵀ M d)  (M = Σ m δᵀ) */
            double r = sqrt(r2), e = lam > 0.0 ? exp(-lam * r) : 1.0, r3 = r2 * r, r5 = r3 * r2;
            double F = k * (1.0 + lam * r) * e / r3, F0 = k / r3;
            double H2 = k * e * (lam * lam * r2 + 3.0 * lam * r + 3.0) / r5, H20 = 3.0 * k / r5;
            double dQd = 0.0, dMd = 0.0, dNd = 0.0;
            int u_, v_;
            for (u_ = 0; u_ < 3; ++u_)
                for (v_ = 0; v_ < 3; ++v_) {
                    dQd += d[u_] * nd->qs[3 * u_ + v_] * d[v_];
                    dMd += d[u_] * nd->mdu[3 * u_ + v_] * d[v_];
                    dNd += d[u_] * nd->mdn[3 * u_ + v_] * d[v_];
                }
            a->single += k * e / r * nd->s + F * (nd->ps[0] * d[0] + nd->ps[1] * d[1] + nd->ps[2] * d[2]) +
                         0.5 * (-F * (nd->qs[0] + nd->qs[4] + nd->qs[8]) + H2 * dQd);
            a->dbl_u += F * (nd->du[0] * d[0] + nd->du[1] * d[1] + nd->du[2] * d[2]) -
                        F * (nd->mdu[0] + nd->mdu[4] + nd->mdu[8]) + H2 * dMd;
            a->dbl_1 += F0 * (nd->dn[0] * d[0] + nd->dn[1] * d[1] + nd->dn[2] * d[2]) -
                        F0 * (nd->mdn[0] + nd->mdn[4] + nd->mdn[8]) + H20 * dNd;
            return;
        }
    }
    if (nd->count) {
        uint32_t i;
        for (i = nd->first; i < nd->first + nd->count; ++i) {
            double dx = x[0] - c->it_p[3 * i], dy = x[1] - c->it_p[3 * i + 1], dz = x[2] - c->it_p[3 * i + 2];
            double q2 = dx * dx + dy * dy + dz * dz, r, e, r3;
            if (q2 <= 0.0) continue;
            r = sqrt(q2);
            e = lam > 0.0 ? exp(-lam * r) : 1.0;
            r3 = q2 * r;
            a->single += k * e / r * c->it_s[i];
            a->dbl_u += k * (1.0 + lam * r) * e / r3 *
                        (c->it_du[3 * i] * dx + c->it_du[3 * i + 1] * dy + c->it_du[3 * i + 2] * dz);
            a->dbl_1 += k / r3 * (c->it_dn[3 * i] * dx + c->it_dn[3 * i + 1] * dy + c->it_dn[3 * i + 2] * dz);
        }
        return;
    }
    bh_eval_node(c, nd->left, x, theta2, lam, a);
    bh_eval_node(c, nd->right, x, theta2, lam, a);
}

/* Nearest Neumann sample (branch and bound on node bounds). */
static void bh_nearest_neu(const geomlib_mcgp_bvc *c, uint32_t id, const double x[3], double *best, float *u) {
    const bh_node *nd = &c->nodes[id];
    double d2 = 0.0;
    int k;
    if (!nd->has_neu) return;
    for (k = 0; k < 3; ++k) {
        double t = x[k] < nd->lo[k] ? nd->lo[k] - x[k] : (x[k] > nd->hi[k] ? x[k] - nd->hi[k] : 0.0);
        d2 += t * t;
    }
    if (d2 >= *best) return;
    if (nd->count) {
        uint32_t i;
        for (i = nd->first; i < nd->first + nd->count; ++i) {
            double dx = x[0] - c->it_p[3 * i], dy = x[1] - c->it_p[3 * i + 1], dz = x[2] - c->it_p[3 * i + 2];
            double q2 = dx * dx + dy * dy + dz * dz;
            if (c->it_neu[i] && q2 < *best) { *best = q2; *u = c->it_u[i]; }
        }
        return;
    }
    bh_nearest_neu(c, nd->left, x, best, u);
    bh_nearest_neu(c, nd->right, x, best, u);
}

typedef struct bvc_job {
    const geomlib_mcgp_bvc *c;
    const geomlib_vec3 *pts;
    float *val;
    double theta2;
} bvc_job;

static void bvc_range(size_t b, size_t e, unsigned tid, void *u) {
    const bvc_job *j = (const bvc_job *)u;
    const geomlib_mcgp_bvc *c = j->c;
    const geomlib_mcgp_scene *s = c->scene;
    size_t i;
    (void)tid;
    for (i = b; i < e; ++i) {
        geomlib_vec3 x = j->pts[i], p = x;
        double xd[3], cval;
        bh_acc a = {0.0, 0.0, 0.0};
        float dD = FLT_MAX, dN;
        xd[0] = x.x; xd[1] = x.y; xd[2] = x.z;
        geomlib_bvh_closest_point(&s->dbvh, x, &p, &dD, NULL);
        dN = s->nmesh ? neumann_distance(s, x) : FLT_MAX;
        if (c->nit) bh_eval_node(c, 0, xd, j->theta2, c->lam, &a);
        if (dD <= dN) {
            cval = c->problem->dirichlet(p, c->problem->user);
        } else {
            double best = DBL_MAX;
            float un = 0.0f;
            bh_nearest_neu(c, 0, xd, &best, &un);
            cval = un;
        }
        /* Subtract the constant c with the Laplace double layer (whose
         * integral is −1), which cancels the strongest singularity. */
        j->val[i] = (float)(cval + a.single - a.dbl_u + cval * a.dbl_1);
    }
}

int geomlib_mcgp_bvc_eval_ex(const geomlib_mcgp_bvc *c, const geomlib_vec3 *pts, size_t n, float *values,
                             unsigned num_threads, float theta) {
    bvc_job j;
    if (!c || (n && (!pts || !values)) || !(theta >= 0.0f)) return GEOMLIB_MCGP_ERROR_INVALID;
    j.c = c;
    j.pts = pts;
    j.val = values;
    j.theta2 = (double)theta * theta;
    geomlib_parallel_for(n, 16, num_threads, bvc_range, &j);
    return GEOMLIB_MCGP_SUCCESS;
}

int geomlib_mcgp_bvc_eval(const geomlib_mcgp_bvc *c, const geomlib_vec3 *pts, size_t n, float *values,
                          unsigned num_threads) {
    return geomlib_mcgp_bvc_eval_ex(c, pts, n, values, num_threads, 0.25f);
}

size_t geomlib_mcgp_bvc_samples(const geomlib_mcgp_bvc *c, const geomlib_vec3 **pos,
                                const geomlib_vec3 **nrm, const float **u, const float **q) {
    if (!c) return 0;
    if (pos) *pos = c->pos;
    if (nrm) *nrm = c->nrm;
    if (u) *u = c->u;
    if (q) *q = c->q;
    return c->n;
}

void geomlib_mcgp_bvc_free(geomlib_mcgp_bvc *c) {
    if (!c) return;
    free(c->pos); free(c->nrm); free(c->u); free(c->q); free(c->w); free(c->dir);
    free(c->vpos); free(c->vwf);
    free(c->it_p); free(c->it_s); free(c->it_du); free(c->it_dn); free(c->it_neu); free(c->it_u);
    free(c->nodes);
    free(c);
}

/* ---------------------------------------------------------------------------
 * tinyvdb export
 * ------------------------------------------------------------------------- */

int geomlib_mcgp_grid_to_vdb_sparse(const geomlib_mcgp_grid *grid, uint32_t level, void *out) {
#if defined(GEOMLIB_HAVE_TINYVDB)
    tvdb_sparse_grid *sg = (tvdb_sparse_grid *)out;
    size_t i, n = 0;
    float h;
    if (!grid || !sg || level > 30) return GEOMLIB_MCGP_ERROR_INVALID;
    for (i = 0; i < grid->count; ++i) n += grid->level[i] == level;
    if (!tvdb_sparse_grid_reserve(sg, sg->count + n)) return GEOMLIB_MCGP_ERROR_MEMORY;
    for (i = 0; i < grid->count; ++i) {
        if (grid->level[i] != level) continue;
        sg->coords[sg->count].x = grid->ijk[3 * i];
        sg->coords[sg->count].y = grid->ijk[3 * i + 1];
        sg->coords[sg->count].z = grid->ijk[3 * i + 2];
        sg->values[sg->count] = grid->value[i];
        sg->count++;
    }
    h = grid->cell / (float)(1u << level);
    sg->voxel_size = h;
    sg->ox = grid->origin.x + 0.5f * h;
    sg->oy = grid->origin.y + 0.5f * h;
    sg->oz = grid->origin.z + 0.5f * h;
    return GEOMLIB_MCGP_SUCCESS;
#else
    (void)grid; (void)level; (void)out;
    return GEOMLIB_MCGP_ERROR_UNAVAILABLE;
#endif
}

int geomlib_mcgp_grid_to_vdb(const geomlib_mcgp_grid *grid, uint32_t level, float background, void *out) {
#if defined(GEOMLIB_HAVE_TINYVDB)
    tvdb_sparse_grid sg;
    tvdb_triangle_mesh tri;
    tvdb_vec3f tv[3];
    tvdb_triangle tf = {0, 1, 2};
    tvdb_mesh_level_set_options_t opt;
    tvdb_grid_t tmpl;
    tvdb_error_t err;
    float h;
    int r;
    bool ok;
    if (!grid || !out || level > 30) return GEOMLIB_MCGP_ERROR_INVALID;
    h = grid->cell / (float)(1u << level);
    if (!(h > 0.0f)) return GEOMLIB_MCGP_ERROR_INVALID;
    tvdb_sparse_grid_init(&sg);
    r = geomlib_mcgp_grid_to_vdb_sparse(grid, level, &sg);
    if (r != GEOMLIB_MCGP_SUCCESS) { tvdb_sparse_grid_free(&sg); return r; }
    /* A float 5/4/3 tree with transform "index i at i h": the level set of
     * one small triangle serves as the template. */
    tv[0].x = 0; tv[0].y = 0; tv[0].z = 0;
    tv[1].x = h; tv[1].y = 0; tv[1].z = 0;
    tv[2].x = 0; tv[2].y = h; tv[2].z = 0;
    tvdb_triangle_mesh_init(&tri);
    tri.vertices = tv;
    tri.vertex_count = 3;
    tri.faces = &tf;
    tri.face_count = 1;
    memset(&opt, 0, sizeof(opt));
    opt.voxel_size = h;
    opt.exterior_width = h;
    opt.interior_width = h;
    memset(&tmpl, 0, sizeof(tmpl));
    memset(&err, 0, sizeof(err));
    memset(out, 0, sizeof(tvdb_grid_t));
    if (tvdb_mesh_to_level_set(&tri, &opt, NULL, &tmpl, NULL, &err) != TVDB_OK) {
        tvdb_sparse_grid_free(&sg);
        return GEOMLIB_MCGP_ERROR_MEMORY;
    }
    ok = tvdb_grid_from_sparse_using_template(&tmpl, &sg, "mcgp", background, (tvdb_grid_t *)out);
    tvdb_grid_destroy_owned(&tmpl);
    tvdb_sparse_grid_free(&sg);
    return ok ? GEOMLIB_MCGP_SUCCESS : GEOMLIB_MCGP_ERROR_MEMORY;
#else
    (void)grid; (void)level; (void)background; (void)out;
    return GEOMLIB_MCGP_ERROR_UNAVAILABLE;
#endif
}

int geomlib_mcgp_solve_grid_vdb(const geomlib_mcgp_scene *scene, const geomlib_mcgp_problem *problem,
                                const geomlib_mcgp_params *params, float cell, uint32_t levels,
                                float refine_band, float background, void *grids_out) {
#if defined(GEOMLIB_HAVE_TINYVDB)
    geomlib_mcgp_grid g;
    tvdb_grid_t *outs = (tvdb_grid_t *)grids_out;
    uint32_t l;
    int r;
    if (!grids_out) return GEOMLIB_MCGP_ERROR_INVALID;
    r = geomlib_mcgp_solve_grid(scene, problem, params, cell, levels, refine_band, &g);
    if (r != GEOMLIB_MCGP_SUCCESS) return r;
    for (l = 0; l <= levels; ++l) {
        r = geomlib_mcgp_grid_to_vdb(&g, l, background, &outs[l]);
        if (r != GEOMLIB_MCGP_SUCCESS) {
            while (l--) tvdb_grid_destroy_owned(&outs[l]);
            break;
        }
    }
    geomlib_mcgp_grid_free(&g);
    return r;
#else
    (void)scene; (void)problem; (void)params; (void)cell; (void)levels; (void)refine_band; (void)background;
    (void)grids_out;
    return GEOMLIB_MCGP_ERROR_UNAVAILABLE;
#endif
}
