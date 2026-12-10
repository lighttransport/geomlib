/*
 * geomlib - Sphere-tree construction and queries (see geomlib_sphere_tree.h)
 *
 * Clean-room implementation from Bradshaw & O'Sullivan 2004 and Hubbard 1996
 * (medial candidates, greedy cover, top-down hierarchy). C11, no external
 * dependencies.
 */

#include "geomlib/geomlib_sphere_tree.h"
#include "geomlib/geomlib_bvh.h"
#include "geomlib/geomlib_fast_winding.h"
#include "geomlib/geomlib_kdtree.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_random.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

geomlib_sphere_tree_params geomlib_sphere_tree_params_default(void)
{
    geomlib_sphere_tree_params p;
    p.grid_resolution = 48;
    p.tolerance = 0.0f;
    p.surface_samples = 0;
    p.max_spheres = 0;
    p.min_radius = 0.0f;
    p.allowed_protrusion = 0.0f;
    p.refine_iterations = 4;
    p.leaf_size = 1;
    p.seed = 0x5eedULL;
    p.num_threads = 0;
    return p;
}

void geomlib_sphere_tree_init(geomlib_sphere_tree *tree)
{
    if (tree) memset(tree, 0, sizeof(*tree));
}

void geomlib_sphere_tree_free(geomlib_sphere_tree *tree)
{
    if (!tree) return;
    free(tree->spheres);
    free(tree->nodes);
    memset(tree, 0, sizeof(*tree));
}

static geomlib_vec3 v3(float x, float y, float z)
{
    geomlib_vec3 r;
    r.x = x; r.y = y; r.z = z;
    return r;
}
static float vdist(geomlib_vec3 a, geomlib_vec3 b)
{
    float dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
    return sqrtf(dx * dx + dy * dy + dz * dz);
}

/* ------------------------------------------------------------------------ */
/* Hierarchy                                                                 */
/* ------------------------------------------------------------------------ */

static int axis_cmp_x(const uint32_t *a, const uint32_t *b, const geomlib_sphere *s, int axis)
{
    float va = (&s[*a].center.x)[axis], vb = (&s[*b].center.x)[axis];
    if (va != vb) return va < vb ? -1 : 1;
    return *a < *b ? -1 : (*a > *b);
}

/* insertion/merge sort on a subrange without global state */
static void sort_range(uint32_t *v, size_t n, const geomlib_sphere *s, int axis, uint32_t *tmp)
{
    size_t h, i, j, k;
    if (n < 2) return;
    if (n <= 16) {
        for (i = 1; i < n; ++i) {
            uint32_t t = v[i];
            j = i;
            while (j > 0 && axis_cmp_x(&v[j - 1], &t, s, axis) > 0) { v[j] = v[j - 1]; --j; }
            v[j] = t;
        }
        return;
    }
    h = n / 2;
    sort_range(v, h, s, axis, tmp);
    sort_range(v + h, n - h, s, axis, tmp);
    i = 0; j = h; k = 0;
    while (i < h && j < n) tmp[k++] = axis_cmp_x(&v[j], &v[i], s, axis) < 0 ? v[j++] : v[i++];
    while (i < h) tmp[k++] = v[i++];
    while (j < n) tmp[k++] = v[j++];
    memcpy(v, tmp, n * sizeof(uint32_t));
}

static geomlib_sphere bound_of(const geomlib_sphere *s, const uint32_t *idx, size_t n)
{
    geomlib_vec3 lo = v3(FLT_MAX, FLT_MAX, FLT_MAX), hi = v3(-FLT_MAX, -FLT_MAX, -FLT_MAX);
    geomlib_sphere b;
    size_t i;
    for (i = 0; i < n; ++i) {
        const geomlib_sphere *q = &s[idx[i]];
        if (q->center.x - q->radius < lo.x) lo.x = q->center.x - q->radius;
        if (q->center.y - q->radius < lo.y) lo.y = q->center.y - q->radius;
        if (q->center.z - q->radius < lo.z) lo.z = q->center.z - q->radius;
        if (q->center.x + q->radius > hi.x) hi.x = q->center.x + q->radius;
        if (q->center.y + q->radius > hi.y) hi.y = q->center.y + q->radius;
        if (q->center.z + q->radius > hi.z) hi.z = q->center.z + q->radius;
    }
    b.center = v3(0.5f * (lo.x + hi.x), 0.5f * (lo.y + hi.y), 0.5f * (lo.z + hi.z));
    b.radius = 0;
    for (i = 0; i < n; ++i) {
        float r = vdist(b.center, s[idx[i]].center) + s[idx[i]].radius;
        if (r > b.radius) b.radius = r;
    }
    b.radius *= 1.0f + 1e-6f;
    return b;
}

static int32_t build_node(geomlib_sphere_tree_node *nodes, size_t *nn, const geomlib_sphere *s,
                          uint32_t *idx, size_t first, size_t n, uint32_t leaf, uint32_t *tmp)
{
    int32_t me = (int32_t)(*nn)++;
    geomlib_sphere_tree_node *nd = &nodes[me];
    nd->bound = bound_of(s, idx + first, n);
    nd->first = (uint32_t)first; nd->count = (uint32_t)n;
    nd->left = nd->right = -1;
    if (n > leaf) {
        geomlib_vec3 lo = v3(FLT_MAX, FLT_MAX, FLT_MAX), hi = v3(-FLT_MAX, -FLT_MAX, -FLT_MAX);
        size_t i, h = n / 2;
        int axis = 0;
        int32_t l, r;
        geomlib_sphere bl, br;
        float rr;
        for (i = 0; i < n; ++i) {
            geomlib_vec3 c = s[idx[first + i]].center;
            if (c.x < lo.x) lo.x = c.x;
            if (c.y < lo.y) lo.y = c.y;
            if (c.z < lo.z) lo.z = c.z;
            if (c.x > hi.x) hi.x = c.x;
            if (c.y > hi.y) hi.y = c.y;
            if (c.z > hi.z) hi.z = c.z;
        }
        if (hi.y - lo.y > hi.x - lo.x) axis = 1;
        if (hi.z - lo.z > (&hi.x)[axis] - (&lo.x)[axis]) axis = 2;
        sort_range(idx + first, n, s, axis, tmp);
        l = build_node(nodes, nn, s, idx, first, h, leaf, tmp);
        r = build_node(nodes, nn, s, idx, first + h, n - h, leaf, tmp);
        nd = &nodes[me];
        nd->left = l; nd->right = r;
        /* parent must bound its children's spheres (not only the leaves) */
        bl = nodes[l].bound; br = nodes[r].bound;
        rr = vdist(nd->bound.center, bl.center) + bl.radius;
        if (vdist(nd->bound.center, br.center) + br.radius > rr) rr = vdist(nd->bound.center, br.center) + br.radius;
        nd->bound.radius = rr * (1.0f + 1e-6f);
    }
    return me;
}

int geomlib_sphere_tree_from_spheres(const geomlib_sphere *spheres, size_t count,
                                     uint32_t leaf_size, geomlib_sphere_tree *out)
{
    uint32_t *idx, *tmp;
    size_t i, nn = 0;
    if (!out || (!spheres && count)) return GEOMLIB_SPHERE_TREE_ERROR_INVALID;
    geomlib_sphere_tree_init(out);
    if (count == 0) return GEOMLIB_SPHERE_TREE_SUCCESS;
    if (leaf_size == 0) leaf_size = 1;
    idx = (uint32_t *)malloc(count * sizeof(uint32_t));
    tmp = (uint32_t *)malloc(count * sizeof(uint32_t));
    out->nodes = (geomlib_sphere_tree_node *)malloc(2 * count * sizeof(geomlib_sphere_tree_node));
    out->spheres = (geomlib_sphere *)malloc(count * sizeof(geomlib_sphere));
    if (!idx || !tmp || !out->nodes || !out->spheres) {
        free(idx); free(tmp); geomlib_sphere_tree_free(out);
        return GEOMLIB_SPHERE_TREE_ERROR_MEMORY;
    }
    for (i = 0; i < count; ++i) idx[i] = (uint32_t)i;
    build_node(out->nodes, &nn, spheres, idx, 0, count, leaf_size, tmp);
    for (i = 0; i < count; ++i) out->spheres[i] = spheres[idx[i]];
    out->sphere_count = count;
    out->node_count = nn;
    free(idx); free(tmp);
    return GEOMLIB_SPHERE_TREE_SUCCESS;
}

/* ------------------------------------------------------------------------ */
/* Queries                                                                   */
/* ------------------------------------------------------------------------ */

float geomlib_sphere_tree_point_distance(const geomlib_sphere_tree *tree, geomlib_vec3 p,
                                         uint32_t *sphere_index)
{
    int32_t stack[128];
    int sp = 0;
    float best = FLT_MAX;
    if (!tree || !tree->node_count) return FLT_MAX;
    stack[sp++] = 0;
    while (sp) {
        const geomlib_sphere_tree_node *nd = &tree->nodes[stack[--sp]];
        if (vdist(p, nd->bound.center) - nd->bound.radius >= best) continue;
        if (nd->left < 0) {
            uint32_t i;
            for (i = nd->first; i < nd->first + nd->count; ++i) {
                float d = vdist(p, tree->spheres[i].center) - tree->spheres[i].radius;
                if (d < best) { best = d; if (sphere_index) *sphere_index = i; }
            }
        } else if (sp + 2 <= 128) {
            const geomlib_sphere_tree_node *l = &tree->nodes[nd->left], *r = &tree->nodes[nd->right];
            float dl = vdist(p, l->bound.center) - l->bound.radius;
            float dr = vdist(p, r->bound.center) - r->bound.radius;
            if (dl < dr) { stack[sp++] = nd->right; stack[sp++] = nd->left; }
            else { stack[sp++] = nd->left; stack[sp++] = nd->right; }
        }
    }
    return best;
}

float geomlib_sphere_tree_tree_distance(const geomlib_sphere_tree *a, const geomlib_sphere_tree *b,
                                        uint32_t *index_a, uint32_t *index_b)
{
    int32_t stack[512][2];
    int sp = 0;
    float best = FLT_MAX;
    if (!a || !b || !a->node_count || !b->node_count) return FLT_MAX;
    stack[sp][0] = 0; stack[sp][1] = 0; sp++;
    while (sp) {
        const geomlib_sphere_tree_node *na, *nb;
        --sp;
        na = &a->nodes[stack[sp][0]]; nb = &b->nodes[stack[sp][1]];
        if (vdist(na->bound.center, nb->bound.center) - na->bound.radius - nb->bound.radius >= best) continue;
        if (na->left < 0 && nb->left < 0) {
            uint32_t i, j;
            for (i = na->first; i < na->first + na->count; ++i)
                for (j = nb->first; j < nb->first + nb->count; ++j) {
                    float d = vdist(a->spheres[i].center, b->spheres[j].center) -
                              a->spheres[i].radius - b->spheres[j].radius;
                    if (d < best) {
                        best = d;
                        if (index_a) *index_a = i;
                        if (index_b) *index_b = j;
                    }
                }
        } else if (sp + 2 <= 512) {
            int32_t ia = stack[sp][0], ib = stack[sp][1];
            if (nb->left < 0 || (na->left >= 0 && na->bound.radius >= nb->bound.radius)) {
                stack[sp][0] = na->left; stack[sp][1] = ib; sp++;
                stack[sp][0] = na->right; stack[sp][1] = ib; sp++;
            } else {
                stack[sp][0] = ia; stack[sp][1] = nb->left; sp++;
                stack[sp][0] = ia; stack[sp][1] = nb->right; sp++;
            }
        }
    }
    return best;
}

float geomlib_sphere_tree_field_distance(const geomlib_sphere_tree *tree,
                                         geomlib_sphere_tree_field_fn field, void *user,
                                         uint32_t *sphere_index)
{
    int32_t stack[128];
    int sp = 0;
    float best = FLT_MAX;
    if (!tree || !field || !tree->node_count) return FLT_MAX;
    stack[sp++] = 0;
    while (sp) {
        const geomlib_sphere_tree_node *nd = &tree->nodes[stack[--sp]];
        /* 1-Lipschitz: field >= field(c) - R over the bounding ball */
        if (field(nd->bound.center, user) - nd->bound.radius >= best) continue;
        if (nd->left < 0) {
            uint32_t i;
            for (i = nd->first; i < nd->first + nd->count; ++i) {
                float d = field(tree->spheres[i].center, user) - tree->spheres[i].radius;
                if (d < best) { best = d; if (sphere_index) *sphere_index = i; }
            }
        } else if (sp + 2 <= 128) {
            stack[sp++] = nd->right;
            stack[sp++] = nd->left;
        }
    }
    return best;
}

static float sdf_field(geomlib_vec3 p, void *user)
{
    return geomlib_sdf_query_distance((const geomlib_sdf *)user, p);
}

float geomlib_sphere_tree_sdf_distance(const geomlib_sphere_tree *tree, const geomlib_sdf *sdf,
                                       uint32_t *sphere_index)
{
    if (!sdf) return FLT_MAX;
    return geomlib_sphere_tree_field_distance(tree, sdf_field, (void *)(uintptr_t)sdf, sphere_index);
}

/* ------------------------------------------------------------------------ */
/* Construction                                                              */
/* ------------------------------------------------------------------------ */

typedef struct {
    const geomlib_bvh *bvh;
    const geomlib_winding_tree *wt;
} depth_ctx;

static float dot3(geomlib_vec3 a, geomlib_vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static geomlib_vec3 sub3(geomlib_vec3 a, geomlib_vec3 b) { return v3(a.x - b.x, a.y - b.y, a.z - b.z); }

/* Squared distance from p to triangle abc (Voronoi-region classification,
 * barycentric form; derived from minimising |p - (a + s e0 + t e1)|^2). */
static float tri_dist2(geomlib_vec3 p, geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    geomlib_vec3 ab = sub3(b, a), ac = sub3(c, a), ap = sub3(p, a), bp, cp, q;
    float d1 = dot3(ab, ap), d2 = dot3(ac, ap), d3, d4, d5, d6, va, vb, vc, v, w, den;
    if (d1 <= 0 && d2 <= 0) { q = a; goto out; }
    bp = sub3(p, b);
    d3 = dot3(ab, bp); d4 = dot3(ac, bp);
    if (d3 >= 0 && d4 <= d3) { q = b; goto out; }
    vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) {
        v = d1 / (d1 - d3);
        q = v3(a.x + v * ab.x, a.y + v * ab.y, a.z + v * ab.z); goto out;
    }
    cp = sub3(p, c);
    d5 = dot3(ab, cp); d6 = dot3(ac, cp);
    if (d6 >= 0 && d5 <= d6) { q = c; goto out; }
    vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) {
        w = d2 / (d2 - d6);
        q = v3(a.x + w * ac.x, a.y + w * ac.y, a.z + w * ac.z); goto out;
    }
    va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
        w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        q = v3(b.x + w * (c.x - b.x), b.y + w * (c.y - b.y), b.z + w * (c.z - b.z)); goto out;
    }
    den = 1.0f / (va + vb + vc);
    v = vb * den; w = vc * den;
    q = v3(a.x + ab.x * v + ac.x * w, a.y + ab.y * v + ac.y * w, a.z + ab.z * v + ac.z * w);
out:
    q = sub3(p, q);
    return dot3(q, q);
}

static float aabb_dist2(const geomlib_aabb *b, geomlib_vec3 p)
{
    float dx = p.x < b->min.x ? b->min.x - p.x : (p.x > b->max.x ? p.x - b->max.x : 0);
    float dy = p.y < b->min.y ? b->min.y - p.y : (p.y > b->max.y ? p.y - b->max.y : 0);
    float dz = p.z < b->min.z ? b->min.z - p.z : (p.z > b->max.z ? p.z - b->max.z : 0);
    return dx * dx + dy * dy + dz * dz;
}

/* Unsigned distance to the mesh by branch-and-bound over the BVH nodes. */
static float mesh_dist(const geomlib_bvh *bvh, geomlib_vec3 p)
{
    uint32_t stack[128];
    int sp = 0;
    float best = FLT_MAX;
    const geomlib_trimesh *m = bvh->mesh;
    if (!bvh->node_count) return FLT_MAX;
    stack[sp++] = 0;
    while (sp) {
        const geomlib_bvh_node *nd = &bvh->nodes[stack[--sp]];
        if (aabb_dist2(&nd->bounds, p) >= best) continue;
        if (nd->is_leaf) {
            uint32_t i;
            for (i = 0; i < nd->data.leaf.primitive_count; ++i) {
                uint32_t t = bvh->primitive_indices[nd->data.leaf.primitive_offset + i];
                float d = tri_dist2(p, m->vertices[m->indices[t * 3]], m->vertices[m->indices[t * 3 + 1]],
                                    m->vertices[m->indices[t * 3 + 2]]);
                if (d < best) best = d;
            }
        } else if (sp + 2 <= 128) {
            uint32_t l = nd->data.interior.left_child, r = nd->data.interior.right_child;
            if (aabb_dist2(&bvh->nodes[l].bounds, p) < aabb_dist2(&bvh->nodes[r].bounds, p)) {
                stack[sp++] = r; stack[sp++] = l;
            } else {
                stack[sp++] = l; stack[sp++] = r;
            }
        }
    }
    return sqrtf(best);
}

/* Exact depth: + inside, - outside. */
static float depth_at(const depth_ctx *c, geomlib_vec3 p)
{
    float d = mesh_dist(c->bvh, p), w;
    if (d == FLT_MAX) return -FLT_MAX;
    w = geomlib_fast_winding_number(c->wt, p);
    return fabsf(w) > 0.5f ? d : -d;
}

typedef struct {
    const depth_ctx *dc;
    geomlib_vec3 origin;
    float h;
    int nx, ny;
    float *depth;
} grid_job;

static void grid_body(size_t begin, size_t end, unsigned tid, void *user)
{
    grid_job *j = (grid_job *)user;
    size_t i;
    (void)tid;
    for (i = begin; i < end; ++i) {
        int x = (int)(i % (size_t)j->nx), y = (int)((i / (size_t)j->nx) % (size_t)j->ny);
        int z = (int)(i / ((size_t)j->nx * (size_t)j->ny));
        geomlib_vec3 p = v3(j->origin.x + x * j->h, j->origin.y + y * j->h, j->origin.z + z * j->h);
        j->depth[i] = depth_at(j->dc, p);
    }
}

typedef struct { float gain; uint32_t cand; } gitem;

static void gpush(gitem *h, size_t *n, gitem it)
{
    size_t i = (*n)++;
    while (i > 0) {
        size_t p = (i - 1) / 2;
        if (h[p].gain >= it.gain) break;
        h[i] = h[p]; i = p;
    }
    h[i] = it;
}

static gitem gpop(gitem *h, size_t *n)
{
    gitem top = h[0], last = h[--(*n)];
    size_t i = 0;
    for (;;) {
        size_t l = 2 * i + 1, r = l + 1, m = i;
        float gm = last.gain;
        if (l < *n && h[l].gain > gm) { m = l; gm = h[l].gain; }
        if (r < *n && h[r].gain > gm) m = r;
        if (m == i) break;
        h[i] = h[m]; i = m;
    }
    if (*n) h[i] = last;
    return top;
}

typedef struct {
    const geomlib_kdtree *kd;
    uint32_t *buf;
    float *dbuf;
    size_t cap;
    float tol;
} cover_ctx;

static size_t covered_by(cover_ctx *cc, geomlib_sphere s)
{
    return geomlib_kdtree_radius(cc->kd, s.center, s.radius + cc->tol, cc->buf, cc->dbuf, cc->cap);
}

/* Greedy lazy set cover over candidate spheres. Appends to sel. */
static int greedy_cover(cover_ctx *cc, const geomlib_sphere *cand, size_t nc, unsigned char *covered,
                        size_t *uncovered, geomlib_sphere *sel, size_t *nsel, size_t max_sel)
{
    gitem *heap = (gitem *)malloc((nc + 1) * sizeof(gitem));
    size_t nh = 0, i;
    if (!heap) return 0;
    for (i = 0; i < nc; ++i) {
        gitem it;
        it.gain = FLT_MAX; it.cand = (uint32_t)i;
        gpush(heap, &nh, it);
    }
    while (nh && *uncovered > 0 && *nsel < max_sel) {
        gitem it = gpop(heap, &nh);
        size_t got = covered_by(cc, cand[it.cand]), g = 0, k;
        for (k = 0; k < got; ++k) g += !covered[cc->buf[k]];
        if (g == 0) continue;
        if (nh && (float)g < heap[0].gain) {
            it.gain = (float)g;
            gpush(heap, &nh, it);
            continue;
        }
        for (k = 0; k < got; ++k)
            if (!covered[cc->buf[k]]) { covered[cc->buf[k]] = 1; (*uncovered)--; }
        sel[(*nsel)++] = cand[it.cand];
    }
    free(heap);
    return 1;
}

int geomlib_sphere_tree_build(const geomlib_trimesh *mesh, const geomlib_sphere_tree_params *params,
                              geomlib_sphere_tree *out)
{
    geomlib_sphere_tree_params P = params ? *params : geomlib_sphere_tree_params_default();
    geomlib_bvh bvh;
    geomlib_winding_tree *wt = NULL;
    geomlib_kdtree *kd = NULL;
    depth_ctx dc;
    grid_job gj;
    geomlib_vec3 bmin, bmax, *samples = NULL;
    geomlib_sphere *cand = NULL, *sel = NULL;
    unsigned char *covered = NULL;
    uint32_t *cover_cnt = NULL;
    size_t ns = 0, nnodes, nc = 0, nsel = 0, uncovered, i, max_sel;
    float h, ext, total_area = 0;
    int nz, rc = GEOMLIB_SPHERE_TREE_ERROR_MEMORY, bvh_ok = 0;
    cover_ctx cc;
    float *cdf = NULL;

    if (!mesh || !out || !mesh->vertices || !mesh->indices || mesh->triangle_count == 0)
        return GEOMLIB_SPHERE_TREE_ERROR_INVALID;
    geomlib_sphere_tree_init(out);
    memset(&cc, 0, sizeof(cc));
    memset(&gj, 0, sizeof(gj));
    if (P.grid_resolution < 4) P.grid_resolution = 4;
    if (P.leaf_size == 0) P.leaf_size = 1;

    bmin = bmax = mesh->vertices[0];
    for (i = 1; i < mesh->vertex_count; ++i) {
        geomlib_vec3 p = mesh->vertices[i];
        if (p.x < bmin.x) bmin.x = p.x;
        if (p.y < bmin.y) bmin.y = p.y;
        if (p.z < bmin.z) bmin.z = p.z;
        if (p.x > bmax.x) bmax.x = p.x;
        if (p.y > bmax.y) bmax.y = p.y;
        if (p.z > bmax.z) bmax.z = p.z;
    }
    ext = bmax.x - bmin.x;
    if (bmax.y - bmin.y > ext) ext = bmax.y - bmin.y;
    if (bmax.z - bmin.z > ext) ext = bmax.z - bmin.z;
    if (!(ext > 0)) return GEOMLIB_SPHERE_TREE_ERROR_INVALID;
    h = ext / (float)P.grid_resolution;
    if (P.tolerance <= 0) P.tolerance = 1.5f * h;
    if (P.min_radius <= 0) P.min_radius = 0.5f * h;
    out->tolerance = P.tolerance;

    if (geomlib_bvh_build(&bvh, mesh, GEOMLIB_BVH_QUALITY_MEDIUM) != 0) goto done;
    bvh_ok = 1;
    wt = geomlib_winding_tree_build(mesh, 8);
    if (!wt) goto done;
    dc.bvh = &bvh; dc.wt = wt;

    /* 1. depth grid */
    gj.dc = &dc; gj.origin = bmin; gj.h = h;
    gj.nx = (int)ceilf((bmax.x - bmin.x) / h) + 1;
    gj.ny = (int)ceilf((bmax.y - bmin.y) / h) + 1;
    nz = (int)ceilf((bmax.z - bmin.z) / h) + 1;
    nnodes = (size_t)gj.nx * (size_t)gj.ny * (size_t)nz;
    gj.depth = (float *)malloc(nnodes * sizeof(float));
    if (!gj.depth) goto done;
    geomlib_parallel_for(nnodes, 256, P.num_threads, grid_body, &gj);

    /* 2. surface samples: vertices + area-weighted random points */
    cdf = (float *)malloc(mesh->triangle_count * sizeof(float));
    if (!cdf) goto done;
    for (i = 0; i < mesh->triangle_count; ++i) {
        geomlib_vec3 a = mesh->vertices[mesh->indices[i * 3]], b = mesh->vertices[mesh->indices[i * 3 + 1]],
                     c = mesh->vertices[mesh->indices[i * 3 + 2]];
        geomlib_vec3 e = v3(b.x - a.x, b.y - a.y, b.z - a.z), f = v3(c.x - a.x, c.y - a.y, c.z - a.z);
        geomlib_vec3 n = v3(e.y * f.z - e.z * f.y, e.z * f.x - e.x * f.z, e.x * f.y - e.y * f.x);
        total_area += 0.5f * sqrtf(n.x * n.x + n.y * n.y + n.z * n.z);
        cdf[i] = total_area;
    }
    if (P.surface_samples == 0) {
        /* auto: about one sample per (tolerance/2)^2 of area */
        double want = (double)total_area / (0.25 * (double)P.tolerance * (double)P.tolerance);
        if (want < 1000.0) want = 1000.0;
        if (want > 200000.0) want = 200000.0;
        P.surface_samples = (uint32_t)want;
    }
    samples = (geomlib_vec3 *)malloc((mesh->vertex_count + P.surface_samples + 1) * sizeof(geomlib_vec3));
    if (!samples) goto done;
    for (i = 0; i < mesh->vertex_count; ++i) samples[ns++] = mesh->vertices[i];
    if (total_area > 0) {
        geomlib_pcg32 rng;
        geomlib_pcg32_init(&rng, P.seed, 54u);
        for (i = 0; i < P.surface_samples; ++i) {
            float u = geomlib_pcg32_nextf(&rng) * total_area, r1, r2, su;
            size_t lo = 0, hi = mesh->triangle_count - 1;
            geomlib_vec3 a, b, c;
            while (lo < hi) { size_t m = (lo + hi) / 2; if (cdf[m] < u) lo = m + 1; else hi = m; }
            a = mesh->vertices[mesh->indices[lo * 3]]; b = mesh->vertices[mesh->indices[lo * 3 + 1]];
            c = mesh->vertices[mesh->indices[lo * 3 + 2]];
            r1 = geomlib_pcg32_nextf(&rng); r2 = geomlib_pcg32_nextf(&rng); su = sqrtf(r1);
            samples[ns++] = v3((1 - su) * a.x + su * (1 - r2) * b.x + su * r2 * c.x,
                               (1 - su) * a.y + su * (1 - r2) * b.y + su * r2 * c.y,
                               (1 - su) * a.z + su * (1 - r2) * b.z + su * r2 * c.z);
        }
    }
    kd = geomlib_kdtree_build(samples, ns);
    covered = (unsigned char *)calloc(ns, 1);
    cover_cnt = (uint32_t *)calloc(ns, sizeof(uint32_t));
    cc.buf = (uint32_t *)malloc(ns * sizeof(uint32_t));
    cc.dbuf = (float *)malloc(ns * sizeof(float));
    if (!kd || !covered || !cover_cnt || !cc.buf || !cc.dbuf) goto done;
    cc.kd = kd; cc.cap = ns; cc.tol = P.tolerance;
    uncovered = ns;
    max_sel = P.max_spheres ? P.max_spheres : (size_t)-1;

    /* 3. medial candidates: local maxima of depth */
    cand = (geomlib_sphere *)malloc(nnodes * sizeof(geomlib_sphere));
    if (!cand) goto done;
    {
        int x, y, z, dx, dy, dz;
        for (z = 0; z < nz; ++z)
            for (y = 0; y < gj.ny; ++y)
                for (x = 0; x < gj.nx; ++x) {
                    size_t id = ((size_t)z * gj.ny + y) * gj.nx + x;
                    float d = gj.depth[id];
                    int ismax = 1;
                    if (d < P.min_radius) continue;
                    for (dz = -1; dz <= 1 && ismax; ++dz)
                        for (dy = -1; dy <= 1 && ismax; ++dy)
                            for (dx = -1; dx <= 1 && ismax; ++dx) {
                                int xx = x + dx, yy = y + dy, zz = z + dz;
                                if (xx < 0 || yy < 0 || zz < 0 || xx >= gj.nx || yy >= gj.ny || zz >= nz) continue;
                                if (gj.depth[((size_t)zz * gj.ny + yy) * gj.nx + xx] > d) ismax = 0;
                            }
                    if (!ismax) continue;
                    cand[nc].center = v3(bmin.x + x * h, bmin.y + y * h, bmin.z + z * h);
                    cand[nc].radius = d + P.allowed_protrusion;
                    nc++;
                }
    }
    sel = (geomlib_sphere *)malloc((nnodes + 1) * sizeof(geomlib_sphere));
    if (!sel) goto done;
    if (!greedy_cover(&cc, cand, nc, covered, &uncovered, sel, &nsel, max_sel)) goto done;
    if (uncovered > 0 && nsel < max_sel) {
        /* fall back to every interior node */
        nc = 0;
        for (i = 0; i < nnodes; ++i) {
            int x = (int)(i % (size_t)gj.nx), y = (int)((i / (size_t)gj.nx) % (size_t)gj.ny);
            int z = (int)(i / ((size_t)gj.nx * (size_t)gj.ny));
            if (gj.depth[i] <= 0) continue;
            cand[nc].center = v3(bmin.x + x * h, bmin.y + y * h, bmin.z + z * h);
            cand[nc].radius = gj.depth[i] + P.allowed_protrusion;
            nc++;
        }
        if (!greedy_cover(&cc, cand, nc, covered, &uncovered, sel, &nsel, max_sel)) goto done;
    }

    /* 4. refinement: descent on the uncovered count, radius refit to depth */
    for (i = 0; i < nsel; ++i) {
        size_t got = covered_by(&cc, sel[i]), k;
        for (k = 0; k < got; ++k) cover_cnt[cc.buf[k]]++;
    }
    if (P.refine_iterations > 0) {
        uint32_t it;
        for (i = 0; i < nsel; ++i) {
            float step = 0.5f * h;
            for (it = 0; it < P.refine_iterations; ++it) {
                geomlib_vec3 c = sel[i].center, g;
                geomlib_vec3 moves[7];
                int m, improved = 0;
                float e = 0.25f * h, gl;
                g = v3(depth_at(&dc, v3(c.x + e, c.y, c.z)) - depth_at(&dc, v3(c.x - e, c.y, c.z)),
                       depth_at(&dc, v3(c.x, c.y + e, c.z)) - depth_at(&dc, v3(c.x, c.y - e, c.z)),
                       depth_at(&dc, v3(c.x, c.y, c.z + e)) - depth_at(&dc, v3(c.x, c.y, c.z - e)));
                gl = sqrtf(g.x * g.x + g.y * g.y + g.z * g.z);
                moves[0] = gl > 0 ? v3(c.x + step * g.x / gl, c.y + step * g.y / gl, c.z + step * g.z / gl) : c;
                moves[1] = v3(c.x + step, c.y, c.z); moves[2] = v3(c.x - step, c.y, c.z);
                moves[3] = v3(c.x, c.y + step, c.z); moves[4] = v3(c.x, c.y - step, c.z);
                moves[5] = v3(c.x, c.y, c.z + step); moves[6] = v3(c.x, c.y, c.z - step);
                for (m = 0; m < 7; ++m) {
                    geomlib_sphere ns_;
                    long delta = 0;
                    size_t got, k;
                    float d = depth_at(&dc, moves[m]);
                    if (d < P.min_radius * 0.5f) continue;
                    ns_.center = moves[m]; ns_.radius = d + P.allowed_protrusion;
                    /* remove old, add new, measure change of uncovered */
                    got = covered_by(&cc, sel[i]);
                    for (k = 0; k < got; ++k) if (--cover_cnt[cc.buf[k]] == 0) delta++;
                    got = covered_by(&cc, ns_);
                    for (k = 0; k < got; ++k) if (cover_cnt[cc.buf[k]]++ == 0) delta--;
                    if (delta < 0 || (delta == 0 && ns_.radius > sel[i].radius)) {
                        sel[i] = ns_; improved = 1;
                        uncovered = (size_t)((long)uncovered + delta);
                        break;
                    }
                    /* revert */
                    for (k = 0; k < got; ++k) cover_cnt[cc.buf[k]]--;
                    got = covered_by(&cc, sel[i]);
                    for (k = 0; k < got; ++k) cover_cnt[cc.buf[k]]++;
                }
                if (!improved) step *= 0.5f;
            }
        }
        /* drop redundant spheres (smallest first) */
        {
            size_t a, b, w = 0;
            for (a = 1; a < nsel; ++a) {
                geomlib_sphere t = sel[a];
                b = a;
                while (b > 0 && sel[b - 1].radius > t.radius) { sel[b] = sel[b - 1]; --b; }
                sel[b] = t;
            }
            for (a = 0; a < nsel; ++a) {
                size_t got = covered_by(&cc, sel[a]), k, need = 0;
                for (k = 0; k < got; ++k) if (cover_cnt[cc.buf[k]] <= 1) { need = 1; break; }
                if (!need && got > 0) {
                    for (k = 0; k < got; ++k) cover_cnt[cc.buf[k]]--;
                    continue;
                }
                sel[w++] = sel[a];
            }
            nsel = w;
        }
    }
    out->uncovered_samples = 0;
    if (P.refine_iterations > 0) { for (i = 0; i < ns; ++i) out->uncovered_samples += cover_cnt[i] == 0; }
    else out->uncovered_samples = uncovered;

    /* 5. hierarchy */
    {
        float tol = out->tolerance;
        size_t unc = out->uncovered_samples;
        rc = geomlib_sphere_tree_from_spheres(sel, nsel, P.leaf_size, out);
        out->tolerance = tol;
        out->uncovered_samples = unc;
    }

done:
    if (bvh_ok) geomlib_bvh_free(&bvh);
    geomlib_winding_tree_free(wt);
    geomlib_kdtree_free(kd);
    free(gj.depth); free(samples); free(cand); free(sel); free(covered); free(cover_cnt);
    free(cc.buf); free(cc.dbuf); free(cdf);
    return rc;
}
