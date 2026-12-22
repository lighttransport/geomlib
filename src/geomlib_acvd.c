/*
 * geomlib - ACVD-style remeshing (see geomlib_acvd.h)
 *
 * Clean-room implementation of the clustering idea from:
 *   Valette, Chassery, Prost, "Generic remeshing of 3D triangular meshes with
 *   metric-dependent discrete Voronoi diagrams", IEEE TVCG 2008.
 *
 * Steps: weld the input and subdivide it until each cluster covers many
 * vertices, grow clusters from random area-weighted seeds, minimise the
 * discrete CVT energy by moving vertices across cluster borders, then contract
 * every cluster to one vertex. Contraction uses only edge collapses that pass
 * the link condition, so the output has the input's topology by construction.
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_acvd.h"
#include "geomlib/geomlib_montecarlo.h"
#include "geomlib/geomlib_random.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib_premesh.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define ACVD_NONE UINT32_MAX
/* Dense edges are at most this fraction of the site spacing. */
#define ACVD_DENSITY 4.0
/* Border sweeps per requested iteration. */
#define ACVD_SWEEPS 10
#define ACVD_MAX_TRIANGLES ((size_t)8000000)

geomlib_acvd_params geomlib_acvd_params_default(uint32_t target_vertices)
{
    geomlib_acvd_params p;
    p.target_vertices = target_vertices;
    p.lloyd_iterations = 5;
    p.seed = 0x12345678u;
    p.feature_angle = 0.0f;
    return p;
}

typedef struct acvd_key {
    float d;
    uint32_t v;
} acvd_key;

static int acvd_cmp_key(const void *pa, const void *pb)
{
    const acvd_key *x = (const acvd_key *)pa, *y = (const acvd_key *)pb;
    if (x->d != y->d) return x->d < y->d ? -1 : 1;
    return x->v < y->v ? -1 : x->v > y->v;
}

static int acvd_compact(geomlib_trimesh *m);

/* Make the winding consistent without reversing the mesh as a whole. */
static int acvd_orient(geomlib_trimesh *m)
{
    size_t T = m->triangle_count, i, changed = 0;
    uint32_t *old = (uint32_t *)malloc(3 * T * sizeof(uint32_t));
    if (!old) return GEOMLIB_MESH_ERROR_MEMORY;
    memcpy(old, m->indices, 3 * T * sizeof(uint32_t));
    geomlib_orient_consistently(m);
    for (i = 0; i < T; ++i) {
        const uint32_t *f = &old[3 * i], *g = &m->indices[3 * i];
        int k = g[0] == f[0] ? 0 : g[1] == f[0] ? 1 : 2;
        changed += g[(k + 1) % 3] != f[1];
    }
    free(old);
    if (2 * changed > T)
        for (i = 0; i < T; ++i) {
            uint32_t t = m->indices[3 * i];
            m->indices[3 * i] = m->indices[3 * i + 1];
            m->indices[3 * i + 1] = t;
        }
    return GEOMLIB_MESH_SUCCESS;
}

/* Copy the input with vertices closer than eps merged and collapsed faces
 * dropped. Candidates come from sorting along a direction
 * that no usual mesh is perpendicular to. */
static int acvd_weld(const geomlib_trimesh *in, float eps, geomlib_trimesh *out)
{
    size_t V = in->vertex_count, i, j, w = 0;
    acvd_key *key = (acvd_key *)malloc(V * sizeof(acvd_key));
    uint32_t *map = (uint32_t *)malloc(V * sizeof(uint32_t));
    out->vertices = (geomlib_vec3 *)malloc(V * sizeof(geomlib_vec3));
    out->indices = (uint32_t *)malloc(3 * in->triangle_count * sizeof(uint32_t));
    if (!key || !map || !out->vertices || !out->indices) {
        free(key);
        free(map);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    memcpy(out->vertices, in->vertices, V * sizeof(geomlib_vec3));
    out->vertex_count = out->vertex_capacity = V;
    for (i = 0; i < V; ++i) {
        geomlib_vec3 p = in->vertices[i];
        float d = 0.6137f * p.x + 0.5291f * p.y + 0.5861f * p.z;
        /* Unreferenced vertices may be anything; keep the order total. */
        key[i].d = isfinite(d) ? d : FLT_MAX;
        key[i].v = (uint32_t)i;
        map[i] = (uint32_t)i;
    }
    qsort(key, V, sizeof(acvd_key), acvd_cmp_key);
    for (i = 1; i < V; ++i)
        for (j = i; j-- > 0 && key[i].d - key[j].d <= 2.0f * eps;) {
            geomlib_vec3 d;
            if (map[key[j].v] != key[j].v) continue;
            d = geomlib_vec3_sub(in->vertices[key[i].v], in->vertices[key[j].v]);
            if (geomlib_vec3_length(d) <= eps) {
                map[key[i].v] = key[j].v;
                break;
            }
        }
    for (i = 0; i < in->triangle_count; ++i) {
        const uint32_t *f = &in->indices[3 * i];
        uint32_t a = map[f[0]], b = map[f[1]], c = map[f[2]];
        if (a == b || b == c || c == a) continue;
        out->indices[3 * w] = a;
        out->indices[3 * w + 1] = b;
        out->indices[3 * w + 2] = c;
        ++w;
    }
    out->triangle_count = w;
    out->triangle_capacity = in->triangle_count;
    free(key);
    free(map);
    if (w == 0) return GEOMLIB_MESH_ERROR_INVALID;
    geomlib_remove_duplicate_faces(out);
    if (acvd_orient(out) != GEOMLIB_MESH_SUCCESS) return GEOMLIB_MESH_ERROR_MEMORY;
    return acvd_compact(out);
}

/* Vertex graph of the dense mesh. Every undirected edge appears twice when it
 * is interior, which is harmless for growing and sweeping. */
typedef struct acvd_graph {
    uint32_t *off, *nbr;
} acvd_graph;

static int acvd_graph_build(acvd_graph *g, const geomlib_trimesh *m)
{
    size_t V = m->vertex_count, nc = 3 * m->triangle_count, i;
    g->off = (uint32_t *)calloc(V + 2, sizeof(uint32_t));
    g->nbr = (uint32_t *)malloc(2 * nc * sizeof(uint32_t));
    if (!g->off || !g->nbr) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < nc; ++i) g->off[m->indices[i] + 2] += 2;
    for (i = 2; i < V + 2; ++i) g->off[i] += g->off[i - 1];
    for (i = 0; i < nc; ++i) {
        const uint32_t *f = &m->indices[i / 3 * 3];
        uint32_t v = f[i % 3];
        g->nbr[g->off[v + 1]++] = f[(i + 1) % 3];
        g->nbr[g->off[v + 1]++] = f[(i + 2) % 3];
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Binary min-heap of (distance, vertex); ties break on the vertex index. */
typedef struct acvd_node {
    float d;
    uint32_t v, label;
} acvd_node;

typedef struct acvd_heap {
    acvd_node *a;
    size_t n;
} acvd_heap;

static int acvd_less(const acvd_node *x, const acvd_node *y)
{
    if (x->d != y->d) return x->d < y->d;
    if (x->v != y->v) return x->v < y->v;
    return x->label < y->label;
}

static void acvd_push(acvd_heap *h, float d, uint32_t v, uint32_t label)
{
    size_t i = h->n++;
    acvd_node x;
    x.d = d;
    x.v = v;
    x.label = label;
    while (i > 0 && acvd_less(&x, &h->a[(i - 1) / 2])) {
        h->a[i] = h->a[(i - 1) / 2];
        i = (i - 1) / 2;
    }
    h->a[i] = x;
}

static acvd_node acvd_pop(acvd_heap *h)
{
    acvd_node top = h->a[0], x = h->a[--h->n];
    size_t i = 0;
    for (;;) {
        size_t c = 2 * i + 1;
        if (c >= h->n) break;
        if (c + 1 < h->n && acvd_less(&h->a[c + 1], &h->a[c])) ++c;
        if (!acvd_less(&h->a[c], &x)) break;
        h->a[i] = h->a[c];
        i = c;
    }
    h->a[i] = x;
    return top;
}

/* Extend the labels to every reachable unlabelled vertex by shortest path.
 * The heap must have room for V + 2 * (graph entries). */
static void acvd_grow(const geomlib_trimesh *m, const acvd_graph *g,
                      uint32_t *label, acvd_heap *h)
{
    size_t v;
    uint32_t j;
    h->n = 0;
    for (v = 0; v < m->vertex_count; ++v) {
        if (label[v] == ACVD_NONE) continue;
        for (j = g->off[v]; j < g->off[v + 1]; ++j)
            if (label[g->nbr[j]] == ACVD_NONE)
                acvd_push(h, geomlib_vec3_length(geomlib_vec3_sub(
                                 m->vertices[v], m->vertices[g->nbr[j]])),
                          g->nbr[j], label[v]);
    }
    while (h->n) {
        acvd_node x = acvd_pop(h);
        if (label[x.v] != ACVD_NONE) continue;
        label[x.v] = x.label;
        for (j = g->off[x.v]; j < g->off[x.v + 1]; ++j)
            if (label[g->nbr[j]] == ACVD_NONE)
                acvd_push(h, x.d + geomlib_vec3_length(geomlib_vec3_sub(
                                 m->vertices[x.v], m->vertices[g->nbr[j]])),
                          g->nbr[j], x.label);
    }
}

typedef struct acvd_cluster {
    double x, y, z, w;
    uint32_t count;
} acvd_cluster;

/* Clusters on creases and corners, made before all others: cluster i has its
 * vertex at dense vertex site[i], and the pinned vertices never change cluster. */
typedef struct acvd_features {
    uint8_t *pinned;
    uint32_t *site;
    uint32_t count;
} acvd_features;

static void acvd_add(acvd_cluster *c, geomlib_vec3 p, double w, int sign)
{
    c->x += sign * w * p.x;
    c->y += sign * w * p.y;
    c->z += sign * w * p.z;
    c->w += sign * w;
    c->count += (uint32_t)sign;
}

/* CVT energy of a cluster without its constant part; lower is better. */
static double acvd_energy(const acvd_cluster *c)
{
    return c->w > 0.0 ? -(c->x * c->x + c->y * c->y + c->z * c->z) / c->w : 0.0;
}

/* The same measure for a cluster whose vertex is fixed at s. */
static double acvd_site_energy(const acvd_cluster *c, geomlib_vec3 s)
{
    double sx = s.x, sy = s.y, sz = s.z;
    return c->w * (sx * sx + sy * sy + sz * sz) -
           2.0 * (sx * c->x + sy * c->y + sz * c->z);
}

static double acvd_label_energy(const geomlib_trimesh *m, const acvd_features *ft,
                                uint32_t label, const acvd_cluster *c)
{
    return label < ft->count ? acvd_site_energy(c, m->vertices[ft->site[label]])
                             : acvd_energy(c);
}

/* Move border vertices to the neighbouring cluster while that lowers the
 * energy. Returns the number of moves. */
static size_t acvd_sweep(const geomlib_trimesh *m, const acvd_graph *g,
                         const double *weight, const acvd_features *ft,
                         uint32_t *label, acvd_cluster *cl)
{
    size_t v, moves = 0;
    for (v = 0; v < m->vertex_count; ++v) {
        uint32_t from = label[v], best = from, j, last = from;
        double base, best_gain = 0.0;
        acvd_cluster without = cl[from];
        if (cl[from].count <= 1 || (ft->pinned && ft->pinned[v])) continue;
        acvd_add(&without, m->vertices[v], weight[v], -1);
        base = acvd_label_energy(m, ft, from, &cl[from]) -
               acvd_label_energy(m, ft, from, &without);
        for (j = g->off[v]; j < g->off[v + 1]; ++j) {
            uint32_t to = label[g->nbr[j]];
            acvd_cluster with;
            double gain;
            if (to == from || to == last) continue;
            last = to;
            with = cl[to];
            acvd_add(&with, m->vertices[v], weight[v], 1);
            gain = base + acvd_label_energy(m, ft, to, &cl[to]) -
                   acvd_label_energy(m, ft, to, &with);
            if (gain > best_gain + 1e-12 * fabs(base)) {
                best_gain = gain;
                best = to;
            }
        }
        if (best != from) {
            cl[from] = without;
            acvd_add(&cl[best], m->vertices[v], weight[v], 1);
            label[v] = best;
            ++moves;
        }
    }
    return moves;
}

/* Keep only the heaviest connected piece of every cluster, or the one with its
 * pinned vertices, and hand the rest to its neighbours. queue and comp hold V entries each. */
static void acvd_reconnect(const geomlib_trimesh *m, const acvd_graph *g,
                           const double *weight, const acvd_features *ft,
                           uint32_t *label, uint32_t nlabels,
                           double *best_w, uint32_t *best_comp, uint32_t *comp,
                           uint32_t *queue, acvd_heap *h)
{
    size_t V = m->vertex_count, v;
    uint32_t i;
    for (i = 0; i < nlabels; ++i) {
        best_w[i] = -1.0;
        best_comp[i] = ACVD_NONE;
    }
    for (v = 0; v < V; ++v) comp[v] = ACVD_NONE;
    for (v = 0; v < V; ++v) {
        size_t head = 0, tail = 0;
        double w = 0.0;
        if (comp[v] != ACVD_NONE) continue;
        comp[v] = (uint32_t)v;
        queue[tail++] = (uint32_t)v;
        while (head < tail) {
            uint32_t x = queue[head++], j;
            w += ft->pinned && ft->pinned[x] ? 1e30 : weight[x];
            for (j = g->off[x]; j < g->off[x + 1]; ++j) {
                uint32_t y = g->nbr[j];
                if (comp[y] != ACVD_NONE || label[y] != label[v]) continue;
                comp[y] = (uint32_t)v;
                queue[tail++] = y;
            }
        }
        if (w > best_w[label[v]]) {
            best_w[label[v]] = w;
            best_comp[label[v]] = (uint32_t)v;
        }
    }
    for (v = 0; v < V; ++v)
        if (comp[v] != best_comp[label[v]]) label[v] = ACVD_NONE;
    acvd_grow(m, g, label, h);
}

/* Place each surviving vertex at its cluster centroid, projected onto the part
 * of the dense surface the cluster covers. Clusters with vertices on a line (a
 * boundary or a crease) use only those, so open edges and creases do not
 * shrink. Feature clusters end up at their site. */
static int acvd_place(const geomlib_trimesh *dense, const double *weight,
                      const uint8_t *line, const acvd_features *ft,
                      const uint32_t *root,
                      geomlib_vec3 *out)
{
    size_t V = dense->vertex_count, i;
    acvd_cluster *c = (acvd_cluster *)calloc(V, sizeof(acvd_cluster));
    float *best = (float *)malloc(V * sizeof(float));
    uint8_t *on_line = (uint8_t *)calloc(V, 1);
    int k;
    if (!c || !best || !on_line) {
        free(c);
        free(best);
        free(on_line);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < V; ++i) on_line[root[i]] |= line[i];
    for (i = 0; i < V; ++i) {
        uint32_t r = root[i];
        out[i] = dense->vertices[i];
        best[i] = FLT_MAX;
        if (on_line[r] && !line[i]) continue;
        acvd_add(&c[r], dense->vertices[i], on_line[r] ? 1.0 : weight[i] + 1e-30, 1);
    }
    for (i = 0; i < V; ++i) {
        uint32_t r = root[i];
        geomlib_vec3 p;
        float d;
        if (!on_line[r] || !line[i]) continue;
        p = geomlib_vec3_create((float)(c[r].x / c[r].w), (float)(c[r].y / c[r].w),
                                (float)(c[r].z / c[r].w));
        d = geomlib_vec3_length(geomlib_vec3_sub(p, dense->vertices[i]));
        if (d < best[r]) {
            best[r] = d;
            out[r] = dense->vertices[i];
        }
    }
    for (i = 0; i < dense->triangle_count; ++i) {
        const uint32_t *f = &dense->indices[3 * i];
        for (k = 0; k < 3; ++k) {
            uint32_t r = root[f[k]];
            geomlib_vec3 p, q;
            float d;
            if (on_line[r] || (k > 0 && r == root[f[0]]) || (k > 1 && r == root[f[1]]))
                continue;
            p = geomlib_vec3_create((float)(c[r].x / c[r].w), (float)(c[r].y / c[r].w),
                                    (float)(c[r].z / c[r].w));
            q = geomlib_closest_point_triangle(p, dense->vertices[f[0]],
                                               dense->vertices[f[1]],
                                               dense->vertices[f[2]]);
            d = geomlib_vec3_length(geomlib_vec3_sub(p, q));
            if (d < best[r]) {
                best[r] = d;
                out[r] = q;
            }
        }
    }
    for (i = 0; i < ft->count; ++i) out[root[ft->site[i]]] = dense->vertices[ft->site[i]];
    free(c);
    free(best);
    free(on_line);
    return GEOMLIB_MESH_SUCCESS;
}

typedef struct acvd_edge {
    uint32_t a, b, t;
} acvd_edge;

static int acvd_cmp_edge(const void *pa, const void *pb)
{
    const acvd_edge *x = (const acvd_edge *)pa, *y = (const acvd_edge *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return (x->t > y->t) - (x->t < y->t);
}

/* Whether the dihedral or turning angle between two directions is sharp. */
static int acvd_sharp(geomlib_vec3 u, geomlib_vec3 v, double cosine)
{
    double l = (double)geomlib_vec3_length(u) * geomlib_vec3_length(v);
    return l > 0.0 && geomlib_vec3_dot(u, v) < cosine * l;
}

static geomlib_vec3 acvd_normal(const geomlib_trimesh *m, uint32_t t)
{
    const uint32_t *f = &m->indices[3 * (size_t)t];
    return geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[f[1]], m->vertices[f[0]]),
                              geomlib_vec3_sub(m->vertices[f[2]], m->vertices[f[0]]));
}

/* Cut one crease line, a path of n + 1 vertices, into pieces of about `spacing`
 * with a cluster around each cut. The ends have their clusters already. */
static void acvd_cut_line(const geomlib_trimesh *m, const uint32_t *path, size_t n,
                          double spacing, acvd_features *ft, uint32_t *label)
{
    double length = 0.0, at = 0.0, pieces;
    uint32_t first = ft->count, last = label[path[n]], current = label[path[0]];
    size_t i;
    for (i = 0; i < n; ++i)
        length += geomlib_vec3_length(geomlib_vec3_sub(m->vertices[path[i + 1]],
                                                       m->vertices[path[i]]));
    pieces = floor(length / spacing + 0.5);
    /* A closed line needs three vertices to stay one. */
    if (path[0] == path[n] && pieces < 3.0) pieces = 3.0;
    if (pieces < 1.0) pieces = 1.0;
    /* `at` runs in units of a piece; the cell around k spans k - 1/2 to k + 1/2. */
    for (i = 1; i < n; ++i) {
        double before = at, k;
        at += geomlib_vec3_length(geomlib_vec3_sub(m->vertices[path[i]],
                                                   m->vertices[path[i - 1]])) *
              pieces / length;
        k = floor(at + 0.5);
        if (k >= pieces) {
            current = last;
        } else if (k > floor(before + 0.5)) {
            current = ft->count++;
            ft->site[current] = path[i];
        }
        label[path[i]] = current;
        /* The site is the vertex closest to the cut. */
        if (current >= first && current != last &&
            fabs(at - k) < fabs(before - k) && floor(before + 0.5) == k)
            ft->site[current] = path[i];
    }
}

/* Find creases and boundaries, and give their vertices fixed clusters: one per
 * corner and evenly spaced ones along the lines between corners. */
static int acvd_find_features(const geomlib_trimesh *m, float angle, double spacing,
                              acvd_features *ft, uint32_t *label)
{
    size_t V = m->vertex_count, nc = 3 * m->triangle_count, i, j, n = 0;
    double cosine = cos((double)angle * (M_PI / 180.0));
    acvd_edge *edge = (acvd_edge *)malloc(nc * sizeof(acvd_edge));
    uint32_t *degree = (uint32_t *)calloc(V, sizeof(uint32_t));
    uint32_t *next = NULL, *path = NULL; /* next: two line edges per vertex */
    uint8_t *used = NULL;
    int rc = GEOMLIB_MESH_ERROR_MEMORY, pass;
    ft->pinned = (uint8_t *)calloc(V, 1);
    ft->site = (uint32_t *)malloc(V * sizeof(uint32_t));
    if (!edge || !degree || !ft->pinned || !ft->site) goto done;
    for (i = 0; i < nc; ++i) {
        uint32_t a = m->indices[i], b = m->indices[i / 3 * 3 + (i + 1) % 3];
        edge[i].a = a < b ? a : b;
        edge[i].b = a < b ? b : a;
        edge[i].t = (uint32_t)(i / 3);
    }
    qsort(edge, nc, sizeof(acvd_edge), acvd_cmp_edge);
    for (i = 0; i < nc; i = j) {
        for (j = i + 1; j < nc && edge[j].a == edge[i].a && edge[j].b == edge[i].b; ++j) {}
        if (j - i == 2 && !acvd_sharp(acvd_normal(m, edge[i].t), acvd_normal(m, edge[i + 1].t),
                                      cosine)) continue;
        edge[n] = edge[i];
        ++degree[edge[n].a];
        ++degree[edge[n++].b];
    }
    next = (uint32_t *)malloc(2 * V * sizeof(uint32_t));
    path = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    used = (uint8_t *)calloc(n ? n : 1, 1);
    if (!next || !path || !used) goto done;
    memset(next, 0xff, 2 * V * sizeof(uint32_t));
    /* next holds the line edges of ordinary line vertices. */
    for (i = 0; i < n; ++i) {
        uint32_t end[2];
        int k;
        end[0] = edge[i].a;
        end[1] = edge[i].b;
        for (k = 0; k < 2; ++k)
            if (degree[end[k]] == 2)
                next[2 * (size_t)end[k] + (next[2 * (size_t)end[k]] != ACVD_NONE)] = (uint32_t)i;
    }
    for (i = 0; i < V; ++i) {
        int corner = degree[i] != 2;
        if (!degree[i]) continue;
        ft->pinned[i] = 1;
        if (!corner) {
            const acvd_edge *e = &edge[next[2 * i]], *f = &edge[next[2 * i + 1]];
            geomlib_vec3 in = geomlib_vec3_sub(m->vertices[i],
                                               m->vertices[e->a == i ? e->b : e->a]);
            geomlib_vec3 out = geomlib_vec3_sub(m->vertices[f->a == i ? f->b : f->a],
                                                m->vertices[i]);
            corner = acvd_sharp(in, out, cosine);
        }
        if (corner) {
            next[2 * i] = ACVD_NONE;
            ft->site[ft->count] = (uint32_t)i;
            label[i] = ft->count++;
        }
    }
    /* Lines between corners first, then closed lines from any vertex. */
    for (pass = 0; pass < 2; ++pass)
        for (i = 0; i < n; ++i) {
            int side;
            for (side = 0; side < 2 && !used[i]; ++side) {
                uint32_t v = side ? edge[i].b : edge[i].a, e = (uint32_t)i;
                size_t length = 0;
                if (pass == 0 && label[v] == ACVD_NONE) continue;
                if (label[v] == ACVD_NONE) {
                    next[2 * (size_t)v] = ACVD_NONE;
                    ft->site[ft->count] = v;
                    label[v] = ft->count++;
                }
                path[length++] = v;
                for (;;) {
                    used[e] = 1;
                    v = edge[e].a == v ? edge[e].b : edge[e].a;
                    path[length++] = v;
                    if (label[v] != ACVD_NONE) break;
                    e = next[2 * (size_t)v] == e ? next[2 * (size_t)v + 1]
                                                 : next[2 * (size_t)v];
                }
                acvd_cut_line(m, path, length - 1, spacing, ft, label);
            }
        }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(edge);
    free(degree);
    free(next);
    free(path);
    free(used);
    return rc;
}

/* Stratified seeds for the clusters left over by the features. */
static void acvd_seed_smooth(const geomlib_trimesh *m, const double *weight,
                             const acvd_features *ft, uint32_t nsites, geomlib_pcg32 *rng,
                             uint32_t *label, uint32_t *nlabels)
{
    double total = 0.0, acc = 0.0, step, next;
    uint32_t wanted = nsites > ft->count ? nsites - ft->count : 0, made = 0;
    size_t v;
    for (v = 0; v < m->vertex_count; ++v) if (label[v] == ACVD_NONE) total += weight[v];
    if (!wanted || !(total > 0.0)) return;
    step = total / wanted;
    next = geomlib_pcg32_nextd(rng) * step;
    for (v = 0; v < m->vertex_count && made < wanted; ++v) {
        if (label[v] != ACVD_NONE) continue;
        acc += weight[v];
        if (acc <= next) continue;
        label[v] = (*nlabels)++;
        next = (++made + geomlib_pcg32_nextd(rng)) * step;
    }
}

/* Drop unreferenced vertices. */
static int acvd_compact(geomlib_trimesh *m)
{
    uint32_t *map = (uint32_t *)malloc(m->vertex_count * sizeof(uint32_t));
    size_t i, n = 0;
    if (!map) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < m->vertex_count; ++i) map[i] = ACVD_NONE;
    for (i = 0; i < 3 * m->triangle_count; ++i) map[m->indices[i]] = 0;
    for (i = 0; i < m->vertex_count; ++i)
        if (map[i] != ACVD_NONE) {
            map[i] = (uint32_t)n;
            m->vertices[n++] = m->vertices[i];
        }
    for (i = 0; i < 3 * m->triangle_count; ++i) m->indices[i] = map[m->indices[i]];
    m->vertex_count = n;
    free(map);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_remesh_acvd(const geomlib_trimesh *input,
                        const geomlib_acvd_params *params,
                        geomlib_trimesh *output)
{
    geomlib_trimesh dense, coarse;
    geomlib_vec3 lo, hi, *placed = NULL;
    geomlib_pcg32 rng;
    acvd_graph g;
    acvd_heap heap;
    acvd_features ft;
    acvd_cluster *cl = NULL;
    double *weight = NULL, *best_w = NULL, area = 0.0, diag, spacing;
    uint32_t *label = NULL, *root = NULL, *scratch = NULL, *best_comp = NULL;
    uint8_t *boundary = NULL;
    float angle;
    uint32_t nsites, nlabels = 0, i;
    size_t V, T, t, v;
    int rc, iters, sweep;

    if (!input || !output || !input->vertices || !input->indices ||
        input->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    nsites = params ? params->target_vertices : 0;
    if (nsites < 10) nsites = 10;
    if (nsites > 4000) nsites = 4000;
    iters = params ? params->lloyd_iterations : 5;
    if (iters < 0) iters = 0;
    if (iters > 20) iters = 20;

    memset(&dense, 0, sizeof(dense));
    memset(&coarse, 0, sizeof(coarse));
    memset(&g, 0, sizeof(g));
    memset(&heap, 0, sizeof(heap));
    memset(&ft, 0, sizeof(ft));
    angle = params ? params->feature_angle : 0.0f;
    if (!(angle > 0.0f && angle < 180.0f)) angle = 0.0f;

    /* Weld first: split seams would otherwise become open boundaries. */
    lo = geomlib_vec3_create(FLT_MAX, FLT_MAX, FLT_MAX);
    hi = geomlib_vec3_create(-FLT_MAX, -FLT_MAX, -FLT_MAX);
    for (t = 0; t < 3 * input->triangle_count; ++t) {
        geomlib_vec3 p;
        if (input->indices[t] >= input->vertex_count) return GEOMLIB_MESH_ERROR_INVALID;
        p = input->vertices[input->indices[t]];
        if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z))
            return GEOMLIB_MESH_ERROR_INVALID;
        lo = geomlib_vec3_create(fminf(lo.x, p.x), fminf(lo.y, p.y), fminf(lo.z, p.z));
        hi = geomlib_vec3_create(fmaxf(hi.x, p.x), fmaxf(hi.y, p.y), fmaxf(hi.z, p.z));
    }
    diag = geomlib_vec3_length(geomlib_vec3_sub(hi, lo));
    if (!(diag > 0.0) || !isfinite(diag)) return GEOMLIB_MESH_ERROR_INVALID;
    rc = acvd_weld(input, (float)(1e-6 * diag), &dense);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    for (t = 0; t < dense.triangle_count; ++t) {
        const uint32_t *f = &dense.indices[3 * t];
        area += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(
                          geomlib_vec3_sub(dense.vertices[f[1]], dense.vertices[f[0]]),
                          geomlib_vec3_sub(dense.vertices[f[2]], dense.vertices[f[0]])));
    }
    if (!(area > 0.0)) {
        rc = GEOMLIB_MESH_ERROR_INVALID;
        goto cleanup;
    }

    /* Hexagonal cells of area A/N have centres sqrt(2A / (sqrt(3) N)) apart. */
    spacing = sqrt(2.0 * area / (sqrt(3.0) * nsites));
    rc = geomlib_premesh_split(&dense, (float)(spacing / ACVD_DENSITY), ACVD_MAX_TRIANGLES);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    V = dense.vertex_count;
    T = dense.triangle_count;

    rc = acvd_graph_build(&g, &dense);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    weight = (double *)calloc(V, sizeof(double));
    label = (uint32_t *)malloc(V * sizeof(uint32_t));
    root = (uint32_t *)malloc(V * sizeof(uint32_t));
    scratch = (uint32_t *)malloc(2 * V * sizeof(uint32_t));
    boundary = (uint8_t *)calloc(V, 1);
    placed = (geomlib_vec3 *)malloc(V * sizeof(geomlib_vec3));
    heap.a = (acvd_node *)malloc((6 * T + 1) * 2 * sizeof(acvd_node));
    if (!weight || !label || !root || !scratch || !boundary || !placed || !heap.a)
        goto cleanup;
    for (t = 0; t < T; ++t) {
        const uint32_t *f = &dense.indices[3 * t];
        double a = geomlib_vec3_length(geomlib_vec3_cross(
                       geomlib_vec3_sub(dense.vertices[f[1]], dense.vertices[f[0]]),
                       geomlib_vec3_sub(dense.vertices[f[2]], dense.vertices[f[0]]))) / 6.0;
        weight[f[0]] += a;
        weight[f[1]] += a;
        weight[f[2]] += a;
    }
    /* A neighbour seen once around a vertex lies across a boundary edge. */
    for (v = 0; v < V; ++v) {
        uint32_t j, k;
        for (j = g.off[v]; j < g.off[v + 1] && !boundary[v]; ++j) {
            uint32_t seen = 0;
            for (k = g.off[v]; k < g.off[v + 1]; ++k) seen += g.nbr[k] == g.nbr[j];
            boundary[v] = seen == 1;
        }
    }

    /* Stratified area-weighted seeds, then shortest-path growth. A component
     * that got no seed becomes one extra cluster. */
    geomlib_pcg32_init(&rng, params ? params->seed : 0x12345678u, 0x9e3779b9u);
    for (v = 0; v < V; ++v) label[v] = ACVD_NONE;
    if (angle > 0.0f) {
        rc = acvd_find_features(&dense, angle, spacing, &ft, label);
        if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        nlabels = ft.count;
        acvd_seed_smooth(&dense, weight, &ft, nsites, &rng, label, &nlabels);
    } else {
        double acc = 0.0, step = area / nsites, next = geomlib_pcg32_nextd(&rng) * step;
        for (v = 0; v < V && nlabels < nsites; ++v) {
            acc += weight[v];
            if (acc <= next) continue;
            label[v] = nlabels++;
            next = (nlabels + geomlib_pcg32_nextd(&rng)) * step;
        }
    }
    acvd_grow(&dense, &g, label, &heap);
    for (v = 0; v < V; ++v)
        if (label[v] == ACVD_NONE && g.off[v + 1] > g.off[v]) {
            label[v] = nlabels++;
            acvd_grow(&dense, &g, label, &heap);
        }
    /* Vertices without faces keep a cluster of their own and are dropped. */
    for (v = 0; v < V; ++v)
        if (label[v] == ACVD_NONE) label[v] = nlabels++;

    cl = (acvd_cluster *)calloc(nlabels, sizeof(acvd_cluster));
    best_w = (double *)malloc(nlabels * sizeof(double));
    best_comp = (uint32_t *)malloc(nlabels * sizeof(uint32_t));
    if (!cl || !best_w || !best_comp) goto cleanup;
    for (i = 0; i <= (uint32_t)iters; ++i) {
        if (i > 0) {
            memset(cl, 0, nlabels * sizeof(acvd_cluster));
            for (v = 0; v < V; ++v)
                acvd_add(&cl[label[v]], dense.vertices[v], weight[v], 1);
            for (sweep = 0; sweep < ACVD_SWEEPS; ++sweep)
                if (!acvd_sweep(&dense, &g, weight, &ft, label, cl)) break;
        }
        acvd_reconnect(&dense, &g, weight, &ft, label, nlabels, best_w, best_comp,
                       scratch, scratch + V, &heap);
    }

    /* Contract a copy, keeping the dense surface for the projection. */
    coarse.vertices = (geomlib_vec3 *)malloc(V * sizeof(geomlib_vec3));
    coarse.indices = (uint32_t *)malloc(3 * T * sizeof(uint32_t));
    if (!coarse.vertices || !coarse.indices) goto cleanup;
    memcpy(coarse.vertices, dense.vertices, V * sizeof(geomlib_vec3));
    memcpy(coarse.indices, dense.indices, 3 * T * sizeof(uint32_t));
    coarse.vertex_count = coarse.vertex_capacity = V;
    coarse.triangle_count = coarse.triangle_capacity = T;
    rc = geomlib_premesh_contract(&coarse, label, root);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    /* Every boundary vertex is pinned too when features are on. */
    rc = acvd_place(&dense, weight, ft.pinned ? ft.pinned : boundary, &ft, root, placed);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    memcpy(coarse.vertices, placed, V * sizeof(geomlib_vec3));
    rc = acvd_compact(&coarse);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_premesh_flip(&coarse, angle);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    geomlib_trimesh_compute_normals(&coarse);
    *output = coarse;
    memset(&coarse, 0, sizeof(coarse));

cleanup:
    free(weight);
    free(label);
    free(root);
    free(scratch);
    free(boundary);
    free(ft.pinned);
    free(ft.site);
    free(placed);
    free(heap.a);
    free(cl);
    free(best_w);
    free(best_comp);
    free(g.off);
    free(g.nbr);
    geomlib_trimesh_free(&dense);
    geomlib_trimesh_free(&coarse);
    return rc;
}
