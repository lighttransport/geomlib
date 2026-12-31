/*
 * geomlib - Repair of meshes that are mostly good (see geomlib_surface_repair.h and
 * docs/contracts/surface_repair.md)
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_surface_repair.h"
#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_healing.h"
#include "geomlib/geomlib_kdtree.h"
#include "geomlib/geomlib_montecarlo.h"
#include "geomlib/geomlib_repair.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib_premesh.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NONE UINT32_MAX
#define NEAREST 16   /* border vertices looked at around each one */

/* A corner stands for the edge from its vertex to the next one of its face. */
typedef struct { uint32_t a, b, corner; } side;   /* a < b */

static uint32_t next_corner(uint32_t c) { return c % 3 == 2 ? c - 2 : c + 1; }

static int cmp_side(const void *pa, const void *pb)
{
    const side *x = (const side *)pa, *y = (const side *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return x->corner < y->corner ? -1 : x->corner > y->corner;
}

/* The sides of all faces, equal edges next to each other. */
static side *sorted_sides(const geomlib_trimesh *m)
{
    size_t n = 3 * m->triangle_count;
    side *s = (side *)malloc((n ? n : 1) * sizeof(side));
    if (!s) return NULL;
    for (size_t c = 0; c < n; ++c) {
        uint32_t a = m->indices[c], b = m->indices[next_corner((uint32_t)c)];
        s[c].a = a < b ? a : b;
        s[c].b = a < b ? b : a;
        s[c].corner = (uint32_t)c;
    }
    qsort(s, n, sizeof(side), cmp_side);
    return s;
}

static size_t run_length(const side *s, size_t i, size_t n)
{
    size_t j = i + 1;
    while (j < n && s[j].a == s[i].a && s[j].b == s[i].b) ++j;
    return j - i;
}

static uint32_t find_root(uint32_t *up, uint32_t i)
{
    while (up[i] != i) i = up[i] = up[up[i]];
    return i;
}

static bool usable(const geomlib_trimesh *m)
{
    if (!m || !m->vertices || !m->indices || !m->triangle_count ||
        m->triangle_count > INT32_MAX / 3 || m->vertex_count > INT32_MAX) return false;
    for (size_t c = 0; c < 3 * m->triangle_count; ++c) {
        geomlib_vec3 p;
        if (m->indices[c] >= m->vertex_count) return false;
        p = m->vertices[m->indices[c]];
        if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z)) return false;
    }
    return true;
}

int geomlib_report_surface(const geomlib_trimesh *m, bool crossing, geomlib_surface_report *r)
{
    size_t n, v;
    side *s;
    uint32_t *up, *fan, *first;
    if (!r) return GEOMLIB_MESH_ERROR_INVALID;
    memset(r, 0, sizeof(*r));
    if (!usable(m)) return GEOMLIB_MESH_ERROR_INVALID;
    n = 3 * m->triangle_count;
    v = m->vertex_count;
    s = sorted_sides(m);
    up = (uint32_t *)malloc(v * sizeof(uint32_t));
    first = (uint32_t *)malloc(v * sizeof(uint32_t));
    fan = (uint32_t *)malloc(n * sizeof(uint32_t));
    if (!s || !up || !first || !fan) {
        free(s); free(up); free(first); free(fan);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t i = 0; i < v; ++i) { up[i] = (uint32_t)i; first[i] = NONE; }
    for (size_t i = 0; i < n; ++i) fan[i] = (uint32_t)i;
    for (size_t i = 0, k; i < n; i += k) {
        size_t forward = 0;
        k = run_length(s, i, n);
        for (size_t j = i; j < i + k; ++j) {
            uint32_t c = s[j].corner, o = s[i].corner;
            uint32_t ca = m->indices[c] == s[i].a ? c : next_corner(c);
            uint32_t cb = m->indices[c] == s[i].a ? next_corner(c) : c;
            uint32_t oa = m->indices[o] == s[i].a ? o : next_corner(o);
            uint32_t ob = m->indices[o] == s[i].a ? next_corner(o) : o;
            fan[find_root(fan, ca)] = find_root(fan, oa);
            fan[find_root(fan, cb)] = find_root(fan, ob);
            forward += m->indices[c] == s[i].a;
        }
        up[find_root(up, s[i].a)] = find_root(up, s[i].b);
        r->open_edges += k == 1;
        r->crowded_edges += k > 2;
        r->turned_edges += k == 2 && forward != 1;
    }
    for (size_t c = 0; c < n; ++c) {
        uint32_t i = m->indices[c];
        if (find_root(fan, (uint32_t)c) != c) continue;
        if (first[i] == NONE) first[i] = 0;
        else if (first[i] == 0) { first[i] = 1; r->pinched_vertices++; }
    }
    for (size_t i = 0; i < v; ++i) r->parts += first[i] != NONE && find_root(up, (uint32_t)i) == i;
    if (!r->open_edges) {
        geomlib_vec3 o = m->vertices[m->indices[0]];
        for (size_t t = 0; t < m->triangle_count; ++t) {
            geomlib_vec3 a = geomlib_vec3_sub(m->vertices[m->indices[3 * t]], o);
            geomlib_vec3 b = geomlib_vec3_sub(m->vertices[m->indices[3 * t + 1]], o);
            geomlib_vec3 c = geomlib_vec3_sub(m->vertices[m->indices[3 * t + 2]], o);
            r->volume += (double)geomlib_vec3_dot(a, geomlib_vec3_cross(b, c)) / 6.0;
        }
    }
    free(s); free(up); free(first); free(fan);
    if (crossing) {
        geomlib_self_intersection x = geomlib_detect_self_intersections(m);
        r->crossing_pairs = x.pair_count;
        geomlib_self_intersection_free(&x);
    }
    return GEOMLIB_MESH_SUCCESS;
}

bool geomlib_surface_is_clean(const geomlib_surface_report *r)
{
    return r && r->parts && !r->open_edges && !r->crowded_edges && !r->turned_edges &&
           !r->pinched_vertices && !r->crossing_pairs && r->volume > 0.0;
}

geomlib_surface_repair_params geomlib_surface_repair_params_default(void)
{
    geomlib_surface_repair_params p;
    p.weld = 1e-6f;
    p.gap = 0.002f;
    p.min_part = 0.03f;
    p.remove_hidden = true;
    p.sliver = 1e-3f;
    p.max_hole_edges = 100;
    return p;
}

/* ------------------------------------------------------------------ gaps */

typedef struct {
    side *open;        /* sides of one face */
    size_t count;
    uint32_t *vertex;  /* border vertices */
    size_t vertices;
    uint32_t *link;    /* per mesh vertex: two neighbors along the border, or NONE */
} border;

static void border_free(border *b)
{
    free(b->open); free(b->vertex); free(b->link);
    memset(b, 0, sizeof(*b));
}

static int border_build(const geomlib_trimesh *m, border *b)
{
    size_t n = 3 * m->triangle_count, w = 0;
    memset(b, 0, sizeof(*b));
    b->open = sorted_sides(m);
    b->link = (uint32_t *)malloc(2 * m->vertex_count * sizeof(uint32_t));
    if (!b->open || !b->link) { border_free(b); return GEOMLIB_MESH_ERROR_MEMORY; }
    memset(b->link, 0xff, 2 * m->vertex_count * sizeof(uint32_t));
    for (size_t i = 0, k; i < n; i += k) {
        k = run_length(b->open, i, n);
        if (k == 1) b->open[w++] = b->open[i];
    }
    b->count = w;
    b->vertex = (uint32_t *)malloc((w ? 2 * w : 1) * sizeof(uint32_t));
    if (!b->vertex) { border_free(b); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (size_t i = 0; i < w; ++i)
        for (int k = 0; k < 2; ++k) {
            uint32_t v = k ? b->open[i].b : b->open[i].a, o = k ? b->open[i].a : b->open[i].b;
            if (b->link[2 * (size_t)v] == NONE) {
                b->vertex[b->vertices++] = v;
                b->link[2 * (size_t)v] = o;
            } else if (b->link[2 * (size_t)v + 1] == NONE) {
                b->link[2 * (size_t)v + 1] = o;
            }
        }
    return GEOMLIB_MESH_SUCCESS;
}

/* Less than three border edges apart? */
static bool close_on_border(const border *b, uint32_t v, uint32_t w)
{
    for (int i = 0; i < 2; ++i) {
        uint32_t u = b->link[2 * (size_t)v + i];
        if (u == NONE) continue;
        if (u == w || b->link[2 * (size_t)u] == w || b->link[2 * (size_t)u + 1] == w) return true;
    }
    return false;
}

/* Apply a vertex map and drop faces that lose a corner. */
static void remap_faces(geomlib_trimesh *m, uint32_t *up)
{
    size_t w = 0;
    for (size_t t = 0; t < m->triangle_count; ++t) {
        uint32_t f[3];
        for (int k = 0; k < 3; ++k) f[k] = find_root(up, m->indices[3 * t + k]);
        if (f[0] == f[1] || f[1] == f[2] || f[2] == f[0]) continue;
        memcpy(&m->indices[3 * w++], f, sizeof(f));
    }
    m->triangle_count = w;
}

static int merge_border(geomlib_trimesh *m, float gap, size_t *merged)
{
    border b;
    geomlib_vec3 *points = NULL;
    uint32_t *best = NULL, *up = NULL;
    geomlib_kdtree *tree = NULL;
    int rc = border_build(m, &b);
    *merged = 0;
    if (rc != GEOMLIB_MESH_SUCCESS || !b.vertices) { border_free(&b); return rc; }
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    points = (geomlib_vec3 *)malloc(b.vertices * sizeof(*points));
    best = (uint32_t *)malloc(b.vertices * sizeof(uint32_t));
    up = (uint32_t *)malloc(m->vertex_count * sizeof(uint32_t));
    if (!points || !best || !up) goto done;
    for (size_t i = 0; i < b.vertices; ++i) points[i] = m->vertices[b.vertex[i]];
    tree = geomlib_kdtree_build(points, b.vertices);
    if (!tree) goto done;
    for (size_t i = 0; i < b.vertices; ++i) {
        uint32_t near[NEAREST];
        float d[NEAREST], least = INFINITY;
        size_t n = geomlib_kdtree_knn(tree, points[i], NEAREST, near, d);
        best[i] = NONE;
        for (size_t k = 0; k < n; ++k) {
            float l;
            if (near[k] == i) continue;
            l = geomlib_vec3_length(geomlib_vec3_sub(points[i], points[near[k]]));
            /* Equal distances: the smaller index, so that both sides agree. */
            if (l > gap || l > least || (l == least && near[k] > best[i])) continue;
            if (close_on_border(&b, b.vertex[i], b.vertex[near[k]])) continue;
            least = l;
            best[i] = near[k];
        }
    }
    for (size_t i = 0; i < m->vertex_count; ++i) up[i] = (uint32_t)i;
    for (size_t i = 0; i < b.vertices; ++i) {
        uint32_t j = best[i], v, w;
        if (j == NONE || j <= i || best[j] != i) continue;
        v = b.vertex[i]; w = b.vertex[j];
        m->vertices[v] = geomlib_vec3_mul(geomlib_vec3_add(points[i], points[j]), 0.5f);
        up[w] = v;
        ++*merged;
    }
    if (*merged) remap_faces(m, up);
    rc = GEOMLIB_MESH_SUCCESS;
done:
    geomlib_kdtree_free(tree);
    free(points); free(best); free(up);
    border_free(&b);
    return rc;
}

typedef struct { uint32_t open, vertex; float s; } cut;   /* vertex goes into edge at s */

static int cmp_cut(const void *pa, const void *pb)
{
    const cut *x = (const cut *)pa, *y = (const cut *)pb;
    if (x->open != y->open) return x->open < y->open ? -1 : 1;
    if (x->s != y->s) return x->s < y->s ? -1 : 1;
    return x->vertex < y->vertex ? -1 : x->vertex > y->vertex;
}

static uint32_t cell_hash(double x, double y, double z, uint32_t mask)
{
    uint64_t h = 1469598103934665603u;
    double c[3];
    c[0] = x; c[1] = y; c[2] = z;
    for (int k = 0; k < 3; ++k) {
        h = (h ^ (uint64_t)(int64_t)c[k]) * 0xff51afd7ed558ccdu;
        h ^= h >> 32;
    }
    return (uint32_t)h & mask;
}

/* Put border vertices into the border edges they lie next to. */
static int split_border(geomlib_trimesh *m, float gap, size_t *split)
{
    border b;
    struct { uint32_t open, next; } *entry = NULL;
    uint32_t *head = NULL, mask = 1023;
    uint8_t *busy = NULL;
    cut *cuts = NULL;
    size_t entries = 0, capacity = 0, n = 0;
    double total = 0.0, cell;
    int rc = border_build(m, &b);
    *split = 0;
    if (rc != GEOMLIB_MESH_SUCCESS || !b.count) { border_free(&b); return rc; }
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t i = 0; i < b.count; ++i)
        total += geomlib_vec3_length(geomlib_vec3_sub(m->vertices[b.open[i].a], m->vertices[b.open[i].b]));
    /* Edges are entered at points half a cell apart, so 27 cells around a vertex find all
     * edges within the gap. */
    cell = fmax(1.5 * gap, total / (double)b.count);
    capacity = (size_t)(2.0 * total / cell) + 3 * b.count + 16;
    while (mask < b.count && mask < 0x7fffffffu) mask = 2 * mask + 1;
    entry = malloc(capacity * sizeof(*entry));
    head = (uint32_t *)malloc(((size_t)mask + 1) * sizeof(uint32_t));
    cuts = (cut *)malloc(b.vertices * sizeof(cut));
    busy = (uint8_t *)calloc(m->triangle_count, 1);
    if (!entry || !head || !cuts || !busy) goto done;
    memset(head, 0xff, ((size_t)mask + 1) * sizeof(uint32_t));
    for (size_t i = 0; i < b.count; ++i) {
        geomlib_vec3 p = m->vertices[b.open[i].a], e = geomlib_vec3_sub(m->vertices[b.open[i].b], p);
        size_t steps = (size_t)(2.0 * geomlib_vec3_length(e) / cell) + 1;
        for (size_t k = 0; k <= steps && entries < capacity; ++k) {
            geomlib_vec3 q = geomlib_vec3_add(p, geomlib_vec3_mul(e, (float)k / (float)steps));
            uint32_t h = cell_hash(floor(q.x / cell), floor(q.y / cell), floor(q.z / cell), mask);
            entry[entries].open = (uint32_t)i;
            entry[entries].next = head[h];
            head[h] = (uint32_t)entries++;
        }
    }
    for (size_t i = 0; i < b.vertices; ++i) {
        uint32_t v = b.vertex[i], best = NONE;
        geomlib_vec3 p = m->vertices[v];
        float least = gap, at = 0.0f;
        for (int k = 0; k < 27; ++k)
            for (uint32_t j = head[cell_hash(floor(p.x / cell) + k % 3 - 1, floor(p.y / cell) + k / 3 % 3 - 1,
                                             floor(p.z / cell) + k / 9 - 1, mask)];
                 j != NONE; j = entry[j].next) {
                const side *o = &b.open[entry[j].open];
                uint32_t opposite = m->indices[next_corner(next_corner(o->corner))];
                geomlib_vec3 e, d;
                float l, s, dist;
                if (v == o->a || v == o->b || v == opposite) continue;
                e = geomlib_vec3_sub(m->vertices[o->b], m->vertices[o->a]);
                d = geomlib_vec3_sub(p, m->vertices[o->a]);
                l = geomlib_vec3_dot(e, e);
                s = l > 0.0f ? geomlib_vec3_dot(d, e) / l : 0.0f;
                if (!(s > 1e-3f && s < 0.999f)) continue;
                dist = geomlib_vec3_length(geomlib_vec3_sub(d, geomlib_vec3_mul(e, s)));
                if (dist > least || (dist == least && entry[j].open >= best)) continue;
                least = dist;
                best = entry[j].open;
                at = s;
            }
        if (best != NONE) {
            cuts[n].open = best;
            cuts[n].vertex = v;
            cuts[n++].s = at;
        }
    }
    qsort(cuts, n, sizeof(cut), cmp_cut);
    for (size_t i = 0, j; i < n; i = j) {
        const side *o = &b.open[cuts[i].open];
        uint32_t t = o->corner / 3, c = o->corner, from, to, apex;
        bool forward;
        for (j = i + 1; j < n && cuts[j].open == cuts[i].open; ++j) {}
        if (busy[t]) continue;   /* another side of this face was cut: next round */
        busy[t] = 1;
        from = m->indices[c];
        to = m->indices[next_corner(c)];
        apex = m->indices[next_corner(next_corner(c))];
        forward = from == o->a;
        for (size_t k = 0; k <= j - i; ++k) {
            /* Vertices in the order of the face */
            uint32_t p = k == 0 ? from : cuts[forward ? i + k - 1 : j - k].vertex;
            uint32_t q = k == j - i ? to : cuts[forward ? i + k : j - k - 1].vertex;
            if (k == 0) {
                m->indices[3 * (size_t)t] = p;
                m->indices[3 * (size_t)t + 1] = q;
                m->indices[3 * (size_t)t + 2] = apex;
            } else if (geomlib_trimesh_add_triangle(m, p, q, apex) != GEOMLIB_MESH_SUCCESS) {
                goto done;
            }
        }
        *split += 1;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(entry); free(head); free(cuts); free(busy);
    border_free(&b);
    return rc;
}

/* ----------------------------------------------------------------- parts */

/* Does any sampled point of the part see the outside? */
static bool part_is_visible(const geomlib_trimesh *m, const geomlib_accel *accel,
                            const uint32_t *faces, size_t count, float diagonal)
{
    size_t samples = count < 64 ? count : 64;
    int seen = 0;
    for (size_t i = 0; i < samples; ++i) {
        geomlib_vec3 a, b, c, n, p;
        geomlib_trimesh_get_triangle_vertices(m, faces[i * count / samples], &a, &b, &c);
        n = geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a));
        if (!(geomlib_vec3_length(n) > 0.0f)) continue;
        n = geomlib_vec3_normalize(n);
        p = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(a, b), c), 1.0f / 3.0f);
        for (int k = 0; k < 64; ++k) {
            /* Directions spread evenly over the sphere */
            double z = 1.0 - (2.0 * k + 1.0) / 64.0, r = sqrt(1.0 - z * z);
            double w = 2.399963229728653 * (k + 0.37 * (double)i);
            geomlib_vec3 d = geomlib_vec3_create((float)(r * cos(w)), (float)(r * sin(w)), (float)z);
            float side_of = geomlib_vec3_dot(d, n) < 0.0f ? -1.0f : 1.0f;
            geomlib_ray ray = geomlib_ray_create(
                geomlib_vec3_add(p, geomlib_vec3_mul(n, 1e-5f * diagonal * side_of)), d);
            /* Two rays, since one may slip between two faces. */
            if (!geomlib_accel_occluded(accel, &ray) && ++seen == 2) return true;
        }
    }
    return false;
}

/* Cut the wanted ones of the first `count` vertices off their faces, halfway along each edge. */
static int trim_tips(geomlib_trimesh *m, uint8_t *want, size_t count)
{
#define WANTED(v) ((v) < count && want[v])
    for (;;) {
        size_t n = 0, w = 0, faces = m->triangle_count;
        uint8_t *wait = (uint8_t *)calloc(count, 1);
        side *s = NULL;
        uint32_t *id = NULL;
        int rc = GEOMLIB_MESH_ERROR_MEMORY;
        if (!wait) return rc;
        /* Of wanted neighbors the first goes first. */
        for (size_t t = 0; t < faces; ++t) {
            const uint32_t *f = &m->indices[3 * t];
            for (int k = 0; k < 3; ++k)
                for (int j = 0; j < 3; ++j)
                    if (WANTED(f[k]) && WANTED(f[j]) && f[j] < f[k]) wait[f[k]] = 1;
        }
        for (size_t i = 0; i < 3 * faces; ++i) n += WANTED(m->indices[i]) && !wait[m->indices[i]];
        if (!n) { free(wait); return GEOMLIB_MESH_SUCCESS; }
        s = (side *)malloc(2 * n * sizeof(*s));
        id = (uint32_t *)malloc(3 * faces * sizeof(*id));
        if (!s || !id) goto done;
        for (size_t i = 0; i < 3 * faces; ++i) {
            uint32_t v = m->indices[i], c = next_corner((uint32_t)i);
            if (!WANTED(v) || wait[v]) continue;
            for (int k = 0; k < 2; ++k, c = next_corner(c)) {
                s[w].a = v; s[w].b = m->indices[c]; s[w++].corner = c;
            }
        }
        qsort(s, w, sizeof(*s), cmp_side);
        for (size_t i = 0; i < w; ++i) {
            if (!i || s[i].a != s[i - 1].a || s[i].b != s[i - 1].b) {
                geomlib_vec3 middle = geomlib_vec3_mul(geomlib_vec3_add(m->vertices[s[i].a],
                                                                        m->vertices[s[i].b]), 0.5f);
                if ((rc = geomlib_trimesh_add_vertex(m, middle, NULL, NULL)) != GEOMLIB_MESH_SUCCESS) goto done;
            }
            id[s[i].corner] = (uint32_t)m->vertex_count - 1;
        }
        for (size_t t = 0; t < faces; ++t)
            for (uint32_t k = 0; k < 3; ++k) {
                uint32_t i = (uint32_t)(3 * t) + k, a = next_corner(i), b = next_corner(a);
                if (!WANTED(m->indices[i]) || wait[m->indices[i]]) continue;
                m->indices[i] = id[a];
                rc = geomlib_trimesh_add_triangle(m, id[a], m->indices[b], id[b]);
                if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                break;
            }
        for (size_t v = 0; v < count; ++v) want[v] = want[v] && wait[v];
        rc = GEOMLIB_MESH_SUCCESS;
done:
        free(s); free(id); free(wait);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    }
#undef WANTED
}

/* Give every fan of a vertex its own vertex. Where a border meets itself, `trim` also cuts the
 * tip off one side: filled as they are, both sides would keep touching in that point. */
static int split_vertices(geomlib_trimesh *m, bool trim)
{
    size_t before = m->vertex_count, corners = 3 * m->triangle_count;
    uint32_t *old = NULL;
    uint8_t *want = NULL, *open = NULL;
    geomlib_component_info info;
    border b;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&info, 0, sizeof(info));
    memset(&b, 0, sizeof(b));
    old = (uint32_t *)malloc(corners * sizeof(*old));
    if (!old) return rc;
    memcpy(old, m->indices, corners * sizeof(*old));
    if (geomlib_split_nonmanifold_vertices(m) < 0) goto done;
    if (!trim || m->vertex_count == before) { rc = GEOMLIB_MESH_SUCCESS; goto done; }
    info = geomlib_find_connected_components(m);
    want = (uint8_t *)calloc(m->vertex_count, 1);
    open = (uint8_t *)calloc(m->vertex_count, 1);
    if (!info.face_labels || !want || !open) goto done;
    if ((rc = border_build(m, &b)) != GEOMLIB_MESH_SUCCESS) goto done;
    for (size_t i = 0; i < b.vertices; ++i) open[b.vertex[i]] = 1;
    /* part[v]: one more than the part of the first fan of v */
    {
        uint32_t *part = (uint32_t *)calloc(before, sizeof(*part));
        if (!part) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (size_t i = 0; i < corners; ++i)
            if (m->indices[i] < before) part[m->indices[i]] = (uint32_t)info.face_labels[i / 3] + 1;
        for (size_t i = 0; i < corners; ++i) {
            uint32_t v = m->indices[i];
            if (v >= before && open[v] && open[old[i]] && part[old[i]] == (uint32_t)info.face_labels[i / 3] + 1)
                want[v] = 1;
        }
        free(part);
    }
    rc = trim_tips(m, want, m->vertex_count);
done:
    geomlib_component_info_free(&info);
    border_free(&b);
    free(old); free(want); free(open);
    return rc;
}

/* Faces that share no edge and hang on others by their corners would be filled to flat
 * pillows. Drop them where they touch a face that has neighbors. */
static int remove_hanging(geomlib_trimesh *m, size_t *dropped)
{
    border b;
    uint8_t *sides, *held;
    size_t w = 0;
    int rc = border_build(m, &b);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    sides = (uint8_t *)calloc(m->triangle_count, 1);
    held = (uint8_t *)calloc(m->vertex_count, 1);
    if (!sides || !held) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (size_t i = 0; i < b.count; ++i) sides[b.open[i].corner / 3]++;
    for (size_t t = 0; t < m->triangle_count; ++t)
        if (sides[t] < 3)
            for (int k = 0; k < 3; ++k) held[m->indices[3 * t + k]] = 1;
    for (size_t t = 0; t < m->triangle_count; ++t) {
        uint32_t f[3] = {m->indices[3 * t], m->indices[3 * t + 1], m->indices[3 * t + 2]};
        if (sides[t] == 3 && (held[f[0]] || held[f[1]] || held[f[2]])) continue;
        memcpy(&m->indices[3 * w++], f, sizeof(f));
    }
    *dropped += m->triangle_count - w;
    m->triangle_count = w;
done:
    free(sides); free(held);
    border_free(&b);
    return rc;
}

static int remove_parts(geomlib_trimesh *m, const geomlib_surface_repair_params *p, float diagonal,
                        geomlib_surface_repair_stats *stats)
{
    geomlib_component_info info;
    geomlib_accel *accel = NULL;
    uint32_t *start = NULL, *faces = NULL;
    uint8_t *drop = NULL;
    geomlib_aabb *box = NULL;
    size_t parts, w = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!m->triangle_count) return GEOMLIB_MESH_SUCCESS;
    info = geomlib_find_connected_components(m);
    if (!info.face_labels) return rc;
    parts = info.component_count;
    start = (uint32_t *)calloc(parts + 2, sizeof(uint32_t));
    faces = (uint32_t *)malloc(m->triangle_count * sizeof(uint32_t));
    drop = (uint8_t *)calloc(parts + 1, 1);
    box = (geomlib_aabb *)malloc((parts + 1) * sizeof(*box));
    if (!start || !faces || !drop || !box) goto done;
    for (size_t t = 0; t < m->triangle_count; ++t) start[info.face_labels[t] + 2]++;
    for (size_t i = 2; i < parts + 2; ++i) start[i] += start[i - 1];
    for (size_t t = 0; t < m->triangle_count; ++t) faces[start[info.face_labels[t] + 1]++] = (uint32_t)t;
    for (size_t i = 0; i < parts; ++i)
        for (uint32_t j = start[i]; j < start[i + 1]; ++j)
            for (int k = 0; k < 3; ++k) {
                geomlib_vec3 v = m->vertices[m->indices[3 * (size_t)faces[j] + k]];
                if (j == start[i] && k == 0) box[i].min = box[i].max = v;
                box[i].min = geomlib_vec3_create(fminf(box[i].min.x, v.x), fminf(box[i].min.y, v.y),
                                                 fminf(box[i].min.z, v.z));
                box[i].max = geomlib_vec3_create(fmaxf(box[i].max.x, v.x), fmaxf(box[i].max.y, v.y),
                                                 fmaxf(box[i].max.z, v.z));
            }
    for (size_t i = 0; i < parts; ++i) {
        if (start[i] == start[i + 1]) continue;
        if (geomlib_vec3_length(geomlib_aabb_size(box[i])) < p->min_part * diagonal) {
            drop[i] = 1;
            stats->small_parts++;
        }
    }
    if (p->remove_hidden && parts > 1) {
        accel = geomlib_accel_create(m, GEOMLIB_ACCEL_AUTO);
        if (!accel) goto done;
        for (size_t i = 0; i < parts; ++i) {
            if (drop[i] || start[i] == start[i + 1]) continue;
            if (!part_is_visible(m, accel, faces + start[i], start[i + 1] - start[i], diagonal)) {
                drop[i] = 1;
                stats->hidden_parts++;
            }
        }
    }
    for (size_t t = 0; t < m->triangle_count; ++t)
        if (!drop[info.face_labels[t]]) memmove(&m->indices[3 * w++], &m->indices[3 * t], 3 * sizeof(uint32_t));
    m->triangle_count = w;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    geomlib_accel_free(accel);
    geomlib_component_info_free(&info);
    free(start); free(faces); free(drop); free(box);
    return rc;
}

/* --------------------------------------------------------------- slivers */

/* Longest side of a face as a corner, and its height over that side. */
static uint32_t longest_side(const geomlib_trimesh *m, size_t t, float *length, float *height, float *shortest)
{
    uint32_t best = 0;
    geomlib_vec3 v[3], n;
    *length = -1.0f;
    *shortest = INFINITY;
    geomlib_trimesh_get_triangle_vertices(m, t, &v[0], &v[1], &v[2]);
    for (uint32_t k = 0; k < 3; ++k) {
        float l = geomlib_vec3_length(geomlib_vec3_sub(v[(k + 1) % 3], v[k]));
        if (l > *length) { *length = l; best = k; }
        if (l < *shortest) *shortest = l;
    }
    n = geomlib_vec3_cross(geomlib_vec3_sub(v[1], v[0]), geomlib_vec3_sub(v[2], v[0]));
    *height = *length > 0.0f ? geomlib_vec3_length(n) / *length : 0.0f;
    return (uint32_t)(3 * t) + best;
}

static bool has_edge(const side *s, size_t n, uint32_t a, uint32_t b)
{
    size_t lo = 0, hi = n;
    if (a > b) { uint32_t t = a; a = b; b = t; }
    while (lo < hi) {
        size_t mid = (lo + hi) / 2;
        if (s[mid].a < a || (s[mid].a == a && s[mid].b < b)) lo = mid + 1;
        else hi = mid;
    }
    return lo < n && s[lo].a == a && s[lo].b == b;
}

static int remove_slivers(geomlib_trimesh *m, float limit, size_t *removed)
{
    uint32_t *label = NULL, *root = NULL;
    uint8_t *busy = NULL;
    side *s = NULL;
    size_t before = m->triangle_count, needles = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    *removed = 0;
    label = (uint32_t *)malloc(m->vertex_count * sizeof(uint32_t));
    root = (uint32_t *)malloc(m->vertex_count * sizeof(uint32_t));
    busy = (uint8_t *)calloc(m->vertex_count, 1);
    if (!label || !root || !busy) goto done;
    for (size_t i = 0; i < m->vertex_count; ++i) label[i] = (uint32_t)i;
    for (size_t t = 0; t < m->triangle_count; ++t) {
        float length, height, shortest;
        uint32_t c = longest_side(m, t, &length, &height, &shortest);
        if (height >= limit * length || shortest >= 2.0f * limit * length) continue;
        for (int k = 0; k < 3; ++k) {
            uint32_t a = m->indices[c], b = m->indices[next_corner(c)];
            if (geomlib_vec3_length(geomlib_vec3_sub(m->vertices[a], m->vertices[b])) == shortest) {
                label[find_root(label, a)] = find_root(label, b);
                ++needles;
                break;
            }
            c = next_corner(c);
        }
    }
    if (needles) {
        for (size_t i = 0; i < m->vertex_count; ++i) label[i] = find_root(label, (uint32_t)i);
        rc = geomlib_premesh_contract(m, label, root);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        *removed = before - m->triangle_count;
        rc = GEOMLIB_MESH_ERROR_MEMORY;
    }
    s = sorted_sides(m);
    if (!s) goto done;
    for (size_t i = 0, k, n = 3 * m->triangle_count; i < n; i += k) {
        k = run_length(s, i, n);
        if (k != 2) continue;
        for (int o = 0; o < 2; ++o) {
            /* Flip the long side of a cap into its neighbor. */
            uint32_t c = s[i + o].corner, d = s[i + 1 - o].corner, a, b, tip, far;
            float length, height, shortest, other_length, other_height;
            geomlib_vec3 normal, x, y;
            if (longest_side(m, c / 3, &length, &height, &shortest) != c || height >= limit * length) continue;
            a = m->indices[c];
            b = m->indices[next_corner(c)];
            tip = m->indices[next_corner(next_corner(c))];
            far = m->indices[next_corner(next_corner(d))];
            longest_side(m, d / 3, &other_length, &other_height, &shortest);
            if (other_height < limit * other_length || m->indices[d] != b || tip == far ||
                busy[a] || busy[b] || busy[tip] || busy[far] || has_edge(s, n, tip, far)) continue;
            normal = geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[a], m->vertices[b]),
                                        geomlib_vec3_sub(m->vertices[far], m->vertices[b]));
            x = geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[a], m->vertices[tip]),
                                   geomlib_vec3_sub(m->vertices[far], m->vertices[tip]));
            y = geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[far], m->vertices[tip]),
                                   geomlib_vec3_sub(m->vertices[b], m->vertices[tip]));
            if (!(geomlib_vec3_dot(x, normal) > 0.0f && geomlib_vec3_dot(y, normal) > 0.0f)) continue;
            busy[a] = busy[b] = busy[tip] = busy[far] = 1;
            c /= 3; d /= 3;
            m->indices[3 * (size_t)c] = tip; m->indices[3 * (size_t)c + 1] = a; m->indices[3 * (size_t)c + 2] = far;
            m->indices[3 * (size_t)d] = tip; m->indices[3 * (size_t)d + 1] = far; m->indices[3 * (size_t)d + 2] = b;
            ++*removed;
            break;
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(label); free(root); free(busy); free(s);
    return rc;
}

/* ----------------------------------------------------------------- holes */

typedef struct { float angle, area; } weight;   /* compared in this order */

static bool lighter(weight x, weight y)
{
    return x.angle < y.angle || (x.angle == y.angle && x.area < y.area);
}

static geomlib_vec3 area_normal(const geomlib_trimesh *m, uint32_t a, uint32_t b, uint32_t c)
{
    return geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[b], m->vertices[a]),
                              geomlib_vec3_sub(m->vertices[c], m->vertices[a]));
}

/* 0 for faces in one plane, 2 for a fold */
static float bend(geomlib_vec3 n, geomlib_vec3 o)
{
    float l = geomlib_vec3_length(n) * geomlib_vec3_length(o);
    return l > 0.0f ? 1.0f - geomlib_vec3_dot(n, o) / l : 0.0f;
}

/* Does the face (i, k, j) touch another vertex of the loop? */
static bool touches_loop(const geomlib_trimesh *m, const uint32_t *v, size_t n, size_t i, size_t k, size_t j)
{
    geomlib_vec3 a = m->vertices[v[i]], b = m->vertices[v[k]], c = m->vertices[v[j]];
    float size = geomlib_vec3_length(geomlib_vec3_sub(b, a)) + geomlib_vec3_length(geomlib_vec3_sub(c, a));
    for (size_t l = 0; l < n; ++l) {
        geomlib_vec3 p = m->vertices[v[l]];
        if (l == i || l == k || l == j) continue;
        if (geomlib_vec3_length(geomlib_vec3_sub(geomlib_closest_point_triangle(p, a, b, c), p)) < 1e-3f * size)
            return true;
    }
    return false;
}

/* Triangulate the loop with the least bending, then the least area. False when that is not
 * possible without using an edge twice. outer holds the third vertex of the face behind each
 * edge of the loop. */
static int fill_loop(geomlib_trimesh *m, const side *sides, size_t side_count, const uint32_t *v,
                     const uint32_t *outer, size_t n, bool *done)
{
    weight *w = (weight *)malloc(n * n * sizeof(weight));
    uint32_t *split = (uint32_t *)malloc(n * n * sizeof(uint32_t));
    uint32_t *stack = (uint32_t *)malloc(2 * n * sizeof(uint32_t));
    size_t top = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    *done = false;
    if (!w || !split || !stack) goto cleanup;
    rc = GEOMLIB_MESH_SUCCESS;
    for (size_t gap = 1; gap < n; ++gap)
        for (size_t i = 0; i + gap < n; ++i) {
            size_t j = i + gap;
            weight best = {gap == 1 ? 0.0f : INFINITY, 0.0f};
            split[i * n + j] = NONE;
            if (gap > 1 && (gap == n - 1 || !has_edge(sides, side_count, v[i], v[j])))
                for (size_t k = i + 1; k < j; ++k) {
                    geomlib_vec3 normal = area_normal(m, v[i], v[k], v[j]), other;
                    weight x = w[i * n + k], y = w[k * n + j];
                    if (x.angle == INFINITY || y.angle == INFINITY) continue;
                    /* The face on the far side of (i, k), then of (k, j) */
                    other = k == i + 1 ? area_normal(m, v[k], v[i], outer[i])
                                       : area_normal(m, v[i], v[split[i * n + k]], v[k]);
                    x.angle = fmaxf(fmaxf(x.angle, y.angle), bend(normal, other));
                    other = j == k + 1 ? area_normal(m, v[j], v[k], outer[k])
                                       : area_normal(m, v[k], v[split[k * n + j]], v[j]);
                    x.angle = fmaxf(x.angle, bend(normal, other));
                    if (gap == n - 1)
                        x.angle = fmaxf(x.angle, bend(normal, area_normal(m, v[0], v[j], outer[j])));
                    x.area += y.area + 0.5f * geomlib_vec3_length(normal);
                    if (split[i * n + j] != NONE && !lighter(x, best)) continue;
                    /* Touching is worse than any bend. */
                    if (touches_loop(m, v, n, i, k, j)) x.angle += 3.0f;
                    if (split[i * n + j] == NONE || lighter(x, best)) {
                        best = x;
                        split[i * n + j] = (uint32_t)k;
                    }
                }
            w[i * n + j] = best;
        }
    if (split[n - 1] == NONE) goto cleanup;
    stack[top++] = 0;
    stack[top++] = (uint32_t)n - 1;
    while (top && rc == GEOMLIB_MESH_SUCCESS) {
        uint32_t j = stack[--top], i = stack[--top], k = split[(size_t)i * n + j];
        if (j - i < 2) continue;
        rc = geomlib_trimesh_add_triangle(m, v[i], v[k], v[j]);
        stack[top++] = i; stack[top++] = k;
        stack[top++] = k; stack[top++] = j;
    }
    *done = rc == GEOMLIB_MESH_SUCCESS;
cleanup:
    free(w); free(split); free(stack);
    return rc;
}

/* Fill what the planar filler leaves. */
static int fill_rest(geomlib_trimesh *m, int max_edges, size_t *filled)
{
    size_t vertices = m->vertex_count, n = 3 * m->triangle_count;
    side *s = sorted_sides(m);
    uint32_t *next = (uint32_t *)malloc(vertices * sizeof(uint32_t));
    uint32_t *third = (uint32_t *)malloc(vertices * sizeof(uint32_t));
    uint32_t *loop = (uint32_t *)malloc(2 * vertices * sizeof(uint32_t));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!s || !next || !third || !loop) goto cleanup;
    rc = GEOMLIB_MESH_SUCCESS;
    memset(next, 0xff, vertices * sizeof(uint32_t));
    for (size_t i = 0, k; i < n; i += k) {
        k = run_length(s, i, n);
        if (k == 1) {
            /* Around the hole, edges run against those of the faces. */
            uint32_t c = s[i].corner, from = m->indices[next_corner(c)];
            next[from] = m->indices[c];
            third[from] = m->indices[next_corner(next_corner(c))];
        }
    }
    for (size_t i = 0; i < vertices && rc == GEOMLIB_MESH_SUCCESS; ++i) {
        size_t length = 0;
        uint32_t v = (uint32_t)i;
        bool done = false;
        while (next[v] != NONE) {
            uint32_t to = next[v];
            loop[length] = v;
            loop[vertices + length++] = third[v];
            next[v] = NONE;
            v = to;
        }
        if (length < 3 || v != i || (max_edges > 0 && length > (size_t)max_edges)) continue;
        if (length <= 512) rc = fill_loop(m, s, n, loop, loop + vertices, length, &done);
        if (rc == GEOMLIB_MESH_SUCCESS && !done) {
            /* A fan around the center uses new edges only. */
            geomlib_vec3 center = {0, 0, 0};
            uint32_t c = (uint32_t)m->vertex_count;
            for (size_t k = 0; k < length; ++k)
                center = geomlib_vec3_add(center, geomlib_vec3_mul(m->vertices[loop[k]], 1.0f / (float)length));
            rc = geomlib_trimesh_add_vertex(m, center, NULL, NULL);
            for (size_t k = 0; k < length && rc == GEOMLIB_MESH_SUCCESS; ++k)
                rc = geomlib_trimesh_add_triangle(m, loop[k], loop[(k + 1) % length], c);
        }
        ++*filled;
    }
cleanup:
    free(s); free(next); free(third); free(loop);
    return rc;
}

static size_t count_crossings(const geomlib_trimesh *m)
{
    geomlib_self_intersection x = geomlib_detect_self_intersections(m);
    size_t n = x.pair_count;
    geomlib_self_intersection_free(&x);
    return n;
}

/* The planar filler gives smooth caps but may cross the surface. Where it does, compare with
 * the triangulation of the bare rims. */
static int fill_all(geomlib_trimesh *m, int max_edges, size_t *filled)
{
    geomlib_trimesh plain;
    size_t bare = 0, before = m->triangle_count, crossings;
    int n, rc = geomlib_trimesh_init(&plain, m->vertex_count, m->triangle_count);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    memcpy(plain.vertices, m->vertices, m->vertex_count * sizeof(*m->vertices));
    memcpy(plain.indices, m->indices, 3 * m->triangle_count * sizeof(*m->indices));
    plain.vertex_count = m->vertex_count;
    plain.triangle_count = m->triangle_count;
    n = geomlib_fill_holes(m, max_edges);
    if (n > 0) *filled = (size_t)n;
    rc = fill_rest(m, max_edges, filled);
    if (rc == GEOMLIB_MESH_SUCCESS && n > 0 && m->triangle_count > before &&
        (crossings = count_crossings(m)) > 0) {
        rc = fill_rest(&plain, max_edges, &bare);
        if (rc == GEOMLIB_MESH_SUCCESS && count_crossings(&plain) < crossings) {
            geomlib_trimesh swap = *m;
            *m = plain;
            plain = swap;
            *filled = bare;
        }
    }
    geomlib_trimesh_free(&plain);
    return rc;
}

/* Cut one-sided surfaces open where faces still disagree: every fan of faces joined by good
 * edges gets a vertex of its own. */
static int cut_turned(geomlib_trimesh *m)
{
    size_t n = 3 * m->triangle_count, vertices = m->vertex_count, turned = 0;
    side *s = sorted_sides(m);
    uint32_t *fan = (uint32_t *)malloc(n * sizeof(uint32_t));
    uint32_t *name = (uint32_t *)malloc(n * sizeof(uint32_t));
    uint8_t *used = (uint8_t *)calloc(vertices, 1);
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!s || !fan || !name || !used) goto cleanup;
    rc = GEOMLIB_MESH_SUCCESS;
    for (size_t c = 0; c < n; ++c) fan[c] = (uint32_t)c;
    for (size_t i = 0, k; i < n; i += k) {
        uint32_t c = s[i].corner, d;
        k = run_length(s, i, n);
        if (k != 2) continue;
        d = s[i + 1].corner;
        if (m->indices[c] == m->indices[d]) { turned++; continue; }
        fan[find_root(fan, c)] = find_root(fan, next_corner(d));
        fan[find_root(fan, next_corner(c))] = find_root(fan, d);
    }
    if (!turned) goto cleanup;
    for (size_t c = 0; c < n && rc == GEOMLIB_MESH_SUCCESS; ++c) {
        uint32_t v = m->indices[c];
        geomlib_vec3 p = m->vertices[v];
        if (find_root(fan, (uint32_t)c) != c) continue;
        name[c] = v;
        if (used[v]) {
            name[c] = (uint32_t)m->vertex_count;
            rc = geomlib_trimesh_add_vertex(m, p, NULL, NULL);
        }
        used[v] = 1;
    }
    for (size_t c = 0; c < n && rc == GEOMLIB_MESH_SUCCESS; ++c) m->indices[c] = name[find_root(fan, (uint32_t)c)];
cleanup:
    free(s); free(fan); free(name); free(used);
    return rc;
}

/* Rays can be wrong about parts that cross. A closed part that is not hidden faces out if
 * its volume is positive. */
static int turn_closed_parts(geomlib_trimesh *m, size_t *turned)
{
    geomlib_component_info info = geomlib_find_connected_components(m);
    double *volume = (double *)calloc((size_t)info.component_count + 1, sizeof(double));
    uint8_t *open = (uint8_t *)calloc((size_t)info.component_count + 1, 1);
    side *s = sorted_sides(m);
    geomlib_vec3 o = m->vertices[m->indices[0]];
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!info.face_labels || !volume || !open || !s) goto cleanup;
    for (size_t i = 0, k, n = 3 * m->triangle_count; i < n; i += k) {
        k = run_length(s, i, n);
        if (k == 1) open[info.face_labels[s[i].corner / 3]] = 1;
    }
    for (size_t t = 0; t < m->triangle_count; ++t) {
        geomlib_vec3 a = geomlib_vec3_sub(m->vertices[m->indices[3 * t]], o);
        geomlib_vec3 b = geomlib_vec3_sub(m->vertices[m->indices[3 * t + 1]], o);
        geomlib_vec3 c = geomlib_vec3_sub(m->vertices[m->indices[3 * t + 2]], o);
        volume[info.face_labels[t]] += geomlib_vec3_dot(a, geomlib_vec3_cross(b, c));
    }
    for (size_t t = 0; t < m->triangle_count; ++t)
        if (!open[info.face_labels[t]] && volume[info.face_labels[t]] < 0.0) {
            uint32_t v = m->indices[3 * t];
            m->indices[3 * t] = m->indices[3 * t + 1];
            m->indices[3 * t + 1] = v;
            ++*turned;
        }
    rc = GEOMLIB_MESH_SUCCESS;
cleanup:
    geomlib_component_info_free(&info);
    free(volume); free(open); free(s);
    return rc;
}

/* ------------------------------------------------------------------ all */

int geomlib_repair_surface(geomlib_trimesh *mesh, const geomlib_surface_repair_params *params,
                           geomlib_surface_repair_stats *stats)
{
    geomlib_surface_repair_params p = params ? *params : geomlib_surface_repair_params_default();
    geomlib_surface_repair_stats local;
    geomlib_trimesh m;
    float diagonal;
    int rc, n;

    if (!stats) stats = &local;
    memset(stats, 0, sizeof(*stats));
    if (!usable(mesh) || !(p.weld >= 0.0f) || !(p.gap >= 0.0f) || !(p.min_part >= 0.0f) ||
        !(p.sliver >= 0.0f)) return GEOMLIB_MESH_ERROR_INVALID;
    diagonal = geomlib_vec3_length(geomlib_aabb_size(geomlib_trimesh_compute_aabb(mesh)));
    rc = geomlib_soup_to_mesh(mesh->vertices, mesh->vertex_count, mesh->indices, 3 * mesh->triangle_count,
                              p.weld * diagonal, &m);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (!m.triangle_count) { rc = GEOMLIB_MESH_ERROR_INVALID; goto fail; }

    for (int round = 0; round < 16 && p.gap > 0.0f; ++round) {
        size_t merged, split;
        if ((rc = merge_border(&m, p.gap * diagonal, &merged)) != GEOMLIB_MESH_SUCCESS ||
            (rc = split_border(&m, p.gap * diagonal, &split)) != GEOMLIB_MESH_SUCCESS) goto fail;
        stats->merged_vertices += merged;
        stats->split_edges += split;
        if (!merged && !split) break;
    }
    geomlib_remove_duplicate_faces(&m);
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (!m.triangle_count) goto fail;
    if ((rc = remove_hanging(&m, &stats->small_parts)) != GEOMLIB_MESH_SUCCESS) goto fail;
    if ((rc = geomlib_repair_nonmanifold_edges(&m, &stats->detached_faces)) != GEOMLIB_MESH_SUCCESS) goto fail;
    if ((rc = split_vertices(&m, p.max_hole_edges != 0)) != GEOMLIB_MESH_SUCCESS) goto fail;
    if ((rc = remove_parts(&m, &p, diagonal, stats)) != GEOMLIB_MESH_SUCCESS) goto fail;
    if (!m.triangle_count) { rc = GEOMLIB_MESH_ERROR_INVALID; goto fail; }
    geomlib_remove_isolated_vertices(&m);
    {
        geomlib_orientation_params o = geomlib_orientation_params_default(GEOMLIB_ORIENT_HYBRID);
        n = geomlib_fix_face_orientation(&m, &o, NULL);
        if (n > 0) stats->turned_faces = (size_t)n;
        if ((rc = cut_turned(&m)) != GEOMLIB_MESH_SUCCESS) goto fail;
        /* Without the search for hidden parts, inner walls may be meant to face in. */
        if (p.remove_hidden && (rc = turn_closed_parts(&m, &stats->turned_faces)) != GEOMLIB_MESH_SUCCESS)
            goto fail;
    }
    if (p.sliver > 0.0f && (rc = remove_slivers(&m, p.sliver, &stats->slivers)) != GEOMLIB_MESH_SUCCESS) goto fail;
    if (p.max_hole_edges &&
        (rc = fill_all(&m, p.max_hole_edges, &stats->filled_holes)) != GEOMLIB_MESH_SUCCESS) goto fail;
    geomlib_remove_isolated_vertices(&m);
    if ((rc = geomlib_trimesh_compute_normals(&m)) != GEOMLIB_MESH_SUCCESS) goto fail;
    geomlib_trimesh_free(mesh);
    *mesh = m;
    return GEOMLIB_MESH_SUCCESS;
fail:
    geomlib_trimesh_free(&m);
    return rc;
}
