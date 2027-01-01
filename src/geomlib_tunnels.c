/*
 * geomlib - Removal of small tunnels and handles (see geomlib_tunnels.h and
 * docs/contracts/tunnels.md)
 *
 * Every edge gets a label such that the labels around each face cancel out. Around a closed
 * loop they then cancel out if and only if the loop splits the surface, up to chance of one in
 * 2^64 and less. Shortest paths that carry their label along find the short loops that do not.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_tunnels.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib/geomlib_tri_aabb.h"
#include "geomlib_loop_fill.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NONE UINT32_MAX
#define WORDS 4                 /* of a label; the first one is enough for searching */
#define BATCH (64 * WORDS - 16) /* loops per round whose labels can be independent */
#define LONGEST_LOOP 512        /* vertices */
#define MOST_ROUNDS 200
#define NEARBY 0.25f            /* of the longest loop: how far one view speaks for others */

typedef struct { uint64_t w[WORDS]; } label;

typedef struct {
    size_t vertices, faces, corners;
    const geomlib_vec3 *at;
    const uint32_t *v;          /* vertex of a corner; the corner also is the edge to the next */
    uint32_t *twin;             /* corner of the same edge in the other face, or NONE */
    uint32_t *start, *around;   /* corners of a vertex */
    label *mark;                /* per corner, equal for twins */
    size_t loops;               /* independent ones: twice the genus */
} topology;

static uint32_t next_corner(uint32_t c) { return c % 3 == 2 ? c - 2 : c + 1; }
static uint32_t last_corner(uint32_t c) { return c % 3 == 0 ? c + 2 : c - 1; }

static uint32_t find_root(uint32_t *up, uint32_t i)
{
    while (up[i] != i) i = up[i] = up[up[i]];
    return i;
}

static uint64_t next_random(uint64_t *s)
{
    uint64_t z = *s += 0x9e3779b97f4a7c15u;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
    return z ^ (z >> 31);
}

static void label_add(label *a, label b) { for (int i = 0; i < WORDS; ++i) a->w[i] ^= b.w[i]; }

static void topology_free(topology *t)
{
    free(t->twin); free(t->start); free(t->around); free(t->mark);
    memset(t, 0, sizeof(*t));
}

/* Connectivity. INVALID unless manifold and oriented. */
static int topology_build(const geomlib_trimesh *m, topology *t)
{
    size_t n = 3 * m->triangle_count;
    geomlib_side *s = (geomlib_side *)malloc((n + 1) * sizeof(*s));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(t, 0, sizeof(*t));
    t->vertices = m->vertex_count; t->faces = m->triangle_count; t->corners = n;
    t->at = m->vertices; t->v = m->indices;
    t->twin = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    t->start = (uint32_t *)calloc(m->vertex_count + 2, sizeof(uint32_t));
    t->around = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    t->mark = (label *)calloc(n + 1, sizeof(label));
    if (!s || !t->twin || !t->start || !t->around || !t->mark) goto done;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    for (size_t c = 0; c < n; ++c) {
        uint32_t a = t->v[c], b = t->v[next_corner((uint32_t)c)];
        if (a >= m->vertex_count || b >= m->vertex_count || a == b) goto done;
        s[c].a = a < b ? a : b;
        s[c].b = a < b ? b : a;
        s[c].corner = (uint32_t)c;
        t->start[a + 1]++;
        t->twin[c] = NONE;
    }
    qsort(s, n, sizeof(*s), geomlib_compare_sides);
    for (size_t i = 0; i + 1 < n; ++i) {
        uint32_t c = s[i].corner, d = s[i + 1].corner;
        if (s[i].a != s[i + 1].a || s[i].b != s[i + 1].b) continue;
        if (t->twin[c] != NONE || t->v[c] == t->v[d]) goto done;
        t->twin[c] = d;
        t->twin[d] = c;
    }
    for (size_t v = 0; v < m->vertex_count; ++v) t->start[v + 1] += t->start[v];
    for (size_t c = 0; c < n; ++c) t->around[t->start[t->v[c]]++] = (uint32_t)c;
    for (size_t v = m->vertex_count; v > 0; --v) t->start[v] = t->start[v - 1];
    t->start[0] = 0;
    /* One fan of faces per vertex */
    for (size_t v = 0; v < m->vertex_count; ++v) {
        size_t count = t->start[v + 1] - t->start[v], seen = 1;
        uint32_t first, c;
        if (!count) continue;
        first = c = t->around[t->start[v]];
        while ((c = t->twin[last_corner(c)]) != NONE && c != first && seen <= count) ++seen;
        if (c == NONE) {
            c = first;
            while ((c = t->twin[c]) != NONE && seen <= count) { c = next_corner(c); ++seen; }
        }
        if (seen != count) goto done;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(s);
    return rc;
}

/* A spanning tree of the vertices, one of the faces across the other edges, and random labels
 * for what is left. Open rims count as one more face each, so loops around them split. */
static int topology_label(topology *t)
{
    size_t rims = 0, all;
    uint64_t seed = 1;
    uint32_t *face_up = NULL, *queue = NULL, *rim = (uint32_t *)malloc((t->vertices + 1) * sizeof(uint32_t));
    uint32_t *rim_start = NULL, *rim_corner = NULL;
    uint8_t *tree = (uint8_t *)calloc(t->corners + 1, 1), *seen = (uint8_t *)calloc(t->vertices + 1, 1);
    uint8_t *reached = NULL;
    size_t queue_room = t->vertices > t->faces ? t->vertices : t->faces, n = 0;
    label *sum = NULL;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    t->loops = 0;
    if (!rim || !tree || !seen) goto done;
    /* Number the rims by their vertices */
    for (size_t v = 0; v < t->vertices; ++v) rim[v] = (uint32_t)v;
    for (size_t c = 0; c < t->corners; ++c)
        if (t->twin[c] == NONE) {
            uint32_t a = find_root(rim, t->v[c]), b = find_root(rim, t->v[next_corner((uint32_t)c)]);
            if (a < b) rim[b] = a; else rim[a] = b;
            ++n;
        }
    rim_start = (uint32_t *)calloc(n + 2, sizeof(uint32_t));
    rim_corner = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    reached = (uint8_t *)calloc(t->faces + n + 1, 1);
    face_up = (uint32_t *)malloc((t->faces + n + 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((queue_room + n + 1) * sizeof(uint32_t));
    sum = (label *)calloc(t->faces + n + 1, sizeof(label));
    if (!rim_start || !rim_corner || !reached || !face_up || !queue || !sum) goto done;
    {
        uint32_t *number = (uint32_t *)malloc((t->vertices + 1) * sizeof(uint32_t));
        if (!number) goto done;
        memset(number, 0xff, (t->vertices + 1) * sizeof(uint32_t));
        for (size_t c = 0; c < t->corners; ++c)
            if (t->twin[c] == NONE) {
                uint32_t r = find_root(rim, t->v[c]);
                if (number[r] == NONE) number[r] = (uint32_t)rims++;
                rim_start[number[r] + 1]++;
            }
        for (size_t v = 0; v < t->vertices; ++v) {
            uint32_t r = find_root(rim, (uint32_t)v);
            if (r != v) number[v] = number[r];
        }
        memcpy(rim, number, t->vertices * sizeof(uint32_t));
        free(number);
    }
    for (size_t r = 0; r < rims; ++r) rim_start[r + 1] += rim_start[r];
    {
        size_t k = rims;
        for (size_t c = 0; c < t->corners; ++c)
            if (t->twin[c] == NONE) rim_corner[rim_start[rim[t->v[c]]]++] = (uint32_t)c;
        for (; k > 0; --k) rim_start[k] = rim_start[k - 1];
        rim_start[0] = 0;
    }
    all = t->faces + rims;
    /* Vertices */
    for (size_t root = 0; root < t->vertices; ++root) {
        size_t head = 0, tail = 0;
        if (seen[root]) continue;
        seen[root] = 1;
        queue[tail++] = (uint32_t)root;
        while (head < tail) {
            uint32_t v = queue[head++];
            for (uint32_t i = t->start[v]; i < t->start[v + 1]; ++i)
                for (int side = 0; side < 2; ++side) {
                    uint32_t e = side ? last_corner(t->around[i]) : t->around[i];
                    uint32_t to = side ? t->v[e] : t->v[next_corner(e)];
                    if (seen[to]) continue;
                    seen[to] = 1;
                    tree[e] = 1;
                    if (t->twin[e] != NONE) tree[t->twin[e]] = 1;
                    queue[tail++] = to;
                }
        }
    }
    /* Faces, breadth first; then from the leaves up every edge to the parent takes the sum of
     * the other edges, which is only known once all free edges have their random labels. */
    for (size_t root = 0; root < all; ++root) {
        size_t head = 0, tail = 0;
        if (reached[root]) continue;
        reached[root] = 1;
        face_up[root] = NONE;
        queue[tail++] = (uint32_t)root;
        while (head < tail) {
            uint32_t f = queue[head++];
            uint32_t from = f < t->faces ? 0 : rim_start[f - t->faces], to = f < t->faces ? 3 : rim_start[f - t->faces + 1];
            for (uint32_t i = from; i < to; ++i) {
                uint32_t c = f < t->faces ? 3 * f + i : rim_corner[i], d = t->twin[c], other;
                if (tree[c]) continue;
                other = f >= t->faces ? c / 3 : d != NONE ? d / 3 : (uint32_t)t->faces + rim[t->v[c]];
                if (reached[other]) continue;
                reached[other] = 1;
                face_up[other] = c;
                tree[c] = 2;
                if (d != NONE) tree[d] = 2;
                queue[tail++] = other;
            }
        }
        /* Free edges of this part: met from both faces, labeled the first time */
        for (size_t q = 0; q < tail; ++q) {
            uint32_t f = queue[q];
            if (f >= t->faces) continue;
            for (uint32_t c = 3 * f; c < 3 * f + 3; ++c) {
                uint32_t d = t->twin[c];
                if (tree[c]) continue;
                tree[c] = 3;
                for (int i = 0; i < WORDS; ++i) t->mark[c].w[i] = next_random(&seed);
                label_add(&sum[f], t->mark[c]);
                if (d != NONE) {
                    tree[d] = 3;
                    t->mark[d] = t->mark[c];
                    label_add(&sum[d / 3], t->mark[c]);
                } else {
                    label_add(&sum[t->faces + rim[t->v[c]]], t->mark[c]);
                }
                t->loops++;
            }
        }
        for (size_t q = tail; q-- > 0;) {
            uint32_t f = queue[q], c = face_up[f], d, parent;
            if (c == NONE) continue;
            d = t->twin[c];
            t->mark[c] = sum[f];
            if (d != NONE) t->mark[d] = sum[f];
            parent = c / 3 != f ? c / 3 : d != NONE ? d / 3 : (uint32_t)t->faces + rim[t->v[c]];
            label_add(&sum[parent], sum[f]);
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(face_up); free(queue); free(rim); free(rim_start); free(rim_corner); free(tree); free(seen);
    free(reached); free(sum);
    return rc;
}

/* ------------------------------------------------------------- searching */

typedef struct { float d; uint32_t v; } entry;

typedef struct {
    float *distance;            /* INFINITY where not reached */
    uint64_t *carried;          /* label of the path */
    uint32_t *from;             /* corner of the edge that led here */
    uint8_t *fixed;
    uint32_t *touched;
    entry *heap;
    size_t touched_count, heap_count, heap_room;
} searcher;

static void searcher_free(searcher *s)
{
    free(s->distance); free(s->carried); free(s->from); free(s->fixed); free(s->touched); free(s->heap);
}

static bool searcher_init(searcher *s, size_t n)
{
    memset(s, 0, sizeof(*s));
    s->distance = (float *)malloc((n + 1) * sizeof(float));
    s->carried = (uint64_t *)malloc((n + 1) * sizeof(uint64_t));
    s->from = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    s->fixed = (uint8_t *)calloc(n + 1, 1);
    s->touched = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    if (!s->distance || !s->carried || !s->from || !s->fixed || !s->touched) return false;
    for (size_t i = 0; i < n; ++i) s->distance[i] = INFINITY;
    return true;
}

static bool sooner(entry a, entry b) { return a.d < b.d || (a.d == b.d && a.v < b.v); }

static bool push(searcher *s, float d, uint32_t v)
{
    entry e = {d, v};
    size_t i = s->heap_count;
    if (i == s->heap_room) {
        size_t room = i ? 2 * i : 256;
        entry *h = (entry *)realloc(s->heap, room * sizeof(entry));
        if (!h) return false;
        s->heap = h;
        s->heap_room = room;
    }
    s->heap_count++;
    for (; i && sooner(e, s->heap[(i - 1) / 2]); i = (i - 1) / 2) s->heap[i] = s->heap[(i - 1) / 2];
    s->heap[i] = e;
    return true;
}

static entry pop(searcher *s)
{
    entry top = s->heap[0], last = s->heap[--s->heap_count];
    size_t i = 0;
    for (;;) {
        size_t c = 2 * i + 1;
        if (c >= s->heap_count) break;
        if (c + 1 < s->heap_count && sooner(s->heap[c + 1], s->heap[c])) ++c;
        if (!sooner(s->heap[c], last)) break;
        s->heap[i] = s->heap[c];
        i = c;
    }
    if (s->heap_count) s->heap[i] = last;
    return top;
}

/* The shortest loop through `seed` that does not split the surface: its length, or INFINITY if
 * longer than limit, and -1 without memory. *edge closes it. The paths stay in the searcher
 * until search_end. */
static float search(const topology *t, searcher *s, const uint8_t *banned, uint32_t seed, float limit,
                    uint32_t *edge)
{
    float best = INFINITY;
    *edge = NONE;
    if (banned[seed]) return best;
    s->distance[seed] = 0.0f;
    s->carried[seed] = 0;
    s->from[seed] = NONE;
    s->touched[s->touched_count++] = seed;
    if (!push(s, 0.0f, seed)) return -1.0f;
    while (s->heap_count) {
        entry e = pop(s);
        if (s->fixed[e.v]) continue;
        if (2.0f * e.d >= best || 2.0f * e.d > limit) break;
        s->fixed[e.v] = 1;
        for (uint32_t i = t->start[e.v]; i < t->start[e.v + 1]; ++i)
            for (int side = 0; side < 2; ++side) {
                uint32_t c = side ? last_corner(t->around[i]) : t->around[i];
                uint32_t to = side ? t->v[c] : t->v[next_corner(c)];
                float d;
                /* Inner edges come up from both of their faces; once is enough. */
                if ((side && t->twin[c] != NONE) || banned[to]) continue;
                d = e.d + geomlib_vec3_length(geomlib_vec3_sub(t->at[e.v], t->at[to]));
                if (s->fixed[to]) {
                    if ((s->carried[to] ^ s->carried[e.v] ^ t->mark[c].w[0]) && d + s->distance[to] < best) {
                        best = d + s->distance[to];
                        *edge = c;
                    }
                } else if (d < s->distance[to]) {
                    if (s->distance[to] == INFINITY) s->touched[s->touched_count++] = to;
                    s->distance[to] = d;
                    s->carried[to] = s->carried[e.v] ^ t->mark[c].w[0];
                    s->from[to] = c;
                    if (!push(s, d, to)) return -1.0f;
                }
            }
    }
    return best <= limit ? best : INFINITY;
}

static void search_end(searcher *s)
{
    for (size_t i = 0; i < s->touched_count; ++i) {
        s->distance[s->touched[i]] = INFINITY;
        s->fixed[s->touched[i]] = 0;
    }
    s->touched_count = s->heap_count = 0;
}

/* Is there no loop at all within `radius` of the seed that does not split the surface? With an
 * owner array, only give `number` to the vertices reached that have none yet. -1 without memory. */
static int explore(const topology *t, searcher *s, const uint8_t *banned, uint32_t seed, float radius,
                   uint32_t *owner, uint32_t number)
{
    s->distance[seed] = 0.0f;
    s->carried[seed] = 0;
    s->touched[s->touched_count++] = seed;
    if (!push(s, 0.0f, seed)) return -1;
    while (s->heap_count) {
        entry e = pop(s);
        if (s->fixed[e.v]) continue;
        s->fixed[e.v] = 1;
        if (owner && owner[e.v] == NONE) owner[e.v] = number;
        for (uint32_t i = t->start[e.v]; i < t->start[e.v + 1]; ++i)
            for (int side = 0; side < 2; ++side) {
                uint32_t c = side ? last_corner(t->around[i]) : t->around[i];
                uint32_t to = side ? t->v[c] : t->v[next_corner(c)];
                uint64_t carried = s->carried[e.v] ^ t->mark[c].w[0];
                float d;
                if ((side && t->twin[c] != NONE) || banned[to]) continue;
                if (s->fixed[to]) {
                    if (!owner && s->carried[to] != carried) return 0;
                    continue;
                }
                d = e.d + geomlib_vec3_length(geomlib_vec3_sub(t->at[e.v], t->at[to]));
                if (d > radius || d >= s->distance[to]) continue;
                if (s->distance[to] == INFINITY) s->touched[s->touched_count++] = to;
                s->distance[to] = d;
                s->carried[to] = carried;
                if (!push(s, d, to)) return -1;
            }
    }
    return 1;
}

/* Where the path to v comes from */
static uint32_t step_back(const topology *t, const searcher *s, uint32_t v)
{
    uint32_t c = s->from[v];
    return c == NONE ? NONE : t->v[c] == v ? t->v[next_corner(c)] : t->v[c];
}

/* The loop that `edge` closes, without the stem that both ways share. 0 if too long. */
static size_t read_loop(const topology *t, const searcher *s, uint32_t edge, uint32_t *loop, label *sum, float *length)
{
    uint32_t a = t->v[edge], b = t->v[next_corner(edge)], back[LONGEST_LOOP];
    size_t n = 0, k = 0;
    *sum = t->mark[edge];
    *length = geomlib_vec3_length(geomlib_vec3_sub(t->at[a], t->at[b]));
    loop[n++] = a;
    back[k++] = b;
    while (a != b) {
        /* Go back on the longer side; equal ones by number, as distances may tie. */
        bool left = s->distance[a] > s->distance[b] || (s->distance[a] == s->distance[b] && a > b);
        uint32_t *v = left ? &a : &b;
        uint32_t to = step_back(t, s, *v);
        if (to == NONE) {   /* this side is at the seed already */
            left = !left;
            v = left ? &a : &b;
            to = step_back(t, s, *v);
            if (to == NONE) return 0;
        }
        label_add(sum, t->mark[s->from[*v]]);
        *length += geomlib_vec3_length(geomlib_vec3_sub(t->at[*v], t->at[to]));
        *v = to;
        if (n + k >= LONGEST_LOOP) return 0;
        if (left) loop[n++] = to; else back[k++] = to;
    }
    /* Both end in the same vertex. The loop runs from a back to it, then along the other. */
    --k;
    while (k > 0) loop[n++] = back[--k];
    return n;
}

typedef struct {
    const topology *t;
    const uint32_t *seed;
    const uint8_t *banned;
    float limit;
    float *length;
    searcher *s;
    uint8_t *failed;
} search_job;

static void search_range(size_t begin, size_t end, unsigned worker, void *user)
{
    search_job *j = (search_job *)user;
    for (size_t i = begin; i < end; ++i) {
        uint32_t edge;
        j->length[i] = search(j->t, &j->s[worker], j->banned, j->seed[i], j->limit, &edge);
        if (j->length[i] < 0.0f) j->failed[worker] = 1;
        search_end(&j->s[worker]);
    }
}

typedef struct {
    const topology *t;
    const uint32_t *center;
    const uint8_t *banned;
    float radius;
    int8_t *plain;
    searcher *s;
} explore_job;

static void explore_range(size_t begin, size_t end, unsigned worker, void *user)
{
    explore_job *j = (explore_job *)user;
    for (size_t i = begin; i < end; ++i) {
        j->plain[i] = (int8_t)explore(j->t, &j->s[worker], j->banned, j->center[i], j->radius, NULL, 0);
        search_end(&j->s[worker]);
    }
}

/* Drop seeds that no short loop can pass. All of a loop is within half its length of each of
 * its vertices, so a wide enough view from a center speaks for the seeds close to it. */
static int drop_plain_seeds(const topology *t, searcher *s, unsigned threads, const uint8_t *banned, float limit,
                            uint32_t *seed, size_t *seeds)
{
    uint32_t *owner = (uint32_t *)malloc((t->vertices + 1) * sizeof(uint32_t));
    uint32_t *center = (uint32_t *)malloc((*seeds + 1) * sizeof(uint32_t));
    int8_t *plain = NULL;
    size_t centers = 0, kept = 0;
    explore_job j;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!owner || !center) goto done;
    memset(owner, 0xff, t->vertices * sizeof(uint32_t));
    for (size_t i = 0; i < *seeds; ++i) {
        if (owner[seed[i]] != NONE) continue;
        center[centers] = seed[i];
        if (explore(t, &s[0], banned, seed[i], NEARBY * limit, owner, (uint32_t)centers++) < 0) goto done;
        search_end(&s[0]);
    }
    plain = (int8_t *)malloc(centers + 1);
    if (!plain) goto done;
    j.t = t; j.center = center; j.banned = banned; j.plain = plain; j.s = s;
    j.radius = (NEARBY + 0.5f) * limit * 1.001f;   /* some room for rounding */
    geomlib_parallel_for(centers, 16, threads, explore_range, &j);
    for (size_t i = 0; i < centers; ++i) if (plain[i] < 0) goto done;
    for (size_t i = 0; i < *seeds; ++i) if (!plain[owner[seed[i]]]) seed[kept++] = seed[i];
    *seeds = kept;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(owner); free(center); free(plain);
    return rc;
}

/* --------------------------------------------------------------- cutting */

/* A loop, its two caps, and how often they crossed something */
typedef struct { uint32_t first, count, first_face, faces, tries; } cut;

/* How far the two rims move apart towards their neighbors, try after try */
static const float PULL[] = {0.2f, 0.5f, 0.05f};
#define TRIES (sizeof(PULL) / sizeof(PULL[0]))

/* Are the labels independent of those before? Keeps a basis, one leading bit per row. */
static bool independent(label *basis, uint8_t *used, label x)
{
    for (int bit = 0; bit < 64 * WORDS; ++bit) {
        if (!(x.w[bit / 64] >> (bit % 64) & 1)) continue;
        if (!used[bit]) { used[bit] = 1; basis[bit] = x; return true; }
        label_add(&x, basis[bit]);
    }
    return false;
}

/* Cut `m` along a loop and cap both sides. The topology is that before all cuts of the round,
 * which do not share faces. *done is false, with the mesh as it was, if a side has no cap. */
static int cut_loop(const topology *t, geomlib_trimesh *m, const uint32_t *v, size_t n, float pull,
                    bool *done)
{
    uint32_t *work = (uint32_t *)malloc(6 * n * sizeof(uint32_t));
    uint32_t *copy = work, *outer = work + n, *loop = work + 2 * n, *third = work + 3 * n;
    uint32_t *changed = NULL;
    geomlib_vec3 *moved = (geomlib_vec3 *)malloc(2 * n * sizeof(geomlib_vec3));
    geomlib_side *s = NULL;
    size_t near = 0, count = 0, room = 0, sides = 0, vertices = m->vertex_count, faces = m->triangle_count;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    *done = false;
    if (!work || !moved) goto cleanup;
    for (size_t i = 0; i < n; ++i) near += t->start[v[i] + 1] - t->start[v[i]];
    changed = (uint32_t *)malloc(near * sizeof(uint32_t));
    room = 3 * near;
    s = (geomlib_side *)malloc(room * sizeof(*s));
    if (!changed || !s) goto cleanup;
    rc = GEOMLIB_MESH_SUCCESS;
    /* Faces on the left of the loop get copies of its vertices. */
    for (size_t i = 0; i < n && rc == GEOMLIB_MESH_SUCCESS; ++i) {
        uint32_t ahead = v[(i + 1) % n], behind = v[(i + n - 1) % n], c = NONE;
        geomlib_vec3 left = {0, 0, 0}, right = {0, 0, 0};
        size_t left_count = 0, right_count = 0, turned = 0;
        for (uint32_t k = t->start[v[i]]; k < t->start[v[i] + 1]; ++k)
            if (t->v[next_corner(t->around[k])] == ahead) c = t->around[k];
        if (c == NONE) goto undo;
        outer[i] = t->v[last_corner(c)];
        if (t->twin[c] == NONE) goto undo;
        third[i] = t->v[last_corner(t->twin[c])];
        rc = geomlib_trimesh_add_vertex(m, m->vertices[v[i]], NULL, NULL);
        if (rc != GEOMLIB_MESH_SUCCESS) goto undo;
        copy[i] = (uint32_t)m->vertex_count - 1;
        for (;;) {
            uint32_t w = t->v[last_corner(c)];
            changed[count++] = c;
            m->indices[c] = copy[i];
            if (w == behind) break;
            left = geomlib_vec3_add(left, t->at[w]);
            ++left_count;
            c = t->twin[last_corner(c)];
            if (c == NONE || ++turned > near) goto undo;
        }
        /* The rest of the way around, back to the next vertex */
        c = t->twin[last_corner(c)];
        for (turned = 0; c != NONE; c = t->twin[last_corner(c)]) {
            uint32_t w = t->v[last_corner(c)];
            if (w == ahead) break;
            right = geomlib_vec3_add(right, t->at[w]);
            ++right_count;
            if (++turned > near) goto undo;
        }
        if (c == NONE) goto undo;
        /* Both caps would lie in the same place: move the rims apart a little. */
        moved[i] = left_count ? geomlib_vec3_lerp(t->at[v[i]], geomlib_vec3_mul(left, 1.0f / (float)left_count), pull)
                              : t->at[v[i]];
        moved[n + i] = right_count
            ? geomlib_vec3_lerp(t->at[v[i]], geomlib_vec3_mul(right, 1.0f / (float)right_count), pull) : t->at[v[i]];
    }
    for (size_t i = 0; i < n; ++i) {
        m->vertices[copy[i]] = moved[i];
        m->vertices[v[i]] = moved[n + i];
    }
    /* Edges next to the loop, as the caps must not use them again */
    for (size_t i = 0; i < n; ++i)
        for (uint32_t k = t->start[v[i]]; k < t->start[v[i] + 1]; ++k)
            for (uint32_t f = t->around[k] / 3, j = 0; j < 3; ++j) {
                uint32_t a = m->indices[3 * f + j], b = m->indices[3 * f + (j + 1) % 3];
                s[sides].a = a < b ? a : b;
                s[sides].b = a < b ? b : a;
                s[sides++].corner = 3 * f + j;
            }
    qsort(s, sides, sizeof(*s), geomlib_compare_sides);
    /* Faces on the left run along the loop, so their cap runs against it. */
    for (size_t i = 0; i < n; ++i) loop[i] = copy[n - 1 - i];
    {
        uint32_t *back = work + 4 * n;
        for (size_t i = 0; i < n; ++i) {
            /* The edge from loop[i] to loop[i + 1] is that from n - 2 - i on. */
            uint32_t e = (uint32_t)((2 * n - 2 - i) % n), w = outer[e];
            back[i] = w;
            for (size_t k = 0; k < n; ++k) if (v[k] == w) back[i] = copy[k];
        }
        rc = geomlib_fill_loop(m, s, sides, loop, back, n, done);
    }
    if (rc == GEOMLIB_MESH_SUCCESS && *done) rc = geomlib_fill_loop(m, s, sides, v, third, n, done);
    if (rc == GEOMLIB_MESH_SUCCESS && *done) goto cleanup;
undo:
    *done = false;
    m->triangle_count = faces;
    for (size_t i = 0; i < count; ++i) m->indices[changed[i]] = t->v[changed[i]];
    for (size_t i = 0; i < n; ++i) m->vertices[v[i]] = t->at[v[i]];
    m->vertex_count = vertices;
cleanup:
    free(work); free(moved); free(changed); free(s);
    return rc;
}

static int copy_mesh(const geomlib_trimesh *m, geomlib_trimesh *out)
{
    int rc = geomlib_trimesh_init(out, m->vertex_count, m->triangle_count);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    memcpy(out->vertices, m->vertices, m->vertex_count * sizeof(*m->vertices));
    memcpy(out->indices, m->indices, 3 * m->triangle_count * sizeof(*m->indices));
    out->vertex_count = m->vertex_count;
    out->triangle_count = m->triangle_count;
    return GEOMLIB_MESH_SUCCESS;
}

typedef struct { float length; uint32_t seed; } candidate;

static int cmp_candidate(const void *pa, const void *pb)
{
    const candidate *a = (const candidate *)pa, *b = (const candidate *)pb;
    if (a->length != b->length) return a->length < b->length ? -1 : 1;
    return a->seed < b->seed ? -1 : a->seed > b->seed;
}

static geomlib_vec3 lower(geomlib_vec3 a, geomlib_vec3 b)
{
    geomlib_vec3 r = {fminf(a.x, b.x), fminf(a.y, b.y), fminf(a.z, b.z)};
    return r;
}

static geomlib_vec3 upper(geomlib_vec3 a, geomlib_vec3 b)
{
    geomlib_vec3 r = {fmaxf(a.x, b.x), fmaxf(a.y, b.y), fmaxf(a.z, b.z)};
    return r;
}

/* Mark the cuts with faces that cross others in hit[]. Only what is near a cut is looked at:
 * the rest of the mesh is as it was. */
static int find_crossed(const geomlib_trimesh *m, const uint32_t *owner, size_t cuts, uint8_t *hit)
{
    geomlib_aabb *box = (geomlib_aabb *)malloc((cuts + 1) * sizeof(geomlib_aabb));
    uint32_t *face = (uint32_t *)malloc((m->triangle_count + 1) * sizeof(uint32_t));
    geomlib_trimesh part = *m;
    geomlib_self_intersection x;
    size_t n = 0;
    part.indices = (uint32_t *)malloc((3 * m->triangle_count + 1) * sizeof(uint32_t));
    if (!box || !face || !part.indices) {
        free(box); free(face); free(part.indices);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t i = 0; i < cuts; ++i) {
        box[i].min.x = box[i].min.y = box[i].min.z = INFINITY;
        box[i].max.x = box[i].max.y = box[i].max.z = -INFINITY;
    }
    for (size_t c = 0; c < 3 * m->triangle_count; ++c)
        if (owner[c / 3] != NONE) {
            geomlib_aabb *b = &box[owner[c / 3]];
            b->min = lower(b->min, m->vertices[m->indices[c]]);
            b->max = upper(b->max, m->vertices[m->indices[c]]);
        }
    for (size_t f = 0; f < m->triangle_count; ++f) {
        const uint32_t *v = &m->indices[3 * f];
        geomlib_vec3 a = m->vertices[v[0]], b = m->vertices[v[1]], c = m->vertices[v[2]];
        geomlib_vec3 lo = lower(a, lower(b, c)), hi = upper(a, upper(b, c));
        bool take = owner[f] != NONE;
        for (size_t i = 0; i < cuts && !take; ++i)
            take = lo.x <= box[i].max.x && hi.x >= box[i].min.x && lo.y <= box[i].max.y && hi.y >= box[i].min.y &&
                   lo.z <= box[i].max.z && hi.z >= box[i].min.z;
        if (!take) continue;
        memcpy(&part.indices[3 * n], v, 3 * sizeof(uint32_t));
        face[n++] = (uint32_t)f;
    }
    part.triangle_count = n;
    x = geomlib_detect_self_intersections(&part);
    for (size_t i = 0; i < x.pair_count; ++i) {
        uint32_t a = owner[face[x.pairs[i].face0]], b = owner[face[x.pairs[i].face1]];
        if (a != NONE) hit[a] = 1;
        if (b != NONE) hit[b] = 1;
    }
    geomlib_self_intersection_free(&x);
    free(box); free(face); free(part.indices);
    return GEOMLIB_MESH_SUCCESS;
}

/* One round: find loops from the seeds, cut those that do not touch each other. The next seeds
 * are those that found a loop and the vertices of new caps: no other vertex can be on one. */
typedef struct {
    geomlib_trimesh mesh;
    uint32_t *seed;
    size_t seeds;
    uint8_t *banned;            /* per vertex: a loop here could not be capped */
    size_t banned_room;
} state;

/* Projected area is largest in the direction of the vector area.
 * 4*pi*area/perimeter^2 is one for a circle and falls for bends and slits. */
static bool regular_loop(const topology *t, const uint32_t *loop, size_t n, float length)
{
    if (n < 12 || !(length > 0.0f)) return false;
    geomlib_vec3 origin = t->at[loop[0]];
    geomlib_vec3 area = {0, 0, 0};
    for (size_t i = 1; i + 1 < n; ++i) {
        geomlib_vec3 a = geomlib_vec3_sub(t->at[loop[i]], origin);
        geomlib_vec3 b = geomlib_vec3_sub(t->at[loop[i + 1]], origin);
        area = geomlib_vec3_add(area, geomlib_vec3_cross(a, b));
    }
    return 6.283185307179586 * geomlib_vec3_length(area) >= 0.85 * length * length;
}

/* The loop, its moved rims and both caps stay within the one-ring. */
static bool protected_loop(const topology *t, const uint32_t *loop, size_t n, const geomlib_tunnel_params *p)
{
    if (!p->protected_region_count) return false;
    geomlib_aabb bounds = geomlib_aabb_empty();
    for (size_t i = 0; i < n; ++i) {
        uint32_t v = loop[i];
        for (uint32_t j = t->start[v]; j < t->start[v + 1]; ++j) {
            uint32_t face = t->around[j] / 3;
            for (uint32_t k = 0; k < 3; ++k)
                bounds = geomlib_aabb_expand(bounds, t->at[t->v[3 * face + k]]);
        }
    }
    for (size_t b = 0; b < p->protected_region_count; ++b) {
        geomlib_aabb box = p->protected_regions[b];
        if (!geomlib_aabb_intersects(bounds, box)) continue;
        for (size_t i = 0; i < n; ++i) {
            uint32_t v = loop[i];
            for (uint32_t j = t->start[v]; j < t->start[v + 1]; ++j) {
                uint32_t face = t->around[j] / 3;
                geomlib_vec3 a = t->at[t->v[3 * face]], c = t->at[t->v[3 * face + 1]],
                             d = t->at[t->v[3 * face + 2]];
                if (geomlib_triangle_aabb_overlap(a, c, d, box.min, box.max)) return true;
            }
        }
    }
    return false;
}

static int run_round(state *st, const geomlib_tunnel_params *p, unsigned threads, geomlib_tunnel_stats *stats,
                     bool *more)
{
    geomlib_trimesh *m = &st->mesh, next;
    topology t;
    searcher *s = NULL;
    search_job j;
    candidate *list = NULL;
    uint32_t *loops = NULL, *owner = NULL, *fresh = NULL;
    uint8_t *taken = NULL, used[64 * WORDS] = {0};
    label basis[64 * WORDS];
    cut *cuts = NULL;
    float *longest = NULL;
    size_t found = 0, chosen = 0, loop_vertices = 0, fresh_count = 0;
    int rc;
    *more = false;
    memset(&j, 0, sizeof(j));
    memset(&next, 0, sizeof(next));
    rc = topology_build(m, &t);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = topology_label(&t);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (!stats->rounds) stats->before = t.loops / 2;
    if (!t.loops) goto done;
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    s = (searcher *)calloc(threads, sizeof(searcher));
    j.length = (float *)malloc((st->seeds + 1) * sizeof(float));
    j.failed = (uint8_t *)calloc(threads, 1);
    list = (candidate *)malloc((st->seeds + 1) * sizeof(candidate));
    loops = (uint32_t *)malloc(BATCH * LONGEST_LOOP * sizeof(uint32_t));
    cuts = (cut *)calloc(BATCH, sizeof(cut));
    longest = (float *)malloc(BATCH * sizeof(float));
    taken = (uint8_t *)calloc(m->vertex_count + 1, 1);
    if (!s || !j.length || !j.failed || !list || !loops || !cuts || !longest || !taken) goto done;
    for (unsigned i = 0; i < threads; ++i) if (!searcher_init(&s[i], m->vertex_count)) goto done;
    rc = drop_plain_seeds(&t, s, threads, st->banned, p->max_length, st->seed, &st->seeds);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    j.t = &t;
    j.seed = st->seed;
    j.banned = st->banned;
    j.limit = p->max_length;
    j.s = s;
    geomlib_parallel_for(st->seeds, 64, threads, search_range, &j);
    for (unsigned i = 0; i < threads; ++i) if (j.failed[i]) goto done;
    for (size_t i = 0; i < st->seeds; ++i)
        if (j.length[i] != INFINITY) {
            list[found].length = j.length[i];
            list[found++].seed = st->seed[i];
        }
    qsort(list, found, sizeof(candidate), cmp_candidate);
    for (size_t i = 0; i < found && chosen < BATCH; ++i) {
        uint32_t edge, *loop = &loops[loop_vertices];
        label sum;
        float length;
        size_t n;
        bool free_way = true;
        if (taken[list[i].seed]) continue;
        if (search(&t, &s[0], st->banned, list[i].seed, p->max_length, &edge) < 0.0f) goto done;
        n = edge == NONE ? 0 : read_loop(&t, &s[0], edge, loop, &sum, &length);
        search_end(&s[0]);
        for (size_t k = 0; k < n; ++k) free_way = free_way && !taken[loop[k]];
        if (n < 3 || !free_way || !independent(basis, used, sum)) continue;
        for (size_t k = 0; k < n; ++k)
            for (uint32_t c = t.start[loop[k]]; c < t.start[loop[k] + 1]; ++c)
                for (uint32_t f = t.around[c] / 3, q = 0; q < 3; ++q) taken[t.v[3 * f + q]] = 1;
        /* Reserve the shortest representative in the basis and its one-ring
         * even when protected, so a detour cannot cut the same handle. */
        if (protected_loop(&t, loop, n, p) ||
            (p->preserve_regular && regular_loop(&t, loop, n, length))) continue;
        cuts[chosen].first = (uint32_t)loop_vertices;
        cuts[chosen].count = (uint32_t)n;
        longest[chosen++] = length;
        loop_vertices += n;
    }
    /* Cut all, look for faces that cross, and leave out the cuts they belong to. */
    for (;;) {
        size_t bad = 0;
        uint8_t hit[BATCH] = {0};
        rc = copy_mesh(m, &next);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        for (size_t i = 0; i < chosen; ++i) {
            bool ok;
            if (!cuts[i].count) continue;
            cuts[i].first_face = (uint32_t)next.triangle_count;
            rc = cut_loop(&t, &next, &loops[cuts[i].first], cuts[i].count, PULL[cuts[i].tries], &ok);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
            cuts[i].faces = (uint32_t)next.triangle_count - cuts[i].first_face;
            if (ok) continue;
            for (uint32_t k = 0; k < cuts[i].count; ++k) st->banned[loops[cuts[i].first + k]] = 1;
            cuts[i].count = 0;
            stats->blocked++;
        }
        free(owner);
        owner = (uint32_t *)malloc((next.triangle_count + 1) * sizeof(uint32_t));
        if (!owner) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        memset(owner, 0xff, next.triangle_count * sizeof(uint32_t));
        for (size_t i = 0; i < chosen; ++i) {
            for (uint32_t k = 0; k < cuts[i].count; ++k) {
                uint32_t v = loops[cuts[i].first + k];
                for (uint32_t c = t.start[v]; c < t.start[v + 1]; ++c) owner[t.around[c] / 3] = (uint32_t)i;
            }
            for (uint32_t f = 0; cuts[i].count && f < cuts[i].faces; ++f) owner[cuts[i].first_face + f] = (uint32_t)i;
        }
        rc = find_crossed(&next, owner, chosen, hit);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        for (size_t o = 0; o < chosen; ++o) {
            if (!hit[o] || !cuts[o].count) continue;
            ++bad;
            if (++cuts[o].tries < TRIES) continue;
            for (uint32_t k = 0; k < cuts[o].count; ++k) st->banned[loops[cuts[o].first + k]] = 1;
            cuts[o].count = 0;
            stats->blocked++;
        }
        if (!bad) break;
        geomlib_trimesh_free(&next);
        memset(&next, 0, sizeof(next));
    }
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    {
        size_t cut_count = 0, old = m->vertex_count;
        uint8_t *grown = (uint8_t *)realloc(st->banned, next.vertex_count + 1);
        if (!grown) goto done;
        st->banned = grown;
        memset(grown + old, 0, next.vertex_count + 1 - old);
        memset(taken, 0, old);
        fresh = (uint32_t *)malloc((next.vertex_count + 1) * sizeof(uint32_t));
        if (!fresh) goto done;
        for (size_t i = 0; i < found; ++i) taken[list[i].seed] = 1;
        for (size_t i = 0; i < chosen; ++i) {
            if (!cuts[i].count) continue;
            ++cut_count;
            stats->longest = fmaxf(stats->longest, longest[i]);
            for (uint32_t k = 0; k < cuts[i].count; ++k) taken[loops[cuts[i].first + k]] = 1;
        }
        for (size_t v = 0; v < next.vertex_count; ++v) if (v >= old || taken[v]) fresh[fresh_count++] = (uint32_t)v;
        stats->removed += cut_count;
        /* Blocked places are avoided from now on, so look again as long as anything happens. */
        *more = found && chosen;
    }
    free(st->seed);
    st->seed = fresh;
    st->seeds = fresh_count;
    fresh = NULL;
    geomlib_trimesh_free(m);
    *m = next;
    memset(&next, 0, sizeof(next));
    rc = GEOMLIB_MESH_SUCCESS;
done:
    stats->rounds++;
    for (unsigned i = 0; s && i < threads; ++i) searcher_free(&s[i]);
    free(s); free(j.length); free(j.failed); free(list); free(loops); free(cuts); free(longest); free(taken);
    free(owner); free(fresh);
    topology_free(&t);
    geomlib_trimesh_free(&next);
    return rc;
}

int geomlib_remove_tunnels(geomlib_trimesh *mesh, const geomlib_tunnel_params *params,
                           geomlib_tunnel_stats *stats)
{
    geomlib_tunnel_stats local;
    state st;
    bool more = true;
    unsigned threads;
    int rc;
    if (!stats) stats = &local;
    memset(stats, 0, sizeof(*stats));
    memset(&st, 0, sizeof(st));
    if (!mesh || !mesh->vertices || !mesh->indices || !params || !(params->max_length > 0.0f) ||
        !isfinite(params->max_length) || mesh->triangle_count > UINT32_MAX / 6)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (params->protected_region_count && !params->protected_regions) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < params->protected_region_count; ++i) {
        geomlib_aabb b = params->protected_regions[i];
        if (!isfinite(b.min.x) || !isfinite(b.min.y) || !isfinite(b.min.z) ||
            !isfinite(b.max.x) || !isfinite(b.max.y) || !isfinite(b.max.z) ||
            b.min.x > b.max.x || b.min.y > b.max.y || b.min.z > b.max.z)
            return GEOMLIB_MESH_ERROR_INVALID;
    }
    threads = geomlib_parallel_hardware_threads();
    if (params->num_threads && params->num_threads < threads) threads = params->num_threads;
    rc = copy_mesh(mesh, &st.mesh);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    st.seeds = mesh->vertex_count;
    st.seed = (uint32_t *)malloc((st.seeds + 1) * sizeof(uint32_t));
    st.banned = (uint8_t *)calloc(st.seeds + 1, 1);
    if (!st.seed || !st.banned) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (size_t i = 0; i < st.seeds; ++i) st.seed[i] = (uint32_t)i;
    while (more && stats->rounds < MOST_ROUNDS) {
        rc = run_round(&st, params, threads, stats, &more);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    if (stats->removed) {
        geomlib_trimesh swap = *mesh;
        *mesh = st.mesh;
        st.mesh = swap;
    }
done:
    geomlib_trimesh_free(&st.mesh);
    free(st.seed); free(st.banned);
    return rc;
}
