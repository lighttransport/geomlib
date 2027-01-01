/*
 * geomlib - Scanned points and Gaussian splats made ready for surface reconstruction (see
 * geomlib_point_prepare.h and docs/contracts/point_prepare.md)
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_point_prepare.h"
#include "geomlib/geomlib_kdtree.h"
#include "geomlib/geomlib_normal_orient.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_pca.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MAX_NEIGHBORS 64
#define MAX_POINTS ((size_t)1 << 28)

geomlib_prepare_params geomlib_prepare_params_default(void)
{
    geomlib_prepare_params p;
    memset(&p, 0, sizeof(p));
    p.normals = GEOMLIB_POINT_NORMALS_AUTO;
    p.neighbors = 16;
    p.outlier = 3.0f;
    p.min_group = 0.01f;
    return p;
}

geomlib_splat_params geomlib_splat_params_default(void)
{
    geomlib_splat_params p;
    memset(&p, 0, sizeof(p));
    p.min_opacity = 0.1f;
    p.max_size = 0.1f;
    p.min_width = 0.05f;
    p.density = 4.0f;
    return p;
}

static bool finite3(geomlib_vec3 p) { return isfinite(p.x) && isfinite(p.y) && isfinite(p.z); }

static geomlib_vec3 unit_or_zero(geomlib_vec3 n)
{
    float l = geomlib_vec3_length(n);
    return l > 1e-20f && isfinite(l) ? geomlib_vec3_mul(n, 1.0f / l) : geomlib_vec3_create(0, 0, 0);
}

static int cmp_float(const void *a, const void *b)
{
    float x = *(const float *)a, y = *(const float *)b;
    return x < y ? -1 : x > y;
}

/* ----------------------------------------------------------- neighbors */

/* The k nearest neighbors of every point, without the point itself */
typedef struct {
    const geomlib_vec3 *points;
    geomlib_kdtree *tree;
    size_t k;
    uint32_t *index;
    float *spacing;
} near_job;

static void near_range(size_t begin, size_t end, unsigned worker, void *user)
{
    near_job *j = (near_job *)user;
    uint32_t found[MAX_NEIGHBORS + 1];
    float distance[MAX_NEIGHBORS + 1];
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        size_t got = geomlib_kdtree_knn(j->tree, j->points[i], j->k + 1, found, distance), n = 0;
        double sum = 0.0;
        for (size_t m = 0; m < got && n < j->k; ++m) {
            geomlib_vec3 d;
            if (found[m] == i) continue;
            d = geomlib_vec3_sub(j->points[found[m]], j->points[i]);
            sum += (double)d.x * d.x + (double)d.y * d.y + (double)d.z * d.z;
            if (j->index) j->index[i * j->k + n] = found[m];
            ++n;
        }
        j->spacing[i] = n ? (float)sqrt(sum / (double)n) : 0.0f;
    }
}

/* k must be less than count. */
static int find_near(const geomlib_vec3 *points, size_t count, size_t k, unsigned threads,
                     uint32_t *index, float *spacing)
{
    near_job j;
    j.points = points;
    j.k = k;
    j.index = index;
    j.spacing = spacing;
    j.tree = geomlib_kdtree_build(points, count);
    if (!j.tree) return GEOMLIB_MESH_ERROR_MEMORY;
    geomlib_parallel_for(count, 512, threads, near_range, &j);
    geomlib_kdtree_free(j.tree);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_point_spacing(const geomlib_vec3 *points, size_t count, int k, unsigned num_threads,
                          float *out)
{
    if (!points || !out || count < 2 || count > MAX_POINTS || k < 1 || k > MAX_NEIGHBORS)
        return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < count; ++i) if (!finite3(points[i])) return GEOMLIB_MESH_ERROR_INVALID;
    return find_near(points, count, (size_t)k < count ? (size_t)k : count - 1, num_threads, NULL, out);
}

/* ------------------------------------------------------------- outliers */

typedef struct {
    const geomlib_vec3 *points;
    size_t k;
    const uint32_t *index;
    const float *spacing;
    float limit;
    uint8_t *drop;
} outlier_job;

/* Far off the plane of its neighbors, which themselves lie close to it? */
static bool off_plane(const outlier_job *j, size_t i)
{
    geomlib_vec3 around[MAX_NEIGHBORS];
    geomlib_pca_result r;
    double d;
    for (size_t m = 0; m < j->k; ++m)
        around[m] = geomlib_vec3_sub(j->points[j->index[i * j->k + m]], j->points[i]);
    if (geomlib_compute_pca(around, j->k, &r) != 0) return false;
    d = fabs((double)geomlib_vec3_dot(r.mean, unit_or_zero(r.eigenvectors[2])));
    return d > 0.7 * j->spacing[i] && d * d > (double)j->limit * j->limit * fmax(r.eigenvalues[2], 0.0);
}

static void outlier_range(size_t begin, size_t end, unsigned worker, void *user)
{
    outlier_job *j = (outlier_job *)user;
    float around[MAX_NEIGHBORS];
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        for (size_t m = 0; m < j->k; ++m) around[m] = j->spacing[j->index[i * j->k + m]];
        qsort(around, j->k, sizeof(float), cmp_float);
        j->drop[i] = j->spacing[i] > j->limit * around[j->k / 4] || off_plane(j, i);
    }
}

/* Are the neighbors of a point spread in all directions? */
static bool fills_space(const geomlib_vec3 *points, size_t k, const uint32_t *index, size_t i)
{
    geomlib_vec3 around[MAX_NEIGHBORS];
    geomlib_pca_result r;
    for (size_t m = 0; m < k; ++m) around[m] = geomlib_vec3_sub(points[index[i * k + m]], points[i]);
    return geomlib_compute_pca(around, k, &r) == 0 && r.eigenvalues[2] > 0.1 * r.eigenvalues[0];
}

static uint32_t find_root(uint32_t *up, uint32_t i)
{
    while (up[i] != i) i = up[i] = up[up[i]];
    return i;
}

static int mark_small_groups(const geomlib_vec3 *points, size_t count, size_t k, const uint32_t *index,
                             const float *spacing, float share, uint8_t *drop)
{
    uint32_t *up = (uint32_t *)malloc(count * sizeof(uint32_t));
    uint32_t *size = (uint32_t *)calloc(count, sizeof(uint32_t));
    uint32_t most = 0;
    if (!up || !size) { free(up); free(size); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (size_t i = 0; i < count; ++i) up[i] = (uint32_t)i;
    for (size_t i = 0; i < count; ++i)
        for (size_t m = 0; m < k; ++m) {
            uint32_t o = index[i * k + m], a, b;
            float reach = 3.0f * fminf(spacing[i], spacing[o]);
            if (geomlib_vec3_length(geomlib_vec3_sub(points[i], points[o])) > reach) continue;
            a = find_root(up, (uint32_t)i);
            b = find_root(up, o);
            if (a < b) up[b] = a; else up[a] = b;
        }
    for (size_t i = 0; i < count; ++i) {
        uint32_t r = find_root(up, (uint32_t)i);
        if (++size[r] > most) most = size[r];
    }
    for (size_t i = 0; i < count; ++i) {
        uint32_t n = size[find_root(up, (uint32_t)i)];
        drop[i] = n < most && (double)n < (double)share * (double)count;
    }
    /* Outliers can link up among themselves. They are far apart and fill space. */
    {
        double *mean = (double *)calloc(count, sizeof(double));
        uint32_t *thick = (uint32_t *)calloc(count, sizeof(uint32_t)), main_group = 0;
        if (!mean || !thick) {
            free(mean); free(thick); free(up); free(size);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (size_t i = 0; i < count; ++i) mean[up[i]] += log(fmax(spacing[i], 1e-30));
        for (size_t i = 0; i < count; ++i) if (up[i] == i && size[i] == most) { main_group = (uint32_t)i; break; }
        for (size_t i = 0; i < count; ++i)
            if (size[up[i]] < most && !drop[i]) thick[up[i]] += fills_space(points, k, index, i);
        for (size_t i = 0; i < count; ++i) {
            uint32_t r = up[i];
            if (size[r] < most && 2 * thick[r] > size[r] &&
                mean[r] / size[r] > mean[main_group] / most + log(3.0)) drop[i] = 1;
        }
        free(mean); free(thick);
    }
    free(up); free(size);
    return GEOMLIB_MESH_SUCCESS;
}

/* -------------------------------------------------------------- normals */

typedef struct {
    const geomlib_vec3 *points;
    size_t k;
    const uint32_t *index;
    geomlib_vec3 *normals;
    float *scatter;      /* off the plane, over the size of the neighborhood */
    float *off;          /* the same as a length */
} normal_job;

static void normal_range(size_t begin, size_t end, unsigned worker, void *user)
{
    normal_job *j = (normal_job *)user;
    geomlib_vec3 around[MAX_NEIGHBORS + 1];
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        geomlib_pca_result r;
        /* Relative to the point, so that far from the origin no digits are lost */
        around[0] = geomlib_vec3_create(0, 0, 0);
        for (size_t m = 0; m < j->k; ++m)
            around[m + 1] = geomlib_vec3_sub(j->points[j->index[i * j->k + m]], j->points[i]);
        j->normals[i] = geomlib_vec3_create(0, 0, 0);
        j->scatter[i] = j->off[i] = 0.0f;
        if (geomlib_compute_pca(around, j->k + 1, &r) != 0 || !(r.eigenvalues[0] > 0.0)) continue;
        j->off[i] = (float)sqrt(fmax(r.eigenvalues[2], 0.0));
        j->scatter[i] = (float)sqrt(fmax(r.eigenvalues[2], 0.0) / r.eigenvalues[0]);
        if (r.eigenvalues[1] > 1e-6 * r.eigenvalues[0]) j->normals[i] = unit_or_zero(r.eigenvectors[2]);
    }
}

/* ---------------------------------------------------------------- signs */

#define ASKED 256   /* points of a group where the winding number is looked at */

typedef struct {
    const geomlib_vec3 *points, *normals;
    const float *spacing;
    const uint32_t *member;
    size_t count, step;
    double *share, *size;    /* per member: its part of the winding numbers, and without signs */
} winding_job;

/* What each point adds to the winding numbers just behind and in front of the places asked
 * about. Across a surface that faces out they are 1 and 0, else 0 and -1, so their sum tells.
 * The pull of points right next to such a place is bounded. */
static void winding_range(size_t begin, size_t end, unsigned worker, void *user)
{
    winding_job *j = (winding_job *)user;
    (void)worker;
    for (size_t m = begin; m < end; ++m) {
        uint32_t o = j->member[m];
        double area = (double)j->spacing[o] * j->spacing[o], sum = 0.0, size = 0.0;
        for (size_t s = 0; s < j->count; s += j->step) {
            uint32_t i = j->member[s];
            geomlib_vec3 off = geomlib_vec3_mul(j->normals[i], j->spacing[i]);
            double both = 0.0;
            for (int side = 0; side < 2; ++side) {
                geomlib_vec3 q = side ? geomlib_vec3_add(j->points[i], off) : geomlib_vec3_sub(j->points[i], off);
                geomlib_vec3 d = geomlib_vec3_sub(j->points[o], q);
                double r = (double)d.x * d.x + (double)d.y * d.y + (double)d.z * d.z + 0.25 * area;
                if (r > 0.0) both += area * geomlib_vec3_dot(d, j->normals[o]) / (r * sqrt(r));
            }
            sum += both;
            size += fabs(both);
        }
        j->share[m] = sum;
        j->size[m] = size;
    }
}

/* How well the signs of two neighbors fit, from -2 to 2. The normal mirrored at the middle
 * between them takes care of rims, the plain one of noise; opposite walls come out near 0. */
static float fit_of(const geomlib_vec3 *points, uint32_t a, uint32_t b, geomlib_vec3 na, geomlib_vec3 nb)
{
    geomlib_vec3 d = geomlib_vec3_sub(points[b], points[a]);
    float r = geomlib_vec3_dot(d, d), along = r > 0.0f ? 2.0f * geomlib_vec3_dot(d, na) / r : 0.0f;
    return 2.0f * geomlib_vec3_dot(na, nb) - along * geomlib_vec3_dot(d, nb);
}

typedef struct { float fit; uint32_t from, to; } link;

/* Best fit first, then a fixed order */
static bool link_before(link a, link b)
{
    float fa = fabsf(a.fit), fb = fabsf(b.fit);
    if (fa != fb) return fa > fb;
    return a.to != b.to ? a.to < b.to : a.from < b.from;
}

typedef struct { link *item; size_t count, room; } heap;

static bool heap_push(heap *h, link l)
{
    size_t at = h->count;
    if (h->count == h->room) {
        size_t room = h->room ? 2 * h->room : 1024;
        link *item = (link *)realloc(h->item, room * sizeof(link));
        if (!item) return false;
        h->item = item;
        h->room = room;
    }
    h->count++;
    for (; at && link_before(l, h->item[(at - 1) / 2]); at = (at - 1) / 2) h->item[at] = h->item[(at - 1) / 2];
    h->item[at] = l;
    return true;
}

static link heap_pop(heap *h)
{
    link top = h->item[0], last = h->item[--h->count];
    size_t at = 0;
    for (;;) {
        size_t c = 2 * at + 1;
        if (c >= h->count) break;
        if (c + 1 < h->count && link_before(h->item[c + 1], h->item[c])) ++c;
        if (!link_before(h->item[c], last)) break;
        h->item[at] = h->item[c];
        at = c;
    }
    if (h->count) h->item[at] = last;
    return top;
}

#define SURE 0.8   /* of the places asked about lie on the same side, by their weight */

/* Turn every group of linked points so that it faces out. Within a group, signs that spread
 * from neighbor to neighbor can go wrong along a rim. So spread them again from the points that
 * have nearly all of the group on one side, and keep that if neighbors then fit better. On
 * open scans with hills and pits they do not. */
static int face_out(const geomlib_vec3 *points, geomlib_vec3 *normals, size_t count, size_t k, size_t links,
                    const uint32_t *index, const float *spacing, unsigned threads,
                    const geomlib_vec3 *viewpoint, const geomlib_vec3 *origins)
{
    uint32_t *up = (uint32_t *)malloc(count * sizeof(uint32_t));
    uint32_t *start = (uint32_t *)calloc(count + 1, sizeof(uint32_t));
    uint32_t *member = (uint32_t *)malloc(count * sizeof(uint32_t));
    uint32_t *near = (uint32_t *)calloc(count + 1, sizeof(uint32_t)), *back = NULL;
    double *share = (double *)malloc(count * sizeof(double)), *size = (double *)malloc(count * sizeof(double));
    geomlib_vec3 *other = (geomlib_vec3 *)malloc(count * sizeof(geomlib_vec3));
    uint8_t *done_with = (uint8_t *)calloc(count, 1);
    heap h = {NULL, 0, 0};
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    back = (uint32_t *)malloc(count * links * sizeof(uint32_t));
    if (!up || !start || !member || !near || !back || !share || !size || !other || !done_with) goto done;
    for (size_t i = 0; i < count; ++i) up[i] = (uint32_t)i;
    for (size_t i = 0; i < count; ++i)
        for (size_t m = 0; m < links; ++m) {
            uint32_t a = find_root(up, (uint32_t)i), b = find_root(up, index[i * k + m]);
            if (a < b) up[b] = a; else up[a] = b;
            near[index[i * k + m] + 1]++;
        }
    /* Who has a point among its neighbors: near[i] is the end of the list of i once filled. */
    for (size_t i = 0; i < count; ++i) near[i + 1] += near[i];
    for (size_t i = 0; i < count; ++i)
        for (size_t m = 0; m < links; ++m) back[near[index[i * k + m]]++] = (uint32_t)i;
    for (size_t i = 0; i < count; ++i) start[find_root(up, (uint32_t)i) + 1]++;
    for (size_t i = 0; i < count; ++i) start[i + 1] += start[i];
    for (size_t i = 0; i < count; ++i) member[start[up[i]]++] = (uint32_t)i;
    /* start[r] is now the end of group r, and the end of the one before is its begin. */
    for (size_t r = 0, begin = 0; r < count; begin = start[r++]) {
        winding_job j;
        double sum = 0.0, before = 0.0, after = 0.0;
        const uint32_t *own = member + begin;
        if (start[r] == begin) continue;
        j.points = points; j.normals = normals; j.spacing = spacing;
        j.member = own;
        j.count = start[r] - begin;
        j.step = (j.count + ASKED - 1) / ASKED;
        j.share = share;
        j.size = size;
        geomlib_parallel_for(j.count, 256, j.count > 1000 ? threads : 1, winding_range, &j);
        for (size_t m = 0; m < j.count; ++m) sum += share[m];
        for (size_t m = 0; m < j.count; ++m) {
            uint32_t i = own[m];
            if (sum < 0.0) { normals[i] = geomlib_vec3_mul(normals[i], -1.0f); share[m] = -share[m]; }
            other[i] = normals[i];
            if (fabs(share[m]) <= SURE * size[m]) continue;
            if (share[m] < 0.0) other[i] = geomlib_vec3_mul(normals[i], -1.0f);
            done_with[i] = 1;
        }
        for (size_t m = 0; m < j.count; ++m) {
            uint32_t i = own[m];
            size_t first = i ? near[i - 1] : 0;
            if (!done_with[i]) continue;
            for (size_t n = 0; n < links + near[i] - first; ++n) {
                link l = {0.0f, i, n < links ? index[i * k + n] : back[first + n - links]};
                if (done_with[l.to]) continue;
                l.fit = fit_of(points, i, l.to, other[i], other[l.to]);
                if (!heap_push(&h, l)) goto done;
            }
        }
        while (h.count) {
            link l = heap_pop(&h);
            uint32_t i = l.to;
            size_t first = i ? near[i - 1] : 0;
            if (done_with[i]) continue;
            done_with[i] = 1;
            if (l.fit < 0.0f) other[i] = geomlib_vec3_mul(other[i], -1.0f);
            for (size_t n = 0; n < links + near[i] - first; ++n) {
                link next = {0.0f, i, n < links ? index[i * k + n] : back[first + n - links]};
                if (done_with[next.to]) continue;
                next.fit = fit_of(points, i, next.to, other[i], other[next.to]);
                if (!heap_push(&h, next)) goto done;
            }
        }
        for (size_t m = 0; m < j.count; ++m)
            for (size_t n = 0; n < links; ++n) {
                uint32_t i = own[m], o = index[i * k + n];
                before += fmaxf(0.0f, -fit_of(points, i, o, normals[i], normals[o]));
                after += fmaxf(0.0f, -fit_of(points, i, o, other[i], other[o]));
            }
        if (after < before)
            for (size_t m = 0; m < j.count; ++m) normals[own[m]] = other[own[m]];
        double vote = 0.0;
        if (viewpoint || origins) {
            /* Decide one sign for the whole patch, including grazing edges. */
            for (size_t m = 0; m < j.count; ++m) {
                uint32_t i = own[m];
                geomlib_vec3 origin = origins ? origins[i] : *viewpoint;
                geomlib_vec3 direction = unit_or_zero(geomlib_vec3_sub(origin, points[i]));
                vote += geomlib_vec3_dot(normals[i], direction);
            }
        } else {
            /* A closed surface has zero vector area. For a strongly aligned
             * sheet use the positive dominant axis, with Z then Y winning ties. */
            double x = 0.0, y = 0.0, z = 0.0, area = 0.0;
            for (size_t m = 0; m < j.count; ++m) {
                uint32_t i = own[m];
                double w = (double)spacing[i] * spacing[i];
                x += w * normals[i].x;
                y += w * normals[i].y;
                z += w * normals[i].z;
                area += w;
            }
            if (x * x + y * y + z * z > 0.75 * 0.75 * area * area) {
                vote = fabs(y) > fabs(z) ? y : z;
                if (fabs(x) > fabs(vote)) vote = x;
            }
        }
        if (vote < 0.0)
            for (size_t m = 0; m < j.count; ++m) {
                uint32_t i = own[m];
                normals[i] = geomlib_vec3_mul(normals[i], -1.0f);
            }
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(up); free(start); free(member); free(near); free(back);
    free(share); free(size); free(other); free(done_with); free(h.item);
    return rc;
}

static int spread_signs(const geomlib_vec3 *points, geomlib_vec3 *normals, size_t count, size_t k,
                        const uint32_t *index, const float *spacing, unsigned threads,
                        const geomlib_vec3 *viewpoint, const geomlib_vec3 *origins)
{
    geomlib_normal_orient_params o = geomlib_normal_orient_params_default();
    o.use_emst = false;
    o.global_refine = false;
    if (o.k > k) o.k = (uint32_t)k;
    if (geomlib_normal_orient(points, normals, count, &o, NULL) != GEOMLIB_NORMAL_ORIENT_SUCCESS)
        return GEOMLIB_MESH_ERROR_MEMORY;
    return face_out(points, normals, count, k, o.k, index, spacing, threads, viewpoint, origins);
}

/* ------------------------------------------------------------ estimates */

/* How far the neighbors of each point lie off its plane, for normals that were given */
static void off_range(size_t begin, size_t end, unsigned worker, void *user)
{
    normal_job *j = (normal_job *)user;
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        double sum = 0.0;
        for (size_t m = 0; m < j->k; ++m) {
            double d = geomlib_vec3_dot(j->normals[i], geomlib_vec3_sub(j->points[j->index[i * j->k + m]], j->points[i]));
            sum += d * d;
        }
        j->off[i] = (float)sqrt(0.5 * sum / (double)j->k);
    }
}

typedef struct {
    const geomlib_vec3 *points, *from, *from_normals;
    geomlib_kdtree *tree;
    geomlib_vec3 *normals;
    bool signs;          /* only turn the normals that are there */
} hand_job;

/* The mean normal of the nearest points of the coarse cloud, close ones first */
static void hand_range(size_t begin, size_t end, unsigned worker, void *user)
{
    hand_job *j = (hand_job *)user;
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        uint32_t found[4];
        float distance[4], base = 0.0f;
        size_t got = geomlib_kdtree_knn(j->tree, j->points[i], 4, found, distance);
        geomlib_vec3 sum = {0, 0, 0}, first = got ? j->from_normals[found[0]] : sum;
        for (size_t m = 0; m < got; ++m)
            distance[m] = geomlib_vec3_length(geomlib_vec3_sub(j->points[i], j->from[found[m]]));
        for (size_t m = 0; m < got; ++m) base = fmaxf(base, distance[m]);
        for (size_t m = 0; m < got; ++m) {
            geomlib_vec3 n = j->from_normals[found[m]];
            /* Not from the other side of a thin wall */
            if (m && geomlib_vec3_dot(n, first) <= 0.0f) continue;
            sum = geomlib_vec3_add(sum, geomlib_vec3_mul(n, 1.0f / (distance[m] + 0.1f * base + 1e-30f)));
        }
        sum = unit_or_zero(sum);
        if (!(geomlib_vec3_length(sum) > 0.5f)) sum = first;
        if (!j->signs || !(geomlib_vec3_length(j->normals[i]) > 0.5f)) j->normals[i] = sum;
        else if (geomlib_vec3_dot(j->normals[i], sum) < 0.0f) j->normals[i] = geomlib_vec3_mul(j->normals[i], -1.0f);
    }
}

#define FLAT 0.45f      /* scatter at which a neighborhood still shows a surface */
#define MANY 250000    /* points for which signs come from a coarser cloud, to save time */

/* Normals from neighborhoods wide enough to look flat through the noise: while they do not, the
 * same is asked of a cloud averaged over cells of about four points. */
static int estimate_normals(const geomlib_vec3 *points, size_t count, size_t k, const uint32_t *index,
                            const float *spacing, unsigned threads, geomlib_vec3 *normals, float *noise,
                            const geomlib_vec3 *viewpoint, const geomlib_vec3 *origins)
{
    float *scatter = (float *)malloc(count * sizeof(float)), *off = (float *)malloc(count * sizeof(float));
    geomlib_pointcloud view, coarse;
    uint32_t *next_index = NULL;
    float *next_spacing = NULL, middle;
    geomlib_vec3 *next_normals = NULL, *next_origins = NULL;
    size_t n;
    bool flat;
    float own_noise;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&view, 0, sizeof(view));
    memset(&coarse, 0, sizeof(coarse));
    if (!scatter || !off) goto done;
    {
        normal_job j = {points, k, index, normals, scatter, off};
        geomlib_parallel_for(count, 256, threads, normal_range, &j);
    }
    qsort(scatter, count, sizeof(float), cmp_float);
    qsort(off, count, sizeof(float), cmp_float);
    flat = scatter[count / 2] <= FLAT;
    own_noise = off[count / 2];
    if ((flat && count < MANY) || count < 64 * k) {
        *noise = own_noise;
        rc = spread_signs(points, normals, count, k, index, spacing, threads, viewpoint, origins);
        goto done;
    }
    memcpy(scatter, spacing, count * sizeof(float));
    qsort(scatter, count, sizeof(float), cmp_float);
    middle = scatter[count / 2];
    free(scatter); scatter = NULL;
    free(off); off = NULL;
    view.points = (geomlib_vec3 *)(uintptr_t)points;
    view.point_count = view.point_capacity = count;
    /* Points are about sqrt(2 pi / k) spacings apart. */
    rc = geomlib_pointcloud_downsample(&view, 2.0f * middle * sqrtf(6.2831853f / (float)k), &coarse);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    n = coarse.point_count;
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (n <= k || n >= count) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
    next_index = (uint32_t *)malloc(n * k * sizeof(uint32_t));
    next_spacing = (float *)malloc(n * sizeof(float));
    next_normals = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
    if (!next_index || !next_spacing || !next_normals) goto done;
    if (origins) {
        geomlib_kdtree *tree;
        next_origins = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
        if (!next_origins) goto done;
        tree = geomlib_kdtree_build(points, count);
        if (!tree) goto done;
        for (size_t i = 0; i < n; ++i) {
            uint32_t found = 0;
            float distance = 0.0f;
            if (geomlib_kdtree_knn(tree, coarse.points[i], 1, &found, &distance) != 1) found = 0;
            next_origins[i] = origins[found];
        }
        geomlib_kdtree_free(tree);
    }
    rc = find_near(coarse.points, n, k, threads, next_index, next_spacing);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = estimate_normals(coarse.points, n, k, next_index, next_spacing, threads, next_normals, noise, viewpoint,
                          next_origins);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {
        hand_job j = {points, coarse.points, next_normals, geomlib_kdtree_build(coarse.points, n), normals, flat};
        if (!j.tree) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        geomlib_parallel_for(count, 512, threads, hand_range, &j);
        geomlib_kdtree_free(j.tree);
    }
    if (flat) *noise = own_noise;
done:
    free(scatter); free(off); free(next_index); free(next_spacing); free(next_normals); free(next_origins);
    geomlib_pointcloud_free(&coarse);
    return rc;
}

/* ------------------------------------------------------------------ all */

/* Keep the points that are not marked. `map` holds their indices in the first cloud. */
static size_t keep_points(geomlib_vec3 *points, uint32_t *map, size_t count, const uint8_t *drop)
{
    size_t w = 0;
    for (size_t i = 0; i < count; ++i) {
        if (drop[i]) continue;
        points[w] = points[i];
        map[w++] = map[i];
    }
    return w;
}

typedef struct { geomlib_vec3 p; uint32_t i; } place;

static int cmp_place(const void *pa, const void *pb)
{
    const place *a = (const place *)pa, *b = (const place *)pb;
    if (a->p.x != b->p.x) return a->p.x < b->p.x ? -1 : 1;
    if (a->p.y != b->p.y) return a->p.y < b->p.y ? -1 : 1;
    if (a->p.z != b->p.z) return a->p.z < b->p.z ? -1 : 1;
    return a->i < b->i ? -1 : a->i > b->i;
}

/* Mark points that are not finite or at the place of an earlier one. */
static int mark_repeated(const geomlib_vec3 *points, size_t count, uint8_t *drop)
{
    place *s = (place *)malloc(count * sizeof(*s));
    size_t n = 0;
    if (!s) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t i = 0; i < count; ++i) {
        drop[i] = 1;
        if (!finite3(points[i])) continue;
        s[n].p = points[i];
        s[n++].i = (uint32_t)i;
    }
    if (n) qsort(s, n, sizeof(*s), cmp_place);
    for (size_t i = 0; i < n; ++i)
        drop[s[i].i] = i && s[i].p.x == s[i - 1].p.x && s[i].p.y == s[i - 1].p.y && s[i].p.z == s[i - 1].p.z;
    free(s);
    return GEOMLIB_MESH_SUCCESS;
}

/* Drop outliers, then small and scattered groups. The neighbors are up to date afterwards. */
static int filter_points(geomlib_vec3 *points, uint32_t *map, size_t *count, size_t k, float outlier,
                         float min_group, unsigned threads, uint32_t *index, float *spacing, uint8_t *drop,
                         size_t *outliers, size_t *small)
{
    for (int round = 0;; ++round) {
        /* 0 and 1 look for outliers, 2 for groups, and 3 is the final search. */
        size_t was = *count;
        int rc;
        if (was <= k) return GEOMLIB_MESH_ERROR_INVALID;
        if (round < 2 && outlier <= 0.0f) continue;
        if (round == 2 && min_group <= 0.0f) continue;
        rc = find_near(points, was, k, threads, index, spacing);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
        if (round == 3) return rc;
        if (round < 2) {
            outlier_job j = {points, k, index, spacing, outlier, drop};
            geomlib_parallel_for(was, 512, threads, outlier_range, &j);
        } else {
            rc = mark_small_groups(points, was, k, index, spacing, min_group, drop);
            if (rc != GEOMLIB_MESH_SUCCESS) return rc;
        }
        *count = keep_points(points, map, was, drop);
        if (round < 2) *outliers += was - *count; else *small += was - *count;
        if (round == 2 && was == *count) return rc;
    }
}

int geomlib_prepare_points(const geomlib_pointcloud *cloud, const geomlib_prepare_params *params,
                           geomlib_pointcloud *out, uint32_t *kept, geomlib_prepare_stats *stats)
{
    geomlib_prepare_params p = params ? *params : geomlib_prepare_params_default();
    geomlib_prepare_stats local;
    geomlib_vec3 *points = NULL, *normals = NULL, *origins = NULL;
    uint32_t *map = NULL, *index = NULL;
    float *spacing = NULL;
    uint8_t *drop = NULL;
    size_t count, k, was;
    bool estimate;
    int rc;

    if (!stats) stats = &local;
    memset(stats, 0, sizeof(*stats));
    if (!out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (!cloud || !cloud->points || cloud->point_count < 4 || cloud->point_count > MAX_POINTS ||
        p.neighbors < 4 || p.neighbors > MAX_NEIGHBORS || !(p.outlier >= 0.0f) || !(p.min_group >= 0.0f) ||
        (p.viewpoint && !finite3(*p.viewpoint)) || (p.viewpoint && p.point_viewpoints) ||
        p.min_group > 1.0f || (p.normals == GEOMLIB_POINT_NORMALS_ORIENT && !cloud->normals))
        return GEOMLIB_MESH_ERROR_INVALID;
    if (p.point_viewpoints)
        for (size_t i = 0; i < cloud->point_count; ++i)
            if (!finite3(p.point_viewpoints[i])) return GEOMLIB_MESH_ERROR_INVALID;
    estimate = p.normals == GEOMLIB_POINT_NORMALS_ESTIMATE || !cloud->normals;
    count = cloud->point_count;
    k = (size_t)p.neighbors;

    rc = GEOMLIB_MESH_ERROR_MEMORY;
    points = (geomlib_vec3 *)malloc(count * sizeof(*points));
    normals = (geomlib_vec3 *)malloc(count * sizeof(*normals));
    map = (uint32_t *)malloc(count * sizeof(*map));
    drop = (uint8_t *)malloc(count);
    spacing = (float *)malloc(count * sizeof(float));
    if (count > SIZE_MAX / sizeof(uint32_t) / k) goto done;
    index = (uint32_t *)malloc(count * k * sizeof(uint32_t));
    if (!points || !normals || !map || !drop || !spacing || !index) goto done;
    memcpy(points, cloud->points, count * sizeof(*points));
    for (size_t i = 0; i < count; ++i) map[i] = (uint32_t)i;

    if ((rc = mark_repeated(points, count, drop)) != GEOMLIB_MESH_SUCCESS) goto done;
    was = count;
    count = keep_points(points, map, count, drop);
    stats->repeated = was - count;
    rc = filter_points(points, map, &count, k, p.outlier, p.min_group, p.num_threads, index, spacing, drop,
                       &stats->outliers, &stats->small_groups);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (p.point_viewpoints) {
        origins = (geomlib_vec3 *)malloc(count * sizeof(*origins));
        if (!origins) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (size_t i = 0; i < count; ++i) origins[i] = p.point_viewpoints[map[i]];
    }

    if (estimate) {
        rc = estimate_normals(points, count, k, index, spacing, p.num_threads, normals, &stats->noise, p.viewpoint,
                              origins);
    } else {
        for (size_t i = 0; i < count; ++i) normals[i] = unit_or_zero(cloud->normals[map[i]]);
        {
            normal_job j = {points, k, index, normals, NULL, (float *)malloc(count * sizeof(float))};
            if (!j.off) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            geomlib_parallel_for(count, 512, p.num_threads, off_range, &j);
            qsort(j.off, count, sizeof(float), cmp_float);
            stats->noise = j.off[count / 2];
            free(j.off);
        }
        if (p.normals == GEOMLIB_POINT_NORMALS_ORIENT)
            rc = spread_signs(points, normals, count, k, index, spacing, p.num_threads, p.viewpoint, origins);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {
        size_t pairs = 0, against = 0, near = k < 6 ? k : 6;
        for (size_t i = 0; i < count; ++i)
            for (size_t m = 0; m < near; ++m) {
                float d = geomlib_vec3_dot(normals[i], normals[index[i * k + m]]);
                pairs += fabsf(d) > 0.5f;
                against += d < -0.5f;
            }
        stats->disagreement = pairs ? (float)((double)against / (double)pairs) : 0.0f;
    }

    if ((rc = geomlib_pointcloud_init(out, count)) != GEOMLIB_MESH_SUCCESS) goto done;
    for (size_t i = 0; i < count; ++i) {
        float c = cloud->confidences ? cloud->confidences[map[i]] : 1.0f;
        if (!isfinite(c) || c < 0.0f) c = 0.0f;
        geomlib_pointcloud_add_point(out, points[i], &normals[i], c);
        if (kept) kept[i] = map[i];
    }
    if (out->point_count != count || !out->normals) {
        geomlib_pointcloud_free(out);
        memset(out, 0, sizeof(*out));
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    qsort(spacing, count, sizeof(float), cmp_float);
    stats->spacing = spacing[count / 2];
done:
    free(points); free(normals); free(origins); free(map); free(index); free(spacing); free(drop);
    return rc;
}

/* --------------------------------------------------------------- splats */

typedef struct {
    uint32_t from;
    geomlib_vec3 center, axis[2], normal;   /* the axes with their lengths */
    float opacity, flat, area;
} splat;

/* Columns of the rotation matrix of the quaternion w, x, y, z. False if it has no length. */
static bool splat_axes(const float *q, geomlib_vec3 axis[3])
{
    double w = q[0], x = q[1], y = q[2], z = q[3], l = w * w + x * x + y * y + z * z, s;
    if (!isfinite(l) || !(l > 0.0)) return false;
    s = 2.0 / l;
    axis[0] = geomlib_vec3_create((float)(1 - s * (y * y + z * z)), (float)(s * (x * y + w * z)),
                                  (float)(s * (x * z - w * y)));
    axis[1] = geomlib_vec3_create((float)(s * (x * y - w * z)), (float)(1 - s * (x * x + z * z)),
                                  (float)(s * (y * z + w * x)));
    axis[2] = geomlib_vec3_create((float)(s * (x * z + w * y)), (float)(s * (y * z - w * x)),
                                  (float)(1 - s * (x * x + y * y)));
    return true;
}

typedef struct {
    const splat *splats;
    size_t k;
    const uint32_t *index;
    geomlib_vec3 *normal;
    bool preserve_rims;
} smooth_job;

#define AXIS_COSINE 0.8660254f  /* 30 degrees, up to sign */

/* The main direction of the sum of n n^T, by a few steps of power iteration from the own one */
static void smooth_range(size_t begin, size_t end, unsigned worker, void *user)
{
    smooth_job *j = (smooth_job *)user;
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        geomlib_vec3 n = j->splats[i].normal;
        for (int step = 0; step < 4; ++step) {
            geomlib_vec3 sum = geomlib_vec3_mul(j->splats[i].normal,
                                                j->splats[i].flat * geomlib_vec3_dot(n, j->splats[i].normal));
            for (size_t m = 0; m < j->k; ++m) {
                const splat *o = &j->splats[j->index[i * j->k + m]];
                /* The signs are unknown. Keep axes within 30 degrees of the
                 * original one so the iteration cannot drift across a rim. */
                if (j->preserve_rims &&
                    fabsf(geomlib_vec3_dot(o->normal, j->splats[i].normal)) < AXIS_COSINE) continue;
                sum = geomlib_vec3_add(sum, geomlib_vec3_mul(o->normal, o->flat * geomlib_vec3_dot(n, o->normal)));
            }
            sum = unit_or_zero(sum);
            if (geomlib_vec3_length(sum) < 0.5f) break;
            n = sum;
        }
        j->normal[i] = n;
    }
}

/* Diagonal of the box around the middle 90 % of the centers along each axis */
static float scene_size(const float *positions, size_t count, float *scratch)
{
    double sum = 0.0;
    for (int k = 0; k < 3; ++k) {
        size_t n = 0, cut;
        double d;
        for (size_t i = 0; i < count; ++i)
            if (isfinite(positions[3 * i + k])) scratch[n++] = positions[3 * i + k];
        if (!n) return 0.0f;
        qsort(scratch, n, sizeof(float), cmp_float);
        cut = n / 20;
        d = (double)scratch[n - 1 - cut] - scratch[cut];
        sum += d * d;
    }
    return (float)sqrt(sum);
}

/* Floaters among the splats, by their centers and with the default limits */
static int filter_splats(splat *s, size_t *count, unsigned threads)
{
    geomlib_prepare_params p = geomlib_prepare_params_default();
    size_t n = *count, k = (size_t)p.neighbors, outliers = 0, small = 0;
    geomlib_vec3 *centers = (geomlib_vec3 *)malloc(n * sizeof(*centers));
    uint32_t *map = (uint32_t *)malloc(n * sizeof(*map)), *index = (uint32_t *)malloc(n * k * sizeof(*index));
    float *spacing = (float *)malloc(n * sizeof(*spacing));
    uint8_t *drop = (uint8_t *)malloc(n);
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!centers || !map || !index || !spacing || !drop) goto done;
    rc = GEOMLIB_MESH_SUCCESS;
    if (n < 4 * k) goto done;       /* too few to tell */
    for (size_t i = 0; i < n; ++i) {
        centers[i] = s[i].center;
        map[i] = (uint32_t)i;
    }
    rc = filter_points(centers, map, &n, k, p.outlier, p.min_group, threads, index, spacing, drop, &outliers, &small);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (size_t i = 0; i < n; ++i) s[i] = s[map[i]];
    *count = n;
done:
    free(centers); free(map); free(index); free(spacing); free(drop);
    return rc;
}

int geomlib_splats_to_points(const float *positions, const float *scales, const float *rotations,
                             const float *opacities, size_t count, const geomlib_splat_params *params,
                             geomlib_pointcloud *out, uint32_t **source)
{
    geomlib_splat_params p = params ? *params : geomlib_splat_params_default();
    splat *s = NULL;
    float *scratch = NULL, size, middle;
    uint32_t *index = NULL, *from = NULL;
    geomlib_vec3 *centers = NULL, *normals = NULL;
    size_t n = 0, total = 0, k;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (source) *source = NULL;
    if (!out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (!positions || !scales || !rotations || count < 4 || count > MAX_POINTS || !(p.min_opacity >= 0.0f) ||
        !(p.max_size > 0.0f) || !(p.min_width >= 0.0f) || !(p.density > 0.0f) || p.density > 64.0f)
        return GEOMLIB_MESH_ERROR_INVALID;
    s = (splat *)malloc(count * sizeof(*s));
    scratch = (float *)malloc(count * sizeof(float));
    if (!s || !scratch) goto done;
    size = scene_size(positions, count, scratch);
    for (size_t i = 0; i < count; ++i) {
        geomlib_vec3 axis[3];
        const float *l = scales + 3 * i;
        float o = opacities ? opacities[i] : 1.0f;
        int a = 0, b = 1, c = 2, t;
        s[n].center = geomlib_vec3_create(positions[3 * i], positions[3 * i + 1], positions[3 * i + 2]);
        if (!finite3(s[n].center) || !(o >= p.min_opacity) || !isfinite(o) || !splat_axes(rotations + 4 * i, axis))
            continue;
        if (!(l[0] > 0.0f) || !(l[1] > 0.0f) || !(l[2] > 0.0f)) continue;
        if (l[a] < l[b]) { t = a; a = b; b = t; }
        if (l[b] < l[c]) { t = b; b = c; c = t; }
        if (l[a] < l[b]) { t = a; a = b; b = t; }
        if (!(l[a] <= p.max_size * size) || l[b] < p.min_width * l[a]) continue;
        s[n].from = (uint32_t)i;
        s[n].axis[0] = geomlib_vec3_mul(axis[a], l[a]);
        s[n].axis[1] = geomlib_vec3_mul(axis[b], l[b]);
        s[n].normal = axis[c];
        s[n].opacity = o < 1.0f ? o : 1.0f;
        s[n].flat = fmaxf(1.0f - l[c] / l[b], 0.05f);
        s[n].area = l[a] * l[b] * s[n].opacity;
        scratch[n] = s[n].area;
        ++n;
    }
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (n < 4) goto done;
    qsort(scratch, n, sizeof(float), cmp_float);
    middle = scratch[n / 2];
    if (!(middle > 0.0f)) goto done;

    if ((rc = filter_splats(s, &n, p.num_threads)) != GEOMLIB_MESH_SUCCESS) goto done;
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    k = n > 8 ? 8 : n - 1;
    centers = (geomlib_vec3 *)malloc(n * sizeof(*centers));
    normals = (geomlib_vec3 *)malloc(n * sizeof(*normals));
    index = (uint32_t *)malloc(n * k * sizeof(uint32_t));
    if (!centers || !normals || !index) goto done;
    for (size_t i = 0; i < n; ++i) centers[i] = s[i].center;
    if ((rc = find_near(centers, n, k, p.num_threads, index, scratch)) != GEOMLIB_MESH_SUCCESS) goto done;
    {
        /* Noisy axes need the whole neighborhood to estimate a direction.
         * Reject sharp changes only when most neighbors already agree. */
        size_t aligned = 0;
        for (size_t i = 0; i < n; ++i)
            for (size_t m = 0; m < k; ++m)
                aligned += fabsf(geomlib_vec3_dot(s[i].normal, s[index[i * k + m]].normal)) >= AXIS_COSINE;
        smooth_job j = {s, k, index, normals, aligned >= 0.75 * (double)(n * k)};
        geomlib_parallel_for(n, 512, p.num_threads, smooth_range, &j);
    }

    for (size_t i = 0; i < n; ++i) {
        float want = p.density * s[i].area / middle;
        s[i].area = want < 1.0f ? 1.0f : want > 64.0f ? 64.0f : floorf(want + 0.5f);
        total += (size_t)s[i].area;
    }
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (total > MAX_POINTS) goto done;
    from = (uint32_t *)malloc(total * sizeof(uint32_t));
    if (!from) goto done;
    if ((rc = geomlib_pointcloud_init(out, total)) != GEOMLIB_MESH_SUCCESS) goto done;
    for (size_t i = 0; i < n; ++i) {
        int m = (int)s[i].area;
        for (int q = 0; q < m; ++q) {
            /* A sunflower, turned by another angle for every splat */
            double r = sqrt((q + 0.5) / m), t = 2.399963229728653 * (q + (double)(s[i].from % 1021));
            geomlib_vec3 at = s[i].center;
            if (m > 1) {
                at = geomlib_vec3_add(at, geomlib_vec3_mul(s[i].axis[0], (float)(r * cos(t))));
                at = geomlib_vec3_add(at, geomlib_vec3_mul(s[i].axis[1], (float)(r * sin(t))));
            }
            from[out->point_count] = s[i].from;
            geomlib_pointcloud_add_point(out, at, &normals[i], fmaxf(s[i].opacity * s[i].flat, 0.05f));
        }
    }
    if (out->point_count != total || !out->normals) {
        geomlib_pointcloud_free(out);
        memset(out, 0, sizeof(*out));
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    if (source) { *source = from; from = NULL; }
done:
    free(s); free(scratch); free(centers); free(normals); free(index); free(from);
    return rc;
}
