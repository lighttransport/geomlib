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

#define VOTES 256   /* points of a group that are asked */

typedef struct {
    const geomlib_vec3 *points, *normals;
    const float *spacing;
    const uint32_t *member;
    size_t count, step;
    int8_t vote[VOTES + 1];
} vote_job;

/* Is the winding number of the group larger behind the point than in front of it? Points right
 * next to the place asked about must not outweigh all others, so their pull is bounded. */
static void vote_range(size_t begin, size_t end, unsigned worker, void *user)
{
    vote_job *j = (vote_job *)user;
    (void)worker;
    for (size_t s = begin; s < end; ++s) {
        uint32_t i = j->member[s * j->step];
        geomlib_vec3 off = geomlib_vec3_mul(j->normals[i], j->spacing[i]);
        double sum = 0.0;
        for (int side = 0; side < 2; ++side) {
            geomlib_vec3 q = side ? geomlib_vec3_add(j->points[i], off) : geomlib_vec3_sub(j->points[i], off);
            double w = 0.0;
            for (size_t m = 0; m < j->count; ++m) {
                uint32_t o = j->member[m];
                geomlib_vec3 d = geomlib_vec3_sub(j->points[o], q);
                double r = (double)d.x * d.x + (double)d.y * d.y + (double)d.z * d.z, a = j->spacing[o];
                a *= a;
                r += 0.25 * a;
                w += a * geomlib_vec3_dot(d, j->normals[o]) / (r * sqrt(r));
            }
            sum += side ? -w : w;
        }
        j->vote[s] = sum > 0.0 ? 1 : sum < 0.0 ? -1 : 0;
    }
}

/* Turn every group of linked points so that most of its points face out. */
static int face_out(const geomlib_vec3 *points, geomlib_vec3 *normals, size_t count, size_t k, size_t links,
                    const uint32_t *index, const float *spacing, unsigned threads)
{
    uint32_t *up = (uint32_t *)malloc(count * sizeof(uint32_t));
    uint32_t *start = (uint32_t *)calloc(count + 1, sizeof(uint32_t));
    uint32_t *member = (uint32_t *)malloc(count * sizeof(uint32_t));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!up || !start || !member) goto done;
    for (size_t i = 0; i < count; ++i) up[i] = (uint32_t)i;
    for (size_t i = 0; i < count; ++i)
        for (size_t m = 0; m < links; ++m) {
            uint32_t a = find_root(up, (uint32_t)i), b = find_root(up, index[i * k + m]);
            if (a < b) up[b] = a; else up[a] = b;
        }
    for (size_t i = 0; i < count; ++i) start[find_root(up, (uint32_t)i) + 1]++;
    for (size_t i = 0; i < count; ++i) start[i + 1] += start[i];
    for (size_t i = 0; i < count; ++i) member[start[up[i]]++] = (uint32_t)i;
    /* start[r] is now the end of group r, and the end of the one before is its begin. */
    for (size_t r = 0, begin = 0; r < count; begin = start[r++]) {
        vote_job j;
        size_t asked;
        int sum = 0;
        if (start[r] == begin) continue;
        j.points = points; j.normals = normals; j.spacing = spacing;
        j.member = member + begin;
        j.count = start[r] - begin;
        j.step = j.count > VOTES ? (j.count + VOTES - 1) / VOTES : 1;
        asked = (j.count + j.step - 1) / j.step;
        geomlib_parallel_for(asked, 4, j.count > 1000 ? threads : 1, vote_range, &j);
        for (size_t s = 0; s < asked; ++s) sum += j.vote[s];
        if (sum < 0)
            for (size_t m = 0; m < j.count; ++m)
                normals[j.member[m]] = geomlib_vec3_mul(normals[j.member[m]], -1.0f);
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(up); free(start); free(member);
    return rc;
}

static int spread_signs(const geomlib_vec3 *points, geomlib_vec3 *normals, size_t count, size_t k,
                        const uint32_t *index, const float *spacing, unsigned threads)
{
    geomlib_normal_orient_params o = geomlib_normal_orient_params_default();
    o.use_emst = false;
    o.global_refine = false;
    if (o.k > k) o.k = (uint32_t)k;
    if (geomlib_normal_orient(points, normals, count, &o, NULL) != GEOMLIB_NORMAL_ORIENT_SUCCESS)
        return GEOMLIB_MESH_ERROR_MEMORY;
    return face_out(points, normals, count, k, o.k, index, spacing, threads);
}

/* ------------------------------------------------------------ estimates */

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
                            const float *spacing, unsigned threads, geomlib_vec3 *normals, float *noise)
{
    float *scatter = (float *)malloc(count * sizeof(float)), *off = (float *)malloc(count * sizeof(float));
    geomlib_pointcloud view, coarse;
    uint32_t *next_index = NULL;
    float *next_spacing = NULL, middle;
    geomlib_vec3 *next_normals = NULL;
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
        rc = spread_signs(points, normals, count, k, index, spacing, threads);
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
    rc = find_near(coarse.points, n, k, threads, next_index, next_spacing);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = estimate_normals(coarse.points, n, k, next_index, next_spacing, threads, next_normals, noise);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {
        hand_job j = {points, coarse.points, next_normals, geomlib_kdtree_build(coarse.points, n), normals, flat};
        if (!j.tree) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        geomlib_parallel_for(count, 512, threads, hand_range, &j);
        geomlib_kdtree_free(j.tree);
    }
    if (flat) *noise = own_noise;
done:
    free(scatter); free(off); free(next_index); free(next_spacing); free(next_normals);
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

int geomlib_prepare_points(const geomlib_pointcloud *cloud, const geomlib_prepare_params *params,
                           geomlib_pointcloud *out, uint32_t *kept, geomlib_prepare_stats *stats)
{
    geomlib_prepare_params p = params ? *params : geomlib_prepare_params_default();
    geomlib_prepare_stats local;
    geomlib_vec3 *points = NULL, *normals = NULL;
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
        p.min_group > 1.0f || (p.normals == GEOMLIB_POINT_NORMALS_ORIENT && !cloud->normals))
        return GEOMLIB_MESH_ERROR_INVALID;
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
    for (int round = 0;; ++round) {
        /* 0 and 1 look for outliers, 2 for groups, and 3 is the final search. */
        rc = GEOMLIB_MESH_ERROR_INVALID;
        if (count <= k) goto done;
        if (round < 2 && p.outlier <= 0.0f) continue;
        if (round == 2 && p.min_group <= 0.0f) continue;
        rc = find_near(points, count, k, p.num_threads, index, spacing);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        if (round == 3) break;
        if (round < 2) {
            outlier_job j = {points, k, index, spacing, p.outlier, drop};
            geomlib_parallel_for(count, 512, p.num_threads, outlier_range, &j);
        } else {
            rc = mark_small_groups(points, count, k, index, spacing, p.min_group, drop);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        }
        was = count;
        count = keep_points(points, map, count, drop);
        if (round < 2) stats->outliers += was - count; else stats->small_groups += was - count;
        if (round == 2 && was == count) break;
    }

    if (estimate) {
        rc = estimate_normals(points, count, k, index, spacing, p.num_threads, normals, &stats->noise);
    } else {
        for (size_t i = 0; i < count; ++i) normals[i] = unit_or_zero(cloud->normals[map[i]]);
        if (p.normals == GEOMLIB_POINT_NORMALS_ORIENT)
            rc = spread_signs(points, normals, count, k, index, spacing, p.num_threads);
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
    free(points); free(normals); free(map); free(index); free(spacing); free(drop);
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
} smooth_job;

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

    rc = GEOMLIB_MESH_ERROR_MEMORY;
    k = n > 8 ? 8 : n - 1;
    centers = (geomlib_vec3 *)malloc(n * sizeof(*centers));
    normals = (geomlib_vec3 *)malloc(n * sizeof(*normals));
    index = (uint32_t *)malloc(n * k * sizeof(uint32_t));
    if (!centers || !normals || !index) goto done;
    for (size_t i = 0; i < n; ++i) centers[i] = s[i].center;
    if ((rc = find_near(centers, n, k, p.num_threads, index, scratch)) != GEOMLIB_MESH_SUCCESS) goto done;
    {
        smooth_job j = {s, k, index, normals};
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
