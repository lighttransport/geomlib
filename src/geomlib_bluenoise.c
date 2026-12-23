/*
 * geomlib - Blue-noise surface sampling (see geomlib_bluenoise.h)
 *
 * Clean-room dart throwing (Cook 1986) on triangle meshes with area-weighted
 * triangle selection. A hash grid over the accepted samples, as in Bridson 2007,
 * makes the distance test of a dart O(1). C11, wasm32 safe.
 */

#include "geomlib/geomlib_bluenoise.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

geomlib_sample_set geomlib_sample_set_create(size_t capacity)
{
    geomlib_sample_set s;
    s.points = (geomlib_vec3 *)malloc((capacity ? capacity : 1) * sizeof(geomlib_vec3));
    s.normals = (geomlib_vec3 *)malloc((capacity ? capacity : 1) * sizeof(geomlib_vec3));
    s.triangle_ids = (uint32_t *)malloc((capacity ? capacity : 1) * sizeof(uint32_t));
    s.count = 0;
    if (!s.points || !s.normals || !s.triangle_ids) geomlib_sample_set_free(&s);
    return s;
}

void geomlib_sample_set_free(geomlib_sample_set *s)
{
    if (!s) return;
    free(s->points); free(s->normals); free(s->triangle_ids);
    s->points = NULL; s->normals = NULL; s->triangle_ids = NULL;
    s->count = 0;
}

/* Accepted samples in a hash grid over space. Buckets are linked lists. */
typedef struct {
    geomlib_sample_set set;
    size_t capacity;            /* samples that fit; also the number of buckets,
                                 * a power of two */
    double cell;                /* side of a grid cell */
    uint32_t *head;             /* per bucket: its newest sample */
    uint32_t *next;             /* per sample: the next one in its bucket */
} sample_grid;

static uint32_t grid_bucket(const sample_grid *grid, const double index[3])
{
    uint64_t w[4] = {0}, h = 0x9e3779b97f4a7c15u;
    memcpy(w, index, 3 * sizeof(w[0]));
    /* Small whole numbers differ only in the high bits of a double. The extra round
     * brings those of the last index down into the bucket number. */
    for (int k = 0; k < 4; ++k) {
        h = (h ^ w[k]) * 0xff51afd7ed558ccdu;
        h ^= h >> 32;
    }
    return (uint32_t)(h & (grid->capacity - 1));
}

/* Cell indices stay doubles: they can exceed every integer type. */
static void grid_cell(const sample_grid *grid, geomlib_vec3 p, double index[3], double side[3])
{
    const double q[3] = {p.x / grid->cell, p.y / grid->cell, p.z / grid->cell};
    for (int k = 0; k < 3; ++k) {
        index[k] = floor(q[k]) + 0.0;               /* turns -0 into +0 */
        side[k] = q[k] - index[k] < 0.5 ? -1.0 : 1.0;
    }
}

static int is_finite_point(geomlib_vec3 p)
{
    return isfinite(p.x) && isfinite(p.y) && isfinite(p.z);
}

static void grid_insert(sample_grid *grid, size_t i)
{
    double index[3], side[3];
    uint32_t bucket;
    if (!is_finite_point(grid->set.points[i])) return;
    grid_cell(grid, grid->set.points[i], index, side);
    bucket = grid_bucket(grid, index);
    grid->next[i] = grid->head[bucket];
    grid->head[bucket] = (uint32_t)i;
}

/* Whether a sample lies closer to p than the distance whose square is min2.
 * Cells are a little wider than twice that distance, so such a sample is in the
 * cell of p or in one of the seven others on the side where p lies. */
static int grid_conflict(const sample_grid *grid, geomlib_vec3 p, float min2)
{
    double index[3], side[3];
    if (!(min2 > 0.0f) || !is_finite_point(p)) return 0;
    grid_cell(grid, p, index, side);
    for (int k = 0; k < 8; ++k) {
        const double other[3] = {
            index[0] + (k & 1 ? side[0] : 0.0) + 0.0,
            index[1] + (k & 2 ? side[1] : 0.0) + 0.0,
            index[2] + (k & 4 ? side[2] : 0.0) + 0.0
        };
        uint32_t i;
        for (i = grid->head[grid_bucket(grid, other)]; i != UINT32_MAX; i = grid->next[i]) {
            geomlib_vec3 d = geomlib_vec3_sub(p, grid->set.points[i]);
            if (geomlib_vec3_dot(d, d) < min2) return 1;
        }
    }
    return 0;
}

static void *resized(void *array, size_t count, size_t size)
{
    return count > SIZE_MAX / size ? NULL : realloc(array, count * size);
}

/* Double the room for samples. Returns 0 when out of memory. */
static int grid_grow(sample_grid *grid)
{
    size_t capacity = grid->capacity ? grid->capacity * 2 : 256;
    void *grown;
    if (capacity > (size_t)1 << 31) return 0;
    if (!(grown = resized(grid->set.points, capacity, sizeof(geomlib_vec3)))) return 0;
    grid->set.points = (geomlib_vec3 *)grown;
    if (!(grown = resized(grid->set.normals, capacity, sizeof(geomlib_vec3)))) return 0;
    grid->set.normals = (geomlib_vec3 *)grown;
    if (!(grown = resized(grid->set.triangle_ids, capacity, sizeof(uint32_t)))) return 0;
    grid->set.triangle_ids = (uint32_t *)grown;
    if (!(grown = resized(grid->next, capacity, sizeof(uint32_t)))) return 0;
    grid->next = (uint32_t *)grown;
    if (!(grown = resized(grid->head, capacity, sizeof(uint32_t)))) return 0;
    grid->head = (uint32_t *)grown;

    grid->capacity = capacity;
    memset(grid->head, 0xff, capacity * sizeof(uint32_t));
    for (size_t i = 0; i < grid->set.count; ++i) grid_insert(grid, i);
    return 1;
}

size_t geomlib_blue_noise_surface(const geomlib_trimesh *mesh,
                                  float min_distance,
                                  geomlib_pcg32 *rng_state,
                                  geomlib_sample_set *out)
{
    geomlib_pcg32 local_rng;
    geomlib_pcg32 *rng = rng_state;
    double *cdf;
    double total_area = 0.0;
    size_t t, i, max_samples;
    float min2;

    if (!mesh || !out || !mesh->vertices || !mesh->indices ||
        mesh->triangle_count == 0 || !(min_distance > 0.0f))
        return 0;
    if (!rng) {
        geomlib_pcg32_init(&local_rng, 0x9e3779b9u, 0x85ebca6bu);
        rng = &local_rng;
    }
    min2 = min_distance * min_distance;
    max_samples = 4 * mesh->triangle_count + 256;

    /* Area-weighted triangle CDF. */
    cdf = (double *)malloc(mesh->triangle_count * sizeof(double));
    if (!cdf) return 0;
    for (t = 0; t < mesh->triangle_count; ++t) {
        uint32_t a = mesh->indices[t*3], b = mesh->indices[t*3+1], c = mesh->indices[t*3+2];
        geomlib_vec3 e1 = geomlib_vec3_sub(mesh->vertices[b], mesh->vertices[a]);
        geomlib_vec3 e2 = geomlib_vec3_sub(mesh->vertices[c], mesh->vertices[a]);
        geomlib_vec3 n = geomlib_vec3_cross(e1, e2);
        total_area += 0.5 * geomlib_vec3_length(n);
        cdf[t] = total_area;
    }
    if (!(total_area > 0.0)) { free(cdf); return 0; }

    /* Dart throwing: keep every random point that is far enough from the others. */
    {
        geomlib_sample_set samples;
        sample_grid grid = {0};
        size_t attempts = 0;
        const size_t max_attempts = max_samples * 30;
        grid.cell = 2.02 * min_distance;
        if (!grid_grow(&grid)) goto out_of_memory;
        while (attempts++ < max_attempts && grid.set.count < max_samples) {
            double pick = geomlib_pcg32_nextd(rng) * total_area;
            size_t lo = 0, hi = mesh->triangle_count;
            while (lo < hi) {
                size_t mid = (lo+hi)/2;
                if (cdf[mid] < pick) lo = mid+1; else hi = mid;
            }
            if (lo >= mesh->triangle_count) continue;
            {
                double u = geomlib_pcg32_nextd(rng);
                double v = geomlib_pcg32_nextd(rng);
                if (u + v > 1.0) { u = 1.0-u; v = 1.0-v; }
                uint32_t a = mesh->indices[lo*3], b = mesh->indices[lo*3+1],
                         c = mesh->indices[lo*3+2];
                geomlib_vec3 p = {
                    mesh->vertices[a].x + (float)u*(mesh->vertices[b].x-mesh->vertices[a].x)
                                       + (float)v*(mesh->vertices[c].x-mesh->vertices[a].x),
                    mesh->vertices[a].y + (float)u*(mesh->vertices[b].y-mesh->vertices[a].y)
                                       + (float)v*(mesh->vertices[c].y-mesh->vertices[a].y),
                    mesh->vertices[a].z + (float)u*(mesh->vertices[b].z-mesh->vertices[a].z)
                                       + (float)v*(mesh->vertices[c].z-mesh->vertices[a].z)
                };
                if (grid_conflict(&grid, p, min2)) continue;
                if (grid.set.count == grid.capacity && !grid_grow(&grid)) goto out_of_memory;
                grid.set.points[grid.set.count] = p;
                grid.set.normals[grid.set.count] = geomlib_trimesh_triangle_normal(mesh, lo);
                grid.set.triangle_ids[grid.set.count] = (uint32_t)lo;
                grid_insert(&grid, grid.set.count++);
            }
        }
        samples = grid.set;
        /* Shuffle for deterministic, unbiased sample order. */
        for (i = samples.count; i > 1; --i) {
            size_t j = (size_t)(geomlib_pcg32_nextf(rng) * (float)i);
            geomlib_vec3 tp = samples.points[i-1];
            geomlib_vec3 tn = samples.normals[i-1];
            uint32_t ti = samples.triangle_ids[i-1];
            samples.points[i-1] = samples.points[j];
            samples.normals[i-1] = samples.normals[j];
            samples.triangle_ids[i-1] = samples.triangle_ids[j];
            samples.points[j] = tp;
            samples.normals[j] = tn;
            samples.triangle_ids[j] = ti;
        }
        *out = samples;
        free(grid.head); free(grid.next); free(cdf);
        return samples.count;

out_of_memory:
        geomlib_sample_set_free(&grid.set);
        free(grid.head); free(grid.next); free(cdf);
        return 0;
    }
}
