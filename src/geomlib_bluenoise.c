/*
 * geomlib - Blue-noise surface sampling (see geomlib_bluenoise.h)
 *
 * Clean-room dart throwing (Cook 1986) on triangle meshes with area-weighted
 * triangle selection. A hash grid over the accepted samples, as in Bridson 2007,
 * makes the distance test of a dart O(1). The gaps that random darts leave are found
 * by subdividing the triangles, after Cline et al. 2009. C11, wasm32 safe.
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

/* Random darts for every accepted sample. More of them make the order in which gaps
 * are filled matter less, fewer are faster. */
#define DARTS_PER_SAMPLE 10

/* Pieces of a triangle that wait for the search for gaps. Splitting the longest edge
 * halves it every two levels, and pieces get at most 2^25 times smaller. */
#define MAX_PIECES 64

/* Accepted samples in a hash grid over space. Buckets are linked lists. */
typedef struct {
    geomlib_sample_set set;
    size_t capacity;            /* samples that fit; also the number of buckets,
                                 * a power of two */
    double min_distance;
    float min2;                 /* its square */
    double cell;                /* side of a grid cell */
    uint32_t *head;             /* per bucket: its newest sample */
    uint32_t *next;             /* per sample: the next one in its bucket */
} sample_grid;

/* Part of a mesh triangle. */
typedef struct { geomlib_vec3d corner[3]; } piece;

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

static void grid_insert(sample_grid *grid, size_t i)
{
    double index[3], side[3];
    uint32_t bucket;
    grid_cell(grid, grid->set.points[i], index, side);
    bucket = grid_bucket(grid, index);
    grid->next[i] = grid->head[bucket];
    grid->head[bucket] = (uint32_t)i;
}

/* Double the room for samples. Returns 0 when out of memory. No size overflows
 * below GEOMLIB_BLUE_NOISE_MAX_SAMPLES. */
static int grid_grow(sample_grid *grid)
{
    size_t capacity = grid->capacity ? grid->capacity * 2 : 256;
    void *grown;
    if (!(grown = realloc(grid->set.points, capacity * sizeof(geomlib_vec3)))) return 0;
    grid->set.points = (geomlib_vec3 *)grown;
    if (!(grown = realloc(grid->set.normals, capacity * sizeof(geomlib_vec3)))) return 0;
    grid->set.normals = (geomlib_vec3 *)grown;
    if (!(grown = realloc(grid->set.triangle_ids, capacity * sizeof(uint32_t)))) return 0;
    grid->set.triangle_ids = (uint32_t *)grown;
    if (!(grown = realloc(grid->next, capacity * sizeof(uint32_t)))) return 0;
    grid->next = (uint32_t *)grown;
    if (!(grown = realloc(grid->head, capacity * sizeof(uint32_t)))) return 0;
    grid->head = (uint32_t *)grown;

    grid->capacity = capacity;
    memset(grid->head, 0xff, capacity * sizeof(uint32_t));
    for (size_t i = 0; i < grid->set.count; ++i) grid_insert(grid, i);
    return 1;
}

/* Returns 0 when out of memory. */
static int grid_add(sample_grid *grid, const geomlib_trimesh *mesh, geomlib_vec3 p, size_t triangle)
{
    size_t i = grid->set.count;
    if (i == grid->capacity && !grid_grow(grid)) return 0;
    grid->set.points[i] = p;
    grid->set.normals[i] = geomlib_trimesh_triangle_normal(mesh, triangle);
    grid->set.triangle_ids[i] = (uint32_t)triangle;
    grid_insert(grid, i);
    grid->set.count++;
    return 1;
}

typedef enum { DART_FREE, DART_TOO_CLOSE, DART_COVERED } dart_result;

/* Whether a sample is too close to p. With a piece that contains p, also whether one
 * sample covers all of it: no dart in the piece can be free then. Cells are a little
 * wider than twice min_distance, so samples closer than that are in the cell of p or
 * in one of the seven others on the side where p lies. */
static dart_result grid_test(const sample_grid *grid, geomlib_vec3 p, const piece *around)
{
    const double reach2 = grid->min_distance * grid->min_distance;
    double index[3], side[3];
    dart_result result = DART_FREE;
    if (!(grid->min2 > 0.0f)) return result;
    grid_cell(grid, p, index, side);
    for (int k = 0; k < 8; ++k) {
        const double other[3] = {
            index[0] + (k & 1 ? side[0] : 0.0) + 0.0,
            index[1] + (k & 2 ? side[1] : 0.0) + 0.0,
            index[2] + (k & 4 ? side[2] : 0.0) + 0.0
        };
        uint32_t i;
        for (i = grid->head[grid_bucket(grid, other)]; i != UINT32_MAX; i = grid->next[i]) {
            geomlib_vec3 s = grid->set.points[i], d = geomlib_vec3_sub(p, s);
            int covered = 0;
            if (!(geomlib_vec3_dot(d, d) < grid->min2)) continue;
            if (!around) return DART_TOO_CLOSE;
            result = DART_TOO_CLOSE;
            for (int c = 0; c < 3; ++c) {
                geomlib_vec3d e = geomlib_vec3d_sub(around->corner[c],
                                                    geomlib_vec3d_create(s.x, s.y, s.z));
                covered += geomlib_vec3d_dot(e, e) < reach2;
            }
            if (covered == 3) return DART_COVERED;
        }
    }
    return result;
}

/* Throw a dart into every part of a triangle that no sample covers. Afterwards each
 * of its points has a sample within min_distance + smallest. Returns 0 when out of
 * memory. */
static int fill_gaps(sample_grid *grid, const geomlib_trimesh *mesh, size_t triangle,
                     double smallest, geomlib_pcg32 *rng)
{
    piece pieces[MAX_PIECES];
    size_t count = 1;
    for (int k = 0; k < 3; ++k) {
        geomlib_vec3 v = mesh->vertices[mesh->indices[triangle * 3 + k]];
        pieces[0].corner[k] = geomlib_vec3d_create(v.x, v.y, v.z);
    }
    while (count > 0 && grid->set.count < GEOMLIB_BLUE_NOISE_MAX_SAMPLES) {
        piece *current = &pieces[count - 1];
        const geomlib_vec3d *corner = current->corner;
        geomlib_vec3d edges[3], q, middle;
        double u = geomlib_pcg32_nextd(rng), v = geomlib_pcg32_nextd(rng), longest = -1.0;
        dart_result result;
        int split = 0;

        if (u + v > 1.0) { u = 1.0 - u; v = 1.0 - v; }
        for (int k = 0; k < 3; ++k)
            edges[k] = geomlib_vec3d_sub(corner[(k + 1) % 3], corner[k]);
        q = geomlib_vec3d_add(corner[0], geomlib_vec3d_sub(geomlib_vec3d_mul(edges[0], u),
                                                           geomlib_vec3d_mul(edges[2], v)));
        geomlib_vec3 p = {(float)q.x, (float)q.y, (float)q.z};
        result = grid_test(grid, p, current);
        if (result == DART_FREE) {
            if (!grid_add(grid, mesh, p, triangle)) return 0;
            continue;
        }
        for (int k = 0; k < 3; ++k) {
            double length = geomlib_vec3d_length(edges[k]);
            if (length > longest) { longest = length; split = k; }
        }
        if (result == DART_COVERED || !(longest > smallest) || count == MAX_PIECES) {
            count--;
            continue;
        }
        middle = geomlib_vec3d_add(corner[split], geomlib_vec3d_mul(edges[split], 0.5));
        pieces[count] = *current;
        pieces[count++].corner[split] = middle;
        current->corner[(split + 1) % 3] = middle;
    }
    return 1;
}

static void shuffle(geomlib_sample_set *set, geomlib_pcg32 *rng)
{
    for (size_t i = set->count; i > 1; --i) {
        size_t j = (size_t)(geomlib_pcg32_nextf(rng) * (float)i);
        geomlib_vec3 point = set->points[i-1], normal = set->normals[i-1];
        uint32_t triangle = set->triangle_ids[i-1];
        set->points[i-1] = set->points[j];
        set->normals[i-1] = set->normals[j];
        set->triangle_ids[i-1] = set->triangle_ids[j];
        set->points[j] = point;
        set->normals[j] = normal;
        set->triangle_ids[j] = triangle;
    }
}

size_t geomlib_blue_noise_surface(const geomlib_trimesh *mesh,
                                  float min_distance,
                                  geomlib_pcg32 *rng_state,
                                  geomlib_sample_set *out)
{
    geomlib_pcg32 local_rng;
    geomlib_pcg32 *rng = rng_state;
    sample_grid grid = {0};
    double *cdf;
    double total_area = 0.0, largest = 0.0, smallest;
    size_t t, attempts = 0;
    int ok;

    if (out) *out = (geomlib_sample_set){0};
    if (!mesh || !out || !mesh->vertices || !mesh->indices ||
        mesh->triangle_count == 0 || !(min_distance > 0.0f))
        return 0;
    if (!rng) {
        geomlib_pcg32_init(&local_rng, 0x9e3779b9u, 0x85ebca6bu);
        rng = &local_rng;
    }

    /* Area-weighted triangle CDF. */
    cdf = (double *)malloc(mesh->triangle_count * sizeof(double));
    if (!cdf) return 0;
    for (t = 0; t < mesh->triangle_count; ++t) {
        geomlib_vec3 a = mesh->vertices[mesh->indices[t*3]];
        geomlib_vec3 e1 = geomlib_vec3_sub(mesh->vertices[mesh->indices[t*3+1]], a);
        geomlib_vec3 e2 = geomlib_vec3_sub(mesh->vertices[mesh->indices[t*3+2]], a);
        geomlib_vec3 n = geomlib_vec3_cross(e1, e2);
        total_area += 0.5 * geomlib_vec3_length(n);
        cdf[t] = total_area;
        largest = fmax(largest, fmax(fabs(a.x), fmax(fabs(a.y), fabs(a.z))));
    }
    if (!(total_area > 0.0) || !isfinite(total_area)) { free(cdf); return 0; }

    grid.min_distance = min_distance;
    grid.min2 = min_distance * min_distance;
    grid.cell = 2.02 * min_distance;
    ok = grid_grow(&grid);

    /* Random darts over the whole surface. */
    while (ok && attempts++ < DARTS_PER_SAMPLE * (grid.set.count + 1) &&
           grid.set.count < GEOMLIB_BLUE_NOISE_MAX_SAMPLES) {
        double pick = geomlib_pcg32_nextd(rng) * total_area;
        double u = geomlib_pcg32_nextd(rng), v = geomlib_pcg32_nextd(rng);
        size_t lo = 0, hi = mesh->triangle_count - 1;
        const uint32_t *corner;
        geomlib_vec3 a, e1, e2, p;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            if (cdf[mid] < pick) lo = mid + 1; else hi = mid;
        }
        if (u + v > 1.0) { u = 1.0 - u; v = 1.0 - v; }
        corner = &mesh->indices[lo * 3];
        a = mesh->vertices[corner[0]];
        e1 = geomlib_vec3_sub(mesh->vertices[corner[1]], a);
        e2 = geomlib_vec3_sub(mesh->vertices[corner[2]], a);
        p.x = a.x + (float)u * e1.x + (float)v * e2.x;
        p.y = a.y + (float)u * e1.y + (float)v * e2.y;
        p.z = a.z + (float)u * e1.z + (float)v * e2.z;
        if (grid_test(&grid, p, NULL) == DART_FREE) ok = grid_add(&grid, mesh, p, lo);
    }

    /* Positions are floats: a much smaller piece has no room for another one. */
    smallest = fmax(min_distance / 64.0, largest * 0x1p-23);
    for (t = 0; ok && t < mesh->triangle_count; ++t)
        if (cdf[t] > (t ? cdf[t-1] : 0.0)) ok = fill_gaps(&grid, mesh, t, smallest, rng);

    free(grid.head); free(grid.next); free(cdf);
    if (!ok) {
        geomlib_sample_set_free(&grid.set);
        return 0;
    }
    /* Gaps were filled triangle by triangle. */
    shuffle(&grid.set, rng);
    *out = grid.set;
    return out->count;
}
