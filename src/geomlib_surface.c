/*
 * geomlib - Surface Reconstruction Implementation
 * MIT License - Copyright (c) 2025 Light Transport Entertainment, Inc.
 */

#include "geomlib/geomlib_surface.h"
#include "geomlib/geomlib_delaunay3d.h"
#include "geomlib/geomlib_random.h"
#include "geomlib/geomlib_sdf.h"
#include "geomlib/geomlib_tetramesh.h"
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Helper Functions
 * ============================================================================ */

static inline float vec3_distance(geomlib_vec3 a, geomlib_vec3 b) {
    float dx = b.x - a.x;
    float dy = b.y - a.y;
    float dz = b.z - a.z;
    return sqrtf(dx * dx + dy * dy + dz * dz);
}

/* ============================================================================
 * Point Cloud Management
 * ============================================================================ */

int geomlib_pointcloud_init(geomlib_pointcloud *pc, size_t initial_capacity) {
    if (!pc) return GEOMLIB_MESH_ERROR_INVALID;

    if (!initial_capacity) initial_capacity = 16;
    if (initial_capacity > SIZE_MAX / sizeof(geomlib_vec3)) return GEOMLIB_MESH_ERROR_INVALID;
    pc->points = (geomlib_vec3*)malloc(initial_capacity * sizeof(geomlib_vec3));
    if (!pc->points) return GEOMLIB_MESH_ERROR_MEMORY;

    pc->normals = NULL;
    pc->confidences = NULL;
    pc->point_count = 0;
    pc->point_capacity = initial_capacity;

    return GEOMLIB_MESH_SUCCESS;
}

void geomlib_pointcloud_free(geomlib_pointcloud *pc) {
    if (!pc) return;

    free(pc->points);
    free(pc->normals);
    free(pc->confidences);

    pc->points = NULL;
    pc->normals = NULL;
    pc->confidences = NULL;
    pc->point_count = 0;
    pc->point_capacity = 0;
}

size_t geomlib_pointcloud_add_point(
    geomlib_pointcloud *pc,
    geomlib_vec3 position,
    geomlib_vec3 *normal,
    float confidence
) {
    if (!pc || !pc->points) return (size_t)-1;

    // Grow if needed
    if (pc->point_count >= pc->point_capacity) {
        if (pc->point_capacity > SIZE_MAX / (2 * sizeof(geomlib_vec3))) return (size_t)-1;
        size_t new_capacity = pc->point_capacity * 2;
        geomlib_vec3 *new_points = (geomlib_vec3*)realloc(pc->points, new_capacity * sizeof(geomlib_vec3));
        if (!new_points) return (size_t)-1;
        pc->points = new_points;

        if (pc->normals) {
            geomlib_vec3 *new_normals = (geomlib_vec3*)realloc(pc->normals, new_capacity * sizeof(geomlib_vec3));
            if (!new_normals) return (size_t)-1;
            pc->normals = new_normals;
        }

        if (pc->confidences) {
            float *new_conf = (float*)realloc(pc->confidences, new_capacity * sizeof(float));
            if (!new_conf) return (size_t)-1;
            pc->confidences = new_conf;
        }

        pc->point_capacity = new_capacity;
    }

    // Allocate normals/confidences on first use
    if (normal && !pc->normals) {
        pc->normals = (geomlib_vec3*)calloc(pc->point_capacity, sizeof(geomlib_vec3));
        if (!pc->normals) return (size_t)-1;
    }

    if (!pc->confidences) {
        pc->confidences = (float*)malloc(pc->point_capacity * sizeof(float));
        if (!pc->confidences) return (size_t)-1;
        for (size_t i = 0; i < pc->point_capacity; i++) {
            pc->confidences[i] = 1.0f;
        }
    }

    size_t idx = pc->point_count++;
    pc->points[idx] = position;

    if (pc->normals) {
        pc->normals[idx] = normal ? *normal : (geomlib_vec3){0};
    }

    if (pc->confidences) {
        pc->confidences[idx] = confidence;
    }

    return idx;
}

geomlib_aabb geomlib_pointcloud_bounds(const geomlib_pointcloud *pc) {
    geomlib_aabb bounds;
    bounds.min = geomlib_vec3_create(FLT_MAX, FLT_MAX, FLT_MAX);
    bounds.max = geomlib_vec3_create(-FLT_MAX, -FLT_MAX, -FLT_MAX);

    if (!pc || !pc->points || pc->point_count == 0) {
        return bounds;
    }

    for (size_t i = 0; i < pc->point_count; i++) {
        geomlib_vec3 p = pc->points[i];
        if (p.x < bounds.min.x) bounds.min.x = p.x;
        if (p.y < bounds.min.y) bounds.min.y = p.y;
        if (p.z < bounds.min.z) bounds.min.z = p.z;
        if (p.x > bounds.max.x) bounds.max.x = p.x;
        if (p.y > bounds.max.y) bounds.max.y = p.y;
        if (p.z > bounds.max.z) bounds.max.z = p.z;
    }

    return bounds;
}

void geomlib_pointcloud_get_stats(
    const geomlib_pointcloud *pc,
    float *avg_spacing_out,
    float *density_out
) {
    if (!pc || pc->point_count < 2) {
        if (avg_spacing_out) *avg_spacing_out = 0.0f;
        if (density_out) *density_out = 0.0f;
        return;
    }

    /* Average nearest neighbor distance of points spread evenly over the array. */
    const size_t samples = pc->point_count < 100 ? pc->point_count : 100;
    float total_dist = 0.0f;

    for (size_t i = 0; i < samples; i++) {
        size_t idx = (size_t)((double)pc->point_count * (double)i / (double)samples);
        geomlib_vec3 p = pc->points[idx];

        float min_dist = FLT_MAX;
        for (size_t j = 0; j < pc->point_count; j++) {
            if (j == idx) continue;
            float dist = vec3_distance(p, pc->points[j]);
            if (dist < min_dist) min_dist = dist;
        }

        total_dist += min_dist;
    }

    float avg_spacing = total_dist / (float)samples;
    if (avg_spacing_out) *avg_spacing_out = avg_spacing;

    if (density_out) {
        geomlib_aabb bounds = geomlib_pointcloud_bounds(pc);
        geomlib_vec3 size = geomlib_vec3_sub(bounds.max, bounds.min);
        float volume = size.x * size.y * size.z;
        *density_out = volume > 0.0f ? (float)pc->point_count / volume : 0.0f;
    }
}

static geomlib_vec3d point_as_double(geomlib_vec3 point) {
    return (geomlib_vec3d){point.x, point.y, point.z};
}

static geomlib_vec3 point_as_float(geomlib_vec3d point) {
    return (geomlib_vec3){(float)point.x, (float)point.y, (float)point.z};
}

static bool finite_point(geomlib_vec3 p) {
    return isfinite(p.x) && isfinite(p.y) && isfinite(p.z);
}

typedef struct voxel_sample {
    int64_t cell[3];
    size_t index;
} voxel_sample;

static int compare_voxels(const void *left, const void *right) {
    const voxel_sample *a = left, *b = right;
    for (int i = 0; i < 3; i++) {
        if (a->cell[i] != b->cell[i]) return a->cell[i] < b->cell[i] ? -1 : 1;
    }
    return 0;
}

static int compare_voxel_samples(const void *left, const void *right) {
    int order = compare_voxels(left, right);
    if (order) return order;
    const voxel_sample *a = left, *b = right;
    return (a->index > b->index) - (a->index < b->index);
}

int geomlib_pointcloud_downsample(const geomlib_pointcloud *pc, float voxel_size,
                                  geomlib_pointcloud *output) {
    if (!pc || !output || pc == output || !(voxel_size > 0) || !isfinite(voxel_size) ||
        (pc->point_count && !pc->points) || pc->point_count > SIZE_MAX / sizeof(voxel_sample))
        return GEOMLIB_MESH_ERROR_INVALID;

    geomlib_pointcloud result = {0};
    if (!pc->point_count) {
        int status = geomlib_pointcloud_init(&result, 0);
        if (status == GEOMLIB_MESH_SUCCESS) *output = result;
        return status;
    }
    for (size_t i = 0; i < pc->point_count; i++) {
        if (!finite_point(pc->points[i]) || (pc->normals && !finite_point(pc->normals[i])) ||
            (pc->confidences && !isfinite(pc->confidences[i]))) return GEOMLIB_MESH_ERROR_INVALID;
    }

    voxel_sample *samples = malloc(pc->point_count * sizeof(*samples));
    if (!samples) return GEOMLIB_MESH_ERROR_MEMORY;
    geomlib_vec3 origin = geomlib_pointcloud_bounds(pc).min;
    int status = GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < pc->point_count; i++) {
        geomlib_vec3 p = pc->points[i];
        double cell[3] = {
            floor(((double)p.x - origin.x) / voxel_size),
            floor(((double)p.y - origin.y) / voxel_size),
            floor(((double)p.z - origin.z) / voxel_size)
        };
        for (int axis = 0; axis < 3; axis++) {
            if (cell[axis] >= 0x1p63) goto finish;
            samples[i].cell[axis] = (int64_t)cell[axis];
        }
        samples[i].index = i;
    }
    qsort(samples, pc->point_count, sizeof(*samples), compare_voxel_samples);
    size_t voxels = 1;
    for (size_t i = 1; i < pc->point_count; i++)
        voxels += compare_voxels(&samples[i - 1], &samples[i]) != 0;

    status = geomlib_pointcloud_init(&result, voxels);
    if (status != GEOMLIB_MESH_SUCCESS) goto finish;
    status = GEOMLIB_MESH_ERROR_MEMORY;
    if (pc->normals) {
        result.normals = malloc(voxels * sizeof(geomlib_vec3));
        if (!result.normals) goto finish;
    }
    if (pc->confidences) {
        result.confidences = malloc(voxels * sizeof(float));
        if (!result.confidences) goto finish;
    }
    for (size_t start = 0; start < pc->point_count;) {
        geomlib_vec3d sum = {0}, normals = {0};
        double confidence = 0;
        size_t end = start;
        do {
            size_t index = samples[end++].index;
            sum = geomlib_vec3d_add(sum, point_as_double(pc->points[index]));
            if (pc->normals) normals = geomlib_vec3d_add(normals, point_as_double(pc->normals[index]));
            if (pc->confidences) confidence += pc->confidences[index];
        } while (end < pc->point_count && compare_voxels(&samples[start], &samples[end]) == 0);

        size_t index = result.point_count++;
        double count = (double)(end - start);
        result.points[index] = point_as_float(geomlib_vec3d_mul(sum, 1 / count));
        double length = geomlib_vec3d_length(normals);
        if (result.normals) result.normals[index] = length > 0
            ? point_as_float(geomlib_vec3d_mul(normals, 1 / length)) : (geomlib_vec3){0};
        if (result.confidences) result.confidences[index] = (float)(confidence / count);
        start = end;
    }
    status = GEOMLIB_MESH_SUCCESS;

finish:
    free(samples);
    if (status == GEOMLIB_MESH_SUCCESS) *output = result;
    else geomlib_pointcloud_free(&result);
    return status;
}

typedef struct normal_neighbor {
    uint32_t index;
    double distance;
} normal_neighbor;

/* Balanced k-d tree stored in place: the middle item of a range splits it. */
#define NEAREST_LEAF 8

typedef struct nearest_item {
    geomlib_vec3 point;
    uint32_t index;
} nearest_item;

typedef struct nearest_tree {
    nearest_item *items;
    /* Of each range, stored at the position of its middle item: */
    uint8_t *axes;      /* Split axis */
    uint32_t *smallest; /* Smallest point index */
} nearest_tree;

static int compare_items_x(const void *left, const void *right) {
    const nearest_item *a = left, *b = right;
    if (a->point.x != b->point.x) return a->point.x < b->point.x ? -1 : 1;
    return (a->index > b->index) - (a->index < b->index);
}

static int compare_items_y(const void *left, const void *right) {
    const nearest_item *a = left, *b = right;
    if (a->point.y != b->point.y) return a->point.y < b->point.y ? -1 : 1;
    return (a->index > b->index) - (a->index < b->index);
}

static int compare_items_z(const void *left, const void *right) {
    const nearest_item *a = left, *b = right;
    if (a->point.z != b->point.z) return a->point.z < b->point.z ? -1 : 1;
    return (a->index > b->index) - (a->index < b->index);
}

static void nearest_build(nearest_tree *tree, size_t begin, size_t end) {
    static int (*const compare[3])(const void *, const void *) = {
        compare_items_x, compare_items_y, compare_items_z};
    if (begin == end) return;
    size_t middle = begin + (end - begin) / 2;
    uint32_t smallest = tree->items[begin].index;
    geomlib_vec3 lo = tree->items[begin].point, hi = lo;
    for (size_t i = begin + 1; i < end; i++) {
        geomlib_vec3 p = tree->items[i].point;
        lo = geomlib_vec3_create(fminf(lo.x, p.x), fminf(lo.y, p.y), fminf(lo.z, p.z));
        hi = geomlib_vec3_create(fmaxf(hi.x, p.x), fmaxf(hi.y, p.y), fmaxf(hi.z, p.z));
        if (tree->items[i].index < smallest) smallest = tree->items[i].index;
    }
    tree->smallest[middle] = smallest;
    if (end - begin <= NEAREST_LEAF) return;
    /* Halve first: the extent of finite floats may overflow. */
    float x = hi.x * 0.5f - lo.x * 0.5f, y = hi.y * 0.5f - lo.y * 0.5f;
    float z = hi.z * 0.5f - lo.z * 0.5f;
    uint8_t axis = x >= y ? (x >= z ? 0 : 2) : (y >= z ? 1 : 2);
    qsort(tree->items + begin, end - begin, sizeof(*tree->items), compare[axis]);
    tree->axes[middle] = axis;
    nearest_build(tree, begin, middle);
    nearest_build(tree, middle + 1, end);
}

/* Keep the closest `capacity` points, ordered by distance and then index. */
static void nearest_offer(normal_neighbor *nearest, size_t *used, size_t capacity,
                          uint32_t index, double distance) {
    if (*used == capacity) {
        const normal_neighbor *last = &nearest[capacity - 1];
        if (distance > last->distance || (distance == last->distance && index > last->index))
            return;
    }
    size_t at = *used < capacity ? (*used)++ : capacity - 1;
    while (at > 0 && (distance < nearest[at - 1].distance ||
                      (distance == nearest[at - 1].distance && index < nearest[at - 1].index))) {
        nearest[at] = nearest[at - 1];
        at--;
    }
    nearest[at] = (normal_neighbor){index, distance};
}

static void nearest_search(const nearest_tree *tree, size_t begin, size_t end,
                           geomlib_vec3 query, uint32_t self, normal_neighbor *nearest,
                           size_t *used, size_t capacity) {
    geomlib_vec3d point = point_as_double(query);
    while (begin < end) {
        bool leaf = end - begin <= NEAREST_LEAF;
        size_t middle = begin + (end - begin) / 2;
        for (size_t i = leaf ? begin : middle; i < (leaf ? end : middle + 1); i++) {
            if (tree->items[i].index == self) continue;
            geomlib_vec3d delta = geomlib_vec3d_sub(point_as_double(tree->items[i].point), point);
            nearest_offer(nearest, used, capacity, tree->items[i].index,
                          geomlib_vec3d_dot(delta, delta));
        }
        if (leaf) return;
        int axis = tree->axes[middle];
        double offset = (double)(&query.x)[axis] - (double)(&tree->items[middle].point.x)[axis];
        bool below = offset <= 0.0;
        nearest_search(tree, below ? begin : middle + 1, below ? middle : end, query, self,
                       nearest, used, capacity);
        if (below) begin = middle + 1;
        else end = middle;
        /* At an equal distance a point may still win by its index. */
        const normal_neighbor *last = &nearest[capacity - 1];
        double gap = offset * offset;
        if (*used == capacity && begin < end &&
            (gap > last->distance ||
             (gap == last->distance &&
              tree->smallest[begin + (end - begin) / 2] > last->index))) return;
    }
}

static geomlib_vec3 estimate_pca_normal(const geomlib_pointcloud *pc, size_t point,
                                        const normal_neighbor *neighbors, size_t count) {
    geomlib_vec3d origin = point_as_double(pc->points[point]);
    geomlib_vec3d centroid = origin;
    for (size_t i = 0; i < count; i++)
        centroid = geomlib_vec3d_add(centroid, point_as_double(pc->points[neighbors[i].index]));
    centroid = geomlib_vec3d_mul(centroid, 1.0 / (count + 1));

    double covariance[3][3] = {{0}};
    for (size_t i = 0; i <= count; i++) {
        geomlib_vec3d p = i == count ? origin : point_as_double(pc->points[neighbors[i].index]);
        geomlib_vec3d offset = geomlib_vec3d_sub(p, centroid);
        const double v[] = {offset.x, offset.y, offset.z};
        for (int j = 0; j < 3; j++) {
            for (int k = 0; k < 3; k++) covariance[j][k] += v[j] * v[k];
        }
    }

    double basis[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    /* Diagonalize the symmetric covariance matrix with Jacobi rotations. */
    for (int sweep = 0; sweep < 32; sweep++) {
        int p = 0, q = 1;
        double scale = 0;
        for (int i = 0; i < 3; i++) {
            scale = fmax(scale, fabs(covariance[i][i]));
            for (int j = i + 1; j < 3; j++) {
                if (fabs(covariance[i][j]) > fabs(covariance[p][q])) {
                    p = i;
                    q = j;
                }
            }
        }
        double off_diagonal = covariance[p][q];
        if (fabs(off_diagonal) <= DBL_EPSILON * scale) break;
        double tau = (covariance[q][q] - covariance[p][p]) / (2 * off_diagonal);
        double tangent = copysign(1.0, tau) / (fabs(tau) + hypot(1.0, tau));
        double c = 1.0 / hypot(1.0, tangent), s = tangent * c;
        covariance[p][p] -= tangent * off_diagonal;
        covariance[q][q] += tangent * off_diagonal;
        covariance[p][q] = covariance[q][p] = 0;
        for (int k = 0; k < 3; k++) {
            if (k != p && k != q) {
                double x = covariance[k][p], y = covariance[k][q];
                covariance[k][p] = covariance[p][k] = c * x - s * y;
                covariance[k][q] = covariance[q][k] = s * x + c * y;
            }
            double x = basis[k][p], y = basis[k][q];
            basis[k][p] = c * x - s * y;
            basis[k][q] = s * x + c * y;
        }
    }

    int smallest = 0, largest = 0;
    for (int i = 1; i < 3; i++) {
        if (covariance[i][i] < covariance[smallest][smallest]) smallest = i;
        if (covariance[i][i] >= covariance[largest][largest]) largest = i;
    }
    int middle = 3 - smallest - largest;
    if (covariance[middle][middle] <= 64 * DBL_EPSILON * covariance[largest][largest])
        return (geomlib_vec3){0};

    double sign = 1, magnitude = 0;
    for (int i = 0; i < 3; i++) {
        if (fabs(basis[i][smallest]) <= magnitude) continue;
        magnitude = fabs(basis[i][smallest]);
        sign = copysign(1, basis[i][smallest]);
    }
    return (geomlib_vec3){(float)(sign * basis[0][smallest]), (float)(sign * basis[1][smallest]),
                          (float)(sign * basis[2][smallest])};
}

typedef struct normal_edge {
    uint32_t from, to;
    float weight;
    bool flip;
} normal_edge;

typedef struct normal_set {
    uint32_t root;
    uint8_t rank;
    bool flip;
} normal_set;

static uint32_t normal_root(normal_set *sets, uint32_t vertex) {
    uint32_t parent = sets[vertex].root;
    if (parent != vertex) {
        sets[vertex].root = normal_root(sets, parent);
        sets[vertex].flip ^= sets[parent].flip;
    }
    return sets[vertex].root;
}

static int compare_normal_edges(const void *left, const void *right) {
    const normal_edge *a = left, *b = right;
    if (a->weight != b->weight) return a->weight < b->weight ? -1 : 1;
    if (a->from != b->from) return a->from < b->from ? -1 : 1;
    return (a->to > b->to) - (a->to < b->to);
}

/* Turn each connected group of normals outward: at the group's extreme point
 * along an axis, the outward normal of a closed surface points along that axis.
 * Of the six extremes the one whose normal is most nearly parallel decides. */
static int orient_normals_outward(const geomlib_pointcloud *pc, geomlib_vec3 *normals,
                                  const normal_set *sets) {
    size_t count = pc->point_count;
    uint32_t (*extreme)[6] = malloc(count * sizeof(*extreme));
    int8_t *flip = calloc(count, sizeof(*flip));
    if (!extreme || !flip) {
        free(extreme);
        free(flip);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t i = 0; i < count; i++)
        for (int d = 0; d < 6; d++) extreme[i][d] = UINT32_MAX;
    for (size_t i = 0; i < count; i++) {
        if (geomlib_vec3_dot(normals[i], normals[i]) == 0) continue;
        uint32_t *best = extreme[sets[i].root];
        for (int d = 0; d < 6; d++) {
            float value = (&pc->points[i].x)[d / 2];
            float current = best[d] == UINT32_MAX ? 0.0f : (&pc->points[best[d]].x)[d / 2];
            if (best[d] == UINT32_MAX || (d % 2 ? value < current : value > current))
                best[d] = (uint32_t)i;
        }
    }
    for (size_t root = 0; root < count; root++) {
        float strongest = 0.0f;
        for (int d = 0; d < 6 && extreme[root][d] != UINT32_MAX; d++) {
            float along = (&normals[extreme[root][d]].x)[d / 2] * (d % 2 ? -1.0f : 1.0f);
            if (fabsf(along) <= strongest) continue;
            strongest = fabsf(along);
            flip[root] = along < 0.0f;
        }
    }
    for (size_t i = 0; i < count; i++)
        if (flip[sets[i].root]) normals[i] = geomlib_vec3_mul(normals[i], -1);
    free(extreme);
    free(flip);
    return GEOMLIB_MESH_SUCCESS;
}

static int estimate_normals(geomlib_pointcloud *pc, int k, bool outward) {
    if (!pc || !pc->points || pc->point_count < 3 || pc->point_count > UINT32_MAX || k < 2 ||
        pc->point_capacity < pc->point_count) return GEOMLIB_MESH_ERROR_INVALID;
    size_t count = pc->point_count;
    size_t neighbors = (size_t)k < count ? (size_t)k : count - 1;
    if (pc->point_capacity > SIZE_MAX / sizeof(geomlib_vec3) ||
        count > SIZE_MAX / sizeof(normal_edge) / neighbors ||
        neighbors > SIZE_MAX / sizeof(normal_neighbor)) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t i = 0; i < count; i++)
        if (!finite_point(pc->points[i])) return GEOMLIB_MESH_ERROR_INVALID;

    geomlib_vec3 *normals = calloc(pc->point_capacity, sizeof(geomlib_vec3));
    normal_neighbor *nearest = malloc(neighbors * sizeof(*nearest));
    normal_edge *edges = malloc(count * neighbors * sizeof(*edges));
    normal_set *sets = calloc(count, sizeof(*sets));
    nearest_tree tree = {malloc(count * sizeof(nearest_item)), malloc(count),
                         malloc(count * sizeof(uint32_t))};
    int status = GEOMLIB_MESH_ERROR_MEMORY;
    if (!normals || !nearest || !edges || !sets || !tree.items || !tree.axes ||
        !tree.smallest) goto finish;
    for (size_t i = 0; i < count; i++)
        tree.items[i] = (nearest_item){pc->points[i], (uint32_t)i};
    nearest_build(&tree, 0, count);

    size_t edge_count = 0;
    for (size_t i = 0; i < count; i++) {
        size_t used = 0;
        nearest_search(&tree, 0, count, pc->points[i], (uint32_t)i, nearest, &used, neighbors);
        normals[i] = estimate_pca_normal(pc, i, nearest, used);
        sets[i].root = (uint32_t)i;
        if (geomlib_vec3_dot(normals[i], normals[i]) == 0) continue;
        for (size_t j = 0; j < used; j++)
            edges[edge_count++] = (normal_edge){(uint32_t)i, nearest[j].index, 0, false};
    }

    size_t valid = 0;
    for (size_t i = 0; i < edge_count; i++) {
        normal_edge edge = edges[i];
        geomlib_vec3 target = normals[edge.to];
        if (geomlib_vec3_dot(target, target) == 0) continue;
        float alignment = geomlib_vec3_dot(normals[edge.from], target);
        edge.weight = 1 - fabsf(alignment);
        edge.flip = alignment < 0;
        edges[valid++] = edge;
    }
    qsort(edges, valid, sizeof(*edges), compare_normal_edges);
    /* Kruskal's forest aligns neighboring normals while preserving arbitrary global sign. */
    for (size_t i = 0; i < valid; i++) {
        normal_edge edge = edges[i];
        uint32_t a = normal_root(sets, edge.from), b = normal_root(sets, edge.to);
        if (a == b) continue;
        if (sets[a].rank < sets[b].rank) {
            uint32_t temp = a;
            a = b;
            b = temp;
        }
        sets[b].root = a;
        sets[b].flip = sets[edge.from].flip ^ sets[edge.to].flip ^ edge.flip;
        if (sets[a].rank == sets[b].rank) sets[a].rank++;
    }
    for (size_t i = 0; i < count; i++) {
        normal_root(sets, (uint32_t)i);
        if (sets[i].flip) normals[i] = geomlib_vec3_mul(normals[i], -1);
    }
    if (outward) {
        status = orient_normals_outward(pc, normals, sets);
        if (status != GEOMLIB_MESH_SUCCESS) goto finish;
    }
    free(pc->normals);
    pc->normals = normals;
    normals = NULL;
    status = GEOMLIB_MESH_SUCCESS;

finish:
    free(normals);
    free(nearest);
    free(edges);
    free(sets);
    free(tree.items);
    free(tree.axes);
    free(tree.smallest);
    return status;
}

int geomlib_pointcloud_estimate_normals(geomlib_pointcloud *pc, int k) {
    return estimate_normals(pc, k, false);
}

/* Unit normals for reconstruction: the supplied ones, or an outward estimate.
 * Unusable normals become zero. The caller frees *out. */
static int reconstruction_normals(const geomlib_pointcloud *pc, geomlib_vec3 **out) {
    size_t count = pc->point_count;
    geomlib_pointcloud copy = {0};
    if (pc->normals) {
        if (count > SIZE_MAX / sizeof(**out)) return GEOMLIB_MESH_ERROR_MEMORY;
        copy.normals = malloc(count * sizeof(*copy.normals));
        if (!copy.normals) return GEOMLIB_MESH_ERROR_MEMORY;
        memcpy(copy.normals, pc->normals, count * sizeof(*copy.normals));
    } else {
        copy.points = pc->points;
        copy.point_count = copy.point_capacity = count;
        /* In a tiny cloud 12 neighbors would span the whole shape. */
        int k = count > 24 ? 12 : count > 7 ? (int)(count - 1) / 2 : 3;
        int status = estimate_normals(&copy, k, true);
        if (status != GEOMLIB_MESH_SUCCESS) return status;
    }
    for (size_t i = 0; i < count; i++) {
        float length = geomlib_vec3_length(copy.normals[i]);
        copy.normals[i] = length > 1e-12f && isfinite(length)
            ? geomlib_vec3_mul(copy.normals[i], 1.0f / length) : geomlib_vec3_create(0, 0, 0);
    }
    *out = copy.normals;
    return GEOMLIB_MESH_SUCCESS;
}

/* ============================================================================
 * Gaussian Splat Conversion
 * ============================================================================ */

int geomlib_gaussians_to_pointcloud(
    const float *positions,
    size_t count,
    geomlib_pointcloud *output
) {
    if (!positions || !output) return GEOMLIB_MESH_ERROR_INVALID;

    int result = geomlib_pointcloud_init(output, count);
    if (result != GEOMLIB_MESH_SUCCESS) return result;

    for (size_t i = 0; i < count; i++) {
        geomlib_vec3 pos = geomlib_vec3_create(
            positions[i * 3 + 0],
            positions[i * 3 + 1],
            positions[i * 3 + 2]
        );
        geomlib_pointcloud_add_point(output, pos, NULL, 1.0f);
    }

    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_gaussians_sample_points(
    const float *positions,
    const float *scales,
    const float *rotations,
    size_t count,
    int samples_per,
    geomlib_pointcloud *output
) {
    (void)rotations;
    if (!positions || !output || samples_per < 1) {
        return GEOMLIB_MESH_ERROR_INVALID;
    }

    int result = geomlib_pointcloud_init(output, count * samples_per);
    if (result != GEOMLIB_MESH_SUCCESS) return result;

    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 42, 54);

    for (size_t i = 0; i < count; i++) {
        geomlib_vec3 center = geomlib_vec3_create(
            positions[i * 3 + 0],
            positions[i * 3 + 1],
            positions[i * 3 + 2]
        );

        // Use scale or default radius
        float radius = 0.1f;
        if (scales) {
            radius = (scales[i * 3 + 0] + scales[i * 3 + 1] + scales[i * 3 + 2]) / 3.0f;
        }

        // Sample points around Gaussian center
        for (int s = 0; s < samples_per; s++) {
            // Generate random point on unit sphere
            float theta = geomlib_pcg32_nextf(&rng) * 2.0f * (float)M_PI;
            float phi = acosf(2.0f * geomlib_pcg32_nextf(&rng) - 1.0f);

            float x = sinf(phi) * cosf(theta);
            float y = sinf(phi) * sinf(theta);
            float z = cosf(phi);

            // Scale by Gaussian radius (use smaller radius for surface points)
            float r = radius * 0.5f;

            geomlib_vec3 offset = geomlib_vec3_create(x * r, y * r, z * r);
            geomlib_vec3 point = geomlib_vec3_add(center, offset);

            geomlib_pointcloud_add_point(output, point, NULL, 1.0f);
        }
    }

    return GEOMLIB_MESH_SUCCESS;
}

/* ============================================================================
 * Surface Reconstruction - Greedy Projection
 * ============================================================================ */

/* ============================================================================
 * Shared reconstruction helpers
 * ============================================================================ */

typedef struct {
    uint32_t v[3];
} recon_face;

typedef struct {
    recon_face *faces;
    size_t count;
    size_t capacity;
} recon_face_list;

static int face_list_push(recon_face_list *list, uint32_t a, uint32_t b, uint32_t c) {
    if (list->count == list->capacity) {
        size_t capacity = list->capacity ? list->capacity * 2 : 64;
        if (capacity > SIZE_MAX / sizeof(*list->faces)) return GEOMLIB_MESH_ERROR_MEMORY;
        recon_face *faces = realloc(list->faces, capacity * sizeof(*faces));
        if (!faces) return GEOMLIB_MESH_ERROR_MEMORY;
        list->faces = faces;
        list->capacity = capacity;
    }
    list->faces[list->count].v[0] = a;
    list->faces[list->count].v[1] = b;
    list->faces[list->count].v[2] = c;
    list->count++;
    return GEOMLIB_MESH_SUCCESS;
}

/* Uniform grid over the point cloud for radius queries. */
typedef struct recon_grid {
    size_t *starts;
    uint32_t *items;
    int64_t dim[3];
    geomlib_vec3 min;
    float cell;
} recon_grid;

static void recon_grid_free(recon_grid *grid) {
    if (!grid) return;
    free(grid->starts);
    free(grid->items);
    memset(grid, 0, sizeof(*grid));
}

static void recon_grid_index(const recon_grid *grid, geomlib_vec3 point, int64_t index[3]) {
    for (int i = 0; i < 3; i++) {
        float coordinate = ((&point.x)[i] - (&grid->min.x)[i]) / grid->cell;
        int64_t value = (int64_t)floorf(coordinate);
        if (value < 0) value = 0;
        if (value >= grid->dim[i]) value = grid->dim[i] - 1;
        index[i] = value;
    }
}

static int recon_grid_build(recon_grid *grid, const geomlib_pointcloud *pc, float cell) {
    memset(grid, 0, sizeof(*grid));
    if (!pc->point_count) return GEOMLIB_MESH_ERROR_INVALID;
    geomlib_aabb bounds = geomlib_pointcloud_bounds(pc);
    grid->min = bounds.min;
    grid->cell = fmaxf(cell, 1e-6f);
    uint64_t cells = 1;
    for (int i = 0; i < 3; i++) {
        float extent = (&bounds.max.x)[i] - (&bounds.min.x)[i];
        int64_t dim = (int64_t)floorf(fmaxf(extent, 0.0f) / grid->cell) + 1;
        if (dim < 1) dim = 1;
        if (dim > 1024) dim = 1024;
        grid->dim[i] = dim;
        if (cells > SIZE_MAX / (uint64_t)dim) return GEOMLIB_MESH_ERROR_MEMORY;
        cells *= (uint64_t)dim;
    }
    grid->starts = calloc((size_t)cells + 1, sizeof(*grid->starts));
    grid->items = malloc(pc->point_count * sizeof(*grid->items));
    if (!grid->starts || !grid->items) {
        recon_grid_free(grid);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t i = 0; i < pc->point_count; i++) {
        int64_t index[3];
        recon_grid_index(grid, pc->points[i], index);
        size_t cell_index = (size_t)((index[2] * grid->dim[1] + index[1]) * grid->dim[0] + index[0]);
        grid->starts[cell_index + 1]++;
    }
    for (size_t i = 0; i < (size_t)cells; i++) grid->starts[i + 1] += grid->starts[i];
    size_t *cursor = malloc((size_t)cells * sizeof(*cursor));
    if (!cursor) {
        recon_grid_free(grid);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    memcpy(cursor, grid->starts, (size_t)cells * sizeof(*cursor));
    for (size_t i = 0; i < pc->point_count; i++) {
        int64_t index[3];
        recon_grid_index(grid, pc->points[i], index);
        size_t cell_index = (size_t)((index[2] * grid->dim[1] + index[1]) * grid->dim[0] + index[0]);
        grid->items[cursor[cell_index]++] = (uint32_t)i;
    }
    free(cursor);
    return GEOMLIB_MESH_SUCCESS;
}

static size_t recon_grid_collect(const recon_grid *grid, const geomlib_pointcloud *pc,
                                 geomlib_vec3 center, float radius, uint32_t *out, size_t capacity) {
    int64_t lo[3], hi[3];
    for (int i = 0; i < 3; i++) {
        geomlib_vec3 offset = {0, 0, 0};
        (&offset.x)[i] = radius;
        int64_t low[3], high[3];
        recon_grid_index(grid, geomlib_vec3_sub(center, offset), low);
        recon_grid_index(grid, geomlib_vec3_add(center, offset), high);
        lo[i] = low[i];
        hi[i] = high[i];
    }
    size_t count = 0;
    float radius2 = radius * radius;
    for (int64_t z = lo[2]; z <= hi[2]; z++) {
        for (int64_t y = lo[1]; y <= hi[1]; y++) {
            for (int64_t x = lo[0]; x <= hi[0]; x++) {
                size_t cell_index = (size_t)((z * grid->dim[1] + y) * grid->dim[0] + x);
                for (size_t k = grid->starts[cell_index]; k < grid->starts[cell_index + 1]; k++) {
                    uint32_t index = grid->items[k];
                    geomlib_vec3 delta = geomlib_vec3_sub(pc->points[index], center);
                    if (geomlib_vec3_dot(delta, delta) > radius2) continue;
                    if (count < capacity) out[count] = index;
                    count++;
                }
            }
        }
    }
    return count;
}

static bool recon_grid_has_inside(const recon_grid *grid, const geomlib_pointcloud *pc,
                                  geomlib_vec3 center, float radius, const uint32_t exclude[3],
                                  size_t exclude_count) {
    int64_t lo[3], hi[3];
    for (int i = 0; i < 3; i++) {
        geomlib_vec3 offset = {0, 0, 0};
        (&offset.x)[i] = radius;
        int64_t low[3], high[3];
        recon_grid_index(grid, geomlib_vec3_sub(center, offset), low);
        recon_grid_index(grid, geomlib_vec3_add(center, offset), high);
        lo[i] = low[i];
        hi[i] = high[i];
    }
    float limit = radius * (1.0f - 1e-5f);
    float limit2 = limit * limit;
    for (int64_t z = lo[2]; z <= hi[2]; z++) {
        for (int64_t y = lo[1]; y <= hi[1]; y++) {
            for (int64_t x = lo[0]; x <= hi[0]; x++) {
                size_t cell_index = (size_t)((z * grid->dim[1] + y) * grid->dim[0] + x);
                for (size_t k = grid->starts[cell_index]; k < grid->starts[cell_index + 1]; k++) {
                    uint32_t index = grid->items[k];
                    bool skip = false;
                    for (size_t e = 0; e < exclude_count; e++) skip |= exclude[e] == index;
                    if (skip) continue;
                    geomlib_vec3 delta = geomlib_vec3_sub(pc->points[index], center);
                    if (geomlib_vec3_dot(delta, delta) < limit2) return true;
                }
            }
        }
    }
    return false;
}

/* Circumcenter/radius of a triangle in 3D (relative to p0). */
static geomlib_vec3 triangle_circumcenter_3d(geomlib_vec3 p0, geomlib_vec3 p1, geomlib_vec3 p2,
                                             float *radius) {
    geomlib_vec3d a = {p1.x - p0.x, p1.y - p0.y, p1.z - p0.z};
    geomlib_vec3d b = {p2.x - p0.x, p2.y - p0.y, p2.z - p0.z};
    double a2 = geomlib_vec3d_dot(a, a), b2 = geomlib_vec3d_dot(b, b), ab = geomlib_vec3d_dot(a, b);
    double det = a2 * b2 - ab * ab;
    if (!(fabs(det) > 1e-30)) {
        *radius = FLT_MAX;
        return p0;
    }
    double alpha = b2 * (a2 - ab) / (2.0 * det);
    double beta = a2 * (b2 - ab) / (2.0 * det);
    geomlib_vec3d offset = geomlib_vec3d_add(geomlib_vec3d_mul(a, alpha),
                                             geomlib_vec3d_mul(b, beta));
    *radius = (float)geomlib_vec3d_length(offset);
    return (geomlib_vec3){(float)(p0.x + offset.x), (float)(p0.y + offset.y),
                          (float)(p0.z + offset.z)};
}

/*
 * Localized Delaunay triangulation, after Gopi, Krishnan, Silva, "Surface
 * reconstruction based on lower dimensional localized Delaunay triangulation"
 * (2000): every point triangulates its neighbors in its own tangent plane, the
 * triangles that most corners agree on are accepted first, and a triangle is
 * only accepted if the surface stays an oriented manifold. Small holes left by
 * disagreeing corners are closed by ear clipping under the same tests.
 */
#define GP_NONE UINT32_MAX
#define GP_MAX_HOLE 24

typedef struct gp_candidate {
    uint32_t v[3];
    uint32_t support; /* Corners whose star has this triangle */
    float circumradius;
} gp_candidate;

typedef struct gp_neighbor {
    uint32_t index;
    float distance;
} gp_neighbor;

/* Vertex of a Voronoi cell; `site` made the cell edge that starts here. */
typedef struct gp_corner {
    double x, y;
    uint32_t site;
} gp_corner;

typedef struct gp_surface {
    const geomlib_vec3 *points;
    const geomlib_vec3 *normals; /* Unit length, or zero when unknown */
    const bool *duplicate;       /* Points left out: an earlier one is in the same place */
    float max_edge, max_circumradius, cosine;
    recon_face_list faces; /* v[0] == GP_NONE marks a removed face */
    uint32_t *head;        /* First face corner (3 * face + k) at each point */
    uint32_t *next;        /* Next corner at the same point */
    size_t next_capacity;
} gp_surface;

static int gp_compare_neighbors(const void *left, const void *right) {
    const gp_neighbor *a = left, *b = right;
    if (a->distance != b->distance) return a->distance < b->distance ? -1 : 1;
    return (a->index > b->index) - (a->index < b->index);
}

static int gp_compare_floats(const void *left, const void *right) {
    float a = *(const float *)left, b = *(const float *)right;
    return (a > b) - (a < b);
}

static int gp_compare_vertices(const gp_candidate *a, const gp_candidate *b) {
    for (int i = 0; i < 3; i++)
        if (a->v[i] != b->v[i]) return a->v[i] < b->v[i] ? -1 : 1;
    return 0;
}

static int gp_compare_faces(const void *left, const void *right) {
    return gp_compare_vertices(left, right);
}

static int gp_compare_priority(const void *left, const void *right) {
    const gp_candidate *a = left, *b = right;
    if (a->support != b->support) return a->support > b->support ? -1 : 1;
    if (a->circumradius != b->circumradius) return a->circumradius < b->circumradius ? -1 : 1;
    return gp_compare_vertices(a, b);
}

/* Default neighborhood radius: twice the distance to the 6th neighbor at the
 * 90th percentile of an evenly spread, deterministic sample of the points. */
static float gp_auto_radius(const geomlib_pointcloud *pc) {
    float radii[200];
    size_t samples = pc->point_count < 200 ? pc->point_count : 200, used = 0;
    for (size_t s = 0; s < samples; s++) {
        double fraction = (double)s * 0.6180339887498949;
        size_t i = samples == pc->point_count
            ? s : (size_t)((fraction - floor(fraction)) * (double)pc->point_count);
        float nearest[6];
        int found = 0;
        for (size_t j = 0; j < pc->point_count; j++) {
            float distance = vec3_distance(pc->points[i], pc->points[j]);
            if (!(distance > 0.0f)) continue;
            if (found == 6 && distance >= nearest[5]) continue;
            int at = found < 6 ? found++ : 5;
            while (at > 0 && distance < nearest[at - 1]) {
                nearest[at] = nearest[at - 1];
                at--;
            }
            nearest[at] = distance;
        }
        if (found) radii[used++] = nearest[found - 1];
    }
    if (!used) return 0.0f;
    qsort(radii, used, sizeof(*radii), gp_compare_floats);
    return 2.0f * radii[(used - 1) * 9 / 10];
}

static void gp_tangent_frame(geomlib_vec3 normal, geomlib_vec3 *u, geomlib_vec3 *w) {
    geomlib_vec3 axis = fabsf(normal.x) < 0.9f ? geomlib_vec3_create(1, 0, 0)
                                               : geomlib_vec3_create(0, 1, 0);
    *u = geomlib_vec3_normalize(
        geomlib_vec3_sub(axis, geomlib_vec3_mul(normal, geomlib_vec3_dot(axis, normal))));
    *w = geomlib_vec3_cross(normal, *u);
}

/* Cut away the part of the cell nearer to (dx, dy) than to the origin. A cut
 * that only touches a vertex, as for cocircular points, is ignored. */
static size_t gp_clip(const gp_corner *in, size_t count, double dx, double dy, uint32_t site,
                      gp_corner *out) {
    double half = 0.5 * (dx * dx + dy * dy), eps = 1e-5 * half;
    size_t n = 0;
    for (size_t k = 0; k < count; k++) {
        const gp_corner *a = &in[k], *b = &in[(k + 1) % count];
        double sa = a->x * dx + a->y * dy - half, sb = b->x * dx + b->y * dy - half;
        if (sa <= eps) out[n++] = *a;
        if ((sa <= eps) != (sb <= eps)) {
            double t = sa / (sa - sb);
            t = t < 0.0 ? 0.0 : t > 1.0 ? 1.0 : t;
            out[n].x = a->x + t * (b->x - a->x);
            out[n].y = a->y + t * (b->y - a->y);
            out[n++].site = sa <= eps ? site : a->site;
        }
    }
    return n;
}

static bool gp_shape_ok(const gp_surface *s, uint32_t a, uint32_t b, uint32_t c,
                        float *circumradius) {
    geomlib_vec3 pa = s->points[a], pb = s->points[b], pc = s->points[c];
    if (a == b || b == c || c == a) return false;
    if (s->duplicate[a] || s->duplicate[b] || s->duplicate[c]) return false;
    if (vec3_distance(pa, pb) > s->max_edge || vec3_distance(pb, pc) > s->max_edge ||
        vec3_distance(pc, pa) > s->max_edge) return false;
    triangle_circumcenter_3d(pa, pb, pc, circumradius);
    if (!(*circumradius <= s->max_circumradius)) return false;
    geomlib_vec3 normal = geomlib_vec3_cross(geomlib_vec3_sub(pb, pa), geomlib_vec3_sub(pc, pa));
    float length = geomlib_vec3_length(normal);
    if (!(length > 0.0f)) return false;
    normal = geomlib_vec3_mul(normal, 1.0f / length);
    const uint32_t v[3] = {a, b, c};
    geomlib_vec3 average = {0, 0, 0};
    for (int k = 0; k < 3; k++) {
        geomlib_vec3 n = s->normals[v[k]];
        if (geomlib_vec3_dot(n, n) > 0.0f && !(geomlib_vec3_dot(normal, n) > 0.0f)) return false;
        average = geomlib_vec3_add(average, n);
    }
    length = geomlib_vec3_length(average);
    return length > 0.0f && geomlib_vec3_dot(normal, average) >= (s->cosine - 1e-4f) * length;
}

/* Counterclockwise angle from p to q around v, in [0, 2 pi). */
static double gp_turn(const gp_surface *s, uint32_t v, uint32_t p, uint32_t q) {
    geomlib_vec3 n = s->normals[v];
    geomlib_vec3 a = geomlib_vec3_sub(s->points[p], s->points[v]);
    geomlib_vec3 b = geomlib_vec3_sub(s->points[q], s->points[v]);
    a = geomlib_vec3_sub(a, geomlib_vec3_mul(n, geomlib_vec3_dot(a, n)));
    b = geomlib_vec3_sub(b, geomlib_vec3_mul(n, geomlib_vec3_dot(b, n)));
    double angle = atan2(geomlib_vec3_dot(n, geomlib_vec3_cross(a, b)), geomlib_vec3_dot(a, b));
    return angle < 0.0 ? angle + 2.0 * M_PI : angle;
}

/* The other two vertices of the face at a corner, in face order. */
static void gp_corner_ends(const gp_surface *s, uint32_t corner, uint32_t *after,
                           uint32_t *before) {
    const uint32_t *v = s->faces.faces[corner / 3].v;
    *after = v[(corner % 3 + 1) % 3];
    *before = v[(corner % 3 + 2) % 3];
}

static bool gp_alive(const gp_surface *s, uint32_t corner) {
    return s->faces.faces[corner / 3].v[0] != GP_NONE;
}

/* Would face (v, after, before) overlap or fold onto a face already at v? */
static bool gp_fits_at(const gp_surface *s, uint32_t v, uint32_t after, uint32_t before) {
    const double two_pi = 2.0 * M_PI, eps = 1e-3;
    bool known = geomlib_vec3_dot(s->normals[v], s->normals[v]) > 0.0f;
    double width = known ? gp_turn(s, v, after, before) : 0.0;
    if (known && !(width > 0.0 && width < M_PI)) return false;
    for (uint32_t c = s->head[v]; c != GP_NONE; c = s->next[c]) {
        uint32_t other_after, other_before;
        if (!gp_alive(s, c)) continue;
        gp_corner_ends(s, c, &other_after, &other_before);
        if (other_after == after || other_before == before ||
            (other_after == before && other_before == after)) return false;
        if (!known) continue;
        double offset = gp_turn(s, v, after, other_after);
        if (other_after != before && offset < width - eps) return false;
        if (other_before != after &&
            two_pi - offset < gp_turn(s, v, other_after, other_before) - eps) return false;
    }
    return true;
}

/* Add the face if it keeps the surface valid. Returns a mesh status. */
static int gp_add(gp_surface *s, uint32_t a, uint32_t b, uint32_t c, bool *added) {
    *added = false;
    if (!gp_fits_at(s, a, b, c) || !gp_fits_at(s, b, c, a) || !gp_fits_at(s, c, a, b))
        return GEOMLIB_MESH_SUCCESS;
    uint32_t face = (uint32_t)s->faces.count;
    if (s->faces.count >= GP_NONE / 3) return GEOMLIB_MESH_ERROR_MEMORY;
    int status = face_list_push(&s->faces, a, b, c);
    if (status != GEOMLIB_MESH_SUCCESS) return status;
    if (s->faces.capacity > s->next_capacity) {
        if (s->faces.capacity > SIZE_MAX / 3 / sizeof(*s->next)) return GEOMLIB_MESH_ERROR_MEMORY;
        uint32_t *next = realloc(s->next, 3 * s->faces.capacity * sizeof(*next));
        if (!next) return GEOMLIB_MESH_ERROR_MEMORY;
        s->next = next;
        s->next_capacity = s->faces.capacity;
    }
    const uint32_t v[3] = {a, b, c};
    for (uint32_t k = 0; k < 3; k++) {
        s->next[3 * face + k] = s->head[v[k]];
        s->head[v[k]] = 3 * face + k;
    }
    *added = true;
    return GEOMLIB_MESH_SUCCESS;
}

/* Does a face run along the directed edge a -> b? */
static bool gp_has_edge(const gp_surface *s, uint32_t a, uint32_t b) {
    for (uint32_t c = s->head[a]; c != GP_NONE; c = s->next[c]) {
        uint32_t after, before;
        if (!gp_alive(s, c)) continue;
        gp_corner_ends(s, c, &after, &before);
        if (after == b) return true;
    }
    return false;
}

/* Walk the hole to the left of the open edge from -> to. Returns the number of
 * vertices, or 0 for a hole with more than GP_MAX_HOLE. */
static size_t gp_trace_hole(const gp_surface *s, uint32_t from, uint32_t to, uint32_t *loop) {
    size_t n = 0;
    uint32_t previous = from, current = to;
    loop[n++] = from;
    for (;;) {
        uint32_t best = GP_NONE;
        double best_turn = 0.0;
        for (uint32_t c = s->head[current]; c != GP_NONE; c = s->next[c]) {
            uint32_t after, before;
            if (!gp_alive(s, c)) continue;
            gp_corner_ends(s, c, &after, &before);
            if (gp_has_edge(s, current, before)) continue;
            double turn = gp_turn(s, current, before, previous);
            if (best == GP_NONE || turn < best_turn) {
                best = before;
                best_turn = turn;
            }
        }
        if (best == GP_NONE) return 0;
        if (current == from && best == to) return n;
        if (n == GP_MAX_HOLE) return 0;
        loop[n++] = current;
        previous = current;
        current = best;
    }
}

static int gp_fill_hole(gp_surface *s, uint32_t *loop, size_t n) {
    while (n >= 3) {
        bool rejected[GP_MAX_HOLE] = {false}, added = false;
        while (!added) {
            size_t best = n;
            float best_radius = FLT_MAX;
            for (size_t k = 0; k < n; k++) {
                float r;
                if (rejected[k]) continue;
                if (!gp_shape_ok(s, loop[k], loop[(k + 1) % n], loop[(k + 2) % n], &r)) {
                    rejected[k] = true;
                } else if (r < best_radius) {
                    best_radius = r;
                    best = k;
                }
            }
            if (best == n) return GEOMLIB_MESH_SUCCESS;
            rejected[best] = true;
            int status = gp_add(s, loop[best], loop[(best + 1) % n], loop[(best + 2) % n], &added);
            if (status != GEOMLIB_MESH_SUCCESS) return status;
            if (added) {
                size_t ear = (best + 1) % n;
                memmove(&loop[ear], &loop[ear + 1], (n - ear - 1) * sizeof(*loop));
            }
        }
        if (n-- == 3) break;
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Small gaps are better closed by a sharp or thin triangle than left open, so
 * only the edge length limit and the vertex normals restrict filling. */
static int gp_fill_holes(gp_surface *s) {
    size_t count = s->faces.count;
    s->max_circumradius = FLT_MAX;
    s->cosine = 0.0f;
    for (size_t i = 0; i < 3 * count; i++) {
        const uint32_t *v = s->faces.faces[i / 3].v;
        uint32_t a = v[i % 3], b = v[(i % 3 + 1) % 3], loop[GP_MAX_HOLE];
        if (gp_has_edge(s, b, a)) continue;
        int status = gp_fill_hole(s, loop, gp_trace_hole(s, b, a, loop));
        if (status != GEOMLIB_MESH_SUCCESS) return status;
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Where separate fans of faces meet in one point, keep only the largest fan. */
static int gp_remove_pinches(gp_surface *s, size_t point_count) {
    size_t capacity = 0;
    uint32_t *corners = NULL, *fan = NULL;
    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t v = 0; v < point_count; v++) {
            size_t n = 0, best = 0, best_size = 0;
            for (uint32_t c = s->head[v]; c != GP_NONE; c = s->next[c]) n += gp_alive(s, c);
            if (n < 2) continue;
            if (n > capacity) {
                free(corners);
                free(fan);
                capacity = 2 * n;
                corners = malloc(capacity * sizeof(*corners));
                fan = malloc(capacity * sizeof(*fan));
                if (!corners || !fan) {
                    free(corners);
                    free(fan);
                    return GEOMLIB_MESH_ERROR_MEMORY;
                }
            }
            n = 0;
            for (uint32_t c = s->head[v]; c != GP_NONE; c = s->next[c])
                if (gp_alive(s, c)) {
                    corners[n] = c;
                    fan[n] = (uint32_t)n;
                    n++;
                }
            for (size_t i = 0; i < n; i++)
                for (size_t j = 0; j < n; j++) {
                    uint32_t ai, bi, aj, bj;
                    gp_corner_ends(s, corners[i], &ai, &bi);
                    gp_corner_ends(s, corners[j], &aj, &bj);
                    if (bi != aj || fan[i] == fan[j]) continue;
                    uint32_t old = fan[j], label = fan[i];
                    for (size_t k = 0; k < n; k++)
                        if (fan[k] == old) fan[k] = label;
                }
            for (size_t i = 0; i < n; i++) {
                size_t size = 0;
                for (size_t j = 0; j < n; j++) size += fan[j] == fan[i];
                if (size > best_size) {
                    best_size = size;
                    best = fan[i];
                }
            }
            for (size_t i = 0; i < n && best_size < n; i++)
                if (fan[i] != best) {
                    s->faces.faces[corners[i] / 3].v[0] = GP_NONE;
                    changed = true;
                }
        }
    }
    free(corners);
    free(fan);
    return GEOMLIB_MESH_SUCCESS;
}

static int gp_add_star(const gp_surface *s, uint32_t i, const gp_neighbor *neighbors,
                       size_t count, float radius, gp_corner *cell, gp_corner *scratch,
                       gp_candidate **list, size_t *used, size_t *capacity) {
    geomlib_vec3 normal = s->normals[i], u, w;
    gp_tangent_frame(normal, &u, &w);
    size_t n = 4;
    for (int k = 0; k < 4; k++) {
        cell[k].x = k == 0 || k == 3 ? -radius : radius;
        cell[k].y = k < 2 ? -radius : radius;
        cell[k].site = GP_NONE;
    }
    for (size_t j = 0; j < count && n >= 3; j++) {
        geomlib_vec3 delta = geomlib_vec3_sub(s->points[neighbors[j].index], s->points[i]);
        double x = geomlib_vec3_dot(delta, u), y = geomlib_vec3_dot(delta, w);
        double flat = sqrt(x * x + y * y), length = neighbors[j].distance, reach = 0.0;
        if (!(flat > 0.25 * length)) continue;
        for (size_t k = 0; k < n; k++)
            reach = fmax(reach, cell[k].x * cell[k].x + cell[k].y * cell[k].y);
        if (length * length > 4.0 * reach) break;
        /* Unroll onto the tangent plane, keeping the distance to i. */
        n = gp_clip(cell, n, x * length / flat, y * length / flat, neighbors[j].index, scratch);
        gp_corner *swap = cell;
        cell = scratch;
        scratch = swap;
    }
    for (size_t k = 0; k < n && n >= 3; k++) {
        uint32_t v[3] = {i, cell[k].site, cell[(k + 1) % n].site};
        gp_candidate face;
        if (v[1] == GP_NONE || v[2] == GP_NONE ||
            !gp_shape_ok(s, v[0], v[1], v[2], &face.circumradius)) continue;
        int low = v[0] < v[1] ? (v[0] < v[2] ? 0 : 2) : (v[1] < v[2] ? 1 : 2);
        for (int m = 0; m < 3; m++) face.v[m] = v[(low + m) % 3];
        face.support = 1;
        if (*used == *capacity) {
            size_t grown = *capacity ? *capacity * 2 : 256;
            if (grown > SIZE_MAX / sizeof(**list)) return GEOMLIB_MESH_ERROR_MEMORY;
            gp_candidate *moved = realloc(*list, grown * sizeof(*moved));
            if (!moved) return GEOMLIB_MESH_ERROR_MEMORY;
            *list = moved;
            *capacity = grown;
        }
        (*list)[(*used)++] = face;
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Of points in the same place only the first takes part. */
static void gp_find_duplicates(const recon_grid *grid, const geomlib_pointcloud *pc,
                               float distance, uint32_t *found, bool *duplicate) {
    for (size_t i = 0; i < pc->point_count; i++) {
        size_t n = recon_grid_collect(grid, pc, pc->points[i], distance, found, pc->point_count);
        for (size_t j = 0; j < n; j++) duplicate[i] |= found[j] < i && !duplicate[found[j]];
    }
}

static int gp_write_mesh(const gp_surface *s, const geomlib_pointcloud *pc,
                         geomlib_trimesh *output) {
    size_t first = 0;
    while (first < s->faces.count && s->faces.faces[first].v[0] == GP_NONE) first++;
    if (first == s->faces.count) return GEOMLIB_MESH_ERROR_DEGENERATE;
    int status = geomlib_trimesh_init(output, pc->point_count, s->faces.count);
    for (size_t i = 0; i < pc->point_count && status == GEOMLIB_MESH_SUCCESS; i++)
        status = geomlib_trimesh_add_vertex(output, pc->points[i],
                                            pc->normals ? &pc->normals[i] : NULL, NULL);
    for (size_t i = 0; i < s->faces.count && status == GEOMLIB_MESH_SUCCESS; i++) {
        const uint32_t *v = s->faces.faces[i].v;
        if (v[0] != GP_NONE) status = geomlib_trimesh_add_triangle(output, v[0], v[1], v[2]);
    }
    if (status != GEOMLIB_MESH_SUCCESS) geomlib_trimesh_free(output);
    return status;
}

static int reconstruct_greedy_projection(
    const geomlib_pointcloud *pc,
    const geomlib_surface_params *params,
    geomlib_trimesh *output
) {
    size_t count = pc ? pc->point_count : 0;
    if (count < 3 || !pc->points || count >= GP_NONE) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < count; i++)
        if (!finite_point(pc->points[i])) return GEOMLIB_MESH_ERROR_INVALID;

    float automatic = params->search_radius > 0.0f && params->max_edge_length > 0.0f
        ? 0.0f : gp_auto_radius(pc);
    float radius = params->search_radius > 0.0f ? params->search_radius : automatic;
    float max_edge = params->max_edge_length > 0.0f ? params->max_edge_length : automatic;
    float max_angle = params->max_surface_angle > 0.0f ? params->max_surface_angle : 45.0f;
    if (!(radius > 0.0f) || !isfinite(radius)) return GEOMLIB_MESH_ERROR_DEGENERATE;
    size_t limit = params->max_neighbors > 0 ? (size_t)params->max_neighbors : count;
    if (limit < 3) limit = 3;
    if (limit > count) limit = count;

    recon_grid grid = {0};
    gp_surface surface = {0};
    gp_candidate *candidates = NULL;
    size_t used = 0, capacity = 0;
    int status = GEOMLIB_MESH_ERROR_MEMORY;
    uint32_t *found = malloc(count * sizeof(*found));
    gp_neighbor *neighbors = malloc(count * sizeof(*neighbors));
    gp_corner *cell = malloc((limit + 8) * sizeof(*cell));
    gp_corner *scratch = malloc((limit + 8) * sizeof(*scratch));
    geomlib_vec3 *normals = NULL;
    bool *duplicate = calloc(count, sizeof(*duplicate));
    surface.head = malloc(count * sizeof(*surface.head));
    if (!found || !neighbors || !cell || !scratch || !duplicate || !surface.head)
        goto finish;

    status = reconstruction_normals(pc, &normals);
    if (status != GEOMLIB_MESH_SUCCESS) goto finish;
    for (size_t i = 0; i < count; i++) surface.head[i] = GP_NONE;
    surface.points = pc->points;
    surface.normals = normals;
    surface.duplicate = duplicate;
    surface.max_edge = max_edge;
    surface.max_circumradius = radius;
    surface.cosine = cosf(max_angle * (float)M_PI / 180.0f);

    /* Bound the grid to 128 cells per axis. */
    geomlib_aabb bounds = geomlib_pointcloud_bounds(pc);
    geomlib_vec3 extent = geomlib_vec3_sub(bounds.max, bounds.min);
    float longest = fmaxf(extent.x, fmaxf(extent.y, extent.z));
    status = recon_grid_build(&grid, pc, fmaxf(radius, longest / 128.0f));
    if (status != GEOMLIB_MESH_SUCCESS) goto finish;

    gp_find_duplicates(&grid, pc, radius * 1e-5f, found, duplicate);
    for (size_t i = 0; i < count; i++) {
        if (duplicate[i] || !(geomlib_vec3_dot(normals[i], normals[i]) > 0.0f)) continue;
        size_t n = recon_grid_collect(&grid, pc, pc->points[i], radius, found, count), kept = 0;
        for (size_t j = 0; j < n; j++) {
            uint32_t k = found[j];
            /* Opposed normals belong to the other side of a thin sheet. */
            if (k == i || duplicate[k] || geomlib_vec3_dot(normals[i], normals[k]) < -0.5f)
                continue;
            neighbors[kept].index = k;
            neighbors[kept++].distance = vec3_distance(pc->points[i], pc->points[k]);
        }
        qsort(neighbors, kept, sizeof(*neighbors), gp_compare_neighbors);
        status = gp_add_star(&surface, (uint32_t)i, neighbors, kept < limit ? kept : limit,
                             radius, cell, scratch, &candidates, &used, &capacity);
        if (status != GEOMLIB_MESH_SUCCESS) goto finish;
    }

    if (used) {
        size_t unique = 0;
        qsort(candidates, used, sizeof(*candidates), gp_compare_faces);
        for (size_t i = 0; i < used; i++) {
            if (unique && gp_compare_vertices(&candidates[i], &candidates[unique - 1]) == 0)
                candidates[unique - 1].support++;
            else
                candidates[unique++] = candidates[i];
        }
        qsort(candidates, unique, sizeof(*candidates), gp_compare_priority);
        for (size_t i = 0; i < unique; i++) {
            bool added;
            const uint32_t *v = candidates[i].v;
            status = gp_add(&surface, v[0], v[1], v[2], &added);
            if (status != GEOMLIB_MESH_SUCCESS) goto finish;
        }
    }
    status = gp_fill_holes(&surface);
    if (status == GEOMLIB_MESH_SUCCESS) status = gp_remove_pinches(&surface, count);
    if (status != GEOMLIB_MESH_SUCCESS) goto finish;

    status = gp_write_mesh(&surface, pc, output);

finish:
    free(found);
    free(neighbors);
    free(cell);
    free(scratch);
    free(normals);
    free(duplicate);
    free(candidates);
    free(surface.faces.faces);
    free(surface.head);
    free(surface.next);
    recon_grid_free(&grid);
    return status;
}

/* ============================================================================
 * Surface Reconstruction - Marching Cubes
 * ============================================================================ */

static int reconstruct_marching_cubes(
    const geomlib_pointcloud *pc,
    const geomlib_surface_params *params,
    geomlib_trimesh *output
) {
    if (!pc || pc->point_count < 3) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < pc->point_count; i++)
        if (!finite_point(pc->points[i])) return GEOMLIB_MESH_ERROR_INVALID;
    geomlib_aabb bounds = geomlib_pointcloud_bounds(pc);
    geomlib_vec3 extent = geomlib_vec3_sub(bounds.max, bounds.min);
    float spacing = 1.0f;
    geomlib_pointcloud_get_stats(pc, &spacing, NULL);
    if (!(spacing > 0.0f)) spacing = 1.0f;

    float voxel = params->voxel_size > 0.0f ? params->voxel_size : spacing;
    if (!(voxel > 0.0f) || !isfinite(voxel)) return GEOMLIB_MESH_ERROR_INVALID;
    float padding = 3.0f * voxel;
    for (;;) {
        double nx = ceil(((double)extent.x + 2.0 * padding) / voxel) + 1.0;
        double ny = ceil(((double)extent.y + 2.0 * padding) / voxel) + 1.0;
        double nz = ceil(((double)extent.z + 2.0 * padding) / voxel) + 1.0;
        if (nx <= 128.0 && ny <= 128.0 && nz <= 128.0) break;
        voxel *= 1.25f;
        padding = 3.0f * voxel;
        if (!isfinite(voxel)) return GEOMLIB_MESH_ERROR_INVALID;
    }
    uint32_t resolution[3] = {
        (uint32_t)(ceil(((double)extent.x + 2.0 * padding) / voxel) + 1.0),
        (uint32_t)(ceil(((double)extent.y + 2.0 * padding) / voxel) + 1.0),
        (uint32_t)(ceil(((double)extent.z + 2.0 * padding) / voxel) + 1.0)
    };
    if (resolution[0] < 2 || resolution[1] < 2 || resolution[2] < 2)
        return GEOMLIB_MESH_ERROR_INVALID;
    size_t total = (size_t)resolution[0] * resolution[1] * resolution[2];
    if (total > SIZE_MAX / sizeof(float)) return GEOMLIB_MESH_ERROR_MEMORY;
    float *values = malloc(total * sizeof(*values));
    if (!values) return GEOMLIB_MESH_ERROR_MEMORY;
    geomlib_vec3 origin = {bounds.min.x - padding, bounds.min.y - padding,
                           bounds.min.z - padding};

    /* Oriented-point implicit field: signed distance to the nearest sample plane. */
    recon_grid grid;
    int status = recon_grid_build(&grid, pc, fmaxf(2.0f * spacing, voxel));
    uint32_t *near = malloc(pc->point_count * sizeof(*near));
    geomlib_vec3 *normals = NULL;
    if (status == GEOMLIB_MESH_SUCCESS) status = reconstruction_normals(pc, &normals);
    if (status != GEOMLIB_MESH_SUCCESS || !near) {
        free(normals);
        free(near);
        free(values);
        recon_grid_free(&grid);
        return status != GEOMLIB_MESH_SUCCESS ? status : GEOMLIB_MESH_ERROR_MEMORY;
    }
    float search = fmaxf(2.0f * spacing, voxel);
    float max_search = geomlib_vec3_length(extent) + 4.0f * padding;
    for (uint32_t z = 0; z < resolution[2]; z++) {
        for (uint32_t y = 0; y < resolution[1]; y++) {
            for (uint32_t x = 0; x < resolution[0]; x++) {
                geomlib_vec3 center = {
                    origin.x + ((float)x + 0.5f) * voxel,
                    origin.y + ((float)y + 0.5f) * voxel,
                    origin.z + ((float)z + 0.5f) * voxel
                };
                float radius = search;
                size_t count = 0;
                while (count == 0 && radius < max_search) {
                    count = recon_grid_collect(&grid, pc, center, radius, near,
                                               pc->point_count);
                    if (count > pc->point_count) count = pc->point_count;
                    if (!count) radius *= 2.0f;
                }
                float value = max_search;
                if (count) {
                    size_t nearest = near[0];
                    float best = vec3_distance(center, pc->points[nearest]);
                    for (size_t i = 1; i < count; i++) {
                        float distance = vec3_distance(center, pc->points[near[i]]);
                        if (distance < best) { best = distance; nearest = near[i]; }
                    }
                    value = geomlib_vec3_dot(geomlib_vec3_sub(center, pc->points[nearest]),
                                             normals[nearest]);
                }
                values[((size_t)z * resolution[1] + y) * resolution[0] + x] = value;
            }
        }
    }
    free(normals);
    free(near);
    recon_grid_free(&grid);

    /* Keep the level set away from the grid border so extraction is closed. */
    for (uint32_t z = 0; z < resolution[2]; z++) {
        for (uint32_t y = 0; y < resolution[1]; y++) {
            for (uint32_t x = 0; x < resolution[0]; x++) {
                if (x != 0 && y != 0 && z != 0 && x != resolution[0] - 1 &&
                    y != resolution[1] - 1 && z != resolution[2] - 1) continue;
                values[((size_t)z * resolution[1] + y) * resolution[0] + x] = max_search;
            }
        }
    }

    geomlib_sdf sdf;
    memset(&sdf, 0, sizeof(sdf));
    sdf.values = values;
    sdf.origin = origin;
    sdf.voxel_size = voxel;
    sdf.resolution[0] = resolution[0];
    sdf.resolution[1] = resolution[1];
    sdf.resolution[2] = resolution[2];
    sdf.total_voxels = total;
    sdf.extent = geomlib_vec3_create(resolution[0] * voxel, resolution[1] * voxel,
                                     resolution[2] * voxel);
    sdf.bounds.min = origin;
    sdf.bounds.max = geomlib_vec3_add(origin, sdf.extent);

    status = geomlib_sdf_to_mesh(&sdf, 0.0f, output);
    free(values);
    if (status == GEOMLIB_MESH_SUCCESS && output->triangle_count == 0) {
        geomlib_trimesh_free(output);
        status = GEOMLIB_MESH_ERROR_DEGENERATE;
    }
    return status;
}

/* ============================================================================
 * Ball Pivoting Algorithm
 * ============================================================================ */

/*
 * After Bernardini et al., "The Ball-Pivoting Algorithm for Surface
 * Reconstruction" (1999): starting from a seed triangle, a ball that rests on
 * an open edge rolls over it until it touches another point. The mesh lives in
 * a gp_surface, whose checks keep it an oriented manifold.
 */
typedef struct bp_edge {
    uint32_t from, to, opposite; /* Directed edge and third vertex of its face */
} bp_edge;

typedef struct bp_front {
    bp_edge *edges;
    size_t count, capacity;
} bp_front;

typedef struct bp_candidate {
    uint32_t point;
    double angle;
} bp_candidate;

static int bp_compare_candidates(const void *left, const void *right) {
    const bp_candidate *a = left, *b = right;
    if (a->angle != b->angle) return a->angle < b->angle ? -1 : 1;
    return (a->point > b->point) - (a->point < b->point);
}

static int bp_push(bp_front *front, uint32_t from, uint32_t to, uint32_t opposite) {
    if (front->count == front->capacity) {
        size_t capacity = front->capacity ? front->capacity * 2 : 256;
        if (capacity > SIZE_MAX / sizeof(*front->edges)) return GEOMLIB_MESH_ERROR_MEMORY;
        bp_edge *edges = realloc(front->edges, capacity * sizeof(*edges));
        if (!edges) return GEOMLIB_MESH_ERROR_MEMORY;
        front->edges = edges;
        front->capacity = capacity;
    }
    front->edges[front->count++] = (bp_edge){from, to, opposite};
    return GEOMLIB_MESH_SUCCESS;
}

/* Center of the ball resting on the outer side of face (a, b, c). */
static bool bp_ball_center(const gp_surface *s, uint32_t a, uint32_t b, uint32_t c,
                           float radius, geomlib_vec3 *center) {
    float circumradius;
    geomlib_vec3 pa = s->points[a];
    geomlib_vec3 middle = triangle_circumcenter_3d(pa, s->points[b], s->points[c],
                                                   &circumradius);
    if (!(circumradius <= radius)) return false;
    geomlib_vec3 normal = geomlib_vec3_cross(geomlib_vec3_sub(s->points[b], pa),
                                             geomlib_vec3_sub(s->points[c], pa));
    float length = geomlib_vec3_length(normal);
    if (!(length > 0.0f)) return false;
    float height = sqrtf(fmaxf(radius * radius - circumradius * circumradius, 0.0f));
    *center = geomlib_vec3_add(middle, geomlib_vec3_mul(normal, height / length));
    return true;
}

/* Add face (a, b, c) if its ball is empty and the surface allows it. */
static int bp_try_face(gp_surface *s, const recon_grid *grid, const geomlib_pointcloud *pc,
                       float radius, uint32_t a, uint32_t b, uint32_t c, bp_front *front,
                       bool *added) {
    float circumradius;
    geomlib_vec3 center;
    const uint32_t v[3] = {a, b, c};
    *added = false;
    if (!gp_shape_ok(s, a, b, c, &circumradius) ||
        !bp_ball_center(s, a, b, c, radius, &center) ||
        recon_grid_has_inside(grid, pc, center, radius, v, 3)) return GEOMLIB_MESH_SUCCESS;
    int status = gp_add(s, a, b, c, added);
    for (int k = 0; k < 3 && *added && status == GEOMLIB_MESH_SUCCESS; k++)
        if (!gp_has_edge(s, v[(k + 1) % 3], v[k]))
            status = bp_push(front, v[k], v[(k + 1) % 3], v[(k + 2) % 3]);
    return status;
}

/* Roll the ball over an open edge and add the first face it finds. */
static int bp_pivot(gp_surface *s, const recon_grid *grid, const geomlib_pointcloud *pc,
                    float radius, bp_edge edge, uint32_t *found, bp_candidate *candidates,
                    bp_front *front) {
    geomlib_vec3 from = s->points[edge.from], to = s->points[edge.to], start;
    if (!bp_ball_center(s, edge.from, edge.to, edge.opposite, radius, &start))
        return GEOMLIB_MESH_SUCCESS;
    geomlib_vec3 middle = geomlib_vec3_mul(geomlib_vec3_add(from, to), 0.5f);
    geomlib_vec3 axis = geomlib_vec3_normalize(geomlib_vec3_sub(to, from));
    geomlib_vec3 rest = geomlib_vec3_sub(start, middle);
    size_t near = recon_grid_collect(grid, pc, middle, 2.0f * radius, found, pc->point_count);
    size_t count = 0;
    for (size_t i = 0; i < near; i++) {
        uint32_t x = found[i];
        geomlib_vec3 center;
        if (x == edge.from || x == edge.to || x == edge.opposite ||
            !bp_ball_center(s, edge.to, edge.from, x, radius, &center)) continue;
        geomlib_vec3 arm = geomlib_vec3_sub(center, middle);
        double angle = atan2(geomlib_vec3_dot(axis, geomlib_vec3_cross(rest, arm)),
                             geomlib_vec3_dot(rest, arm));
        /* Points already touching the ball may come out just below zero. */
        if (angle < -1e-3) angle += 2.0 * M_PI;
        candidates[count++] = (bp_candidate){x, angle};
    }
    qsort(candidates, count, sizeof(*candidates), bp_compare_candidates);
    for (size_t i = 0; i < count; i++) {
        bool added;
        int status = bp_try_face(s, grid, pc, radius, edge.to, edge.from, candidates[i].point,
                                 front, &added);
        if (status != GEOMLIB_MESH_SUCCESS || added) return status;
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Find a first face at a point that has none, among its nearest neighbors. */
static int bp_seed(gp_surface *s, const recon_grid *grid, const geomlib_pointcloud *pc,
                   float radius, uint32_t i, uint32_t *found, gp_neighbor *neighbors,
                   bp_front *front) {
    size_t near = recon_grid_collect(grid, pc, s->points[i], 2.0f * radius, found,
                                     pc->point_count), count = 0;
    for (size_t j = 0; j < near; j++) {
        float distance = vec3_distance(s->points[i], s->points[found[j]]);
        if (distance > 0.0f) neighbors[count++] = (gp_neighbor){found[j], distance};
    }
    qsort(neighbors, count, sizeof(*neighbors), gp_compare_neighbors);
    if (count > 24) count = 24;
    for (size_t k = 1; k < count; k++)
        for (size_t j = 0; j < k; j++)
            for (int turn = 0; turn < 2; turn++) {
                bool added;
                uint32_t b = neighbors[turn ? k : j].index, c = neighbors[turn ? j : k].index;
                int status = bp_try_face(s, grid, pc, radius, i, b, c, front, &added);
                if (status != GEOMLIB_MESH_SUCCESS || added) return status;
            }
    return GEOMLIB_MESH_SUCCESS;
}

static int reconstruct_ball_pivoting(
    const geomlib_pointcloud *pc,
    const geomlib_surface_params *params,
    geomlib_trimesh *output
) {
    size_t count = pc ? pc->point_count : 0;
    if (count < 3 || !pc->points || count >= GP_NONE) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < count; i++)
        if (!finite_point(pc->points[i])) return GEOMLIB_MESH_ERROR_INVALID;
    /* Without a given radius, a small ball first and larger ones for the gaps. */
    bool automatic = !(params->ball_radius > 0.0f);
    float largest = automatic ? gp_auto_radius(pc) : params->ball_radius;
    if (!isfinite(largest)) return GEOMLIB_MESH_ERROR_INVALID;
    if (!(largest > 0.0f)) return GEOMLIB_MESH_ERROR_DEGENERATE;

    recon_grid grid = {0};
    gp_surface surface = {0};
    bp_front front = {0};
    geomlib_vec3 *normals = NULL;
    int status = GEOMLIB_MESH_ERROR_MEMORY;
    uint32_t *found = malloc(count * sizeof(*found));
    gp_neighbor *neighbors = malloc(count * sizeof(*neighbors));
    bp_candidate *candidates = malloc(count * sizeof(*candidates));
    bool *duplicate = calloc(count, sizeof(*duplicate));
    surface.head = malloc(count * sizeof(*surface.head));
    if (!found || !neighbors || !candidates || !duplicate || !surface.head) goto finish;
    status = reconstruction_normals(pc, &normals);
    if (status != GEOMLIB_MESH_SUCCESS) goto finish;
    for (size_t i = 0; i < count; i++) surface.head[i] = GP_NONE;
    surface.points = pc->points;
    surface.normals = normals;
    surface.duplicate = duplicate;
    surface.cosine = 0.2f;

    geomlib_aabb bounds = geomlib_pointcloud_bounds(pc);
    geomlib_vec3 extent = geomlib_vec3_sub(bounds.max, bounds.min);
    float longest = fmaxf(extent.x, fmaxf(extent.y, extent.z));
    static const float scales[] = {0.125f, 0.25f, 0.5f, 0.75f, 1.0f};
    for (int pass = automatic ? 0 : 4; pass < 5; pass++) {
        float radius = largest * scales[pass];
        surface.max_edge = 2.0f * radius;
        surface.max_circumradius = radius;
        recon_grid_free(&grid);
        status = recon_grid_build(&grid, pc, fmaxf(radius, longest / 128.0f));
        if (status != GEOMLIB_MESH_SUCCESS) goto finish;
        if (surface.faces.count == 0)
            gp_find_duplicates(&grid, pc, largest * 1e-5f, found, duplicate);
        /* Roll over the edges the smaller ball left open. */
        front.count = 0;
        for (size_t i = 0; i < 3 * surface.faces.count; i++) {
            const uint32_t *v = surface.faces.faces[i / 3].v;
            uint32_t a = v[i % 3], b = v[(i % 3 + 1) % 3];
            if (gp_has_edge(&surface, b, a)) continue;
            status = bp_push(&front, a, b, v[(i % 3 + 2) % 3]);
            if (status != GEOMLIB_MESH_SUCCESS) goto finish;
        }
        for (size_t seed = 0; seed <= count; seed++) {
            while (front.count) {
                bp_edge edge = front.edges[--front.count];
                if (gp_has_edge(&surface, edge.to, edge.from)) continue;
                status = bp_pivot(&surface, &grid, pc, radius, edge, found, candidates, &front);
                if (status != GEOMLIB_MESH_SUCCESS) goto finish;
            }
            if (seed == count || surface.head[seed] != GP_NONE || duplicate[seed]) continue;
            status = bp_seed(&surface, &grid, pc, radius, (uint32_t)seed, found, neighbors,
                             &front);
            if (status != GEOMLIB_MESH_SUCCESS) goto finish;
        }
    }
    if (automatic) status = gp_fill_holes(&surface);
    if (status == GEOMLIB_MESH_SUCCESS) status = gp_remove_pinches(&surface, count);
    if (status == GEOMLIB_MESH_SUCCESS) status = gp_write_mesh(&surface, pc, output);

finish:
    free(found);
    free(neighbors);
    free(candidates);
    free(duplicate);
    free(normals);
    free(front.edges);
    free(surface.faces.faces);
    free(surface.head);
    free(surface.next);
    recon_grid_free(&grid);
    return status;
}

/* ============================================================================
 * Alpha Shape Algorithm
 * ============================================================================ */

/*
 * The solid is a set of Delaunay tetrahedra and the output is its boundary.
 * With a given alpha these are the tetrahedra of circumradius below alpha. That
 * needs an alpha near the thickness of the object, so the automatic mode instead
 * rolls a ball of the size of the point spacing in from outside: it passes a
 * face if its radius is at most the face's circumradius, and what it cannot reach
 * is solid. This is the alpha shape with its enclosed voids filled.
 */
typedef struct alpha_solid {
    geomlib_delaunay3d dt;
    float *cell_radius; /* Circumradius of each tetrahedron */
    float *gate_radius; /* Circumradius of the face opposite each corner */
    bool *inside;
    size_t *starts;     /* Tetrahedra around point p: cells[starts[p] .. starts[p + 1]] */
    uint32_t *cells;
    uint32_t *stack;
} alpha_solid;

/* Corners of the face opposite corner k, counterclockwise from outside. */
static const uint8_t alpha_face[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};

static void alpha_free(alpha_solid *solid) {
    geomlib_delaunay3d_free(&solid->dt);
    free(solid->cell_radius);
    free(solid->gate_radius);
    free(solid->inside);
    free(solid->starts);
    free(solid->cells);
    free(solid->stack);
}

static int alpha_build(alpha_solid *solid, const geomlib_pointcloud *pc) {
    geomlib_delaunay3d_init(&solid->dt);
    switch (geomlib_delaunay3d_build(pc->points, pc->point_count, 1, &solid->dt)) {
        case GEOMLIB_DELAUNAY3D_SUCCESS: break;
        case GEOMLIB_DELAUNAY3D_ERROR_MEMORY: return GEOMLIB_MESH_ERROR_MEMORY;
        case GEOMLIB_DELAUNAY3D_ERROR_INVALID: return GEOMLIB_MESH_ERROR_INVALID;
        default: return GEOMLIB_MESH_ERROR_DEGENERATE;
    }
    size_t cells = solid->dt.tet_count, count = pc->point_count;
    const uint32_t *tets = solid->dt.tets;
    solid->cell_radius = malloc(cells * sizeof(float));
    solid->gate_radius = malloc(4 * cells * sizeof(float));
    solid->inside = calloc(cells, sizeof(bool));
    solid->starts = calloc(count + 2, sizeof(size_t));
    solid->cells = malloc(4 * cells * sizeof(uint32_t));
    solid->stack = malloc((cells > count ? cells : count) * sizeof(uint32_t));
    if (!solid->cell_radius || !solid->gate_radius || !solid->inside || !solid->starts ||
        !solid->cells || !solid->stack) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t t = 0; t < cells; t++) {
        const uint32_t *v = &tets[4 * t];
        geomlib_vec3 center;
        geomlib_tetrahedron_circumsphere(pc->points[v[0]], pc->points[v[1]], pc->points[v[2]],
                                         pc->points[v[3]], &center, &solid->cell_radius[t]);
        if (!isfinite(solid->cell_radius[t])) solid->cell_radius[t] = FLT_MAX;
        for (int k = 0; k < 4; k++) {
            triangle_circumcenter_3d(pc->points[v[alpha_face[k][0]]],
                                     pc->points[v[alpha_face[k][1]]],
                                     pc->points[v[alpha_face[k][2]]],
                                     &solid->gate_radius[4 * t + (size_t)k]);
            if (!isfinite(solid->gate_radius[4 * t + (size_t)k]))
                solid->gate_radius[4 * t + (size_t)k] = FLT_MAX;
            solid->starts[v[k] + 2]++;
        }
    }
    for (size_t i = 2; i < count + 2; i++) solid->starts[i] += solid->starts[i - 1];
    for (size_t i = 0; i < 4 * cells; i++)
        solid->cells[solid->starts[tets[i] + 1]++] = (uint32_t)(i / 4);
    return GEOMLIB_MESH_SUCCESS;
}

/* Mark what a ball of radius alpha cannot reach from outside. */
static void alpha_flood(alpha_solid *solid, float alpha) {
    size_t cells = solid->dt.tet_count, top = 0;
    const int32_t *neighbors = solid->dt.neighbors;
    for (size_t t = 0; t < cells; t++) solid->inside[t] = true;
    for (size_t i = 0; i < 4 * cells; i++)
        if (neighbors[i] < 0 && solid->inside[i / 4] && solid->gate_radius[i] >= alpha) {
            solid->inside[i / 4] = false;
            solid->stack[top++] = (uint32_t)(i / 4);
        }
    while (top) {
        size_t t = solid->stack[--top];
        for (size_t k = 4 * t; k < 4 * t + 4; k++) {
            int32_t next = neighbors[k];
            if (next < 0 || !solid->inside[next] || solid->gate_radius[k] < alpha) continue;
            solid->inside[next] = false;
            solid->stack[top++] = (uint32_t)next;
        }
    }
}

static bool alpha_covers_all(const alpha_solid *solid) {
    for (size_t p = 0; p < solid->dt.point_count; p++) {
        bool covered = solid->starts[p] == solid->starts[p + 1];
        for (size_t i = solid->starts[p]; i < solid->starts[p + 1] && !covered; i++)
            covered = solid->inside[solid->cells[i]];
        if (!covered) return false;
    }
    return true;
}

/* Around a point of a manifold boundary the tetrahedra inside are connected
 * through faces, and so are those outside, where all hull faces lead to the same
 * outside. `seen` and `queue` hold one entry per tetrahedron around p. */
static bool alpha_regular_point(const alpha_solid *solid, size_t p, uint8_t *seen,
                                uint32_t *queue) {
    size_t begin = solid->starts[p], n = solid->starts[p + 1] - begin;
    const uint32_t *cells = &solid->cells[begin];
    for (int side = 0; side < 2; side++) {
        size_t total = 0, head = 0, tail = 0;
        bool hull = false;
        for (size_t i = 0; i < n; i++) {
            seen[i] = solid->inside[cells[i]] != (side == 0);
            if (seen[i]) continue;
            total++;
            if (!tail) {
                seen[i] = 1;
                queue[tail++] = (uint32_t)i;
            }
        }
        while (head < tail) {
            size_t t = cells[queue[head++]];
            for (size_t k = 4 * t; k < 4 * t + 4; k++) {
                if (solid->dt.tets[k] == p) continue;
                int32_t next = solid->dt.neighbors[k];
                if (next < 0 && side == 1 && !hull) {
                    hull = true;
                    for (size_t i = 0; i < n; i++) {
                        if (seen[i]) continue;
                        for (size_t m = 4 * (size_t)cells[i]; m < 4 * (size_t)cells[i] + 4; m++)
                            if (!seen[i] && solid->dt.tets[m] != p &&
                                solid->dt.neighbors[m] < 0) {
                                seen[i] = 1;
                                queue[tail++] = (uint32_t)i;
                            }
                    }
                }
                for (size_t i = 0; next >= 0 && i < n; i++)
                    if (!seen[i] && cells[i] == (uint32_t)next) {
                        seen[i] = 1;
                        queue[tail++] = (uint32_t)i;
                    }
            }
        }
        if (tail != total) return false;
        if (side == 1 && total && !hull) {
            /* A hull point needs its outside connected to the unbounded part. */
            for (size_t i = 0; i < n; i++)
                for (size_t m = 4 * (size_t)cells[i]; m < 4 * (size_t)cells[i] + 4; m++)
                    if (solid->dt.tets[m] != p && solid->dt.neighbors[m] < 0) return false;
        }
    }
    return true;
}

/* Where the boundary touches itself, add the smallest tetrahedra around that
 * point until it no longer does. */
static int alpha_make_manifold(alpha_solid *solid) {
    size_t count = solid->dt.point_count, largest = 1, top = 0;
    for (size_t p = 0; p < count; p++)
        if (solid->starts[p + 1] - solid->starts[p] > largest)
            largest = solid->starts[p + 1] - solid->starts[p];
    uint8_t *seen = malloc(largest);
    uint32_t *queue = malloc(largest * sizeof(*queue));
    bool *queued = malloc(count * sizeof(*queued));
    if (!seen || !queue || !queued) {
        free(seen);
        free(queue);
        free(queued);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t p = count; p-- > 0;) {
        queued[p] = true;
        solid->stack[top++] = (uint32_t)p;
    }
    while (top) {
        size_t p = solid->stack[--top];
        queued[p] = false;
        while (!alpha_regular_point(solid, p, seen, queue)) {
            size_t best = SIZE_MAX;
            for (size_t i = solid->starts[p]; i < solid->starts[p + 1]; i++) {
                uint32_t t = solid->cells[i];
                if (!solid->inside[t] &&
                    (best == SIZE_MAX || solid->cell_radius[t] < solid->cell_radius[best]))
                    best = t;
            }
            if (best == SIZE_MAX) break;
            solid->inside[best] = true;
            for (size_t k = 4 * best; k < 4 * best + 4; k++) {
                uint32_t v = solid->dt.tets[k];
                if (v == p || queued[v]) continue;
                queued[v] = true;
                solid->stack[top++] = v;
            }
        }
    }
    free(seen);
    free(queue);
    free(queued);
    return GEOMLIB_MESH_SUCCESS;
}

static int reconstruct_alpha_shape(
    const geomlib_pointcloud *pc,
    const geomlib_surface_params *params,
    geomlib_trimesh *output
) {
    if (!pc || !pc->points || pc->point_count < 4) return GEOMLIB_MESH_ERROR_INVALID;
    alpha_solid solid = {0};
    gp_surface surface = {0};
    int status = alpha_build(&solid, pc);
    if (status != GEOMLIB_MESH_SUCCESS) goto finish;
    if (params->alpha > 0.0f) {
        for (size_t t = 0; t < solid.dt.tet_count; t++)
            solid.inside[t] = solid.cell_radius[t] < params->alpha;
    } else {
        /* Too small a ball slips in between the points and leaves some of them
         * bare; the smallest one that does not follows the shape most closely. */
        float alpha = fmaxf(0.2f * gp_auto_radius(pc), FLT_MIN);
        for (alpha_flood(&solid, alpha); !alpha_covers_all(&solid); alpha_flood(&solid, alpha))
            alpha *= 1.15f;
    }
    status = alpha_make_manifold(&solid);
    for (size_t t = 0; t < solid.dt.tet_count && status == GEOMLIB_MESH_SUCCESS; t++) {
        const uint32_t *v = &solid.dt.tets[4 * t];
        for (int k = 0; k < 4 && solid.inside[t] && status == GEOMLIB_MESH_SUCCESS; k++) {
            int32_t next = solid.dt.neighbors[4 * t + (size_t)k];
            if (next >= 0 && solid.inside[next]) continue;
            status = face_list_push(&surface.faces, v[alpha_face[k][0]], v[alpha_face[k][1]],
                                    v[alpha_face[k][2]]);
        }
    }
    if (status == GEOMLIB_MESH_SUCCESS)
        status = gp_write_mesh(&surface, pc, output);

finish:
    free(surface.faces.faces);
    alpha_free(&solid);
    return status;
}

/* ============================================================================
 * Surface Reconstruction - Main API
 * ============================================================================ */

geomlib_surface_params geomlib_surface_params_default(geomlib_surface_method method) {
    geomlib_surface_params params;
    memset(&params, 0, sizeof(params));

    params.method = method;
    params.search_radius = 0.0f;  // Auto
    params.max_neighbors = 20;

    switch (method) {
        case GEOMLIB_SURFACE_GREEDY_PROJECTION:
            params.max_edge_length = 0.0f;  // Auto
            params.max_surface_angle = 45.0f;
            params.max_neighbors = 100;
            break;

        case GEOMLIB_SURFACE_BALL_PIVOTING:
            params.ball_radius = 0.0f;  // Auto
            break;

        case GEOMLIB_SURFACE_MARCHING_CUBES:
            params.voxel_size = 0.0f;  // Auto
            params.iso_value = 0.5f;
            break;

        case GEOMLIB_SURFACE_ALPHA_SHAPE:
            params.alpha = 0.0f;  // Auto
            break;
    }

    return params;
}

int geomlib_reconstruct_surface(
    const geomlib_pointcloud *pc,
    const geomlib_surface_params *params,
    geomlib_trimesh *output
) {
    if (!pc || !params || !output) return GEOMLIB_MESH_ERROR_INVALID;
    if (pc->point_count < 3) return GEOMLIB_MESH_ERROR_INVALID;

    switch (params->method) {
        case GEOMLIB_SURFACE_GREEDY_PROJECTION:
            return reconstruct_greedy_projection(pc, params, output);

        case GEOMLIB_SURFACE_MARCHING_CUBES:
            return reconstruct_marching_cubes(pc, params, output);

        case GEOMLIB_SURFACE_BALL_PIVOTING:
            return reconstruct_ball_pivoting(pc, params, output);

        case GEOMLIB_SURFACE_ALPHA_SHAPE:
            return reconstruct_alpha_shape(pc, params, output);

        default:
            return GEOMLIB_MESH_ERROR_INVALID;
    }
}

int geomlib_reconstruct_surface_auto(
    const geomlib_pointcloud *pc,
    size_t target_faces,
    geomlib_trimesh *output
) {
    if (!pc || !output) return GEOMLIB_MESH_ERROR_INVALID;

    geomlib_surface_method method = target_faces
        ? GEOMLIB_SURFACE_MARCHING_CUBES
        : (pc->point_count < 1000 ? GEOMLIB_SURFACE_GREEDY_PROJECTION
                                  : GEOMLIB_SURFACE_MARCHING_CUBES);
    geomlib_surface_params params = geomlib_surface_params_default(method);
    if (target_faces) {
        float spacing = 0.0f;
        geomlib_pointcloud_get_stats(pc, &spacing, NULL);
        if (!(spacing > 0.0f)) spacing = 1.0f;
        double area = (double)pc->point_count * (double)spacing * (double)spacing;
        if (area > 0.0) {
            float edge = (float)sqrt(2.0 * area / (double)target_faces);
            float minimum = method == GEOMLIB_SURFACE_MARCHING_CUBES
                ? spacing * 0.5f : spacing * 1.5f;
            if (edge < minimum) edge = minimum;
            if (method == GEOMLIB_SURFACE_MARCHING_CUBES)
                params.voxel_size = edge;
            else {
                params.max_edge_length = edge;
                params.search_radius = edge * 2.0f;
            }
        }
    }
    return geomlib_reconstruct_surface(pc, &params, output);
}
