/*
 * geomlib - A portable geometry processing library
 * MIT License - Copyright (c) 2025 Light Transport Entertainment, Inc.
 *
 * BVH and Ray Tracing Implementation
 */

#include "geomlib_closest_internal.h"
#include "geomlib/geomlib_bvh.h"
#include "geomlib/geomlib_montecarlo.h"
#include "geomlib_closest_triangle.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

#define GEOMLIB_BVH_MAX_PRIMS_IN_LEAF 4
#define GEOMLIB_BVH_SAH_BUCKETS 12
#define GEOMLIB_BVH_TRAVERSAL_COST 0.125f
#define GEOMLIB_BVH_INTERSECTION_COST 1.0f

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

geomlib_ray geomlib_ray_create(geomlib_vec3 origin, geomlib_vec3 direction) {
    geomlib_ray ray;
    ray.origin = origin;
    ray.direction = geomlib_vec3_normalize(direction);
    ray.t_min = 0.0f;
    ray.t_max = FLT_MAX;
    return ray;
}

geomlib_vec3 geomlib_ray_at(const geomlib_ray *ray, float t) {
    geomlib_vec3 result;
    result.x = ray->origin.x + t * ray->direction.x;
    result.y = ray->origin.y + t * ray->direction.y;
    result.z = ray->origin.z + t * ray->direction.z;
    return result;
}

/* ============================================================================
 * Ray-Primitive Intersection
 * ============================================================================ */

bool geomlib_ray_triangle_intersect(
    const geomlib_ray *ray,
    geomlib_vec3 v0,
    geomlib_vec3 v1,
    geomlib_vec3 v2,
    float *t_out,
    float *u_out,
    float *v_out
) {
    /* Moller-Trumbore, written out so it inlines into BVH traversal. The
     * parallel test is relative to |d||e1||e2| so it does not depend on the
     * mesh scale or the ray direction length. */
    float e1x = v1.x - v0.x, e1y = v1.y - v0.y, e1z = v1.z - v0.z;
    float e2x = v2.x - v0.x, e2y = v2.y - v0.y, e2z = v2.z - v0.z;
    float dx = ray->direction.x, dy = ray->direction.y, dz = ray->direction.z;
    float hx = dy * e2z - dz * e2y, hy = dz * e2x - dx * e2z, hz = dx * e2y - dy * e2x;
    float a = e1x * hx + e1y * hy + e1z * hz;
    float scale = (fabsf(dx) + fabsf(dy) + fabsf(dz)) *
                  (fabsf(e1x) + fabsf(e1y) + fabsf(e1z)) *
                  (fabsf(e2x) + fabsf(e2y) + fabsf(e2z));
    float f, sx, sy, sz, u, qx, qy, qz, v, t;

    if (!(fabsf(a) > 1e-12f * scale)) {
        return false; /* parallel or degenerate */
    }
    f = 1.0f / a;
    sx = ray->origin.x - v0.x;
    sy = ray->origin.y - v0.y;
    sz = ray->origin.z - v0.z;
    u = f * (sx * hx + sy * hy + sz * hz);
    if (u < 0.0f || u > 1.0f) {
        return false;
    }
    qx = sy * e1z - sz * e1y;
    qy = sz * e1x - sx * e1z;
    qz = sx * e1y - sy * e1x;
    v = f * (dx * qx + dy * qy + dz * qz);
    if (v < 0.0f || u + v > 1.0f) {
        return false;
    }
    t = f * (e2x * qx + e2y * qy + e2z * qz);
    if (t < ray->t_min || t > ray->t_max) {
        return false;
    }
    if (t_out) *t_out = t;
    if (u_out) *u_out = u;
    if (v_out) *v_out = v;
    return true;
}

/* One axis of the slab test. Computes the parametric interval [*tlo, *thi] over
 * which the ray is inside the slab [lo, hi] along this axis, returning false if
 * the ray is parallel to the slab and outside it. Handles a zero direction
 * component explicitly so we never form 0*inf = NaN. */
static bool slab_axis(float origin, float dir, float lo, float hi,
                      float *tlo, float *thi) {
    if (fabsf(dir) < 1e-20f) {
        /* Ray parallel to this slab: inside it for all t iff the origin lies
         * within [lo, hi]; otherwise it can never intersect. */
        if (origin < lo || origin > hi) return false;
        *tlo = -INFINITY;
        *thi = INFINITY;
        return true;
    }
    float inv = 1.0f / dir;
    float ta = (lo - origin) * inv;
    float tb = (hi - origin) * inv;
    if (ta > tb) { float tmp = ta; ta = tb; tb = tmp; }
    *tlo = ta;
    *thi = tb;
    return true;
}

bool geomlib_ray_aabb_intersect(
    const geomlib_ray *ray,
    const geomlib_aabb *aabb
) {
    float txlo, txhi, tylo, tyhi, tzlo, tzhi;
    if (!slab_axis(ray->origin.x, ray->direction.x, aabb->min.x, aabb->max.x, &txlo, &txhi) ||
        !slab_axis(ray->origin.y, ray->direction.y, aabb->min.y, aabb->max.y, &tylo, &tyhi) ||
        !slab_axis(ray->origin.z, ray->direction.z, aabb->min.z, aabb->max.z, &tzlo, &tzhi)) {
        return false;
    }

    float tmin = fmaxf(fmaxf(txlo, tylo), tzlo);
    float tmax = fminf(fminf(txhi, tyhi), tzhi);

    /* Ray intersects AABB if tmax >= max(0, tmin) && tmin < ray.t_max */
    return tmax >= fmaxf(0.0f, tmin) && tmin < ray->t_max;
}

/* ============================================================================
 * BVH Construction Helpers
 * ============================================================================ */

typedef struct bvh_build_node {
    geomlib_aabb bounds;
    uint32_t first_prim_offset;
    uint32_t prim_count;
    uint32_t split_axis;
    uint32_t left_child;
    uint32_t right_child;
} bvh_build_node;

typedef struct bvh_primitive_info {
    uint32_t primitive_index;
    geomlib_vec3 centroid;
    geomlib_aabb bounds;
} bvh_primitive_info;

typedef struct sah_bucket {
    uint32_t count;
    geomlib_aabb bounds;
} sah_bucket;

static geomlib_aabb compute_triangle_bounds(
    const geomlib_trimesh *mesh,
    uint32_t tri_idx
) {
    uint32_t i0 = mesh->indices[tri_idx * 3 + 0];
    uint32_t i1 = mesh->indices[tri_idx * 3 + 1];
    uint32_t i2 = mesh->indices[tri_idx * 3 + 2];

    geomlib_vec3 v0 = mesh->vertices[i0];
    geomlib_vec3 v1 = mesh->vertices[i1];
    geomlib_vec3 v2 = mesh->vertices[i2];

    geomlib_aabb bounds;
    bounds.min.x = fminf(fminf(v0.x, v1.x), v2.x);
    bounds.min.y = fminf(fminf(v0.y, v1.y), v2.y);
    bounds.min.z = fminf(fminf(v0.z, v1.z), v2.z);
    bounds.max.x = fmaxf(fmaxf(v0.x, v1.x), v2.x);
    bounds.max.y = fmaxf(fmaxf(v0.y, v1.y), v2.y);
    bounds.max.z = fmaxf(fmaxf(v0.z, v1.z), v2.z);

    return bounds;
}

static geomlib_vec3 aabb_centroid(const geomlib_aabb *aabb) {
    geomlib_vec3 centroid;
    centroid.x = (aabb->min.x + aabb->max.x) * 0.5f;
    centroid.y = (aabb->min.y + aabb->max.y) * 0.5f;
    centroid.z = (aabb->min.z + aabb->max.z) * 0.5f;
    return centroid;
}

static float aabb_surface_area(const geomlib_aabb *aabb) {
    geomlib_vec3 size = geomlib_vec3_sub(aabb->max, aabb->min);
    return 2.0f * (size.x * size.y + size.y * size.z + size.z * size.x);
}

static geomlib_aabb aabb_union(const geomlib_aabb *a, const geomlib_aabb *b) {
    geomlib_aabb result;
    result.min.x = fminf(a->min.x, b->min.x);
    result.min.y = fminf(a->min.y, b->min.y);
    result.min.z = fminf(a->min.z, b->min.z);
    result.max.x = fmaxf(a->max.x, b->max.x);
    result.max.y = fmaxf(a->max.y, b->max.y);
    result.max.z = fmaxf(a->max.z, b->max.z);
    return result;
}

static int compare_primitive_x(const void *a, const void *b) {
    const bvh_primitive_info *pa = (const bvh_primitive_info *)a;
    const bvh_primitive_info *pb = (const bvh_primitive_info *)b;
    if (pa->centroid.x < pb->centroid.x) return -1;
    if (pa->centroid.x > pb->centroid.x) return 1;
    return 0;
}

static int compare_primitive_y(const void *a, const void *b) {
    const bvh_primitive_info *pa = (const bvh_primitive_info *)a;
    const bvh_primitive_info *pb = (const bvh_primitive_info *)b;
    if (pa->centroid.y < pb->centroid.y) return -1;
    if (pa->centroid.y > pb->centroid.y) return 1;
    return 0;
}

static int compare_primitive_z(const void *a, const void *b) {
    const bvh_primitive_info *pa = (const bvh_primitive_info *)a;
    const bvh_primitive_info *pb = (const bvh_primitive_info *)b;
    if (pa->centroid.z < pb->centroid.z) return -1;
    if (pa->centroid.z > pb->centroid.z) return 1;
    return 0;
}

static uint32_t build_bvh_recursive(
    geomlib_bvh *bvh,
    bvh_primitive_info *primitives,
    uint32_t start,
    uint32_t end,
    geomlib_bvh_build_quality quality
) {
    uint32_t node_idx = bvh->node_count++;

    if (bvh->node_count > bvh->node_capacity) {
        /* Expand node array */
        bvh->node_capacity *= 2;
        bvh->nodes = (geomlib_bvh_node *)realloc(
            bvh->nodes,
            sizeof(geomlib_bvh_node) * bvh->node_capacity
        );
    }

    geomlib_bvh_node *node = &bvh->nodes[node_idx];
    uint32_t prim_count = end - start;

    /* Compute bounds for all primitives */
    geomlib_aabb bounds = primitives[start].bounds;
    geomlib_aabb centroid_bounds = {{primitives[start].centroid.x, primitives[start].centroid.y, primitives[start].centroid.z},
                                     {primitives[start].centroid.x, primitives[start].centroid.y, primitives[start].centroid.z}};

    for (uint32_t i = start + 1; i < end; i++) {
        bounds = aabb_union(&bounds, &primitives[i].bounds);
        centroid_bounds.min.x = fminf(centroid_bounds.min.x, primitives[i].centroid.x);
        centroid_bounds.min.y = fminf(centroid_bounds.min.y, primitives[i].centroid.y);
        centroid_bounds.min.z = fminf(centroid_bounds.min.z, primitives[i].centroid.z);
        centroid_bounds.max.x = fmaxf(centroid_bounds.max.x, primitives[i].centroid.x);
        centroid_bounds.max.y = fmaxf(centroid_bounds.max.y, primitives[i].centroid.y);
        centroid_bounds.max.z = fmaxf(centroid_bounds.max.z, primitives[i].centroid.z);
    }

    node->bounds = bounds;

    /* Create leaf if few primitives or centroids degenerate */
    geomlib_vec3 centroid_extent = geomlib_vec3_sub(centroid_bounds.max, centroid_bounds.min);
    bool degenerate = (centroid_extent.x < 1e-6f && centroid_extent.y < 1e-6f && centroid_extent.z < 1e-6f);

    if (prim_count <= GEOMLIB_BVH_MAX_PRIMS_IN_LEAF || degenerate) {
        /* Create leaf node */
        node->is_leaf = true;
        node->data.leaf.primitive_offset = start;
        node->data.leaf.primitive_count = prim_count;
        node->axis = 0;
        return node_idx;
    }

    /* Choose split axis (longest centroid extent) */
    uint32_t split_axis = 0;
    if (centroid_extent.y > centroid_extent.x) split_axis = 1;
    if (centroid_extent.z > centroid_extent.x && centroid_extent.z > centroid_extent.y) split_axis = 2;

    node->axis = split_axis;
    node->is_leaf = false;

    uint32_t mid = start + prim_count / 2;

    /* Split using SAH or median based on quality */
    if (quality >= GEOMLIB_BVH_QUALITY_MEDIUM && prim_count > GEOMLIB_BVH_MAX_PRIMS_IN_LEAF) {
        /* SAH split */
        sah_bucket buckets[GEOMLIB_BVH_SAH_BUCKETS];
        memset(buckets, 0, sizeof(buckets));

        /* Assign primitives to buckets */
        float centroid_min = (split_axis == 0) ? centroid_bounds.min.x :
                            (split_axis == 1) ? centroid_bounds.min.y : centroid_bounds.min.z;
        float centroid_max = (split_axis == 0) ? centroid_bounds.max.x :
                            (split_axis == 1) ? centroid_bounds.max.y : centroid_bounds.max.z;
        float extent = centroid_max - centroid_min;

        if (extent > 1e-6f) {
            for (uint32_t i = start; i < end; i++) {
                float centroid_val = (split_axis == 0) ? primitives[i].centroid.x :
                                    (split_axis == 1) ? primitives[i].centroid.y :
                                                        primitives[i].centroid.z;
                uint32_t bucket_idx = (uint32_t)(GEOMLIB_BVH_SAH_BUCKETS *
                    ((centroid_val - centroid_min) / extent));
                if (bucket_idx >= GEOMLIB_BVH_SAH_BUCKETS) bucket_idx = GEOMLIB_BVH_SAH_BUCKETS - 1;

                buckets[bucket_idx].count++;
                if (buckets[bucket_idx].count == 1) {
                    buckets[bucket_idx].bounds = primitives[i].bounds;
                } else {
                    buckets[bucket_idx].bounds = aabb_union(&buckets[bucket_idx].bounds, &primitives[i].bounds);
                }
            }

            /* Compute costs for splitting at each bucket boundary */
            float min_cost = FLT_MAX;
            uint32_t min_cost_split = 0;

            for (uint32_t i = 0; i < GEOMLIB_BVH_SAH_BUCKETS - 1; i++) {
                geomlib_aabb left_bounds = buckets[0].bounds;
                uint32_t left_count = buckets[0].count;
                for (uint32_t j = 1; j <= i; j++) {
                    if (buckets[j].count > 0) {
                        left_bounds = aabb_union(&left_bounds, &buckets[j].bounds);
                        left_count += buckets[j].count;
                    }
                }

                geomlib_aabb right_bounds = buckets[i + 1].bounds;
                uint32_t right_count = buckets[i + 1].count;
                for (uint32_t j = i + 2; j < GEOMLIB_BVH_SAH_BUCKETS; j++) {
                    if (buckets[j].count > 0) {
                        right_bounds = aabb_union(&right_bounds, &buckets[j].bounds);
                        right_count += buckets[j].count;
                    }
                }

                if (left_count > 0 && right_count > 0) {
                    float cost = GEOMLIB_BVH_TRAVERSAL_COST +
                                (left_count * aabb_surface_area(&left_bounds) +
                                 right_count * aabb_surface_area(&right_bounds)) /
                                aabb_surface_area(&bounds) * GEOMLIB_BVH_INTERSECTION_COST;

                    if (cost < min_cost) {
                        min_cost = cost;
                        min_cost_split = i;
                    }
                }
            }

            /* Partition primitives based on best split */
            bvh_primitive_info *pmid = primitives + start;
            for (uint32_t i = start; i < end; i++) {
                float centroid_val = (split_axis == 0) ? primitives[i].centroid.x :
                                    (split_axis == 1) ? primitives[i].centroid.y :
                                                        primitives[i].centroid.z;
                uint32_t bucket_idx = (uint32_t)(GEOMLIB_BVH_SAH_BUCKETS *
                    ((centroid_val - centroid_min) / extent));
                if (bucket_idx >= GEOMLIB_BVH_SAH_BUCKETS) bucket_idx = GEOMLIB_BVH_SAH_BUCKETS - 1;

                if (bucket_idx <= min_cost_split) {
                    bvh_primitive_info tmp = *pmid;
                    *pmid = primitives[i];
                    primitives[i] = tmp;
                    pmid++;
                }
            }

            mid = (uint32_t)(pmid - primitives);
            if (mid == start || mid == end) mid = start + prim_count / 2;
        }
    } else {
        /* Median split (fast) */
        if (split_axis == 0) {
            qsort(primitives + start, prim_count, sizeof(bvh_primitive_info), compare_primitive_x);
        } else if (split_axis == 1) {
            qsort(primitives + start, prim_count, sizeof(bvh_primitive_info), compare_primitive_y);
        } else {
            qsort(primitives + start, prim_count, sizeof(bvh_primitive_info), compare_primitive_z);
        }
    }

    /* Recursively build children */
    uint32_t left = build_bvh_recursive(bvh, primitives, start, mid, quality);
    uint32_t right = build_bvh_recursive(bvh, primitives, mid, end, quality);

    node = &bvh->nodes[node_idx];  /* Refresh pointer after recursion */
    node->data.interior.left_child = left;
    node->data.interior.right_child = right;

    return node_idx;
}

/* ============================================================================
 * BVH Construction
 * ============================================================================ */

int geomlib_bvh_build(
    geomlib_bvh *bvh,
    const geomlib_trimesh *mesh,
    geomlib_bvh_build_quality quality
) {
    if (!bvh || !mesh || mesh->triangle_count == 0) {
        return GEOMLIB_MESH_ERROR_INVALID;
    }

    bvh->mesh = mesh;
    bvh->primitive_count = mesh->triangle_count;
    bvh->node_count = 0;
    /* Grow geometrically instead of reserving 2T nodes up front: the build
     * path already handles expansion, and the upfront estimate dominates the
     * construction peak for large meshes. */
    bvh->node_capacity = mesh->triangle_count < 128 ? mesh->triangle_count * 2 : 256;

    bvh->nodes = (geomlib_bvh_node *)malloc(sizeof(geomlib_bvh_node) * bvh->node_capacity);
    bvh->primitive_indices = (uint32_t *)malloc(sizeof(uint32_t) * bvh->primitive_count);

    if (!bvh->nodes || !bvh->primitive_indices) {
        geomlib_bvh_free(bvh);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    /* Build primitive info array */
    bvh_primitive_info *primitives = (bvh_primitive_info *)malloc(
        sizeof(bvh_primitive_info) * mesh->triangle_count
    );

    if (!primitives) {
        geomlib_bvh_free(bvh);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    for (size_t i = 0; i < mesh->triangle_count; i++) {
        primitives[i].primitive_index = (uint32_t)i;
        primitives[i].bounds = compute_triangle_bounds(mesh, (uint32_t)i);
        primitives[i].centroid = aabb_centroid(&primitives[i].bounds);
    }

    /* Build BVH */
    build_bvh_recursive(bvh, primitives, 0, (uint32_t)mesh->triangle_count, quality);

    /* Copy reordered primitive indices */
    for (size_t i = 0; i < mesh->triangle_count; i++) {
        bvh->primitive_indices[i] = primitives[i].primitive_index;
    }

    free(primitives);

    /* Shrink the upfront 2T node estimate to the nodes actually used. Large
     * blocks are mmap-backed, so the tail is returned to the OS. */
    if (bvh->node_count < bvh->node_capacity) {
        geomlib_bvh_node *shrunk = (geomlib_bvh_node *)realloc(
            bvh->nodes, sizeof(geomlib_bvh_node) * bvh->node_count);
        if (shrunk) {
            bvh->nodes = shrunk;
            bvh->node_capacity = bvh->node_count;
        }
    }

    return GEOMLIB_MESH_SUCCESS;
}

void geomlib_bvh_free(geomlib_bvh *bvh) {
    if (bvh) {
        free(bvh->nodes);
        free(bvh->primitive_indices);
        bvh->nodes = NULL;
        bvh->primitive_indices = NULL;
        bvh->node_count = 0;
        bvh->node_capacity = 0;
        bvh->primitive_count = 0;
        bvh->mesh = NULL;
    }
}

static void compute_bvh_stats_recursive(
    const geomlib_bvh *bvh,
    uint32_t node_idx,
    uint32_t depth,
    uint32_t *max_depth,
    uint32_t *leaf_count,
    uint64_t *total_leaf_prims
) {
    const geomlib_bvh_node *node = &bvh->nodes[node_idx];

    if (depth > *max_depth) {
        *max_depth = depth;
    }

    if (node->is_leaf) {
        (*leaf_count)++;
        *total_leaf_prims += node->data.leaf.primitive_count;
    } else {
        compute_bvh_stats_recursive(bvh, node->data.interior.left_child, depth + 1,
                                    max_depth, leaf_count, total_leaf_prims);
        compute_bvh_stats_recursive(bvh, node->data.interior.right_child, depth + 1,
                                    max_depth, leaf_count, total_leaf_prims);
    }
}

void geomlib_bvh_get_stats(
    const geomlib_bvh *bvh,
    uint32_t *max_depth_out,
    uint32_t *leaf_count_out,
    float *avg_leaf_size_out
) {
    uint32_t max_depth = 0;
    uint32_t leaf_count = 0;
    uint64_t total_leaf_prims = 0;

    if (bvh && bvh->node_count > 0) {
        compute_bvh_stats_recursive(bvh, 0, 0, &max_depth, &leaf_count, &total_leaf_prims);
    }

    if (max_depth_out) *max_depth_out = max_depth;
    if (leaf_count_out) *leaf_count_out = leaf_count;
    if (avg_leaf_size_out) {
        *avg_leaf_size_out = (leaf_count > 0) ? ((float)total_leaf_prims / leaf_count) : 0.0f;
    }
}

/* ============================================================================
 * BVH Ray Queries
 * ============================================================================ */

/* Precomputed per-ray data for slab tests. A zero direction component maps
 * to a huge finite reciprocal so (bound - origin) * inv never forms 0 * inf. */
typedef struct bvh_ray_ctx {
    geomlib_ray ray;
    float inv[3];
} bvh_ray_ctx;

static float safe_inv(float d) {
    if (fabsf(d) < 1e-30f) return d < 0.0f ? -1e30f : 1e30f;
    return 1.0f / d;
}

/* Entry distance of the ray into a node box, or +inf when it misses within
 * [max(t_min, 0), t_max]. */
/* Branch-free-friendly min/max; fminf/fmaxf become libm calls without
 * -ffast-math. NaN inputs cannot arise here (see safe_inv). */
#define BVH_MIN(a, b) ((a) < (b) ? (a) : (b))
#define BVH_MAX(a, b) ((a) > (b) ? (a) : (b))

static float node_entry(const bvh_ray_ctx *c, const geomlib_aabb *b) {
    float t0x = (b->min.x - c->ray.origin.x) * c->inv[0], t1x = (b->max.x - c->ray.origin.x) * c->inv[0];
    float t0y = (b->min.y - c->ray.origin.y) * c->inv[1], t1y = (b->max.y - c->ray.origin.y) * c->inv[1];
    float t0z = (b->min.z - c->ray.origin.z) * c->inv[2], t1z = (b->max.z - c->ray.origin.z) * c->inv[2];
    float nx = BVH_MIN(t0x, t1x), fx = BVH_MAX(t0x, t1x);
    float ny = BVH_MIN(t0y, t1y), fy = BVH_MAX(t0y, t1y);
    float nz = BVH_MIN(t0z, t1z), fz = BVH_MAX(t0z, t1z);
    float tn = BVH_MAX(BVH_MAX(nx, ny), nz);
    float tf = BVH_MIN(BVH_MIN(fx, fy), fz);
    float tmin0 = BVH_MAX(c->ray.t_min, 0.0f);
    float lo = BVH_MAX(tn, tmin0);
    /* Inflate the far bound slightly so grazing rays are not lost to rounding. */
    if (lo > tf * 1.00000024f + 1e-30f || tn > c->ray.t_max) return INFINITY;
    return lo;
}

#define BVH_STACK 64

/* Front-to-back traversal from `root`. Records the closest hit primitive in
 * *best_prim / c->ray.t_max (and u, v). On stack overflow the subtree is
 * traversed by a recursive call rather than dropped. */
static bool traverse_from(const geomlib_bvh *bvh, bvh_ray_ctx *c, uint32_t root, bool any_hit,
                          uint32_t *best_prim, float *bu, float *bv) {
    uint32_t stack[BVH_STACK];
    float stack_t[BVH_STACK];
    int sp = 0;
    bool found = false;
    float t0 = node_entry(c, &bvh->nodes[root].bounds);
    if (t0 == INFINITY) return false;
    stack[sp] = root;
    stack_t[sp++] = t0;
    while (sp > 0) {
        const geomlib_bvh_node *node;
        --sp;
        if (stack_t[sp] > c->ray.t_max) continue;
        node = &bvh->nodes[stack[sp]];
        if (node->is_leaf) {
            uint32_t i;
            for (i = 0; i < node->data.leaf.primitive_count; i++) {
                uint32_t prim = bvh->primitive_indices[node->data.leaf.primitive_offset + i];
                const uint32_t *tri = &bvh->mesh->indices[prim * 3];
                float t, u, v;
                if (geomlib_ray_triangle_intersect(&c->ray, bvh->mesh->vertices[tri[0]],
                                                   bvh->mesh->vertices[tri[1]],
                                                   bvh->mesh->vertices[tri[2]], &t, &u, &v)) {
                    found = true;
                    *best_prim = prim;
                    *bu = u;
                    *bv = v;
                    c->ray.t_max = t;
                    if (any_hit) return true;
                }
            }
        } else {
            uint32_t l = node->data.interior.left_child, r = node->data.interior.right_child;
            float tl = node_entry(c, &bvh->nodes[l].bounds);
            float tr = node_entry(c, &bvh->nodes[r].bounds);
            uint32_t near_n = l, far_n = r;
            float near_t = tl, far_t = tr;
            if (tr < tl) { near_n = r; far_n = l; near_t = tr; far_t = tl; }
            if (far_t != INFINITY) {
                if (sp < BVH_STACK) { stack[sp] = far_n; stack_t[sp++] = far_t; }
                else if (traverse_from(bvh, c, far_n, any_hit, best_prim, bu, bv)) {
                    found = true;
                    if (any_hit) return true;
                }
            }
            if (near_t != INFINITY) {
                if (sp < BVH_STACK) { stack[sp] = near_n; stack_t[sp++] = near_t; }
                else if (traverse_from(bvh, c, near_n, any_hit, best_prim, bu, bv)) {
                    found = true;
                    if (any_hit) return true;
                }
            }
        }
    }
    return found;
}

static bool traverse_bvh_ray(
    const geomlib_bvh *bvh,
    const geomlib_ray *ray,
    geomlib_ray_hit *closest_hit,
    bool any_hit
) {
    bvh_ray_ctx c;
    uint32_t prim = 0;
    float u = 0.0f, v = 0.0f;
    if (bvh->node_count == 0) {
        return false;
    }
    c.ray = *ray;
    c.inv[0] = safe_inv(ray->direction.x);
    c.inv[1] = safe_inv(ray->direction.y);
    c.inv[2] = safe_inv(ray->direction.z);
    if (!traverse_from(bvh, &c, 0, any_hit, &prim, &u, &v)) return false;
    if (closest_hit && !any_hit) {
        const uint32_t *tri = &bvh->mesh->indices[prim * 3];
        float t = c.ray.t_max;
        closest_hit->hit = true;
        closest_hit->t = t;
        closest_hit->position = geomlib_ray_at(ray, t);
        closest_hit->barycentric.x = 1.0f - u - v;
        closest_hit->barycentric.y = u;
        closest_hit->barycentric.z = v;
        closest_hit->primitive_id = prim;
        if (bvh->mesh->normals) {
            geomlib_vec3 n = geomlib_vec3_add(
                geomlib_vec3_add(geomlib_vec3_mul(bvh->mesh->normals[tri[0]], 1.0f - u - v),
                                 geomlib_vec3_mul(bvh->mesh->normals[tri[1]], u)),
                geomlib_vec3_mul(bvh->mesh->normals[tri[2]], v));
            closest_hit->normal = geomlib_vec3_normalize(n);
        } else {
            geomlib_vec3 v0 = bvh->mesh->vertices[tri[0]];
            geomlib_vec3 e1 = geomlib_vec3_sub(bvh->mesh->vertices[tri[1]], v0);
            geomlib_vec3 e2 = geomlib_vec3_sub(bvh->mesh->vertices[tri[2]], v0);
            closest_hit->normal = geomlib_vec3_normalize(geomlib_vec3_cross(e1, e2));
        }
    }
    return true;
}

bool geomlib_bvh_trace_ray(
    const geomlib_bvh *bvh,
    const geomlib_ray *ray,
    geomlib_ray_hit *hit
) {
    if (hit) {
        hit->hit = false;
    }
    return traverse_bvh_ray(bvh, ray, hit, false);
}

bool geomlib_bvh_test_occlusion(
    const geomlib_bvh *bvh,
    const geomlib_ray *ray
) {
    return traverse_bvh_ray(bvh, ray, NULL, true);
}

/* ============================================================================
 * BVH Point Queries
 * ============================================================================ */

/* Double-precision box distance with conservative `<=` pruning, so a leaf
 * containing the true closest point is never dropped by rounding. */
static double point_box_dist2(const geomlib_aabb *b, geomlib_vec3 q) {
    double dx = BVH_MAX(BVH_MAX((double)b->min.x - q.x, 0.0), (double)q.x - b->max.x);
    double dy = BVH_MAX(BVH_MAX((double)b->min.y - q.y, 0.0), (double)q.y - b->max.y);
    double dz = BVH_MAX(BVH_MAX((double)b->min.z - q.z, 0.0), (double)q.z - b->max.z);
    return dx * dx + dy * dy + dz * dz;
}

/* Nearest-first closest-point search from `root`; on stack overflow the
 * subtree is searched recursively instead of being dropped. */
static void closest_from(const geomlib_bvh *bvh, geomlib_vec3 q, uint32_t root, double *best2,
                         geomlib_vec3 *best_pt, uint32_t *best_prim, uint32_t seed) {
    uint32_t stack[BVH_STACK];
    double stack_d[BVH_STACK];
    int sp = 0;
    stack[sp] = root;
    stack_d[sp++] = point_box_dist2(&bvh->nodes[root].bounds, q);
    while (sp > 0) {
        const geomlib_bvh_node *node;
        --sp;
        if (stack_d[sp] > *best2) continue;
        node = &bvh->nodes[stack[sp]];
visit:
        if (node->is_leaf) {
            uint32_t i;
            for (i = 0; i < node->data.leaf.primitive_count; i++) {
                uint32_t prim = bvh->primitive_indices[node->data.leaf.primitive_offset + i];
                if (prim == seed) {
                    /* The seed is already projected. Until the first hit,
                     * best2 is its inclusive bound and best_pt its point. */
                    if (*best_prim == UINT32_MAX) {
                        *best_prim = prim;
                        if (*best2 == 0.0) return;
                    }
                    continue;
                }
                const uint32_t *tri = &bvh->mesh->indices[prim * 3];
                /* A leaf can span several disjoint triangles. Skip the
                 * extended-precision projection when the individual
                 * bounds already exclude a closer point. */
                if (*best2 < DBL_MAX) {
                    geomlib_aabb bounds = compute_triangle_bounds(bvh->mesh, prim);
                    if (point_box_dist2(&bounds, q) > *best2) continue;
                }
                geomlib_vec3 pt = cp_triangle(q, bvh->mesh->vertices[tri[0]],
                                            bvh->mesh->vertices[tri[1]],
                                            bvh->mesh->vertices[tri[2]]);
                double dx = (double)pt.x - q.x, dy = (double)pt.y - q.y, dz = (double)pt.z - q.z;
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < *best2 || (d2 == *best2 && *best_prim == UINT32_MAX)) {
                    *best2 = d2;
                    *best_pt = pt;
                    *best_prim = prim;
                    if (d2 == 0.0) return;
                }
            }
        } else {
            uint32_t l = node->data.interior.left_child, r = node->data.interior.right_child;
            double dl = point_box_dist2(&bvh->nodes[l].bounds, q);
            double dr = point_box_dist2(&bvh->nodes[r].bounds, q);
            uint32_t near_n = l, far_n = r;
            double near_d = dl, far_d = dr;
            if (dr < dl) { near_n = r; far_n = l; near_d = dr; far_d = dl; }
            if (far_d <= *best2) {
                if (sp < BVH_STACK) { stack[sp] = far_n; stack_d[sp++] = far_d; }
                else closest_from(bvh, q, far_n, best2, best_pt, best_prim, seed);
            }
            if (near_d <= *best2) {
                node = &bvh->nodes[near_n];
                goto visit;
            }
        }
    }
}

bool geomlib_bvh_project_hint(const geomlib_bvh *bvh, geomlib_vec3 q, geomlib_vec3 *pt,
                              uint32_t *hint)
{
    double bound = DBL_MAX;
    uint32_t seed = UINT32_MAX;
    if (!bvh->node_count) return false;
    if (*hint < bvh->mesh->triangle_count) {
        const uint32_t *tri = bvh->mesh->indices + 3 * (size_t)*hint;
        const geomlib_vec3 *v = bvh->mesh->vertices;
        geomlib_vec3 p = cp_triangle(q, v[tri[0]], v[tri[1]], v[tri[2]]);
        double dx = (double)p.x - q.x, dy = (double)p.y - q.y, dz = (double)p.z - q.z;
        double d2 = dx * dx + dy * dy + dz * dz;
        /* Admit the first equal-distance hit in normal traversal order. */
        if (d2 < DBL_MAX) {
            bound = d2;
            seed = *hint;
            *pt = p;
        }
    }
    *hint = UINT32_MAX;
    closest_from(bvh, q, 0, &bound, pt, hint, seed);
    if (*hint != UINT32_MAX) return true;
    return geomlib_bvh_closest_point(bvh, q, pt, NULL, hint);
}

bool geomlib_bvh_closest_point(
    const geomlib_bvh *bvh,
    geomlib_vec3 query,
    geomlib_vec3 *closest_out,
    float *distance_out,
    uint32_t *primitive_id_out
) {
    double best2 = DBL_MAX;
    geomlib_vec3 pt = {0, 0, 0};
    uint32_t prim = 0;
    if (!bvh || bvh->node_count == 0 || !closest_out) {
        return false;
    }
    closest_from(bvh, query, 0, &best2, &pt, &prim, UINT32_MAX);
    *closest_out = pt;
    if (distance_out) {
        double dx = (double)pt.x - query.x, dy = (double)pt.y - query.y, dz = (double)pt.z - query.z;
        *distance_out = (float)sqrt(dx * dx + dy * dy + dz * dz);
    }
    if (primitive_id_out) *primitive_id_out = prim;
    return true;
}

typedef struct knn_candidate {
    float dist2;
    geomlib_vec3 point;
    uint32_t primitive;
} knn_candidate;

static int compare_knn_candidates(const void *left, const void *right) {
    const knn_candidate *a = left, *b = right;
    return (a->dist2 > b->dist2) - (a->dist2 < b->dist2);
}

size_t geomlib_bvh_knn_query(
    const geomlib_bvh *bvh,
    geomlib_vec3 query,
    size_t k,
    geomlib_vec3 *points_out,
    float *distances_out,
    uint32_t *primitive_ids_out
) {
    if (!bvh || !bvh->mesh || bvh->node_count == 0 || k == 0 || !points_out || k > SIZE_MAX / sizeof(knn_candidate))
        return 0;
    knn_candidate *best = malloc(k * sizeof(*best));
    if (!best) return 0;
    size_t count = 0;

    uint32_t stack[64];
    int stack_ptr = 0;
    stack[stack_ptr++] = 0;
    while (stack_ptr > 0) {
        uint32_t node_index = stack[--stack_ptr];
        const geomlib_bvh_node *node = &bvh->nodes[node_index];
        geomlib_vec3 node_point = geomlib_aabb_closest_point(&node->bounds, query);
        geomlib_vec3 node_delta = geomlib_vec3_sub(node_point, query);
        float node_dist2 = geomlib_vec3_dot(node_delta, node_delta);
        if (count == k) {
            float worst = 0.0f;
            for (size_t i = 0; i < count; i++) if (best[i].dist2 > worst) worst = best[i].dist2;
            if (node_dist2 > worst) continue;
        }

        if (node->is_leaf) {
            for (uint32_t i = 0; i < node->data.leaf.primitive_count; i++) {
                uint32_t primitive = bvh->primitive_indices[node->data.leaf.primitive_offset + i];
                uint32_t i0 = bvh->mesh->indices[primitive * 3 + 0];
                uint32_t i1 = bvh->mesh->indices[primitive * 3 + 1];
                uint32_t i2 = bvh->mesh->indices[primitive * 3 + 2];
                geomlib_vec3 point = geomlib_closest_point_triangle(query,
                    bvh->mesh->vertices[i0], bvh->mesh->vertices[i1],
                    bvh->mesh->vertices[i2]);
                geomlib_vec3 delta = geomlib_vec3_sub(point, query);
                float dist2 = geomlib_vec3_dot(delta, delta);
                bool duplicate = false;
                for (size_t j = 0; j < count && !duplicate; j++)
                    duplicate = best[j].primitive == primitive;
                if (duplicate) continue;
                if (count < k) {
                    best[count++] = (knn_candidate){dist2, point, primitive};
                    continue;
                }
                size_t worst = 0;
                for (size_t j = 1; j < count; j++)
                    if (best[j].dist2 > best[worst].dist2) worst = j;
                if (dist2 < best[worst].dist2)
                    best[worst] = (knn_candidate){dist2, point, primitive};
            }
        } else {
            const geomlib_bvh_node *left = &bvh->nodes[node->data.interior.left_child];
            const geomlib_bvh_node *right = &bvh->nodes[node->data.interior.right_child];
            geomlib_vec3 left_delta = geomlib_vec3_sub(
                geomlib_aabb_closest_point(&left->bounds, query), query);
            geomlib_vec3 right_delta = geomlib_vec3_sub(
                geomlib_aabb_closest_point(&right->bounds, query), query);
            float left_dist2 = geomlib_vec3_dot(left_delta, left_delta);
            float right_dist2 = geomlib_vec3_dot(right_delta, right_delta);
            /* Push the farther child first so the nearer subtree is visited next. */
            if (left_dist2 < right_dist2) {
                if (stack_ptr < 63) stack[stack_ptr++] = node->data.interior.right_child;
                if (stack_ptr < 63) stack[stack_ptr++] = node->data.interior.left_child;
            } else {
                if (stack_ptr < 63) stack[stack_ptr++] = node->data.interior.left_child;
                if (stack_ptr < 63) stack[stack_ptr++] = node->data.interior.right_child;
            }
        }
    }

    qsort(best, count, sizeof(*best), compare_knn_candidates);
    for (size_t i = 0; i < count; i++) {
        points_out[i] = best[i].point;
        if (distances_out) distances_out[i] = sqrtf(best[i].dist2);
        if (primitive_ids_out) primitive_ids_out[i] = best[i].primitive;
    }
    free(best);
    return count;
}

size_t geomlib_bvh_radius_query(
    const geomlib_bvh *bvh,
    geomlib_vec3 query,
    float radius,
    size_t max_results,
    geomlib_vec3 *points_out,
    float *distances_out,
    uint32_t *primitive_ids_out
) {
    if (!bvh || bvh->node_count == 0 || max_results == 0 || !points_out) {
        return 0;
    }

    float radius_sq = radius * radius;
    size_t found_count = 0;

    uint32_t stack[64];
    int stack_ptr = 0;
    stack[stack_ptr++] = 0;

    while (stack_ptr > 0 && found_count < max_results) {
        uint32_t node_idx = stack[--stack_ptr];
        const geomlib_bvh_node *node = &bvh->nodes[node_idx];

        /* Check if node intersects query sphere */
        geomlib_vec3 node_closest = geomlib_aabb_closest_point(&node->bounds, query);
        geomlib_vec3 diff = geomlib_vec3_sub(node_closest, query);
        float node_dist_sq = geomlib_vec3_dot(diff, diff);

        if (node_dist_sq > radius_sq) {
            continue;
        }

        if (node->is_leaf) {
            /* Test primitives in leaf */
            for (uint32_t i = 0; i < node->data.leaf.primitive_count && found_count < max_results; i++) {
                uint32_t prim_idx = bvh->primitive_indices[node->data.leaf.primitive_offset + i];

                uint32_t i0 = bvh->mesh->indices[prim_idx * 3 + 0];
                uint32_t i1 = bvh->mesh->indices[prim_idx * 3 + 1];
                uint32_t i2 = bvh->mesh->indices[prim_idx * 3 + 2];

                geomlib_vec3 v0 = bvh->mesh->vertices[i0];
                geomlib_vec3 v1 = bvh->mesh->vertices[i1];
                geomlib_vec3 v2 = bvh->mesh->vertices[i2];

                geomlib_vec3 pt = geomlib_closest_point_triangle(query, v0, v1, v2);
                geomlib_vec3 diff_pt = geomlib_vec3_sub(pt, query);
                float dist_sq = geomlib_vec3_dot(diff_pt, diff_pt);

                if (dist_sq <= radius_sq) {
                    points_out[found_count] = pt;
                    if (distances_out) distances_out[found_count] = sqrtf(dist_sq);
                    if (primitive_ids_out) primitive_ids_out[found_count] = prim_idx;
                    found_count++;
                }
            }
        } else {
            /* Push children to stack */
            if (stack_ptr < 63) {
                stack[stack_ptr++] = node->data.interior.left_child;
                stack[stack_ptr++] = node->data.interior.right_child;
            }
        }
    }

    return found_count;
}

static float lb_box_dist2(const float *lo, const float *hi, geomlib_vec3 p) {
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

/* Conservative distance to the surface of a builtin BVH: best-first BVH search that
 * stops once the smallest unexplored node distance (a lower bound on the true
 * distance) reaches `ratio` times the best distance found. Any lower bound is a
 * valid empty-ball radius for a walk step, and this avoids exhaustive search
 * when many triangles are nearly equidistant (e.g. deep inside a sphere). */
#define BVH_LB_HEAP_CAP 256
float geomlib_bvh_distance_lower_bound(const geomlib_bvh *b, geomlib_vec3 x, float ratio) {
    float hd[BVH_LB_HEAP_CAP];
    uint32_t hn[BVH_LB_HEAP_CAP];
    int size = 0;
    float best2 = FLT_MAX, r2 = ratio * ratio;
    float lo[3], hi[3];
#define BVH_LB_NODE_D2(idx, out)                                                    \
    do {                                                                          \
        const geomlib_aabb *bb = &b->nodes[idx].bounds;                           \
        lo[0] = bb->min.x; lo[1] = bb->min.y; lo[2] = bb->min.z;                  \
        hi[0] = bb->max.x; hi[1] = bb->max.y; hi[2] = bb->max.z;                  \
        out = lb_box_dist2(lo, hi, x);                                               \
    } while (0)
    if (b->node_count == 0) return FLT_MAX;
    BVH_LB_NODE_D2(0, hd[0]);
    hn[0] = 0;
    size = 1;
    while (size > 0) {
        /* Pop min. */
        float d2 = hd[0];
        uint32_t ni = hn[0];
        const geomlib_bvh_node *n;
        int i = 0;
        --size;
        hd[0] = hd[size];
        hn[0] = hn[size];
        for (;;) {
            int l = 2 * i + 1, r = l + 1, m = i;
            if (l < size && hd[l] < hd[m]) m = l;
            if (r < size && hd[r] < hd[m]) m = r;
            if (m == i) break;
            { float td = hd[i]; uint32_t tn = hn[i]; hd[i] = hd[m]; hn[i] = hn[m]; hd[m] = td; hn[m] = tn; }
            i = m;
        }
        if (d2 >= best2) break;               /* exact */
        if (d2 >= r2 * best2) return sqrtf(d2); /* good enough lower bound */
        n = &b->nodes[ni];
        if (n->is_leaf) {
            uint32_t k;
            for (k = 0; k < n->data.leaf.primitive_count; ++k) {
                uint32_t p = b->primitive_indices[n->data.leaf.primitive_offset + k];
                const uint32_t *t = &b->mesh->indices[3 * p];
                geomlib_vec3 c = geomlib_closest_point_triangle(x, b->mesh->vertices[t[0]],
                                                                b->mesh->vertices[t[1]],
                                                                b->mesh->vertices[t[2]]);
                geomlib_vec3 dv = geomlib_vec3_sub(c, x);
                float e2 = geomlib_vec3_dot(dv, dv);
                if (e2 < best2) best2 = e2;
            }
        } else {
            uint32_t ch[2];
            int c;
            ch[0] = n->data.interior.left_child;
            ch[1] = n->data.interior.right_child;
            for (c = 0; c < 2; ++c) {
                float cd;
                BVH_LB_NODE_D2(ch[c], cd);
                if (cd >= best2) continue;
                if (size == BVH_LB_HEAP_CAP) {
                    /* Heap full: fall back to the exact query so the ratio
                     * guarantee still holds. */
                    geomlib_vec3 cp;
                    float d = FLT_MAX;
                    geomlib_bvh_closest_point(b, x, &cp, &d, NULL);
                    return d;
                }
                i = size++;
                hd[i] = cd;
                hn[i] = ch[c];
                while (i > 0 && hd[(i - 1) / 2] > hd[i]) {
                    int p = (i - 1) / 2;
                    float td = hd[i]; uint32_t tn = hn[i];
                    hd[i] = hd[p]; hn[i] = hn[p]; hd[p] = td; hn[p] = tn;
                    i = p;
                }
            }
        }
    }
#undef BVH_LB_NODE_D2
    return best2 == FLT_MAX ? FLT_MAX : sqrtf(best2);
}

