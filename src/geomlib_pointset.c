/*
 * geomlib - Feature-preserving point-set processing (see geomlib_pointset.h)
 *
 * Clean-room implementation of bilateral filtering for point clouds:
 *   x_i' = sum_j w_ij x_j / sum_j w_ij
 *   w_ij = exp(-||x_i-x_j||^2 / (2 sigma_d^2))
 *          * exp(-(1 - n_i . n_j) / sigma_n)
 * and of statistical outlier removal based on average k-NN distance.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_pointset.h"
#include "geomlib_nearest.h"

#include <float.h>
#include <stdbool.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

geomlib_bilateral_params geomlib_bilateral_params_default(void)
{
    geomlib_bilateral_params p;
    p.spatial_sigma = 0.0f;
    p.normal_sigma = 0.5f;
    p.neighbors = 16;
    p.iterations = 2;
    return p;
}

/* Mean distance to the two nearest points at other places, over all points or
 * every eighth of a large cloud. More than two copies of a point make no
 * difference and would slow the search down. */
static int spacing_estimate(const geomlib_pointcloud *cloud, float *spacing)
{
    size_t i, count = 0, step = cloud->point_count > 512 ? 8 : 1;
    double sum = 0.0;
    geomlib_nearest_tree tree;
    int rc = geomlib_nearest_build_limited(&tree, cloud->points, cloud->point_count, 2);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    for (i = 0; i < cloud->point_count; i += step) {
        geomlib_neighbor two[2];
        if (geomlib_nearest_find(&tree, cloud->points[i], (uint32_t)i, GEOMLIB_NEAREST_FLOAT,
                                 1e-18, two, 2) < 2 || !isfinite(two[1].distance)) continue;
        sum += sqrt(two[0].distance) + sqrt(two[1].distance);
        count++;
    }
    geomlib_nearest_free(&tree);
    *spacing = count ? (float)(sum / (2.0*count)) : 1e-3f;
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_pointcloud_bilateral_smooth(geomlib_pointcloud *cloud,
                                        const geomlib_bilateral_params *params)
{
    size_t n, i, j, iter;
    int k, iters;
    float sigma_d, sigma_n;
    geomlib_vec3 *dest;
    geomlib_neighbor *near;
    int rc;

    if (!cloud || !cloud->points || cloud->point_count < 3)
        return GEOMLIB_MESH_ERROR_INVALID;
    n = cloud->point_count;
    for (i = 0; i < n; ++i)
        if (!isfinite(cloud->points[i].x) || !isfinite(cloud->points[i].y) ||
            !isfinite(cloud->points[i].z)) return GEOMLIB_MESH_ERROR_INVALID;
    k = params ? params->neighbors : 16;
    if (k < 2) k = 2;
    if (k > 64) k = 64;
    iters = params ? params->iterations : 2;
    if (iters < 0) iters = 0;
    sigma_d = params ? params->spatial_sigma : 0.0f;
    if (!(sigma_d > 0.0f)) {
        rc = spacing_estimate(cloud, &sigma_d);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    }
    if (!(sigma_d > 0.0f)) sigma_d = 1e-3f;
    sigma_n = params ? params->normal_sigma : 0.5f;
    if (!(sigma_n > 0.0f)) sigma_n = 0.5f;

    if (!cloud->normals) {
        rc = geomlib_pointcloud_estimate_normals(cloud, k);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    }

    dest = (geomlib_vec3 *)malloc(n*sizeof(geomlib_vec3));
    near = (geomlib_neighbor *)malloc((size_t)k*sizeof(geomlib_neighbor));
    rc = dest && near ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_MEMORY;

    for (iter = 0; iter < (size_t)iters && rc == GEOMLIB_MESH_SUCCESS; ++iter) {
        const geomlib_vec3 *source = cloud->points;
        geomlib_nearest_tree tree;
        rc = geomlib_nearest_build(&tree, source, n);
        if (rc != GEOMLIB_MESH_SUCCESS) break;
        for (i = 0; i < n; ++i) {
            size_t count = geomlib_nearest_find(&tree, source[i], (uint32_t)i,
                                                GEOMLIB_NEAREST_FLOAT, 0.0, near, (size_t)k);
            double wx=0, wy=0, wz=0, wsum=0;
            for (j = 0; j < count; ++j) {
                uint32_t other = near[j].index;
                double ds = near[j].distance / (2.0*sigma_d*sigma_d);
                double nd = 1.0 - geomlib_vec3_dot(cloud->normals[i], cloud->normals[other]);
                double w = exp(-ds - nd/sigma_n);
                wx += w * source[other].x;
                wy += w * source[other].y;
                wz += w * source[other].z;
                wsum += w;
            }
            dest[i] = geomlib_vec3_create((float)(wx/wsum), (float)(wy/wsum),
                                          (float)(wz/wsum));
            /* All weights may vanish, or overflow with normals that are not unit
             * length: the point then stays where it is. */
            if (!(wsum > 0) || !isfinite(dest[i].x) || !isfinite(dest[i].y) ||
                !isfinite(dest[i].z)) dest[i] = source[i];
        }
        geomlib_nearest_free(&tree);
        memcpy(cloud->points, dest, n*sizeof(geomlib_vec3));
    }
    free(dest); free(near);
    return rc;
}

typedef struct { size_t index; double dist; } rank_item;

static int cmp_rank(const void *a, const void *b)
{
    const rank_item *x = (const rank_item *)a, *y = (const rank_item *)b;
    if (x->dist != y->dist) return x->dist > y->dist ? -1 : 1;
    return (x->index > y->index) - (x->index < y->index);
}

size_t geomlib_pointcloud_remove_outliers(geomlib_pointcloud *cloud,
                                          float fraction, int k)
{
    size_t n, i, j, wanted, remove_count, kept = 0;
    geomlib_nearest_tree tree;
    geomlib_neighbor *near;
    rank_item *rank;
    bool *removed;

    if (!cloud || !cloud->points || cloud->point_count < 4 ||
        !(fraction > 0.0f) || fraction >= 1.0f)
        return 0;
    n = cloud->point_count;
    wanted = k < 1 ? 1 : (size_t)k;
    if (wanted > n - 1) wanted = n - 1;
    if (wanted > SIZE_MAX / sizeof(*near)) return 0;
    near = (geomlib_neighbor *)malloc(wanted*sizeof(*near));
    rank = (rank_item *)malloc(n*sizeof(rank_item));
    removed = (bool *)calloc(n, sizeof(bool));
    if (!near || !rank || !removed ||
        geomlib_nearest_build(&tree, cloud->points, n) != GEOMLIB_MESH_SUCCESS) {
        free(near); free(rank); free(removed);
        return 0;
    }

    for (i = 0; i < n; ++i) {
        geomlib_vec3 p = cloud->points[i];
        double sum = 0.0;
        size_t count = 0;
        /* A non-finite point has no neighbours and goes first. */
        if (isfinite(p.x) && isfinite(p.y) && isfinite(p.z))
            count = geomlib_nearest_find(&tree, p, (uint32_t)i, GEOMLIB_NEAREST_FLOAT, 0.0,
                                         near, wanted);
        for (j = 0; j < count; ++j) sum += near[j].distance;
        rank[i].index = i;
        rank[i].dist = count ? sum / (double)count : INFINITY;
    }
    free(near);
    geomlib_nearest_free(&tree);
    qsort(rank, n, sizeof(rank_item), cmp_rank);
    remove_count = (size_t)(n * fraction);
    if (remove_count >= n) remove_count = n-1;
    for (i = 0; i < remove_count; ++i) removed[rank[i].index] = true;

    for (i = 0; i < n; ++i) {
        if (removed[i]) continue;
        cloud->points[kept] = cloud->points[i];
        if (cloud->normals) cloud->normals[kept] = cloud->normals[i];
        if (cloud->confidences) cloud->confidences[kept] = cloud->confidences[i];
        kept++;
    }
    cloud->point_count = kept;
    free(rank); free(removed);
    return remove_count;
}
