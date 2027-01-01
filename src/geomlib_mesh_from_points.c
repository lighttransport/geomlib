/*
 * geomlib - One call from scanned points or Gaussian splats to a mesh (see
 * geomlib_mesh_from_points.h and docs/contracts/mesh_from_points.md)
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_reconstruction_smooth.h"
#include "geomlib/geomlib_mesh_from_points.h"
#include "geomlib/geomlib_kdtree.h"
#include "geomlib/geomlib_parallel.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MOST_NEIGHBORS 64
#define MOST_CHANNELS 64

typedef struct {
    const geomlib_kdtree *tree;
    const geomlib_vec3 *normals, *targets, *target_normals;
    const float *values;
    uint32_t channels;
    size_t k;
    float *out;
} transfer_job;

static void transfer_range(size_t begin, size_t end, unsigned worker, void *user)
{
    transfer_job *j = (transfer_job *)user;
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        uint32_t index[MOST_NEIGHBORS];
        float distance[MOST_NEIGHBORS];
        double sum[MOST_CHANNELS] = {0}, all = 0.0, reach;
        size_t got = geomlib_kdtree_knn(j->tree, j->targets[i], j->k, index, distance), facing = 0;
        bool check = j->normals && j->target_normals;
        for (size_t m = 0; check && m < got; ++m)
            facing += geomlib_vec3_dot(j->normals[index[m]], j->target_normals[i]) > 0.0f;
        check = check && facing;
        /* The weight falls to zero a little beyond the last neighbor. */
        reach = got ? 1.1 * distance[got - 1] : 0.0;
        for (size_t m = 0; m < got; ++m) {
            double w = reach > 0.0 ? 1.0 - distance[m] / reach : 1.0;
            if (check && !(geomlib_vec3_dot(j->normals[index[m]], j->target_normals[i]) > 0.0f)) continue;
            w *= w;
            for (uint32_t c = 0; c < j->channels; ++c) sum[c] += w * j->values[(size_t)index[m] * j->channels + c];
            all += w;
        }
        for (uint32_t c = 0; c < j->channels; ++c)
            j->out[i * j->channels + c] = all > 0.0 ? (float)(sum[c] / all) : 0.0f;
    }
}

int geomlib_transfer_point_attributes(const geomlib_vec3 *points, const geomlib_vec3 *normals, size_t count,
                                      const float *values, uint32_t channels, const geomlib_vec3 *targets,
                                      const geomlib_vec3 *target_normals, size_t target_count, int neighbors,
                                      unsigned num_threads, float *out)
{
    transfer_job j;
    geomlib_kdtree *tree;
    size_t k = neighbors ? (size_t)neighbors : 8;
    if (!points || !count || count >= UINT32_MAX || !values || !channels || channels > MOST_CHANNELS ||
        (target_count && (!targets || !out)) || neighbors < 0 || neighbors > MOST_NEIGHBORS)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (!target_count) return GEOMLIB_MESH_SUCCESS;
    tree = geomlib_kdtree_build(points, count);
    if (!tree) return GEOMLIB_MESH_ERROR_MEMORY;
    j.tree = tree;
    j.normals = normals; j.targets = targets; j.target_normals = target_normals;
    j.values = values;
    j.channels = channels;
    j.k = k < count ? k : count;
    j.out = out;
    geomlib_parallel_for(target_count, 512, num_threads, transfer_range, &j);
    geomlib_kdtree_free(tree);
    return GEOMLIB_MESH_SUCCESS;
}

geomlib_from_points_params geomlib_from_points_params_default(void)
{
    geomlib_from_points_params p;
    memset(&p, 0, sizeof(p));
    p.splats = geomlib_splat_params_default();
    p.prepare = geomlib_prepare_params_default();
    p.poisson = geomlib_screened_poisson_params_default();
    p.clean = geomlib_clean_params_default();
    p.max_tunnel = 10.0f;
    p.adapt_to_noise = true;
    p.neighbors = 8;
    p.smoothing_iterations = 0;
    return p;
}

/* `source` tells which row of the values belongs to a point; NULL if all in order. */
static int from_points(const geomlib_pointcloud *cloud, const float *values, uint32_t channels,
                       const uint32_t *source, bool splats, geomlib_from_points_params p, geomlib_trimesh *out,
                       float **out_values, geomlib_from_points_stats *stats)
{
    geomlib_pointcloud ready;
    uint32_t *kept = NULL;
    float *own = NULL, *result = NULL;
    int rc;
    memset(&ready, 0, sizeof(ready));
    p.prepare.num_threads = p.poisson.num_threads = p.clean.volume.num_threads = p.num_threads;
    kept = (uint32_t *)malloc(cloud->point_count * sizeof(uint32_t));
    if (!kept) return GEOMLIB_MESH_ERROR_MEMORY;
    rc = geomlib_prepare_points(cloud, &p.prepare, &ready, kept, &stats->prepare);
    if (rc != GEOMLIB_MESH_SUCCESS) { free(kept); return rc; }
    stats->points_used = ready.point_count;
    if (p.adapt_to_noise) {
        p.poisson.min_cell = fmaxf(p.poisson.min_cell, 3.0f * stats->prepare.noise);
        /* Bends count as noise too, but stay well below the spacing in clean scans. */
        if (splats || stats->prepare.noise > 0.15f * stats->prepare.spacing)
            p.poisson.screening = fminf(p.poisson.screening, 1.0f);
    }
    rc = geomlib_reconstruct_screened_poisson(&ready, &p.poisson, out, NULL, &stats->poisson);
    if (rc == GEOMLIB_MESH_SUCCESS && p.max_tunnel > 0.0f) {
        geomlib_tunnel_params t = {p.max_tunnel * stats->poisson.cell_size, p.num_threads,
                                   p.clean.preserve_regular_tunnels, p.clean.protected_tunnel_regions,
                                   p.clean.protected_tunnel_region_count};
        rc = geomlib_remove_tunnels(out, &t, &stats->tunnels);
    }
    if (rc == GEOMLIB_MESH_SUCCESS && p.smoothing_iterations > 0) {
        rc = smooth_reconstruction(out, stats->poisson.cell_size, p.smoothing_iterations);
    }
    if (rc == GEOMLIB_MESH_SUCCESS && (stats->tunnels.removed || p.smoothing_iterations))
        rc = geomlib_trimesh_compute_normals(out);
    if (rc == GEOMLIB_MESH_SUCCESS && (p.clean.target_length != 0.0f || stats->poisson.crossing_pairs)) {
        if (p.poisson.trim > 0.0f) p.clean.keep_open = true;
        rc = geomlib_make_clean_mesh(out, &p.clean, &stats->clean);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_trimesh_compute_normals(out);
    }
    if (rc == GEOMLIB_MESH_SUCCESS && out_values) {
        size_t n = ready.point_count;
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        own = (float *)malloc(n * channels * sizeof(float));
        result = (float *)malloc(out->vertex_count * channels * sizeof(float));
        if (own && result) {
            for (size_t i = 0; i < n; ++i) {
                size_t row = source ? source[kept[i]] : kept[i];
                memcpy(&own[i * channels], &values[row * channels], channels * sizeof(float));
            }
            rc = geomlib_transfer_point_attributes(ready.points, ready.normals, n, own, channels, out->vertices,
                                                   out->normals, out->vertex_count, p.neighbors, p.num_threads,
                                                   result);
        }
        if (rc == GEOMLIB_MESH_SUCCESS) { *out_values = result; result = NULL; }
    }
    if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_trimesh_free(out); memset(out, 0, sizeof(*out)); }
    free(kept); free(own); free(result);
    geomlib_pointcloud_free(&ready);
    return rc;
}

static bool start_call(uint32_t channels, const float *values, geomlib_trimesh *out, float **out_values,
                       const geomlib_from_points_params *p)
{
    if (out_values) *out_values = NULL;
    if (!out) return false;
    memset(out, 0, sizeof(*out));
    return p->smoothing_iterations >= 0 && p->max_tunnel >= 0.0f && isfinite(p->max_tunnel) &&
           p->neighbors >= 0 && p->neighbors <= MOST_NEIGHBORS &&
           (!out_values || (values && channels && channels <= MOST_CHANNELS));
}

static bool in_region(const geomlib_aabb *r, geomlib_vec3 p)
{
    return p.x >= r->min.x && p.y >= r->min.y && p.z >= r->min.z &&
           p.x <= r->max.x && p.y <= r->max.y && p.z <= r->max.z;
}

/* A copy of the points in the region, and where they came from */
static int crop_cloud(const geomlib_pointcloud *cloud, const geomlib_aabb *region, geomlib_pointcloud *out,
                      uint32_t **source)
{
    size_t n = cloud->point_count, w = 0;
    memset(out, 0, sizeof(*out));
    if (n > UINT32_MAX) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < n; ++i) w += in_region(region, cloud->points[i]);
    if (!w) return GEOMLIB_MESH_ERROR_INVALID;
    out->points = (geomlib_vec3 *)malloc(w * sizeof(geomlib_vec3));
    if (cloud->normals) out->normals = (geomlib_vec3 *)malloc(w * sizeof(geomlib_vec3));
    if (cloud->confidences) out->confidences = (float *)malloc(w * sizeof(float));
    *source = (uint32_t *)malloc(w * sizeof(uint32_t));
    if (!out->points || (cloud->normals && !out->normals) || (cloud->confidences && !out->confidences) || !*source) {
        geomlib_pointcloud_free(out);
        free(*source);
        *source = NULL;
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    out->point_count = out->point_capacity = w;
    w = 0;
    for (size_t i = 0; i < n; ++i) {
        if (!in_region(region, cloud->points[i])) continue;
        out->points[w] = cloud->points[i];
        if (cloud->normals) out->normals[w] = cloud->normals[i];
        if (cloud->confidences) out->confidences[w] = cloud->confidences[i];
        (*source)[w++] = (uint32_t)i;
    }
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_mesh_from_points(const geomlib_pointcloud *cloud, const float *values, uint32_t channels,
                             const geomlib_from_points_params *params, geomlib_trimesh *out, float **out_values,
                             geomlib_from_points_stats *stats)
{
    geomlib_from_points_params p = params ? *params : geomlib_from_points_params_default();
    geomlib_from_points_stats local;
    if (!stats) stats = &local;
    memset(stats, 0, sizeof(*stats));
    if (!start_call(channels, values, out, out_values, &p) || !cloud || !cloud->points || !cloud->point_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (p.crop) {
        geomlib_pointcloud part;
        uint32_t *source = NULL;
        int rc = crop_cloud(cloud, &p.region, &part, &source);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
        rc = from_points(&part, values, channels, source, false, p, out, out_values, stats);
        free(source);
        geomlib_pointcloud_free(&part);
        return rc;
    }
    return from_points(cloud, values, channels, NULL, false, p, out, out_values, stats);
}

int geomlib_mesh_from_splats(const float *positions, const float *scales, const float *rotations,
                             const float *opacities, size_t count, const float *values, uint32_t channels,
                             const geomlib_from_points_params *params, geomlib_trimesh *out, float **out_values,
                             geomlib_from_points_stats *stats)
{
    geomlib_from_points_params p = params ? *params : geomlib_from_points_params_default();
    geomlib_from_points_stats local;
    geomlib_pointcloud cloud;
    uint32_t *source = NULL;
    int rc;
    if (!stats) stats = &local;
    memset(stats, 0, sizeof(*stats));
    if (!start_call(channels, values, out, out_values, &p)) return GEOMLIB_MESH_ERROR_INVALID;
    p.splats.num_threads = p.num_threads;
    if (p.crop) {
        /* Before anything is judged by comparison with the rest of the scene */
        float *part;
        uint32_t *row;
        size_t w = 0;
        if (!positions || !scales || !rotations || !opacities || !count || count > UINT32_MAX)
            return GEOMLIB_MESH_ERROR_INVALID;
        for (size_t i = 0; i < count; ++i)
            w += in_region(&p.region, geomlib_vec3_create(positions[3 * i], positions[3 * i + 1], positions[3 * i + 2]));
        if (!w) return GEOMLIB_MESH_ERROR_INVALID;
        part = (float *)malloc(w * 11 * sizeof(float));
        row = (uint32_t *)malloc(w * sizeof(uint32_t));
        if (!part || !row) { free(part); free(row); return GEOMLIB_MESH_ERROR_MEMORY; }
        for (size_t i = 0, o = 0; i < count; ++i) {
            const float *q = &positions[3 * i];
            if (!in_region(&p.region, geomlib_vec3_create(q[0], q[1], q[2]))) continue;
            memcpy(&part[3 * o], q, 3 * sizeof(float));
            memcpy(&part[3 * w + 3 * o], &scales[3 * i], 3 * sizeof(float));
            memcpy(&part[6 * w + 4 * o], &rotations[4 * i], 4 * sizeof(float));
            part[10 * w + o] = opacities[i];
            row[o++] = (uint32_t)i;
        }
        rc = geomlib_splats_to_points(part, part + 3 * w, part + 6 * w, part + 10 * w, w, &p.splats, &cloud, &source);
        if (rc == GEOMLIB_MESH_SUCCESS)
            for (size_t i = 0; i < cloud.point_count; ++i) source[i] = row[source[i]];
        free(part);
        free(row);
    } else {
        rc = geomlib_splats_to_points(positions, scales, rotations, opacities, count, &p.splats, &cloud, &source);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    /* A splat knows its normal, but not which side is out. */
    if (p.prepare.normals == GEOMLIB_POINT_NORMALS_AUTO) p.prepare.normals = GEOMLIB_POINT_NORMALS_ORIENT;
    rc = from_points(&cloud, values, channels, source, true, p, out, out_values, stats);
    free(source);
    geomlib_pointcloud_free(&cloud);
    return rc;
}
