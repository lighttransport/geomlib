/*
 * geomlib - Mesh-mesh minimum distance (see geomlib_mesh_distance.h)
 *
 * Clean-room dual BVH vertex-to-surface scan. C11, no external dependencies,
 * wasm32 safe.
 */

#include "geomlib/geomlib_mesh_distance.h"
#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_bvh.h"
#include "geomlib/geomlib_intersection.h"
#include "geomlib/geomlib_parallel.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

int geomlib_mesh_mesh_distance(const geomlib_trimesh *a,
                               const geomlib_trimesh *b,
                               geomlib_mesh_distance *out)
{
    geomlib_bvh bvha, bvhb;
    size_t i;
    double best=DBL_MAX;
    geomlib_vec3 best_a={0,0,0}, best_b={0,0,0};
    int have_a=0,have_b=0;

    if (!out || !a || !b || !a->vertices || !b->vertices ||
        !a->triangle_count || !b->triangle_count) return GEOMLIB_MESH_ERROR_INVALID;
    /* Intersecting surfaces have zero separation. */
    {
        geomlib_intersection inter=geomlib_mesh_mesh_intersection(a,b);
        if (inter.segment_count>0) {
            geomlib_intersection_free(&inter);
            out->point_a=geomlib_vec3_create(0,0,0);
            out->point_b=geomlib_vec3_create(0,0,0);
            out->distance=0.0f;
            return GEOMLIB_MESH_SUCCESS;
        }
        geomlib_intersection_free(&inter);
    }
    if (geomlib_bvh_build(&bvha,a,GEOMLIB_BVH_QUALITY_MEDIUM)!=
        GEOMLIB_MESH_SUCCESS) return GEOMLIB_MESH_ERROR_INVALID;
    if (geomlib_bvh_build(&bvhb,b,GEOMLIB_BVH_QUALITY_MEDIUM)!=
        GEOMLIB_MESH_SUCCESS) { geomlib_bvh_free(&bvha);
                                return GEOMLIB_MESH_ERROR_INVALID; }

    for (i=0;i<a->vertex_count;++i) {
        geomlib_vec3 cp; float d;
        if (!geomlib_bvh_closest_point(&bvhb,a->vertices[i],&cp,&d,NULL)) continue;
        if (d<best) { best=d; best_a=a->vertices[i]; best_b=cp; have_a=1; }
    }
    for (i=0;i<b->vertex_count;++i) {
        geomlib_vec3 cp; float d;
        if (!geomlib_bvh_closest_point(&bvha,b->vertices[i],&cp,&d,NULL)) continue;
        if (d<best) { best=d; best_a=cp; best_b=b->vertices[i]; have_b=1; }
    }
    (void)have_a; (void)have_b;
    geomlib_bvh_free(&bvha);
    geomlib_bvh_free(&bvhb);
    if (best==DBL_MAX) return GEOMLIB_MESH_ERROR_INVALID;
    out->point_a=best_a;
    out->point_b=best_b;
    out->distance=(float)best;
    return GEOMLIB_MESH_SUCCESS;
}

/* ---------------------------------------------------------- deviation */

typedef struct {
    const geomlib_trimesh *from;
    geomlib_accel *accel;
    float *worst;     /* per face */
    float *mean;
} deviation_job;

static void deviation_range(size_t begin, size_t end, unsigned worker, void *user)
{
    deviation_job *j = (deviation_job *)user;
    (void)worker;
    for (size_t t = begin; t < end; ++t) {
        geomlib_vec3 v[3], p[7];
        float sum = 0.0f;
        geomlib_trimesh_get_triangle_vertices(j->from, t, &v[0], &v[1], &v[2]);
        for (int k = 0; k < 3; ++k) {
            p[k] = v[k];
            p[3 + k] = geomlib_vec3_mul(geomlib_vec3_add(v[k], v[(k + 1) % 3]), 0.5f);
        }
        p[6] = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(v[0], v[1]), v[2]), 1.0f / 3.0f);
        j->worst[t] = 0.0f;
        for (int k = 0; k < 7; ++k) {
            geomlib_vec3 q;
            float d = 0.0f;
            uint32_t face;
            geomlib_accel_closest_point(j->accel, p[k], &q, &d, &face);
            /* Weights that integrate a cubic over the face exactly */
            sum += d * (k < 3 ? 0.05f : k < 6 ? 2.0f / 15.0f : 0.45f);
            if (d > j->worst[t]) j->worst[t] = d;
        }
        j->mean[t] = sum;
    }
}

int geomlib_mesh_deviation(const geomlib_trimesh *from, const geomlib_trimesh *to,
                           unsigned num_threads, float *max_out, float *mean_out)
{
    deviation_job j;
    double sum = 0.0, area = 0.0;
    float worst = 0.0f;
    if (!from || !to || !from->vertices || !to->vertices || !from->indices || !to->indices ||
        !from->triangle_count || !to->triangle_count) return GEOMLIB_MESH_ERROR_INVALID;
    j.from = from;
    j.worst = (float *)malloc(from->triangle_count * sizeof(float));
    j.mean = (float *)malloc(from->triangle_count * sizeof(float));
    j.accel = geomlib_accel_create(to, GEOMLIB_ACCEL_AUTO);
    if (!j.worst || !j.mean || !j.accel) {
        free(j.worst); free(j.mean);
        geomlib_accel_free(j.accel);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    geomlib_parallel_for(from->triangle_count, 256, num_threads, deviation_range, &j);
    for (size_t t = 0; t < from->triangle_count; ++t) {
        geomlib_vec3 a, b, c;
        double s;
        geomlib_trimesh_get_triangle_vertices(from, t, &a, &b, &c);
        s = 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a)));
        sum += s * j.mean[t];
        area += s;
        if (j.worst[t] > worst) worst = j.worst[t];
    }
    if (max_out) *max_out = worst;
    if (mean_out) *mean_out = area > 0.0 ? (float)(sum / area) : 0.0f;
    free(j.worst); free(j.mean);
    geomlib_accel_free(j.accel);
    return GEOMLIB_MESH_SUCCESS;
}
