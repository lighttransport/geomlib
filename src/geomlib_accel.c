/* Ray-query acceleration facade. See geomlib_accel.h. */
#include "geomlib_closest_internal.h"
#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_parallel.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#if defined(GEOMLIB_HAVE_LIGHTRT)
#include "lightrt_c_tri.h"
#endif

struct geomlib_accel {
    const geomlib_trimesh *mesh;
    geomlib_bvh bvh;
    geomlib_accel_backend backend;
#if defined(GEOMLIB_HAVE_LIGHTRT)
    lrt_tri_scene *lrt;
#endif
};

bool geomlib_accel_has_lightrt(void) {
#if defined(GEOMLIB_HAVE_LIGHTRT)
    return true;
#else
    return false;
#endif
}

geomlib_accel *geomlib_accel_create(const geomlib_trimesh *mesh,
                                    geomlib_accel_backend backend) {
    geomlib_accel *a;
    if (!mesh || !mesh->vertices || !mesh->indices || mesh->triangle_count == 0) return NULL;
    if (backend == GEOMLIB_ACCEL_LIGHTRT && !geomlib_accel_has_lightrt()) return NULL;
    a = (geomlib_accel *)calloc(1, sizeof(*a));
    if (!a) return NULL;
    a->mesh = mesh;
    a->backend = GEOMLIB_ACCEL_BUILTIN;
#if defined(GEOMLIB_HAVE_LIGHTRT)
    if (backend != GEOMLIB_ACCEL_BUILTIN) {
        lrt_result err = LRT_RESULT_OK;
        /* geomlib_vec3 is three packed floats, matching lightrt's layout. */
        a->lrt = lrt_tri_scene_build_indexed((const float *)mesh->vertices,
                                             mesh->vertex_count, mesh->indices,
                                             mesh->triangle_count, NULL, &err);
        if (a->lrt) {
            /* One acceleration structure only: the lightrt scene is a
             * superset of the BVH for every query the accel exposes. */
            a->backend = GEOMLIB_ACCEL_LIGHTRT;
            return a;
        }
        if (backend == GEOMLIB_ACCEL_LIGHTRT) {
            geomlib_accel_free(a);
            return NULL;
        }
    }
#endif
    if (geomlib_bvh_build(&a->bvh, mesh, GEOMLIB_BVH_QUALITY_MEDIUM) != 0) {
        geomlib_accel_free(a);
        return NULL;
    }
    return a;
}

void geomlib_accel_free(geomlib_accel *a) {
    if (!a) return;
#if defined(GEOMLIB_HAVE_LIGHTRT)
    if (a->lrt) lrt_tri_scene_free(a->lrt);
#endif
    geomlib_bvh_free(&a->bvh);
    free(a);
}

geomlib_accel_backend geomlib_accel_get_backend(const geomlib_accel *a) {
    return a ? a->backend : GEOMLIB_ACCEL_BUILTIN;
}

const geomlib_bvh *geomlib_accel_bvh(const geomlib_accel *a) {
    return a ? &a->bvh : NULL;
}

#if defined(GEOMLIB_HAVE_LIGHTRT)
static void to_lrt_ray(const geomlib_ray *r, lrt_ray *o) {
    o->org[0] = r->origin.x; o->org[1] = r->origin.y; o->org[2] = r->origin.z;
    o->dir[0] = r->direction.x; o->dir[1] = r->direction.y; o->dir[2] = r->direction.z;
    o->tmin = r->t_min;
    o->tmax = r->t_max;
}

static bool fill_hit(const geomlib_accel *a, const geomlib_ray *r, const lrt_hit *h,
                     geomlib_ray_hit *hit) {
    const geomlib_trimesh *m = a->mesh;
    uint32_t i0, i1, i2;
    float w;
    memset(hit, 0, sizeof(*hit));
    if (h->prim_id == LRT_TRI_NO_HIT) return false;
    i0 = m->indices[3u * h->prim_id + 0];
    i1 = m->indices[3u * h->prim_id + 1];
    i2 = m->indices[3u * h->prim_id + 2];
    w = 1.0f - h->u - h->v;
    hit->hit = true;
    hit->t = h->t;
    hit->primitive_id = h->prim_id;
    hit->barycentric = geomlib_vec3_create(w, h->u, h->v);
    hit->position = geomlib_vec3_add(r->origin, geomlib_vec3_mul(r->direction, h->t));
    if (m->normals) {
        geomlib_vec3 n = geomlib_vec3_add(
            geomlib_vec3_add(geomlib_vec3_mul(m->normals[i0], w),
                             geomlib_vec3_mul(m->normals[i1], h->u)),
            geomlib_vec3_mul(m->normals[i2], h->v));
        hit->normal = geomlib_vec3_normalize(n);
    } else {
        geomlib_vec3 e1 = geomlib_vec3_sub(m->vertices[i1], m->vertices[i0]);
        geomlib_vec3 e2 = geomlib_vec3_sub(m->vertices[i2], m->vertices[i0]);
        hit->normal = geomlib_vec3_normalize(geomlib_vec3_cross(e1, e2));
    }
    return true;
}
#endif

bool geomlib_accel_trace_ray(const geomlib_accel *a, const geomlib_ray *ray,
                             geomlib_ray_hit *hit) {
    geomlib_ray_hit tmp;
    if (!hit) hit = &tmp;
    if (!a || !ray) return false;
#if defined(GEOMLIB_HAVE_LIGHTRT)
    if (a->lrt) {
        lrt_ray lr;
        lrt_hit lh;
        to_lrt_ray(ray, &lr);
        lrt_tri_intersect1(a->lrt, &lr, &lh);
        return fill_hit(a, ray, &lh, hit);
    }
#endif
    return geomlib_bvh_trace_ray(&a->bvh, ray, hit);
}

bool geomlib_accel_occluded(const geomlib_accel *a, const geomlib_ray *ray) {
    if (!a || !ray) return false;
#if defined(GEOMLIB_HAVE_LIGHTRT)
    if (a->lrt) {
        lrt_ray lr;
        to_lrt_ray(ray, &lr);
        return lrt_tri_occluded1(a->lrt, &lr) != 0;
    }
#endif
    return geomlib_bvh_test_occlusion(&a->bvh, ray);
}

typedef struct accel_batch {
    const geomlib_accel *a;
    const geomlib_ray *rays;
    geomlib_ray_hit *hits;
    uint8_t *occ;
} accel_batch;

static void trace_range(size_t b, size_t e, unsigned tid, void *u) {
    accel_batch *bt = (accel_batch *)u;
    size_t i;
    (void)tid;
    for (i = b; i < e; ++i) geomlib_accel_trace_ray(bt->a, &bt->rays[i], &bt->hits[i]);
}

static void occ_range(size_t b, size_t e, unsigned tid, void *u) {
    accel_batch *bt = (accel_batch *)u;
    size_t i;
    (void)tid;
    for (i = b; i < e; ++i) bt->occ[i] = geomlib_accel_occluded(bt->a, &bt->rays[i]) ? 1u : 0u;
}

void geomlib_accel_trace_batch(const geomlib_accel *a, const geomlib_ray *rays, size_t n,
                               geomlib_ray_hit *hits, unsigned num_threads) {
    accel_batch bt;
    if (!a || !rays || !hits) return;
    bt.a = a; bt.rays = rays; bt.hits = hits; bt.occ = NULL;
    geomlib_parallel_for(n, 256, num_threads, trace_range, &bt);
}

void geomlib_accel_occluded_batch(const geomlib_accel *a, const geomlib_ray *rays, size_t n,
                                  uint8_t *occluded, unsigned num_threads) {
    accel_batch bt;
    if (!a || !rays || !occluded) return;
    bt.a = a; bt.rays = rays; bt.hits = NULL; bt.occ = occluded;
    geomlib_parallel_for(n, 256, num_threads, occ_range, &bt);
}

float geomlib_accel_distance_lower_bound(const geomlib_accel *a, geomlib_vec3 q, float ratio) {
    if (!a) return FLT_MAX;
#if defined(GEOMLIB_HAVE_LIGHTRT)
    if (a->lrt) {
        const float p[3] = {q.x, q.y, q.z};
        lrt_point_hit h;
        if (!lrt_tri_closest_point_bound(a->lrt, p, ratio, &h)) return FLT_MAX;
        return sqrtf(h.dist_sq);
    }
#endif
    return geomlib_bvh_distance_lower_bound(&a->bvh, q, ratio);
}

bool geomlib_accel_closest_point(const geomlib_accel *a, geomlib_vec3 q,
                                 geomlib_vec3 *closest, float *dist, uint32_t *prim) {
    if (!a) return false;
#if defined(GEOMLIB_HAVE_LIGHTRT)
    if (a->lrt) {
        const float p[3] = {q.x, q.y, q.z};
        lrt_point_hit h;
        if (!lrt_tri_closest_point(a->lrt, p, &h)) return false;
        if (closest) *closest = geomlib_vec3_create(h.point[0], h.point[1], h.point[2]);
        if (dist) *dist = sqrtf(h.dist_sq);
        if (prim) *prim = h.prim_id;
        return true;
    }
#endif
    return geomlib_bvh_closest_point(&a->bvh, q, closest, dist, prim);
}

bool geomlib_accel_project_hint(const geomlib_accel *a, geomlib_vec3 q, geomlib_vec3 *pt,
                                uint32_t *hint)
{
#if defined(GEOMLIB_HAVE_LIGHTRT)
    if (a->lrt) return geomlib_accel_closest_point(a, q, pt, NULL, hint);
#endif
    return geomlib_bvh_project_hint(&a->bvh, q, pt, hint);
}
