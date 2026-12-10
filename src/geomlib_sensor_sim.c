/* LiDAR / depth-camera simulation via geomlib_accel batch tracing.
 * See docs/contracts/sensor_sim.md. */
#include "geomlib/geomlib_sensor_sim.h"
#include "geomlib/geomlib_random.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define TWO_PI 6.28318530717958647692

geomlib_sensor_noise geomlib_sensor_noise_default(void) {
    geomlib_sensor_noise n;
    memset(&n, 0, sizeof(n));
    n.reflectivity = 1.0f;
    return n;
}

void geomlib_sensor_scan_init(geomlib_sensor_scan *s) {
    if (s) memset(s, 0, sizeof(*s));
}

void geomlib_sensor_scan_free(geomlib_sensor_scan *s) {
    if (!s) return;
    free(s->range);
    free(s->valid);
    free(s->points_sensor);
    free(s->points_world);
    free(s->intensity);
    free(s->primitive_id);
    free(s->depth);
    memset(s, 0, sizeof(*s));
}

size_t geomlib_sensor_scan_valid_count(const geomlib_sensor_scan *s) {
    size_t n = 0;
    if (!s || !s->valid) return 0;
    for (size_t i = 0; i < s->count; i++) n += s->valid[i] != 0;
    return n;
}

static geomlib_vec3 v3(float x, float y, float z) {
    geomlib_vec3 r = {x, y, z};
    return r;
}

static geomlib_vec3 beam(double az, double el) {
    return v3((float)(cos(el) * cos(az)), (float)(cos(el) * sin(az)), (float)sin(el));
}

geomlib_vec3 geomlib_lidar_spinning_direction(const geomlib_lidar_spinning *l, uint32_t ring,
                                              uint32_t col) {
    double el;
    if (l->vertical_angles) el = l->vertical_angles[ring];
    else if (l->channels <= 1) el = 0.5 * ((double)l->vertical_min + l->vertical_max);
    else el = l->vertical_min + ((double)l->vertical_max - l->vertical_min) * ring / (l->channels - 1);
    double az = l->azimuth_offset + TWO_PI * col / (double)l->horizontal_samples;
    return beam(az, el);
}

geomlib_vec3 geomlib_lidar_raster_direction(const geomlib_lidar_raster *l, uint32_t row, uint32_t col) {
    /* Columns sweep +azimuth (left) to -azimuth; rows sweep top to bottom. */
    double fu = l->columns > 1 ? (double)col / (l->columns - 1) : 0.5;
    double fv = l->rows > 1 ? (double)row / (l->rows - 1) : 0.5;
    double az = l->horizontal_fov * (0.5 - fu);
    double el = l->vertical_fov * (0.5 - fv);
    return beam(az, el);
}

static bool pose_ok(const geomlib_mat4 *m) {
    for (int i = 0; i < 16; i++)
        if (!isfinite(m->m[i])) return false;
    return true;
}

static float gaussian(geomlib_pcg32 *rng) {
    double u1 = 1.0 - geomlib_pcg32_nextd(rng); /* (0,1] */
    double u2 = geomlib_pcg32_nextd(rng);
    return (float)(sqrt(-2.0 * log(u1)) * cos(TWO_PI * u2));
}

/* dirs: unit sensor-frame directions (count = rows*cols). */
static int simulate(const geomlib_accel *accel, const geomlib_vec3 *dirs, uint32_t rows, uint32_t cols,
                    float rmin, float rmax, const geomlib_mat4 *pose, const geomlib_sensor_noise *noise,
                    unsigned threads, bool is_depth, geomlib_sensor_scan *out) {
    size_t n = (size_t)rows * cols;
    const float *m = pose->m;
    geomlib_sensor_noise nz = noise ? *noise : geomlib_sensor_noise_default();
    bool want_int = nz.compute_intensity;
    out->count = n;
    out->rows = rows;
    out->cols = cols;
    out->range = (float *)calloc(n, sizeof(float));
    out->valid = (uint8_t *)calloc(n, 1);
    out->points_sensor = (geomlib_vec3 *)calloc(n, sizeof(geomlib_vec3));
    out->points_world = (geomlib_vec3 *)calloc(n, sizeof(geomlib_vec3));
    out->primitive_id = (uint32_t *)malloc(n * sizeof(uint32_t));
    out->intensity = want_int ? (float *)calloc(n, sizeof(float)) : NULL;
    out->depth = is_depth ? (float *)calloc(n, sizeof(float)) : NULL;
    geomlib_ray *rays = (geomlib_ray *)malloc(n * sizeof(geomlib_ray));
    geomlib_ray_hit *hits = (geomlib_ray_hit *)malloc(n * sizeof(geomlib_ray_hit));
    if (!out->range || !out->valid || !out->points_sensor || !out->points_world || !out->primitive_id ||
        (want_int && !out->intensity) || (is_depth && !out->depth) || !rays || !hits) {
        free(rays);
        free(hits);
        geomlib_sensor_scan_free(out);
        return GEOMLIB_SENSOR_ERROR_MEMORY;
    }
    for (size_t i = 0; i < n; i++) {
        geomlib_vec3 d = dirs[i];
        rays[i].origin = v3(m[12], m[13], m[14]);
        rays[i].direction = v3(m[0] * d.x + m[4] * d.y + m[8] * d.z, m[1] * d.x + m[5] * d.y + m[9] * d.z,
                               m[2] * d.x + m[6] * d.y + m[10] * d.z);
        rays[i].t_min = rmin;
        rays[i].t_max = rmax;
    }
    geomlib_accel_trace_batch(accel, rays, n, hits, threads);

    const geomlib_bvh *bvh = geomlib_accel_bvh(accel);
    const geomlib_trimesh *mesh = bvh ? bvh->mesh : NULL;
    float refl = nz.reflectivity > 0.0f ? nz.reflectivity : 1.0f;
    for (size_t i = 0; i < n; i++) {
        out->primitive_id[i] = UINT32_MAX;
        if (!hits[i].hit || !(hits[i].t >= rmin) || !(hits[i].t <= rmax)) continue;
        float r = hits[i].t;
        if (nz.range_sigma > 0.0f || nz.dropout > 0.0f) {
            geomlib_pcg32 rng;
            geomlib_pcg32_init(&rng, nz.seed, (uint64_t)i);
            if (nz.dropout > 0.0f && geomlib_pcg32_nextf(&rng) < nz.dropout) continue;
            if (nz.range_sigma > 0.0f) r += nz.range_sigma * gaussian(&rng);
            if (!(r > 0.0f)) continue;
        }
        geomlib_vec3 d = dirs[i];
        out->valid[i] = 1;
        out->range[i] = r;
        out->primitive_id[i] = hits[i].primitive_id;
        out->points_sensor[i] = v3(d.x * r, d.y * r, d.z * r);
        out->points_world[i] = v3(rays[i].origin.x + rays[i].direction.x * r,
                                  rays[i].origin.y + rays[i].direction.y * r,
                                  rays[i].origin.z + rays[i].direction.z * r);
        if (is_depth) out->depth[i] = r * d.z;
        if (want_int) {
            geomlib_vec3 nrm = hits[i].normal;
            if (mesh && hits[i].primitive_id < mesh->triangle_count) {
                const uint32_t *t = mesh->indices + 3 * (size_t)hits[i].primitive_id;
                geomlib_vec3 a = mesh->vertices[t[0]], b = mesh->vertices[t[1]], c = mesh->vertices[t[2]];
                geomlib_vec3 e1 = v3(b.x - a.x, b.y - a.y, b.z - a.z), e2 = v3(c.x - a.x, c.y - a.y, c.z - a.z);
                nrm = v3(e1.y * e2.z - e1.z * e2.y, e1.z * e2.x - e1.x * e2.z, e1.x * e2.y - e1.y * e2.x);
            }
            float nl = sqrtf(nrm.x * nrm.x + nrm.y * nrm.y + nrm.z * nrm.z);
            geomlib_vec3 wd = rays[i].direction;
            float cosi = nl > 0.0f ? fabsf(nrm.x * wd.x + nrm.y * wd.y + nrm.z * wd.z) / nl : 0.0f;
            out->intensity[i] = refl * (cosi > 1.0f ? 1.0f : cosi);
        }
    }
    free(rays);
    free(hits);
    return GEOMLIB_SENSOR_SUCCESS;
}

static bool range_ok(float rmin, float rmax) {
    return rmin >= 0.0f && rmax > rmin && !isnan(rmax);
}

static bool noise_ok(const geomlib_sensor_noise *n) {
    return !n || (n->range_sigma >= 0.0f && n->dropout >= 0.0f && n->dropout <= 1.0f &&
                  isfinite(n->range_sigma));
}

int geomlib_sensor_simulate_spinning(const geomlib_accel *accel, const geomlib_lidar_spinning *l,
                                     const geomlib_mat4 *pose, const geomlib_sensor_noise *noise,
                                     unsigned threads, geomlib_sensor_scan *out) {
    if (!out) return GEOMLIB_SENSOR_ERROR_INVALID;
    geomlib_sensor_scan_init(out);
    if (!accel || !l || !pose || !pose_ok(pose) || !l->channels || !l->horizontal_samples ||
        !range_ok(l->min_range, l->max_range) || !noise_ok(noise))
        return GEOMLIB_SENSOR_ERROR_INVALID;
    size_t n = (size_t)l->channels * l->horizontal_samples;
    geomlib_vec3 *dirs = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
    if (!dirs) return GEOMLIB_SENSOR_ERROR_MEMORY;
    for (uint32_t r = 0; r < l->channels; r++)
        for (uint32_t c = 0; c < l->horizontal_samples; c++)
            dirs[(size_t)r * l->horizontal_samples + c] = geomlib_lidar_spinning_direction(l, r, c);
    int rc = simulate(accel, dirs, l->channels, l->horizontal_samples, l->min_range, l->max_range, pose,
                      noise, threads, false, out);
    free(dirs);
    return rc;
}

int geomlib_sensor_simulate_raster(const geomlib_accel *accel, const geomlib_lidar_raster *l,
                                   const geomlib_mat4 *pose, const geomlib_sensor_noise *noise,
                                   unsigned threads, geomlib_sensor_scan *out) {
    if (!out) return GEOMLIB_SENSOR_ERROR_INVALID;
    geomlib_sensor_scan_init(out);
    if (!accel || !l || !pose || !pose_ok(pose) || !l->rows || !l->columns ||
        !range_ok(l->min_range, l->max_range) || !noise_ok(noise) || !(l->horizontal_fov >= 0.0f) ||
        !(l->vertical_fov >= 0.0f) || l->vertical_fov >= 3.14159265f)
        return GEOMLIB_SENSOR_ERROR_INVALID;
    size_t n = (size_t)l->rows * l->columns;
    geomlib_vec3 *dirs = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
    if (!dirs) return GEOMLIB_SENSOR_ERROR_MEMORY;
    for (uint32_t r = 0; r < l->rows; r++)
        for (uint32_t c = 0; c < l->columns; c++)
            dirs[(size_t)r * l->columns + c] = geomlib_lidar_raster_direction(l, r, c);
    int rc = simulate(accel, dirs, l->rows, l->columns, l->min_range, l->max_range, pose, noise, threads,
                      false, out);
    free(dirs);
    return rc;
}

int geomlib_sensor_simulate_depth(const geomlib_accel *accel, const geomlib_depth_camera *cam,
                                  const geomlib_mat4 *pose, const geomlib_sensor_noise *noise,
                                  unsigned threads, geomlib_sensor_scan *out) {
    if (!out) return GEOMLIB_SENSOR_ERROR_INVALID;
    geomlib_sensor_scan_init(out);
    if (!accel || !cam || !pose || !pose_ok(pose) || !cam->width || !cam->height ||
        !(cam->fx > 0.0f) || !(cam->fy > 0.0f) || !range_ok(cam->min_range, cam->max_range) ||
        !noise_ok(noise))
        return GEOMLIB_SENSOR_ERROR_INVALID;
    size_t n = (size_t)cam->width * cam->height;
    geomlib_vec3 *dirs = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
    if (!dirs) return GEOMLIB_SENSOR_ERROR_MEMORY;
    for (uint32_t v = 0; v < cam->height; v++)
        for (uint32_t u = 0; u < cam->width; u++) {
            float x = ((float)u + 0.5f - cam->cx) / cam->fx, y = ((float)v + 0.5f - cam->cy) / cam->fy;
            float l = sqrtf(x * x + y * y + 1.0f);
            dirs[(size_t)v * cam->width + u] = v3(x / l, y / l, 1.0f / l);
        }
    int rc = simulate(accel, dirs, cam->height, cam->width, cam->min_range, cam->max_range, pose, noise,
                      threads, true, out);
    free(dirs);
    return rc;
}
