/**
 * @file geomlib_sensor_sim.h
 * @brief LiDAR and depth-camera simulation by batched ray casting through
 *        geomlib_accel (lightrt or built-in BVH).
 *
 * Sensor frames:
 *  - LiDAR (spinning and solid-state): x forward, y left, z up. A beam at
 *    azimuth a and elevation e points along (cos e cos a, cos e sin a, sin e).
 *  - Depth camera: pinhole/OpenCV (x right, y down, z forward).
 * The pose maps sensor to world (column-major geomlib_mat4, rigid).
 *
 * Noise: Gaussian range noise (Box-Muller from geomlib_pcg32) and Bernoulli
 * dropout, drawn per ray from a stream seeded by (seed, ray index), so results
 * are deterministic and independent of the thread count.
 */
#ifndef GEOMLIB_SENSOR_SIM_H
#define GEOMLIB_SENSOR_SIM_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "geomlib_accel.h"
#include "geomlib_linalg.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_SENSOR_SUCCESS       0
#define GEOMLIB_SENSOR_ERROR_MEMORY  1
#define GEOMLIB_SENSOR_ERROR_INVALID 2

typedef struct geomlib_lidar_spinning {
    uint32_t channels;            /* number of vertical beams (rings) */
    const float *vertical_angles; /* channels elevations in radians, or NULL */
    float vertical_min, vertical_max; /* uniform elevations when the array is NULL */
    uint32_t horizontal_samples;  /* azimuth steps over 360 degrees */
    float azimuth_offset;         /* radians, first azimuth */
    float min_range, max_range;
} geomlib_lidar_spinning;

typedef struct geomlib_lidar_raster {
    float horizontal_fov, vertical_fov; /* radians, centered on +x */
    uint32_t columns, rows;
    float min_range, max_range;
} geomlib_lidar_raster;

typedef struct geomlib_depth_camera {
    float fx, fy, cx, cy;
    uint32_t width, height;
    float min_range, max_range; /* along the ray */
} geomlib_depth_camera;

typedef struct geomlib_sensor_noise {
    float range_sigma;      /* std. dev. of additive range noise (0 = none) */
    float dropout;          /* probability of dropping a valid return, [0,1] */
    uint64_t seed;
    bool compute_intensity; /* intensity = |cos(incidence)| * reflectivity */
    float reflectivity;     /* 0 means 1 */
} geomlib_sensor_noise;

/** Per-ray result; all arrays have `count` entries (count = rays cast). */
typedef struct geomlib_sensor_scan {
    size_t count;
    uint32_t rows, cols;      /* rows*cols == count (rings x azimuths, or image) */
    float *range;             /* along-ray distance, 0 when invalid */
    uint8_t *valid;
    geomlib_vec3 *points_sensor; /* zero when invalid */
    geomlib_vec3 *points_world;  /* zero when invalid */
    float *intensity;         /* NULL unless requested */
    uint32_t *primitive_id;   /* UINT32_MAX when invalid */
    float *depth;             /* depth camera only: camera z, 0 when invalid */
} geomlib_sensor_scan;

geomlib_sensor_noise geomlib_sensor_noise_default(void); /* no noise */

void geomlib_sensor_scan_init(geomlib_sensor_scan *scan);
void geomlib_sensor_scan_free(geomlib_sensor_scan *scan);

/** Number of valid returns. */
size_t geomlib_sensor_scan_valid_count(const geomlib_sensor_scan *scan);

/** Unit beam direction of ring r, column c in the sensor frame. */
geomlib_vec3 geomlib_lidar_spinning_direction(const geomlib_lidar_spinning *lidar, uint32_t ring,
                                              uint32_t column);
geomlib_vec3 geomlib_lidar_raster_direction(const geomlib_lidar_raster *lidar, uint32_t row,
                                            uint32_t column);

/* Ray index = ring * horizontal_samples + column (row-major). noise may be NULL. */
int geomlib_sensor_simulate_spinning(const geomlib_accel *accel, const geomlib_lidar_spinning *lidar,
                                     const geomlib_mat4 *sensor_to_world,
                                     const geomlib_sensor_noise *noise, unsigned num_threads,
                                     geomlib_sensor_scan *out);

int geomlib_sensor_simulate_raster(const geomlib_accel *accel, const geomlib_lidar_raster *lidar,
                                   const geomlib_mat4 *sensor_to_world,
                                   const geomlib_sensor_noise *noise, unsigned num_threads,
                                   geomlib_sensor_scan *out);

/** Rays through pixel centers (u + 0.5, v + 0.5); fills out->depth too. */
int geomlib_sensor_simulate_depth(const geomlib_accel *accel, const geomlib_depth_camera *camera,
                                  const geomlib_mat4 *camera_to_world,
                                  const geomlib_sensor_noise *noise, unsigned num_threads,
                                  geomlib_sensor_scan *out);

#ifdef __cplusplus
}
#endif
#endif
