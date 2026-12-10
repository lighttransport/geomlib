/* Sensor simulation tests: LiDAR in a box room vs analytic ranges, noise
 * statistics, depth-camera parity with single-ray tracing. */
#include <geomlib/geomlib_accel.h>
#include <geomlib/geomlib_sensor_sim.h>

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <vector>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

static const float HX = 4.0f, HY = 3.0f, HZ = 2.0f; /* room half extents */

/* Distance from o (inside) along unit d to the room walls. */
static float room_range(geomlib_vec3 o, geomlib_vec3 d) {
    float t = FLT_MAX;
    const float oc[3] = {o.x, o.y, o.z}, dc[3] = {d.x, d.y, d.z}, h[3] = {HX, HY, HZ};
    for (int a = 0; a < 3; a++) {
        if (dc[a] > 1e-9f) t = fminf(t, (h[a] - oc[a]) / dc[a]);
        else if (dc[a] < -1e-9f) t = fminf(t, (-h[a] - oc[a]) / dc[a]);
    }
    return t;
}

static geomlib_mat4 pose_rz(float ang, geomlib_vec3 t) {
    geomlib_mat4 m;
    memset(&m, 0, sizeof(m));
    float c = cosf(ang), s = sinf(ang);
    m.m[0] = c; m.m[1] = s; m.m[4] = -s; m.m[5] = c; m.m[10] = 1;
    m.m[12] = t.x; m.m[13] = t.y; m.m[14] = t.z; m.m[15] = 1;
    return m;
}

static geomlib_vec3 rot(const geomlib_mat4 &m, geomlib_vec3 d) {
    return {m.m[0] * d.x + m.m[4] * d.y + m.m[8] * d.z, m.m[1] * d.x + m.m[5] * d.y + m.m[9] * d.z,
            m.m[2] * d.x + m.m[6] * d.y + m.m[10] * d.z};
}

int main() {
    geomlib_trimesh room;
    CHECK(geomlib_create_box(&room, 2 * HX, 2 * HY, 2 * HZ) == GEOMLIB_MESH_SUCCESS);
    geomlib_accel *accel = geomlib_accel_create(&room, GEOMLIB_ACCEL_AUTO);
    CHECK(accel != NULL);
    if (!accel) return 1;
    printf("backend=%s\n", geomlib_accel_get_backend(accel) == GEOMLIB_ACCEL_LIGHTRT ? "lightrt" : "builtin");

    geomlib_vec3 origin = {0.5f, -0.3f, 0.2f};
    geomlib_mat4 pose = pose_rz(0.3f, origin);

    /* ---- spinning LiDAR, noiseless ---- */
    geomlib_lidar_spinning lidar;
    memset(&lidar, 0, sizeof(lidar));
    lidar.channels = 16;
    lidar.vertical_min = -15.0f * 3.14159265f / 180.0f;
    lidar.vertical_max = 15.0f * 3.14159265f / 180.0f;
    lidar.horizontal_samples = 360;
    lidar.min_range = 0.1f;
    lidar.max_range = 100.0f;
    geomlib_sensor_noise nz = geomlib_sensor_noise_default();
    nz.compute_intensity = true;
    geomlib_sensor_scan scan;
    CHECK(geomlib_sensor_simulate_spinning(accel, &lidar, &pose, &nz, 0, &scan) == GEOMLIB_SENSOR_SUCCESS);
    CHECK(scan.count == 16 * 360 && scan.rows == 16 && scan.cols == 360);
    CHECK(geomlib_sensor_scan_valid_count(&scan) == scan.count);
    float max_err = 0, max_werr = 0;
    for (uint32_t r = 0; r < lidar.channels; r++)
        for (uint32_t c = 0; c < lidar.horizontal_samples; c++) {
            size_t i = (size_t)r * lidar.horizontal_samples + c;
            geomlib_vec3 ds = geomlib_lidar_spinning_direction(&lidar, r, c);
            geomlib_vec3 dw = rot(pose, ds);
            float exact = room_range(origin, dw);
            max_err = fmaxf(max_err, fabsf(scan.range[i] - exact));
            geomlib_vec3 pw = {origin.x + dw.x * exact, origin.y + dw.y * exact, origin.z + dw.z * exact};
            max_werr = fmaxf(max_werr, fabsf(scan.points_world[i].x - pw.x) + fabsf(scan.points_world[i].y - pw.y) +
                                           fabsf(scan.points_world[i].z - pw.z));
            CHECK(fabsf(scan.points_sensor[i].x - ds.x * scan.range[i]) < 1e-5f);
            CHECK(scan.intensity[i] >= 0.0f && scan.intensity[i] <= 1.0f);
        }
    printf("spinning: max range err=%g max world err=%g\n", max_err, max_werr);
    CHECK(max_err < 1e-3f);
    CHECK(max_werr < 3e-3f);
    /* Uniform elevations: first ring at vertical_min. */
    geomlib_vec3 d0 = geomlib_lidar_spinning_direction(&lidar, 0, 0);
    CHECK(fabsf(asinf(d0.z) - lidar.vertical_min) < 1e-5f);
    geomlib_sensor_scan_free(&scan);

    /* Intensity: horizontal beam at a wall it meets head-on (identity pose). */
    {
        geomlib_mat4 ident = pose_rz(0.0f, origin);
        float el = 0.0f;
        geomlib_lidar_spinning one = lidar;
        one.channels = 1;
        one.vertical_angles = &el;
        one.horizontal_samples = 4; /* 0, 90, 180, 270 degrees: all perpendicular */
        CHECK(geomlib_sensor_simulate_spinning(accel, &one, &ident, &nz, 1, &scan) == GEOMLIB_SENSOR_SUCCESS);
        for (size_t i = 0; i < scan.count; i++) CHECK(fabsf(scan.intensity[i] - 1.0f) < 1e-4f);
        CHECK(fabsf(scan.range[0] - (HX - origin.x)) < 1e-4f);
        CHECK(fabsf(scan.range[1] - (HY - origin.y)) < 1e-4f);
        geomlib_sensor_scan_free(&scan);
    }

    /* Max range: a short-range sensor sees nothing. */
    {
        geomlib_lidar_spinning near = lidar;
        near.max_range = 0.5f;
        CHECK(geomlib_sensor_simulate_spinning(accel, &near, &pose, NULL, 0, &scan) == GEOMLIB_SENSOR_SUCCESS);
        CHECK(geomlib_sensor_scan_valid_count(&scan) == 0);
        CHECK(scan.primitive_id[0] == UINT32_MAX);
        geomlib_sensor_scan_free(&scan);
    }

    /* ---- noise statistics ---- */
    {
        geomlib_lidar_spinning dense = lidar;
        dense.channels = 64;
        dense.horizontal_samples = 1024;
        geomlib_sensor_noise n2 = geomlib_sensor_noise_default();
        n2.range_sigma = 0.02f;
        n2.dropout = 0.1f;
        n2.seed = 1234;
        CHECK(geomlib_sensor_simulate_spinning(accel, &dense, &pose, &n2, 0, &scan) == GEOMLIB_SENSOR_SUCCESS);
        double sum = 0, sum2 = 0;
        size_t nv = 0;
        for (uint32_t r = 0; r < dense.channels; r++)
            for (uint32_t c = 0; c < dense.horizontal_samples; c++) {
                size_t i = (size_t)r * dense.horizontal_samples + c;
                if (!scan.valid[i]) continue;
                float exact = room_range(origin, rot(pose, geomlib_lidar_spinning_direction(&dense, r, c)));
                double e = scan.range[i] - exact;
                sum += e;
                sum2 += e * e;
                nv++;
            }
        double mean = sum / nv, sd = sqrt(sum2 / nv - mean * mean);
        double drop = 1.0 - (double)nv / scan.count;
        printf("noise: n=%zu mean=%g sd=%g dropout=%g\n", nv, mean, sd, drop);
        CHECK(fabs(mean) < 4.0 * 0.02 / sqrt((double)nv) + 1e-4);
        CHECK(fabs(sd - 0.02) < 0.02 * 0.02);
        CHECK(fabs(drop - 0.1) < 0.01);
        /* Deterministic and thread-count independent. */
        geomlib_sensor_scan s1;
        CHECK(geomlib_sensor_simulate_spinning(accel, &dense, &pose, &n2, 1, &s1) == GEOMLIB_SENSOR_SUCCESS);
        CHECK(memcmp(s1.range, scan.range, scan.count * sizeof(float)) == 0);
        geomlib_sensor_scan_free(&s1);
        geomlib_sensor_scan_free(&scan);
    }

    /* ---- solid-state raster ---- */
    {
        geomlib_lidar_raster ras = {1.2f, 0.4f, 64, 16, 0.1f, 50.0f};
        CHECK(geomlib_sensor_simulate_raster(accel, &ras, &pose, NULL, 0, &scan) == GEOMLIB_SENSOR_SUCCESS);
        CHECK(scan.rows == 16 && scan.cols == 64);
        float me = 0;
        for (uint32_t r = 0; r < ras.rows; r++)
            for (uint32_t c = 0; c < ras.columns; c++) {
                float exact = room_range(origin, rot(pose, geomlib_lidar_raster_direction(&ras, r, c)));
                me = fmaxf(me, fabsf(scan.range[(size_t)r * ras.columns + c] - exact));
            }
        printf("raster: max err=%g\n", me);
        CHECK(me < 1e-3f);
        geomlib_vec3 dc = geomlib_lidar_raster_direction(&ras, 0, 0);
        CHECK(fabsf(atan2f(dc.y, dc.x) - 0.6f) < 1e-5f && fabsf(asinf(dc.z) - 0.2f) < 1e-5f);
        geomlib_sensor_scan_free(&scan);
    }

    /* ---- depth camera parity against single-ray tracing ---- */
    {
        /* Camera looking along world +x: camera z -> world x, camera x -> world -y, y -> world -z. */
        geomlib_mat4 cp;
        memset(&cp, 0, sizeof(cp));
        cp.m[1] = -1; cp.m[6] = -1; cp.m[8] = 1; cp.m[15] = 1;
        cp.m[12] = origin.x; cp.m[13] = origin.y; cp.m[14] = origin.z;
        geomlib_depth_camera cam = {60, 60, 40, 30, 80, 60, 0.05f, 100.0f};
        CHECK(geomlib_sensor_simulate_depth(accel, &cam, &cp, NULL, 0, &scan) == GEOMLIB_SENSOR_SUCCESS);
        size_t mismatch = 0;
        float dmax = 0;
        for (uint32_t v = 0; v < cam.height; v++)
            for (uint32_t u = 0; u < cam.width; u++) {
                size_t i = (size_t)v * cam.width + u;
                float x = (u + 0.5f - cam.cx) / cam.fx, y = (v + 0.5f - cam.cy) / cam.fy;
                float l = sqrtf(x * x + y * y + 1);
                geomlib_ray ray;
                ray.origin = origin;
                ray.direction = rot(cp, geomlib_vec3{x / l, y / l, 1 / l});
                ray.t_min = cam.min_range;
                ray.t_max = cam.max_range;
                geomlib_ray_hit hit;
                bool h = geomlib_accel_trace_ray(accel, &ray, &hit);
                if (h != (scan.valid[i] != 0)) { mismatch++; continue; }
                if (h) {
                    dmax = fmaxf(dmax, fabsf(hit.t - scan.range[i]));
                    dmax = fmaxf(dmax, fabsf(hit.t / l - scan.depth[i]));
                }
            }
        /* Center pixel looks at the +x wall: depth is the planar distance. */
        size_t ci = (size_t)30 * cam.width + 40;
        printf("depth: mismatches=%zu max diff=%g center depth=%g\n", mismatch, dmax, scan.depth[ci]);
        CHECK(mismatch == 0);
        CHECK(dmax < 1e-5f);
        CHECK(fabsf(scan.depth[ci] - (HX - origin.x)) < 1e-3f);
        geomlib_sensor_scan_free(&scan);
    }

    /* ---- invalid input ---- */
    geomlib_lidar_spinning bad = lidar;
    bad.channels = 0;
    CHECK(geomlib_sensor_simulate_spinning(accel, &bad, &pose, NULL, 0, &scan) == GEOMLIB_SENSOR_ERROR_INVALID);
    bad = lidar;
    bad.max_range = 0.0f;
    CHECK(geomlib_sensor_simulate_spinning(accel, &bad, &pose, NULL, 0, &scan) == GEOMLIB_SENSOR_ERROR_INVALID);
    geomlib_sensor_scan_free(&scan);

    geomlib_accel_free(accel);
    geomlib_trimesh_free(&room);
    if (g_fail) { fprintf(stderr, "%d failure(s)\n", g_fail); return 1; }
    printf("test_sensor_sim: all passed\n");
    return 0;
}
