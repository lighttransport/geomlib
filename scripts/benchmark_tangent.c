/* Compare SWTA streaming tangents with Mikkelsen-compatible per-corner tangents. */
#include "geomlib/geomlib.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { repetitions = 5 };

#define TANGENT_PI 3.14159265358979323846f

static int compare_time(const void *left, const void *right) {
    double a = *(const double *)left, b = *(const double *)right;
    return (a > b) - (a < b);
}

static int attach_spherical_uv(geomlib_trimesh *mesh) {
    size_t i;
    geomlib_vec2 *uv = (geomlib_vec2 *)malloc(mesh->vertex_count * sizeof(geomlib_vec2));
    if (!uv) return 1;
    for (i = 0; i < mesh->vertex_count; ++i) {
        geomlib_vec3 p = mesh->vertices[i];
        float theta = atan2f(p.z, p.x);
        float phi = acosf(p.y < -1.0f ? -1.0f : (p.y > 1.0f ? 1.0f : p.y));
        uv[i].x = theta / (2.0f * TANGENT_PI) + 0.5f;
        uv[i].y = phi / TANGENT_PI;
    }
    free(mesh->texcoords);
    mesh->texcoords = uv;
    return 0;
}

static double median_ms(double *samples) {
    qsort(samples, repetitions, sizeof(double), compare_time);
    return samples[repetitions / 2];
}

static void bench_acos(void) {
    enum { N = 1000000, R = 5 };
    volatile float sink = 0.0f;
    clock_t start, end;
    double libm_ms, fast_ms;
    int r, k;

    start = clock();
    for (r = 0; r < R; ++r)
        for (k = 0; k < N; ++k) {
            float x = -1.0f + 2.0f * (float)k / (float)N;
            sink = sink + geomlib_tangent_acos(x);
        }
    end = clock();
    fast_ms = 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;

    sink = 0.0f;
    start = clock();
    for (r = 0; r < R; ++r)
        for (k = 0; k < N; ++k) {
            float x = -1.0f + 2.0f * (float)k / (float)N;
            sink = sink + acosf(x);
        }
    end = clock();
    libm_ms = 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;
    printf("acos_micro,libm_ms=%.3f,fast_ms=%.3f,speedup=%.2f\n", libm_ms,
           fast_ms, libm_ms / fast_ms);
}

/* Time one run configuration `repetitions` times and print its median.
 * `algo` 0 = SWTA streaming, 1 = MikkTSpace; `per_corner` picks the output
 * mode; `aux` is the documented auxiliary bytes per vertex for that mode. */
static int bench_one(const geomlib_trimesh *mesh, const char *name, int algo,
                     int per_corner, int per_vertex, double aux) {
    geomlib_tangent_options opts = geomlib_tangent_options_default();
    geomlib_tangent_field field;
    double samples[repetitions];
    int i;

    opts.compute_bitangent = true;
    opts.per_corner = per_corner != 0;
    opts.per_vertex = per_vertex != 0;

    field = geomlib_tangent_field_create(0, per_corner != 0);
    for (i = 0; i < repetitions; ++i) {
        clock_t start = clock();
        clock_t end;
        int rc = algo == 0 ? geomlib_tangent_compute_streaming(mesh, &opts, &field)
                           : geomlib_mikktspace_compute(mesh, &opts, &field);
        end = clock();
        if (rc != GEOMLIB_MESH_SUCCESS || start == (clock_t)-1 || end == (clock_t)-1) {
            geomlib_tangent_field_free(&field);
            return 1;
        }
        samples[i] = 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;
    }
    printf("%s,%zu,%zu,%.3f,%.1f\n", name, mesh->vertex_count,
           mesh->triangle_count, median_ms(samples), aux);
    geomlib_tangent_field_free(&field);
    return 0;
}

int main(void) {
    geomlib_trimesh sphere = {0};
    int failed = 0;

    if (geomlib_create_sphere(&sphere, 1.0f, 512, 256) != GEOMLIB_MESH_SUCCESS) return 1;
    if (attach_spherical_uv(&sphere)) {
        geomlib_trimesh_free(&sphere);
        return 1;
    }
    printf("sphere: %zu vertices, %zu triangles\n", sphere.vertex_count,
           sphere.triangle_count);
    printf("algorithm,vertices,triangles,median_ms,aux_bytes_per_vertex\n");

    {
        /* SWTA: 2 accumulators (2*vec3) + 1 orientation/seen state byte. Its
         * per-corner mode adds two vec3 + one float + (optionally) one vec3
         * scratch per vertex while expanding to corners. */
        double swta_pv = 2.0 * sizeof(geomlib_vec3) + 1.0;
        double swta_pc = swta_pv + 2.0 * sizeof(geomlib_vec3) + sizeof(float) +
                         sizeof(geomlib_vec3);
        /* MikkTSpace: weld id (uint32) + 4 accumulators (4*vec3) + 2 has-flags
         * + 2 frames (2*vec3) + 2 handedness floats + 2 orientation weights
         * (float) = 96 bytes/vertex, plus 1 byte/triangle. */
        double mikkt = (double)sizeof(uint32_t) + 4.0 * sizeof(geomlib_vec3) + 2.0 +
                       2.0 * sizeof(geomlib_vec3) + 2.0 * sizeof(float) +
                       2.0 * sizeof(float) +
                       (double)sphere.triangle_count / (double)sphere.vertex_count;

        failed |= bench_one(&sphere, "swta_per_vertex", 0, 0, 0, swta_pv);
        failed |= bench_one(&sphere, "swta_per_corner", 0, 1, 0, swta_pc);
        failed |= bench_one(&sphere, "mikktspace_per_corner", 1, 0, 0, mikkt);
        failed |= bench_one(&sphere, "mikktspace_per_vertex", 1, 0, 1, mikkt);
    }

    bench_acos();
    geomlib_trimesh_free(&sphere);
    return failed;
}
