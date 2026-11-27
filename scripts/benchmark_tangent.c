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

int main(void) {
    geomlib_trimesh sphere = {0};
    geomlib_tangent_options opts;
    geomlib_tangent_field field;
    double streaming[repetitions];
    double mikkt[repetitions];
    int i;
    int failed = 0;

    if (geomlib_create_sphere(&sphere, 1.0f, 512, 256) != GEOMLIB_MESH_SUCCESS) return 1;
    if (attach_spherical_uv(&sphere)) {
        geomlib_trimesh_free(&sphere);
        return 1;
    }
    printf("sphere: %zu vertices, %zu triangles\n", sphere.vertex_count,
           sphere.triangle_count);
    printf("algorithm,vertices,triangles,median_ms,aux_bytes_per_vertex\n");

    opts = geomlib_tangent_options_default();
    opts.compute_bitangent = true;
    opts.per_corner = false;

    field = geomlib_tangent_field_create(0, false);
    for (i = 0; i < repetitions; ++i) {
        clock_t start = clock();
        clock_t end;
        int rc = geomlib_tangent_compute_streaming(&sphere, &opts, &field);
        end = clock();
        if (rc != GEOMLIB_MESH_SUCCESS || start == (clock_t)-1 || end == (clock_t)-1) {
            failed = 1;
            break;
        }
        streaming[i] = 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;
    }
    if (!failed) {
        /* 2 accumulators (2*12) + one orientation/seen state byte. */
        double aux = 2.0 * sizeof(geomlib_vec3) + 1.0;
        printf("swta_streaming,%zu,%zu,%.3f,%.1f\n", sphere.vertex_count,
               sphere.triangle_count, median_ms(streaming), aux);
    }
    geomlib_tangent_field_free(&field);

    field = geomlib_tangent_field_create(0, true);
    for (i = 0; i < repetitions; ++i) {
        clock_t start = clock();
        clock_t end;
        int rc = geomlib_mikktspace_compute(&sphere, &opts, &field);
        end = clock();
        if (rc != GEOMLIB_MESH_SUCCESS || start == (clock_t)-1 || end == (clock_t)-1) {
            failed = 1;
            break;
        }
        mikkt[i] = 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;
    }
    if (!failed) {
        /* weld id (4) + 4 accumulators (48) + has flags (2) + 2 frames (24)
         * + 2 handedness floats (8) = 86 bytes/vertex, plus 1 byte/triangle. */
        double aux = 4.0 + 4.0 * sizeof(geomlib_vec3) + 2.0 +
                     2.0 * sizeof(geomlib_vec3) + 2.0 * sizeof(float) +
                     (double)sphere.triangle_count / (double)sphere.vertex_count;
        printf("mikktspace,%zu,%zu,%.3f,%.1f\n", sphere.vertex_count,
               sphere.triangle_count, median_ms(mikkt), aux);
    }
    geomlib_tangent_field_free(&field);

    bench_acos();
    geomlib_trimesh_free(&sphere);
    return failed;
}
