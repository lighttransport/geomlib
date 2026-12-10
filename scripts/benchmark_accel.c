/* Ray and Walk-on-Spheres throughput: builtin BVH vs lightrt, 1 vs N threads.
 * Usage: benchmark_accel [segments] [rays] */
#define _POSIX_C_SOURCE 200809L
#include <geomlib/geomlib.h>

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static float g_saddle(geomlib_vec3 p, void *u) {
    (void)u;
    return p.x * p.x - p.y * p.y + p.z;
}

int main(int argc, char **argv) {
    int seg = argc > 1 ? atoi(argv[1]) : 512;
    size_t n = argc > 2 ? (size_t)atol(argv[2]) : 2000000u, i;
    unsigned hw = geomlib_parallel_hardware_threads();
    geomlib_trimesh m;
    geomlib_ray *rays;
    geomlib_ray_hit *hits;
    geomlib_pcg32 rng;
    int b;
    geomlib_trimesh_init(&m, 0, 0);
    geomlib_create_sphere(&m, 1.0f, seg, seg / 2);
    printf("mesh: %zu triangles, %zu rays, %u hw threads\n", m.triangle_count, n, hw);
    rays = (geomlib_ray *)malloc(n * sizeof(*rays));
    hits = (geomlib_ray_hit *)malloc(n * sizeof(*hits));
    geomlib_pcg32_init(&rng, 1u, 1u);
    for (i = 0; i < n; ++i) {
        geomlib_vec3 o = geomlib_vec3_mul(geomlib_sample_sphere_uniform(&rng), 3.0f);
        geomlib_vec3 t = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 1.2f);
        rays[i] = geomlib_ray_create(o, geomlib_vec3_sub(t, o));
        rays[i].t_min = 0.0f;
        rays[i].t_max = 1e30f;
    }
    for (b = 0; b < 2; ++b) {
        geomlib_accel_backend want = b == 0 ? GEOMLIB_ACCEL_BUILTIN : GEOMLIB_ACCEL_LIGHTRT;
        double t0 = now(), t1, t2, t3;
        geomlib_accel *a = geomlib_accel_create(&m, want);
        if (!a) { printf("%-8s: unavailable\n", b ? "lightrt" : "builtin"); continue; }
        t1 = now();
        geomlib_accel_trace_batch(a, rays, n, hits, 1);
        t2 = now();
        geomlib_accel_trace_batch(a, rays, n, hits, 0);
        t3 = now();
        printf("%-8s: build %.1f ms | 1T %.2f Mrays/s | %uT %.2f Mrays/s\n",
               b ? "lightrt" : "builtin", 1e3 * (t1 - t0), n / (t2 - t1) * 1e-6, hw,
               n / (t3 - t2) * 1e-6);
        geomlib_accel_free(a);
    }
    {
        geomlib_mcgp_scene *s = geomlib_mcgp_scene_create(&m, NULL);
        geomlib_mcgp_problem pb = {g_saddle, NULL, NULL, 0.0f, NULL};
        geomlib_mcgp_params pr = geomlib_mcgp_params_default();
        geomlib_vec3 pts[256];
        float v[256];
        double t0, t1, t2;
        for (i = 0; i < 256; ++i) pts[i] = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 0.8f);
        pr.walks = 256;
        pr.num_threads = 1;
        t0 = now();
        geomlib_mcgp_solve(s, &pb, &pr, pts, 256, v, NULL);
        t1 = now();
        pr.num_threads = 0;
        geomlib_mcgp_solve(s, &pb, &pr, pts, 256, v, NULL);
        t2 = now();
        printf("WoS     : 1T %.1f Kwalks/s | %uT %.1f Kwalks/s\n", 65536.0 / (t1 - t0) * 1e-3,
               hw, 65536.0 / (t2 - t1) * 1e-3);
        geomlib_mcgp_scene_free(s);
    }
    free(rays);
    free(hits);
    geomlib_trimesh_free(&m);
    return 0;
}
