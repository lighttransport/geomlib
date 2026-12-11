/* geomlib_accel / geomlib_parallel tests: backend parity and batch APIs. */
#include <geomlib/geomlib.h>
#include <geomlib/geomlib_accel.h>
#include <geomlib/geomlib_parallel.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <vector>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

static void sum_range(size_t b, size_t e, unsigned, void *u) {
    unsigned *out = (unsigned *)u;
    for (size_t i = b; i < e; ++i) out[i] += 1u;
}

static void test_parallel_for() {
    std::vector<unsigned> v(100003, 0u);
    unsigned used = geomlib_parallel_for(v.size(), 0, 0, sum_range, v.data());
    CHECK(used >= 1);
    for (size_t i = 0; i < v.size(); ++i) {
        if (v[i] != 1u) { CHECK(v[i] == 1u); break; }
    }
    CHECK(geomlib_parallel_hardware_threads() >= 1);
}

static void test_parity() {
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 0, 0);
    CHECK(geomlib_create_sphere(&m, 1.0f, 48, 24) == 0);

    geomlib_accel *ab = geomlib_accel_create(&m, GEOMLIB_ACCEL_BUILTIN);
    geomlib_accel *aa = geomlib_accel_create(&m, GEOMLIB_ACCEL_AUTO);
    CHECK(ab && aa);
    CHECK(geomlib_accel_get_backend(ab) == GEOMLIB_ACCEL_BUILTIN);
    if (geomlib_accel_has_lightrt())
        CHECK(geomlib_accel_get_backend(aa) == GEOMLIB_ACCEL_LIGHTRT);
    else
        CHECK(geomlib_accel_create(&m, GEOMLIB_ACCEL_LIGHTRT) == NULL);

    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 7u, 1u);
    const size_t n = 20000;
    std::vector<geomlib_ray> rays(n);
    for (size_t i = 0; i < n; ++i) {
        geomlib_vec3 o = geomlib_vec3_mul(geomlib_sample_sphere_uniform(&rng), 3.0f);
        geomlib_vec3 target = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 1.3f);
        rays[i] = geomlib_ray_create(o, geomlib_vec3_sub(target, o));
        rays[i].t_min = 0.0f;
        rays[i].t_max = 1e30f;
    }
    std::vector<geomlib_ray_hit> hb(n), ha(n);
    std::vector<uint8_t> ob(n), oa(n);
    geomlib_accel_trace_batch(ab, rays.data(), n, hb.data(), 0);
    geomlib_accel_trace_batch(aa, rays.data(), n, ha.data(), 0);
    geomlib_accel_occluded_batch(ab, rays.data(), n, ob.data(), 0);
    geomlib_accel_occluded_batch(aa, rays.data(), n, oa.data(), 0);
    size_t mismatch = 0, hits = 0;
    for (size_t i = 0; i < n; ++i) {
        if (hb[i].hit != ha[i].hit) { ++mismatch; continue; }
        if (ob[i] != oa[i] || (ob[i] != 0) != hb[i].hit) ++mismatch;
        if (!hb[i].hit) continue;
        ++hits;
        if (fabsf(hb[i].t - ha[i].t) > 1e-4f) ++mismatch;
        if (geomlib_vec3_dot(hb[i].normal, ha[i].normal) < 0.999f) ++mismatch;
        /* Serial single-ray path agrees with the batch. */
        geomlib_ray_hit s;
        CHECK(geomlib_accel_trace_ray(aa, &rays[i], &s) && s.primitive_id == ha[i].primitive_id);
    }
    /* Rays grazing shared edges may legitimately pick a neighbour or slip
     * through in one backend; require near-perfect agreement. */
    CHECK(mismatch <= n / 1000);
    CHECK(hits > n / 2);

    geomlib_vec3 cp;
    float d;
    CHECK(geomlib_accel_closest_point(aa, geomlib_vec3_create(0, 0, 2), &cp, &d, NULL));
    CHECK(fabsf(d - 1.0f) < 0.01f);

    /* Closest-point parity between backends on random queries. */
    size_t cp_bad = 0;
    for (int i = 0; i < 5000; ++i) {
        geomlib_vec3 q = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 2.5f), ca, cb;
        float da = -1.0f, db = -2.0f;
        CHECK(geomlib_accel_closest_point(aa, q, &ca, &da, NULL));
        CHECK(geomlib_accel_closest_point(ab, q, &cb, &db, NULL));
        if (fabsf(da - db) > 1e-5f) ++cp_bad;
    }
    CHECK(cp_bad == 0);

    printf("accel: backend=%s hits=%zu mismatches=%zu\n",
           geomlib_accel_get_backend(aa) == GEOMLIB_ACCEL_LIGHTRT ? "lightrt" : "builtin",
           hits, mismatch);
    geomlib_accel_free(ab);
    geomlib_accel_free(aa);
    geomlib_trimesh_free(&m);
}

int main() {
    test_parallel_for();
    test_parity();
    if (g_fail) { fprintf(stderr, "%d failures\n", g_fail); return 1; }
    printf("test_accel: all passed\n");
    return 0;
}
