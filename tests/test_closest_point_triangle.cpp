/* Regression: closest point on triangle vs dense brute-force sampling. */
#include <geomlib/geomlib.h>
#include <math.h>
#include <stdio.h>

static float d(geomlib_vec3 a, geomlib_vec3 b) { return geomlib_vec3_length(geomlib_vec3_sub(a, b)); }

int main() {
    int fail = 0;
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 3u, 5u);
    /* Reported case: query above the interior of a face. */
    {
        geomlib_vec3 a = {-1, -0.5f, -0.4f}, b = {1, -0.5f, -0.4f}, c = {1, -0.5f, 0.4f};
        geomlib_vec3 q = {-0.375f, -0.333f, -0.15f};
        geomlib_vec3 p = geomlib_closest_point_triangle(q, a, b, c);
        if (fabsf(d(p, q) - 0.167f) > 1e-3f) { fprintf(stderr, "face case %g\n", d(p, q)); ++fail; }
    }
    for (int it = 0; it < 2000; ++it) {
        geomlib_vec3 v[3], q;
        for (int k = 0; k < 3; ++k) v[k] = geomlib_sample_sphere_volume(&rng);
        q = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 2.0f);
        geomlib_vec3 p = geomlib_closest_point_triangle(q, v[0], v[1], v[2]);
        float best = 1e30f;
        const int N = 200;
        for (int i = 0; i <= N; ++i)
            for (int j = 0; i + j <= N; ++j) {
                float s = (float)i / N, t = (float)j / N;
                geomlib_vec3 x = geomlib_vec3_add(v[0], geomlib_vec3_add(
                    geomlib_vec3_mul(geomlib_vec3_sub(v[1], v[0]), s),
                    geomlib_vec3_mul(geomlib_vec3_sub(v[2], v[0]), t)));
                float e = d(x, q);
                if (e < best) best = e;
            }
        /* Result must not be farther than the best sample, nor (much) nearer
         * than the true minimum, which is within one grid step of it. */
        if (d(p, q) > best + 1e-4f || d(p, q) < best - 0.02f) { ++fail; if (fail < 5) fprintf(stderr, "it %d got %g brute %g\n", it, d(p, q), best); }
    }
    if (fail) { fprintf(stderr, "%d failures\n", fail); return 1; }
    printf("test_closest_point_triangle: all passed\n");
    return 0;
}
