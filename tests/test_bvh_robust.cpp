/* BVH robustness: scale-independent ray hits and exact closest points. */
#include <geomlib/geomlib.h>
#include <math.h>
#include <stdio.h>
#include <initializer_list>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

int main() {
    /* Tiny geometry (1e-4 units) and a short, unnormalized ray direction:
     * the old absolute parallel test (|a| < 1e-8) rejected every hit. */
    for (float s : {1e-4f, 1.0f, 1e4f}) {
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 0, 0);
        geomlib_create_sphere(&m, s, 64, 32);
        geomlib_bvh bvh;
        CHECK(geomlib_bvh_build(&bvh, &m, GEOMLIB_BVH_QUALITY_MEDIUM) == 0);
        geomlib_pcg32 rng;
        geomlib_pcg32_init(&rng, 9u, 2u);
        int hits = 0, n = 2000, bad_cp = 0;
        for (int i = 0; i < n; ++i) {
            geomlib_vec3 o = geomlib_vec3_mul(geomlib_sample_sphere_uniform(&rng), 3.0f * s);
            geomlib_vec3 t = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 0.5f * s);
            geomlib_ray r;
            r.origin = o;
            r.direction = geomlib_vec3_mul(geomlib_vec3_sub(t, o), 1e-3f); /* short */
            r.t_min = 0.0f;
            r.t_max = 1e30f;
            geomlib_ray_hit h;
            if (geomlib_bvh_trace_ray(&bvh, &r, &h)) {
                ++hits;
                /* Hit point lies on the sphere (within tessellation error). */
                float rad = geomlib_vec3_length(h.position);
                if (fabsf(rad - s) > 0.01f * s) ++bad_cp;
            }
            /* Closest point equals brute force over all triangles. */
            if (i < 200) {
                geomlib_vec3 q = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 2.0f * s), c;
                float d = 0.0f, best = INFINITY;
                CHECK(geomlib_bvh_closest_point(&bvh, q, &c, &d, NULL));
                for (size_t k = 0; k < m.triangle_count; ++k) {
                    const uint32_t *tri = &m.indices[3 * k];
                    geomlib_vec3 p = geomlib_closest_point_triangle(q, m.vertices[tri[0]], m.vertices[tri[1]],
                                                                    m.vertices[tri[2]]);
                    float e = geomlib_vec3_length(geomlib_vec3_sub(p, q));
                    if (e < best) best = e;
                }
                if (fabsf(d - best) > 1e-5f * s) ++bad_cp;
            }
        }
        printf("scale %g: hits %d/%d, mismatches %d\n", s, hits, n, bad_cp);
        CHECK(hits == n); /* every ray aims inside the sphere */
        CHECK(bad_cp == 0);
        geomlib_bvh_free(&bvh);
        geomlib_trimesh_free(&m);
    }
    if (g_fail) { fprintf(stderr, "%d failures\n", g_fail); return 1; }
    printf("test_bvh_robust: all passed\n");
    return 0;
}
