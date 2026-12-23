/*
 * Blue-noise surface sampling test: separation, surface proximity and
 * determinism with a fixed RNG seed.
 */
#include <geomlib/geomlib_bluenoise.h>
#include <geomlib/geomlib_montecarlo.h>

#include <cmath>
#include <cstdio>
#include <initializer_list>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

/* Every pair of samples keeps the distance and every sample lies on its triangle. */
static void check_samples(const geomlib_trimesh *mesh, float min_distance,
                          const geomlib_sample_set *set, const char *name)
{
    geomlib_aabb box = geomlib_trimesh_compute_aabb(mesh);
    float reach = 0.0f;
    bool separated = true, on_triangle = true;
    for (float x : {box.min.x, box.min.y, box.min.z, box.max.x, box.max.y, box.max.z})
        reach = std::fmax(reach, std::fabs(x));
    for (size_t i = 0; i < set->count; ++i) {
        const uint32_t *v = &mesh->indices[(size_t)set->triangle_ids[i] * 3];
        geomlib_vec3 q = geomlib_closest_point_triangle(set->points[i], mesh->vertices[v[0]],
                                                        mesh->vertices[v[1]], mesh->vertices[v[2]]);
        if (!(geomlib_vec3_length(geomlib_vec3_sub(q, set->points[i])) <= 1e-5f * reach)) on_triangle = false;
        for (size_t j = 0; j < i; ++j) {
            geomlib_vec3 d = geomlib_vec3_sub(set->points[i], set->points[j]);
            if (geomlib_vec3_dot(d, d) < min_distance * min_distance) separated = false;
        }
    }
    check(separated, name);
    check(on_triangle, "samples lie on their triangles");
}

static void test_scales()
{
    const struct { float scale, offset; } places[] = {
        {1.0f, 0.0f}, {1e-4f, 0.0f}, {1e4f, 0.0f}, {1.0f, 1000.0f}, {100.0f, -1e7f}
    };
    for (const auto &place : places) {
        geomlib_trimesh m;
        geomlib_create_sphere(&m, 1.0f, 16, 8);
        for (size_t v = 0; v < m.vertex_count; ++v) {
            geomlib_vec3 *p = &m.vertices[v];
            *p = {p->x * place.scale + place.offset, p->y * place.scale - place.offset,
                  p->z * place.scale + place.offset};
        }
        for (float d : {1e-9f, 0.02f, 0.3f, 1.0f}) {
            geomlib_sample_set set = {};
            size_t n = geomlib_blue_noise_surface(&m, d * place.scale, nullptr, &set);
            check(n > 0 && n == set.count, "samples at every scale");
            check_samples(&m, d * place.scale, &set, "separation at every scale");
            geomlib_sample_set_free(&set);
        }
        for (float d : {10.0f * place.scale, 1e25f, INFINITY}) {
            geomlib_sample_set set = {};
            check(geomlib_blue_noise_surface(&m, d, nullptr, &set) == 1,
                  "a distance above the mesh size gives one sample");
            geomlib_sample_set_free(&set);
        }
        geomlib_trimesh_free(&m);
    }
}

int main(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 24, 12);
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 42, 7);
    geomlib_sample_set samples = {0};
    float min_distance = 0.12f;
    size_t n = geomlib_blue_noise_surface(&sphere, min_distance, &rng, &samples);
    std::printf("samples=%zu min_distance=%.3f\n", n, min_distance);
    check(n > 50, "generated a useful number of samples");

    int min_ok = 1, on_surface = 1;
    for (size_t i = 0; i < samples.count; ++i) {
        geomlib_vec3 p = samples.points[i];
        check(std::fabs(std::sqrt(p.x*p.x+p.y*p.y+p.z*p.z) - 1.0f) < 0.05f,
              "samples lie near the unit sphere");
        for (size_t j = i+1; j < samples.count; ++j) {
            geomlib_vec3 d = geomlib_vec3_sub(p, samples.points[j]);
            if (geomlib_vec3_length(d) < min_distance * 0.999f) min_ok = 0;
        }
    }
    (void)on_surface;
    check(min_ok, "Poisson-disk separation is respected");

    geomlib_pcg32 rng2;
    geomlib_pcg32_init(&rng2, 42, 7);
    geomlib_sample_set again = {0};
    size_t n2 = geomlib_blue_noise_surface(&sphere, min_distance, &rng2, &again);
    check(n2 == n, "sampling is deterministic for a fixed seed");
    if (n == n2 && n > 0) {
        bool same = true;
        for (size_t i = 0; i < n; ++i) {
            geomlib_vec3 a = samples.points[i], b = again.points[i];
            if (fabsf(a.x-b.x) > 1e-6f || fabsf(a.y-b.y) > 1e-6f || fabsf(a.z-b.z) > 1e-6f)
                same = false;
        }
        check(same, "sampled points match exactly for the same seed");
    }

    geomlib_sample_set_free(&samples);
    geomlib_sample_set_free(&again);
    geomlib_trimesh_free(&sphere);

    test_scales();

    if (failures != 0) {
        std::printf("%d blue-noise test(s) failed\n", failures);
        return 1;
    }
    std::printf("All blue-noise tests passed\n");
    return 0;
}
