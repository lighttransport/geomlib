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
        for (float d : {0.05f, 0.3f, 1.0f}) {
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

/* Largest distance from a grid of points on every triangle to the nearest sample. */
static float largest_gap(const geomlib_trimesh *mesh, const geomlib_sample_set *set, int steps)
{
    float gap = 0.0f;
    for (size_t t = 0; t < mesh->triangle_count; ++t) {
        geomlib_vec3 a = mesh->vertices[mesh->indices[t * 3]],
                     b = mesh->vertices[mesh->indices[t * 3 + 1]],
                     c = mesh->vertices[mesh->indices[t * 3 + 2]];
        for (int i = 0; i <= steps; ++i)
            for (int j = 0; i + j <= steps; ++j) {
                float u = (float)i / steps, v = (float)j / steps, w = 1.0f - u - v, best = INFINITY;
                geomlib_vec3 p = {w * a.x + u * b.x + v * c.x, w * a.y + u * b.y + v * c.y,
                                  w * a.z + u * b.z + v * c.z};
                for (size_t k = 0; k < set->count; ++k) {
                    geomlib_vec3 d = geomlib_vec3_sub(p, set->points[k]);
                    best = std::fmin(best, geomlib_vec3_dot(d, d));
                }
                gap = std::fmax(gap, std::sqrt(best));
            }
    }
    return gap;
}

/* The number of samples follows from the surface, however few or many triangles it
 * has, and they leave no gaps. */
static void test_covering()
{
    size_t counts[2];
    for (int fine = 0; fine < 2; ++fine) {
        const float d = 0.03f;
        geomlib_trimesh plane;
        geomlib_sample_set set = {};
        geomlib_create_plane(&plane, 1.0f, 1.0f, fine ? 50 : 1);
        counts[fine] = geomlib_blue_noise_surface(&plane, d, nullptr, &set);
        std::printf("plane of %zu triangles: %zu samples, largest gap %.3f of min_distance\n",
                    plane.triangle_count, set.count, largest_gap(&plane, &set, fine ? 1 : 50) / d);
        check(largest_gap(&plane, &set, fine ? 1 : 50) < 1.02f * d, "a plane is covered");
        check_samples(&plane, d, &set, "separation on a plane");
        geomlib_sample_set_free(&set);
        geomlib_trimesh_free(&plane);
    }
    check(counts[0] > 700 && counts[0] < 1000 &&
          std::fabs((double)counts[0] - (double)counts[1]) < 0.05 * counts[0],
          "the triangulation does not change the density");

    /* A thin strip, and tiny triangles next to a big one. */
    geomlib_trimesh pieces;
    geomlib_trimesh_init(&pieces, 4 + 63, 2 + 21);
    for (int i = 0; i < 4; ++i)
        geomlib_trimesh_add_vertex(&pieces, {i & 1 ? 10.0f : 0.0f, i & 2 ? 0.001f : 0.0f, 0.0f}, nullptr, nullptr);
    geomlib_trimesh_add_triangle(&pieces, 0, 1, 2);
    geomlib_trimesh_add_triangle(&pieces, 1, 3, 2);
    for (uint32_t i = 0; i < 21; ++i) {
        float x = (float)i, s = i == 20 ? 2.0f : 1e-3f;
        geomlib_trimesh_add_vertex(&pieces, {x, 5, 0}, nullptr, nullptr);
        geomlib_trimesh_add_vertex(&pieces, {x + s, 5, 0}, nullptr, nullptr);
        geomlib_trimesh_add_vertex(&pieces, {x, 5 + s, 0}, nullptr, nullptr);
        geomlib_trimesh_add_triangle(&pieces, 4 + 3 * i, 5 + 3 * i, 6 + 3 * i);
    }
    geomlib_sample_set set = {};
    geomlib_blue_noise_surface(&pieces, 0.1f, nullptr, &set);
    check(largest_gap(&pieces, &set, 50) < 0.102f, "strips and tiny pieces are covered");
    check_samples(&pieces, 0.1f, &set, "separation on strips");
    geomlib_sample_set_free(&set);
    geomlib_trimesh_free(&pieces);
}

static void test_limits()
{
    geomlib_trimesh plane;
    geomlib_sample_set set = {};
    geomlib_create_plane(&plane, 1.0f, 1.0f, 1);
    check(geomlib_blue_noise_surface(&plane, 1e-5f, nullptr, &set) == GEOMLIB_BLUE_NOISE_MAX_SAMPLES &&
          set.count == GEOMLIB_BLUE_NOISE_MAX_SAMPLES, "too many samples stop at the limit");
    geomlib_sample_set_free(&set);

    /* `set` holds garbage on purpose: failures must empty it. */
    geomlib_vec3 junk = {0, 0, 0};
    set.points = &junk;
    set.count = 5;
    plane.vertices[0].x = NAN;
    check(geomlib_blue_noise_surface(&plane, 0.1f, nullptr, &set) == 0 && !set.points && !set.count,
          "a mesh without a finite area gives an empty set");
    set.count = 5;
    check(geomlib_blue_noise_surface(&plane, -1.0f, nullptr, &set) == 0 && !set.count,
          "a negative distance gives an empty set");
    geomlib_trimesh_free(&plane);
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
    test_covering();
    test_limits();

    if (failures != 0) {
        std::printf("%d blue-noise test(s) failed\n", failures);
        return 1;
    }
    std::printf("All blue-noise tests passed\n");
    return 0;
}
