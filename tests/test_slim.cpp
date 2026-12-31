#include "asset_fixtures.h"

#include <chrono>
#include <cstdio>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } \
                         std::printf("PASS: %s\n", m); } while (0)

static geomlib_trimesh grid(int nx, int ny, const std::function<geomlib_vec3(float, float)> &f)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 16, 16);
    for (int j = 0; j <= ny; ++j)
        for (int i = 0; i <= nx; ++i)
            geomlib_trimesh_add_vertex(&m, f((float)i / nx, (float)j / ny), NULL, NULL);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            uint32_t a = (uint32_t)(j * (nx + 1) + i), b = a + 1, c = a + (uint32_t)nx + 1, d = c + 1;
            geomlib_trimesh_add_triangle(&m, a, b, d);
            geomlib_trimesh_add_triangle(&m, a, d, c);
        }
    return m;
}

struct result { int rc; geomlib_slim_stats st; std::vector<geomlib_vec2> uv; double seconds; };

static result solve(const geomlib_trimesh &m, int iterations = 30, const std::vector<geomlib_vec2> *start = nullptr)
{
    result r;
    geomlib_uv_coords uv = geomlib_uv_coords_create(m.vertex_count, m.triangle_count);
    geomlib_slim_params p = geomlib_slim_params_default();
    p.max_iterations = iterations;
    if (start) { p.use_initial = true; std::copy(start->begin(), start->end(), uv.uvs); }
    auto t0 = std::chrono::steady_clock::now();
    r.rc = geomlib_parameterize_slim(&m, &p, &uv, &r.st);
    r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    r.uv.assign(uv.uvs, uv.uvs + m.vertex_count);
    geomlib_uv_coords_free(&uv);
    std::printf("  tris=%zu rc=%d energy %.4g -> %.6f in %d, flipped %zu, %.3fs\n", m.triangle_count, r.rc,
                r.st.initial_energy, r.st.final_energy, r.st.iterations, r.st.flipped, r.seconds);
    return r;
}

int main()
{
    {
        geomlib_trimesh m = grid(30, 20, [](float u, float v) { return geomlib_vec3_create(3 * u, v, 0.5f * u); });
        result r = solve(m);
        CHECK(r.rc == 0 && r.st.flipped == 0 && r.st.final_energy < 4.001, "a flat sheet comes out isometric");
        std::vector<geomlib_vec2> again = r.uv;
        result s = solve(m, 30, &again);
        CHECK(s.rc == 0 && s.st.initial_energy < 4.001, "given UVs are used as the start");
        for (auto &q : again) q.x = -q.x;
        s = solve(m, 30, &again);
        CHECK(s.rc == 0 && s.st.flipped == 0 && s.st.final_energy < 4.001, "folded start UVs are replaced");
        geomlib_trimesh_free(&m);
    }
    {
        geomlib_trimesh m = grid(40, 40, [](float u, float v) {
            float x = 2 * u - 1, y = 2 * v - 1, r = std::max(std::fabs(x), std::fabs(y));
            float l = std::hypot(x, y), a = 1.5f * r, k = l > 0 ? std::sin(a) / l : 0;
            return geomlib_vec3_create(k * x, k * y, std::cos(a));
        });
        result r = solve(m);
        geomlib_uv_coords uv = geomlib_uv_coords_create(m.vertex_count, m.triangle_count);
        geomlib_param_params p = geomlib_param_params_default(GEOMLIB_PARAM_HARMONIC);
        int rc = geomlib_parameterize(&m, &p, &uv);
        std::vector<geomlib_vec2> h(uv.uvs, uv.uvs + m.vertex_count);
        if (rc == 0) {
            result s = solve(m, 0, &h);
            CHECK(r.rc == 0 && r.st.flipped == 0 && r.st.final_energy < s.st.initial_energy,
                  "a hemisphere is less distorted than by the harmonic map");
        }
        geomlib_param_params sp = geomlib_param_params_default(GEOMLIB_PARAM_SLIM);
        CHECK(geomlib_parameterize(&m, &sp, &uv) == 0, "available through geomlib_parameterize");
        geomlib_uv_coords_free(&uv);
        geomlib_trimesh_free(&m);
    }
    {
        geomlib_trimesh m = grid(400, 4, [](float u, float v) {
            float a = 12 * u; return geomlib_vec3_create((1 + 0.3f * a) * std::cos(a), (1 + 0.3f * a) * std::sin(a), 0.2f * v); });
        result r = solve(m, 60);
        CHECK(r.rc == 0 && r.st.flipped == 0 && r.st.final_energy < 4.1, "a rolled strip unrolls");
        geomlib_trimesh_free(&m);
    }
    {
        uint32_t seed = 3;
        auto rnd = [&]() { seed = seed * 1664525u + 1013904223u; return (float)(seed >> 8) / 16777216.f - 0.5f; };
        geomlib_trimesh m = grid(150, 150, [&](float u, float v) {
            return geomlib_vec3_create(u, v, 0.1f * std::sin(9 * u) * std::cos(8 * v) + 0.006f * rnd()); });
        result r = solve(m), s = solve(m);
        CHECK(r.rc == 0 && r.st.flipped == 0 && r.st.final_energy < 5, "a noisy patch has no folds");
        CHECK(std::memcmp(r.uv.data(), s.uv.data(), r.uv.size() * sizeof(r.uv[0])) == 0, "runs agree bit for bit");
        geomlib_trimesh_free(&m);
    }
    {
        /* Rows on top of each other and columns of tiny width */
        geomlib_trimesh m = grid(12, 12, [](float u, float v) {
            return geomlib_vec3_create(u < 0.5f ? u : 0.5f + 1e-6f * u, v < 0.3f ? 0.0f : v, 0); });
        result r = solve(m);
        CHECK(r.rc == 0 && std::isfinite(r.st.final_energy), "degenerate faces are accepted");
        geomlib_trimesh_free(&m);
    }
    {
        geomlib_trimesh m;
        geomlib_create_sphere(&m, 1, 12, 8);
        CHECK(solve(m).rc == GEOMLIB_MESH_ERROR_INVALID, "a closed mesh is refused");
        geomlib_trimesh_free(&m);
        geomlib_trimesh_init(&m, 16, 16);
        for (int i = 0; i < 16; ++i)
            geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(std::cos(i / 2 * 0.785f), std::sin(i / 2 * 0.785f), (float)(i & 1)), NULL, NULL);
        for (uint32_t i = 0; i < 8; ++i) {
            uint32_t a = 2 * i, b = a + 1, c = (a + 2) % 16, d = c + 1;
            geomlib_trimesh_add_triangle(&m, a, c, d);
            geomlib_trimesh_add_triangle(&m, a, d, b);
        }
        CHECK(solve(m).rc == GEOMLIB_MESH_ERROR_INVALID, "a tube is refused");
        geomlib_trimesh_free(&m);
        geomlib_trimesh_init(&m, 5, 2);
        for (int i = 0; i < 5; ++i)
            geomlib_trimesh_add_vertex(&m, geomlib_vec3_create((float)i, (float)(i * i % 3), 0), NULL, NULL);
        geomlib_trimesh_add_triangle(&m, 0, 1, 2);
        geomlib_trimesh_add_triangle(&m, 2, 3, 4);
        CHECK(solve(m).rc == GEOMLIB_MESH_ERROR_INVALID, "two faces at one vertex are refused");
        geomlib_trimesh_free(&m);
        geomlib_trimesh_init(&m, 3, 1);
        for (int i = 0; i < 3; ++i)
            geomlib_trimesh_add_vertex(&m, geomlib_vec3_create((float)i, (float)(i * i), 0), NULL, NULL);
        geomlib_trimesh_add_triangle(&m, 0, 1, 2);
        CHECK(solve(m).rc == 0, "a single triangle works");
        geomlib_trimesh_free(&m);
    }
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
