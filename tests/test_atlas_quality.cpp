#include "asset_fixtures.h"

#include <cstdio>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } \
                         std::printf("PASS: %s\n", m); } while (0)

static bool every_triangle_once(const geomlib_trimesh &m, const geomlib_atlas &a)
{
    std::vector<int> seen(m.triangle_count, 0);
    for (size_t c = 0; c < a.chart_count; ++c)
        for (size_t t = 0; t < a.charts[c].triangle_count; ++t) seen[a.charts[c].triangles[t]]++;
    return std::all_of(seen.begin(), seen.end(), [](int n) { return n == 1; });
}

static geomlib_trimesh copy(const geomlib_trimesh &s)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, s.vertex_count, s.triangle_count);
    for (size_t i = 0; i < s.vertex_count; ++i) geomlib_trimesh_add_vertex(&m, s.vertices[i], NULL, NULL);
    for (size_t t = 0; t < s.triangle_count; ++t)
        geomlib_trimesh_add_triangle(&m, s.indices[3 * t], s.indices[3 * t + 1], s.indices[3 * t + 2]);
    return m;
}

static int check_shape(const char *name, geomlib_trimesh &m, size_t most_charts)
{
    geomlib_atlas_params p = geomlib_atlas_params_quality();
    p.texture_size = 512;
    geomlib_atlas a = geomlib_atlas_create(0);
    int rc = geomlib_generate_atlas(&m, &p, &a);
    std::printf("%s: rc %d, %zu charts\n", name, rc, a.chart_count);
    CHECK(rc == 0 && a.texture_size == 512 && a.page_count == 1, "atlas succeeds");
    asset::uv_report r = asset::check_uvs(m, a, 512, (int)p.padding_pixels);
    std::printf("  stretch %.3f, coverage %.1f%% (%.1f%%)\n", r.stretch99, 100 * r.coverage, a.coverage);
    CHECK(every_triangle_once(m, a) && a.chart_count <= most_charts, "few charts cover every triangle");
    CHECK(r.flipped == 0 && r.overlap == 0, "no fold and no overlap");
    CHECK(r.close == 0, "padding is kept");
    CHECK(r.stretch99 < 1.05 * p.distortion_threshold, "stretch stays within the limit");
    CHECK(std::fabs(a.coverage - 100 * r.coverage) < 0.1, "reported coverage is the UV area");
    for (size_t v = 0; v < m.vertex_count; ++v)
        if (!(m.texcoords[v].x >= 0 && m.texcoords[v].x <= 1 && m.texcoords[v].y >= 0 && m.texcoords[v].y <= 1)) {
            std::printf("FAIL: UV outside the page\n");
            return 1;
        }
    geomlib_atlas_free(&a);
    return 0;
}

int main()
{
    /* The second face has positive area locally but rounds backwards at the page offset. */
    {
        geomlib_trimesh patch;
        geomlib_trimesh_init(&patch, 4, 2);
        for (geomlib_vec3 v : {geomlib_vec3_create(0, 0, 0), geomlib_vec3_create(1, 0, 0),
                               geomlib_vec3_create(0.4f, 0.71f, 0), geomlib_vec3_create(0.42406f, 0.683529f, 0)})
            geomlib_trimesh_add_vertex(&patch, v, NULL, NULL);
        geomlib_trimesh_add_triangle(&patch, 0, 1, 2);
        geomlib_trimesh_add_triangle(&patch, 2, 1, 3);
        geomlib_atlas_params params = geomlib_atlas_params_quality();
        params.optimize_rotation = false;
        params.texture_size = 32;
        params.texels_per_unit = 0.000034f;
        geomlib_atlas atlas = geomlib_atlas_create(0);
        CHECK(!geomlib_generate_atlas(&patch, &params, &atlas), "pack sliver");
        CHECK(!asset::check_uvs(patch, atlas, 32, 4).flipped, "packed sliver keeps its winding");
        geomlib_atlas_free(&atlas);
        geomlib_trimesh_free(&patch);
    }
    geomlib_trimesh m;
    const struct { const char *name; std::function<bool()> build; size_t charts; } shapes[] = {
        {"bevel box", [&] { return asset::bevel_box(&m); }, 6},
        {"genus 2", [&] { return asset::genus2(32, &m); }, 16},
        {"shell", [&] { return asset::shell(32, &m); }, 8},
        {"scan patch", [&] { return asset::scan_patch(40, &m); }, 4},
        {"noisy blob", [&] { return asset::blob(40, 0.04f, &m); }, 30},
    };
    for (const auto &s : shapes) {
        CHECK(s.build(), "fixture");
        if (check_shape(s.name, m, s.charts)) return 1;
        geomlib_trimesh_free(&m);
    }

    /* Runs agree, although charts are flattened on several threads */
    CHECK(asset::blob(32, 0.04f, &m), "fixture");
    {
        geomlib_trimesh n = copy(m);
        geomlib_atlas_params p = geomlib_atlas_params_quality();
        geomlib_atlas a = geomlib_atlas_create(4), b = geomlib_atlas_create(0);
        CHECK(!geomlib_generate_atlas(&m, &p, &a) && !geomlib_generate_atlas(&n, &p, &b), "two runs");
        CHECK(m.vertex_count == n.vertex_count &&
              !std::memcmp(m.texcoords, n.texcoords, m.vertex_count * sizeof(geomlib_vec2)), "runs agree bit for bit");
        geomlib_atlas_free(&a); geomlib_atlas_free(&b);
        geomlib_trimesh_free(&n); geomlib_trimesh_free(&m);
    }

    /* Texel density and pages */
    CHECK(asset::bevel_box(&m), "fixture");
    {
        geomlib_trimesh n = copy(m);
        geomlib_atlas_params p = geomlib_atlas_params_quality();
        geomlib_atlas a = geomlib_atlas_create(0);
        p.texture_size = 256;
        p.texels_per_unit = 100;
        CHECK(geomlib_generate_atlas(&m, &p, &a) == GEOMLIB_MESH_ERROR_INVALID, "charts that do not fit are an error");
        geomlib_trimesh_free(&m);
        m = copy(n);
        p.crease_angle = 30;
        p.texels_per_unit = 45;
        p.max_pages = 16;
        int rc = geomlib_generate_atlas(&m, &p, &a);
        double uv = 0;
        for (size_t t = 0; rc == 0 && t < m.triangle_count; ++t) {
            geomlib_vec2 u = m.texcoords[m.indices[3 * t]], v = m.texcoords[m.indices[3 * t + 1]],
                         w = m.texcoords[m.indices[3 * t + 2]];
            uv += 0.5 * std::fabs((v.x - u.x) * (w.y - u.y) - (v.y - u.y) * (w.x - u.x));
        }
        double density = 256 * std::sqrt(uv / geomlib_trimesh_surface_area(&m));
        std::printf("  %u pages, density %.2f\n", a.page_count, density);
        CHECK(rc == 0 && a.page_count > 1 && a.page_count <= 16, "several pages");
        CHECK(std::fabs(density - 45) < 0.1, "texel density as asked");
        asset::uv_report r = asset::check_uvs(m, a, 256, 4, (int)a.page_count);
        CHECK(r.overlap == 0 && r.close == 0 && r.flipped == 0, "pages do not overlap");

        /* Labels are borders */
        std::vector<uint32_t> label(n.triangle_count);
        for (size_t t = 0; t < label.size(); ++t) label[t] = n.vertices[n.indices[3 * t]].x > 0 ? 5 : 9;
        p = geomlib_atlas_params_quality();
        p.face_labels = label.data();
        bool pure = geomlib_atlas_segment_mesh(&n, &p, &a) == 0;
        for (size_t c = 0; c < a.chart_count; ++c)
            for (size_t t = 0; t < a.charts[c].triangle_count; ++t)
                pure = pure && label[a.charts[c].triangles[t]] == label[a.charts[c].triangles[0]];
        CHECK(pure, "charts stay within a label");
        p.face_labels = NULL;
        CHECK(geomlib_atlas_pack_charts(&a, &p) == GEOMLIB_MESH_ERROR_INVALID, "bitmap packing needs the mesh");
        geomlib_atlas_free(&a);
        geomlib_trimesh_free(&n); geomlib_trimesh_free(&m);
    }

    /* Broken input: random soups with shared, repeated and degenerate parts */
    for (uint32_t seed = 1; seed <= 60; ++seed) {
        uint32_t s = seed * 7919u;
        auto rnd = [&](uint32_t n) { s = s * 1664525u + 1013904223u; return (s >> 8) % n; };
        uint32_t nv = 4 + rnd(24), nt = 1 + rnd(80);
        geomlib_trimesh_init(&m, nv, nt);
        for (uint32_t i = 0; i < nv; ++i)
            geomlib_trimesh_add_vertex(&m, geomlib_vec3_create((float)rnd(5), (float)rnd(5), (float)rnd(5)), NULL, NULL);
        for (uint32_t t = 0; t < nt; ++t) geomlib_trimesh_add_triangle(&m, rnd(nv), rnd(nv), rnd(nv));
        geomlib_atlas_params p = geomlib_atlas_params_quality();
        p.texture_size = 256;
        p.padding_pixels = 1;
        geomlib_atlas a = geomlib_atlas_create(0);
        int rc = geomlib_generate_atlas(&m, &p, &a);
        bool ok = rc == 0 && every_triangle_once(m, a);
        for (size_t v = 0; ok && v < m.vertex_count; ++v)
            ok = std::isfinite(m.texcoords[v].x) && std::isfinite(m.texcoords[v].y);
        if (ok) { asset::uv_report r = asset::check_uvs(m, a, 256, 1); ok = !r.overlap && !r.close && !r.flipped; }
        if (!ok) { std::printf("FAIL: soup %u, rc %d\n", seed, rc); return 1; }
        geomlib_atlas_free(&a);
        geomlib_trimesh_free(&m);
    }
    std::printf("PASS: soups\nALL TESTS PASSED\n");
    return 0;
}
