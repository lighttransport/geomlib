#include "broken_fixtures.h"

#include <cstdio>
#include <string>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } \
                         std::printf("PASS: %s\n", m); } while (0)

int main()
{
    geomlib_trimesh m;
    geomlib_clean_stats st;
    for (const broken::shape &shape : broken::all()) {
        std::string name = shape.name;
        geomlib_clean_params p = geomlib_clean_params_default();
        p.volume.cells = 64;
        p.volume.num_threads = 4;
        p.target_length = 0.15f;
        p.max_error = 0.005f;
        shape.build(32).mesh(&m);
        CHECK(geomlib_make_clean_mesh(&m, &p, &st) == 0, shape.name);
        broken::report r = broken::check(m);
        std::printf("  parts %d chi %d volume %.3f grid %d remeshed %d, %zu faces\n", r.parts, r.chi, r.volume,
                    st.used_volume, st.remeshed, m.triangle_count);
        CHECK(r.clean() && geomlib_surface_is_clean(&st.after), "clean");
        CHECK(r.parts == shape.parts && r.chi == shape.chi, "parts and topology");
        CHECK(st.used_volume == (name == "overlap" || name == "handle" || name == "cad"),
              "the grid is used only where parts cross");
        CHECK(st.remeshed, "remeshed");
        geomlib_trimesh_free(&m);
    }

    /* Broken blob -> clean -> quads -> atlas -> bake from the clean surface */
    {
        geomlib_trimesh blob, clean, high, coarse, low;
        broken::soup s;
        broken::random r{3};
        CHECK(asset::blob(56, 0.02f, &blob), "blob");
        s.add(blob, 1, broken::v3(0, 0, 0));
        for (size_t t = 0; t < s.tri.size(); t += 3) if (r() < 0.2f) std::swap(s.tri[t], s.tri[t + 1]);
        s.add(blob, 0.4f, broken::v3(0.9f, 0.2f, 0));     /* crosses the wall */
        s.add(blob, 0.3f, broken::v3(-0.3f, 0, 0));       /* hidden */
        CHECK(s.mesh(&clean), "broken blob");
        CHECK(!broken::check(clean).clean(), "it is broken");
        geomlib_clean_params p = geomlib_clean_params_default();
        p.volume.cells = 96;
        p.volume.num_threads = 4;
        CHECK(geomlib_make_clean_mesh(&clean, &p, &st) == 0 && geomlib_surface_is_clean(&st.after), "cleaned");
        CHECK(st.after.parts == 1 && st.used_volume, "one part from the grid");
        s = broken::soup();
        s.add(clean, 1, broken::v3(0, 0, 0));
        s.mesh(&high);
        geomlib_trimesh_compute_normals(&high);
        geomlib_quadremesh_params qp = geomlib_quadremesh_params_default();
        geomlib_quadmesh quads;
        qp.target_edge_length = 0.12f;
        qp.output_mode = GEOMLIB_QUAD_OUTPUT_MIXED;
        qp.project_to_surface = 1;
        CHECK(geomlib_remesh_to_quads(&clean, &qp, &quads) == 0, "quads");
        CHECK(geomlib_quadmesh_to_trimesh(&quads, &coarse) == 0, "triangles");
        CHECK(geomlib_soup_to_mesh(coarse.vertices, coarse.vertex_count, coarse.indices, 3 * coarse.triangle_count,
                                   0, &low) == 0, "weld");
        geomlib_trimesh_compute_normals(&low);
        broken::report lr = broken::check(low);
        std::printf("  %zu -> %zu -> %zu faces, low: open %zu crowded %zu parts %d\n", s.tri.size() / 3,
                    high.triangle_count, low.triangle_count, lr.open, lr.crowded, lr.parts);
        CHECK(!lr.open && !lr.crowded && lr.parts == 1, "quads are closed");
        geomlib_atlas_params ap = geomlib_atlas_params_quality();
        geomlib_atlas atlas = geomlib_atlas_create(0);
        ap.texture_size = 512;
        CHECK(geomlib_generate_atlas(&low, &ap, &atlas) == 0, "atlas");
        asset::uv_report u = asset::check_uvs(low, atlas, 512, (int)ap.padding_pixels);
        CHECK(!u.overlap && !u.flipped && !u.close, "atlas has no overlaps or folds");
        geomlib_bake_params bp = geomlib_bake_params_default();
        geomlib_bake_result maps;
        bp.width = bp.height = 512;
        bp.cage_distance = 0.1f;
        bp.num_threads = 4;
        CHECK(geomlib_bake(&low, &high, &bp, &maps) == 0, "bake");
        double all = (double)(maps.hits + maps.closest + maps.misses);
        std::printf("  %zu charts, %.3f%% misses\n", atlas.chart_count, 100 * maps.misses / all);
        CHECK(maps.misses < 0.02 * all, "the bake finds its source");
        geomlib_bake_free(&maps); geomlib_atlas_free(&atlas); geomlib_quadmesh_free(&quads);
        geomlib_trimesh_free(&blob); geomlib_trimesh_free(&clean); geomlib_trimesh_free(&high);
        geomlib_trimesh_free(&coarse); geomlib_trimesh_free(&low);
    }

    broken::cad().mesh(&m);
    geomlib_clean_params p = geomlib_clean_params_default();
    p.allow_volume = false;
    CHECK(geomlib_make_clean_mesh(&m, &p, &st) == 0 && !geomlib_surface_is_clean(&st.after) &&
          st.after.crossing_pairs > 0, "without the grid the defects are reported");
    p.target_length = -1;
    size_t had = m.triangle_count;
    CHECK(geomlib_make_clean_mesh(&m, &p, &st) == GEOMLIB_MESH_ERROR_INVALID && m.triangle_count == had,
          "bad parameters are refused");
    geomlib_trimesh_free(&m);
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
