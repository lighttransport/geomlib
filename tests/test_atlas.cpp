/* Atlas statistics: normalized stretch is one for isometric UVs and sqrt(2) for a 2x stretch. */
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include "geomlib/geomlib.h"

#define CHECK(condition, message) do { \
    if (!(condition)) { std::printf("FAIL: %s (line %d)\n", message, __LINE__); return 1; } \
} while (0)

static geomlib_trimesh make_square(float u_scale, float v_scale) {
    geomlib_trimesh mesh = {};
    geomlib_trimesh_init(&mesh, 4, 2);
    const geomlib_vec3 positions[4] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    for (int i = 0; i < 4; i++) {
        geomlib_vec2 uv = {positions[i].x * u_scale, positions[i].y * v_scale};
        geomlib_trimesh_add_vertex(&mesh, positions[i], nullptr, &uv);
    }
    geomlib_trimesh_add_triangle(&mesh, 0, 1, 2);
    geomlib_trimesh_add_triangle(&mesh, 0, 2, 3);
    return mesh;
}

static geomlib_atlas make_atlas_for_all_triangles(const geomlib_trimesh *mesh) {
    geomlib_atlas atlas = {};
    atlas.chart_count = 1;
    atlas.charts = (geomlib_atlas_chart*)calloc(1, sizeof(geomlib_atlas_chart));
    atlas.charts[0].triangles = (uint32_t*)malloc(mesh->triangle_count * sizeof(uint32_t));
    atlas.charts[0].triangle_count = mesh->triangle_count;
    for (size_t i = 0; i < mesh->triangle_count; i++) atlas.charts[0].triangles[i] = (uint32_t)i;
    atlas.charts[0].uv_min = {0, 0};
    atlas.charts[0].uv_max = {1, 1};
    return atlas;
}

int main() {
    std::printf("=== Atlas Test Suite ===\n\n");

    geomlib_trimesh isometric = make_square(1.0f, 1.0f);
    geomlib_atlas atlas = make_atlas_for_all_triangles(&isometric);
    geomlib_atlas_compute_stats(&isometric, &atlas);
    CHECK(std::fabs(atlas.avg_stretch - 1.0f) < 1e-4f &&
          std::fabs(atlas.max_stretch - 1.0f) < 1e-4f,
          "Isometric UVs have unit stretch");
    geomlib_atlas_free(&atlas);
    geomlib_trimesh_free(&isometric);

    geomlib_trimesh stretched = make_square(2.0f, 1.0f);
    atlas = make_atlas_for_all_triangles(&stretched);
    geomlib_atlas_compute_stats(&stretched, &atlas);
    CHECK(std::fabs(atlas.max_stretch - std::sqrt(2.0f)) < 1e-3f,
          "A 2x UV stretch reports sqrt(2) maximum stretch");
    CHECK(atlas.avg_stretch > 1.05f && atlas.avg_stretch < 1.12f,
          "Average stretch reflects the anisotropic mapping");
    std::printf("  avg stretch %.4f, max %.4f\n", atlas.avg_stretch, atlas.max_stretch);
    geomlib_atlas_free(&atlas);
    geomlib_trimesh_free(&stretched);

    /* Wave 1: full atlas pipeline with all segmentation and packing modes. */
    {
        geomlib_trimesh bent;
        geomlib_trimesh_init(&bent, 6, 4);
        /* Two planar patches meeting at a right angle along x = 1. */
        const geomlib_vec3 p[6] = {
            {0,0,0},{1,0,0},{1,1,0},{0,1,0},{1,0,-1},{1,1,-1}
        };
        for (int i = 0; i < 6; ++i)
            geomlib_trimesh_add_vertex(&bent, p[i], nullptr, nullptr);
        geomlib_trimesh_add_triangle(&bent, 0, 1, 2);
        geomlib_trimesh_add_triangle(&bent, 0, 2, 3);
        geomlib_trimesh_add_triangle(&bent, 1, 4, 5);
        geomlib_trimesh_add_triangle(&bent, 1, 5, 2);

        const geomlib_atlas_segmentation segs[] = {
            GEOMLIB_ATLAS_SEG_PLANARITY, GEOMLIB_ATLAS_SEG_DISTORTION
        };
        const geomlib_atlas_packing packs[] = {
            GEOMLIB_ATLAS_PACK_SHELF, GEOMLIB_ATLAS_PACK_MAXRECTS,
            GEOMLIB_ATLAS_PACK_GUILLOTINE
        };
        for (int s = 0; s < 2; ++s) {
            for (int k = 0; k < 3; ++k) {
                geomlib_atlas_params params = geomlib_atlas_params_default();
                params.segmentation = segs[s];
                params.packing = packs[k];
                params.parameterization = GEOMLIB_PARAM_HARMONIC;
                params.optimize_rotation = true;
                geomlib_atlas a = {};
                a.charts = (geomlib_atlas_chart*)calloc(256, sizeof(geomlib_atlas_chart));
                CHECK(geomlib_generate_atlas(&bent, &params, &a) == GEOMLIB_MESH_SUCCESS,
                      "atlas pipeline succeeds");
                CHECK(a.chart_count >= 1 && a.chart_count <= 256, "chart count in range");
                CHECK(a.coverage > 0.0f && a.coverage <= 100.0f, "coverage is a percentage");
                geomlib_atlas_free(&a);
            }
        }
        geomlib_trimesh_free(&bent);
    }

    /* NORMAL_CLUSTER and AUTO segmentation route through segment_by_normals,
     * which the loop above (PLANARITY/DISTORTION only) never reaches. This
     * exercises that path; with an undersized normal buffer (malloc of
     * triangle_count rather than triangle_count*sizeof(vec3)) ASan reports a
     * heap-buffer-overflow here. */
    {
        geomlib_trimesh bent;
        geomlib_trimesh_init(&bent, 6, 4);
        const geomlib_vec3 p[6] = {
            {0,0,0},{1,0,0},{1,1,0},{0,1,0},{1,0,-1},{1,1,-1}
        };
        for (int i = 0; i < 6; ++i)
            geomlib_trimesh_add_vertex(&bent, p[i], nullptr, nullptr);
        geomlib_trimesh_add_triangle(&bent, 0, 1, 2);
        geomlib_trimesh_add_triangle(&bent, 0, 2, 3);
        geomlib_trimesh_add_triangle(&bent, 1, 4, 5);
        geomlib_trimesh_add_triangle(&bent, 1, 5, 2);
        const geomlib_atlas_segmentation segs[] = {
            GEOMLIB_ATLAS_SEG_NORMAL_CLUSTER, GEOMLIB_ATLAS_SEG_AUTO
        };
        for (int s = 0; s < 2; ++s) {
            geomlib_atlas_params params = geomlib_atlas_params_default();
            params.segmentation = segs[s];
            params.parameterization = GEOMLIB_PARAM_HARMONIC;
            geomlib_atlas a = {};
            a.charts = (geomlib_atlas_chart*)calloc(256, sizeof(geomlib_atlas_chart));
            CHECK(geomlib_generate_atlas(&bent, &params, &a) == GEOMLIB_MESH_SUCCESS,
                  "normal-cluster segmentation succeeds");
            CHECK(a.chart_count >= 1, "normal-cluster yields at least one chart");
            geomlib_atlas_free(&a);
        }
        geomlib_trimesh_free(&bent);
    }

    /* The chart array grows: no triangle may be left out, however small the
     * atlas was created and however many charts the mesh needs. */
    {
        const geomlib_atlas_segmentation segs[] = {
            GEOMLIB_ATLAS_SEG_AUTO, GEOMLIB_ATLAS_SEG_PLANARITY, GEOMLIB_ATLAS_SEG_DISTORTION
        };
        geomlib_trimesh soup = {};
        const int count = 700;
        geomlib_trimesh_init(&soup, count * 3, count);
        for (int i = 0; i < count; ++i) {
            /* Separate planes and growing aspect ratios force one chart each. */
            float x = 3.0f * (float)i, w = std::pow(1.2f, (float)(i % 40)), s = i % 2 ? 1.0f : -1.0f;
            geomlib_trimesh_add_vertex(&soup, {x, 0, x}, nullptr, nullptr);
            geomlib_trimesh_add_vertex(&soup, {x + w, 0, x}, nullptr, nullptr);
            geomlib_trimesh_add_vertex(&soup, {x, s, x}, nullptr, nullptr);
            uint32_t v = (uint32_t)i * 3;
            geomlib_trimesh_add_triangle(&soup, v, v + 1, v + 2);
        }
        for (int s = 0; s < 3; ++s) {
            geomlib_atlas_params params = geomlib_atlas_params_default();
            params.segmentation = segs[s];
            geomlib_atlas a = geomlib_atlas_create(s);
            for (int pass = 0; pass < 2; ++pass) {
                CHECK(geomlib_atlas_segment_mesh(&soup, &params, &a) == GEOMLIB_MESH_SUCCESS,
                      "segmentation of a triangle soup succeeds");
                std::vector<int> uses(count, 0);
                for (size_t c = 0; c < a.chart_count; ++c)
                    for (size_t t = 0; t < a.charts[c].triangle_count; ++t)
                        uses[a.charts[c].triangles[t]]++;
                for (int n : uses) CHECK(n == 1, "every triangle is in exactly one chart");
            }
            std::printf("  soup segmentation %d: %zu charts\n", s, a.chart_count);
            if (s == 0) CHECK(a.chart_count == (size_t)count, "separate triangles get a chart each");
            geomlib_atlas_free(&a);
        }
        geomlib_atlas_params params = geomlib_atlas_params_default();
        geomlib_atlas a = geomlib_atlas_create(2);
        CHECK(geomlib_generate_atlas(&soup, &params, &a) == GEOMLIB_MESH_SUCCESS &&
              a.chart_count == (size_t)count, "the whole pipeline handles 700 charts");
        geomlib_atlas_free(&a);
        geomlib_trimesh_free(&soup);

        geomlib_trimesh empty = {};
        a = geomlib_atlas_create(0);
        CHECK(geomlib_atlas_segment_mesh(&empty, &params, &a) == GEOMLIB_MESH_SUCCESS &&
              a.chart_count == 0 && geomlib_atlas_pack_charts(&a, &params) == GEOMLIB_MESH_SUCCESS,
              "an empty mesh has no charts");
        geomlib_atlas_free(&a);
    }

    std::printf("\n=== ALL TESTS PASSED ===\n");
    return 0;
}
