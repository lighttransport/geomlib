/* Atlas statistics: normalized stretch is one for isometric UVs and sqrt(2) for a 2x stretch. */
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <map>
#include <set>
#include <cstdio>
#include <algorithm>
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

/* Charts as their definition says: `normals` joins every triangle with a shared
 * edge whose normal is close to the seed's; DISTORTION grows across shared edges
 * within the symmetric anisotropy interval of the seed, passing each directed
 * edge at most once so every chart has a boundary and can unfold. */
static std::vector<std::vector<uint32_t>> reference_charts(const geomlib_trimesh &m, bool normals,
                                                           const geomlib_atlas_params &params) {
    const size_t count = m.triangle_count;
    std::vector<geomlib_vec3> normal(count);
    std::vector<float> ratio(count);
    for (size_t t = 0; t < count; ++t) {
        float lo = 1e30f, hi = 0.0f;
        for (int k = 0; k < 3; ++k) {
            float length = geomlib_vec3_length(geomlib_vec3_sub(m.vertices[m.indices[t * 3 + (k + 1) % 3]],
                                                                m.vertices[m.indices[t * 3 + k]]));
            lo = std::fmin(lo, length); hi = std::fmax(hi, length);
        }
        normal[t] = geomlib_trimesh_triangle_normal(&m, t);
        ratio[t] = lo > 1e-8f ? hi / lo : 1.0f;
    }
    const float cosine = std::cos(params.normal_threshold * 3.14159265358979 / 180.0);
    const float limit = 1.0f + 0.5f * (params.distortion_threshold - 1.0f);

    /* Undirected edges with their corners newest first, as in the C edge table.
     * The directed-edge array records the charts using each direction. */
    struct edge_ref {
        uint32_t a, b;
        uint32_t chart = UINT32_MAX;
        std::vector<std::pair<uint32_t, int>> corners;
    };
    std::vector<edge_ref> edges;
    std::map<std::pair<uint32_t, uint32_t>, uint32_t> edge_index;
    std::map<std::pair<uint32_t, uint32_t>, std::vector<uint32_t>> directed;
    auto edge_of = [&](uint32_t a, uint32_t b) -> edge_ref & {
        auto key = std::make_pair(std::min(a, b), std::max(a, b));
        auto it = edge_index.find(key);
        if (it == edge_index.end()) {
            it = edge_index.emplace(key, (uint32_t)edges.size()).first;
            edges.push_back({key.first, key.second, UINT32_MAX, {}});
            directed[key] = {};
        }
        return edges[it->second];
    };
    bool loops = false;
    for (uint32_t t = 0; t < count; ++t)
        for (int k = 0; k < 3; ++k) {
            uint32_t a = m.indices[t * 3 + k], b = m.indices[t * 3 + (k + 1) % 3];
            if (a == b) loops = true;
            edge_of(a, b).corners.insert(edge_of(a, b).corners.begin(), {t, k});
        }

    std::vector<bool> used(count);
    std::vector<std::vector<uint32_t>> charts;
    for (uint32_t seed = 0; seed < count; ++seed) {
        if (used[seed]) continue;
        std::vector<uint32_t> stack = {seed}, members;
        used[seed] = true;
        const uint32_t chart = (uint32_t)charts.size();
        if (normals) {
            while (!stack.empty()) {
                uint32_t s = stack.back();
                stack.pop_back();
                members.push_back(s);
                for (uint32_t t = 0; t < count; ++t) {
                    int shared = 0;
                    for (int k = 0; k < 3; ++k) {
                        uint32_t v = m.indices[t * 3 + k];
                        shared += v == m.indices[s * 3] || v == m.indices[s * 3 + 1] || v == m.indices[s * 3 + 2];
                    }
                    if (used[t] || shared < 2 ||
                        !(geomlib_vec3_dot(normal[seed], normal[t]) >= cosine)) continue;
                    used[t] = true;
                    stack.push_back(t);
                }
            }
        } else {
            auto commit = [&](uint32_t t) {
                for (int k = 0; k < 3; ++k)
                    directed[{m.indices[t * 3 + k], m.indices[t * 3 + (k + 1) % 3]}].push_back(chart);
            };
            commit(seed);
            while (!stack.empty()) {
                uint32_t s = stack.back();
                stack.pop_back();
                size_t first = stack.size();
                members.push_back(s);
                for (int k = 0; k < (loops ? 6 : 3); ++k) {
                    uint32_t a = m.indices[s * 3 + k % 3], b = m.indices[s * 3 + (k < 3 ? (k + 1) % 3 : k - 3)];
                    edge_ref &e = edge_of(a, b);
                    if (e.chart == chart) continue;
                    e.chart = chart;
                    for (const auto &c : e.corners) {
                        uint32_t t = c.first;
                        float rs = ratio[seed], rt = ratio[t];
                        if (used[t] || !(rt >= rs / limit && rt <= rs * limit)) continue;
                        bool ok = true;
                        for (int j = 0; ok && j < 3; ++j) {
                            uint32_t x = m.indices[t * 3 + j], y = m.indices[t * 3 + (j + 1) % 3];
                            auto &u = directed[{x, y}];
                            ok = std::find(u.begin(), u.end(), chart) == u.end();
                        }
                        if (!ok) continue;
                        used[t] = true;
                        commit(t);
                        stack.push_back(t);
                    }
                }
                if (stack.size() - first > 1)
                    std::sort(stack.begin() + first, stack.end());
            }
        }
        charts.push_back(members);
    }
    return charts;
}

/* Charts that pass each non-loop directed edge at most once always have a boundary. */
static int check_charts_have_boundary(const geomlib_trimesh &m, const geomlib_atlas &a) {
    std::set<std::pair<uint32_t, uint32_t>> chart_dirs;
    for (size_t c = 0; c < a.chart_count; ++c) {
        const geomlib_atlas_chart &chart = a.charts[c];
        chart_dirs.clear();
        for (size_t i = 0; i < chart.triangle_count; ++i)
            for (int k = 0; k < 3; ++k) {
                uint32_t v = m.indices[chart.triangles[i] * 3 + k];
                uint32_t w = m.indices[chart.triangles[i] * 3 + (k + 1) % 3];
                if (v != w) CHECK(chart_dirs.insert({v, w}).second, "charts pass each directed edge at most once");
            }
    }
    return 0;
}

static int test_reference_charts() {
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 5, 5);
    for (int round = 0; round < 60; ++round) {
        /* Random triangles on few vertices: edges with many triangles, triangles
         * that repeat a vertex, and duplicates. Every third mesh is a sphere. */
        geomlib_trimesh m;
        if (round % 3 == 0) {
            geomlib_create_sphere(&m, 1.0f, 5 + round / 3, 6 + round / 5);
        } else {
            const int vertices = 5 + round, triangles = 4 * round;
            geomlib_trimesh_init(&m, vertices, triangles);
            for (int i = 0; i < vertices; ++i)
                geomlib_trimesh_add_vertex(&m, {geomlib_pcg32_nextf(&rng), geomlib_pcg32_nextf(&rng),
                                                round % 3 == 1 ? 0.0f : geomlib_pcg32_nextf(&rng)}, nullptr, nullptr);
            for (int i = 0; i < triangles; ++i) {
                uint32_t v[3];
                for (uint32_t &x : v) x = geomlib_pcg32_next(&rng) % (uint32_t)vertices;
                geomlib_trimesh_add_triangle(&m, v[0], v[1], v[2]);
            }
        }
        for (int mode = 0; mode < 2; ++mode) {
            geomlib_atlas_params params = geomlib_atlas_params_default();
            params.segmentation = mode ? GEOMLIB_ATLAS_SEG_DISTORTION : GEOMLIB_ATLAS_SEG_AUTO;
            params.normal_threshold = round % 2 ? 60.0f : 25.0f;
            params.distortion_threshold = round % 2 ? 2.0f : 1.1f;
            geomlib_atlas a = geomlib_atlas_create(1);
            CHECK(geomlib_atlas_segment_mesh(&m, &params, &a) == GEOMLIB_MESH_SUCCESS, "segmentation succeeds");
            const auto expected = reference_charts(m, mode == 0, params);
            CHECK(a.chart_count == expected.size(), "as many charts as defined");
            if (mode==1 && check_charts_have_boundary(m, a)) return 1;
            for (size_t c = 0; c < a.chart_count; ++c)
                CHECK(a.charts[c].triangle_count == expected[c].size() &&
                      !std::memcmp(a.charts[c].triangles, expected[c].data(), expected[c].size() * sizeof(uint32_t)),
                      "charts have the triangles their definition says, in order");
            geomlib_atlas_free(&a);
        }
        geomlib_trimesh_free(&m);
    }

    /* 50,000 triangles around one vertex. */
    const uint32_t n = 50000;
    geomlib_trimesh fan;
    geomlib_trimesh_init(&fan, n + 1, n);
    geomlib_trimesh_add_vertex(&fan, {0, 0.1f, 0}, nullptr, nullptr);
    for (uint32_t i = 0; i < n; ++i)
        geomlib_trimesh_add_vertex(&fan, {std::cos(6.2831853f * i / n), 0, std::sin(6.2831853f * i / n)}, nullptr, nullptr);
    for (uint32_t i = 0; i < n; ++i) geomlib_trimesh_add_triangle(&fan, 0, 1 + (i + 1) % n, 1 + i);
    geomlib_atlas_params params = geomlib_atlas_params_default();
    geomlib_atlas a = geomlib_atlas_create(1);
    CHECK(geomlib_atlas_segment_mesh(&fan, &params, &a) == GEOMLIB_MESH_SUCCESS && a.chart_count == 1,
          "a large fan is one chart");
    fan.indices[7] = n + 1;
    CHECK(geomlib_atlas_segment_mesh(&fan, &params, &a) == GEOMLIB_MESH_ERROR_INVALID, "bad indices are refused");
    geomlib_atlas_free(&a);
    geomlib_trimesh_free(&fan);
    return 0;
}

/* Planarity charts are connected, lie close to a plane and always unfold, also those of
 * closed, separate, doubled and entangled triangles. */
static int test_planarity() {
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 9, 9);
    for (int kind = 0; kind < 26; ++kind) {
        geomlib_trimesh m;
        size_t least = 1, most = SIZE_MAX;
        if (kind == 0) { geomlib_create_sphere(&m, 1.0f, 64, 33); least = 58; most = 300; }
        else if (kind == 1) {
            geomlib_create_box(&m, 4.0f, 1.0f, 0.3f);
            geomlib_remove_duplicate_vertices(&m, 1e-5f);
            least = most = 6;
        } else if (kind == 2) { geomlib_create_plane(&m, 1.0f, 1.0f, 20); most = 1; }
        else if (kind == 3) {
            /* Coplanar, but not connected. */
            geomlib_trimesh_init(&m, 2100, 700);
            for (uint32_t i = 0; i < 700; ++i) {
                float x = 2.0f * (float)i;
                geomlib_trimesh_add_vertex(&m, {x, 0, 0}, nullptr, nullptr);
                geomlib_trimesh_add_vertex(&m, {x + 1, 0, 0}, nullptr, nullptr);
                geomlib_trimesh_add_vertex(&m, {x, 1, 0}, nullptr, nullptr);
                geomlib_trimesh_add_triangle(&m, 3 * i, 3 * i + 1, 3 * i + 2);
            }
            least = most = 700;
        } else if (kind == 4) {
            /* Every triangle twice: no edge of the square has a single one. */
            m = make_square(1.0f, 1.0f);
            geomlib_trimesh_add_triangle(&m, 0, 1, 2);
            geomlib_trimesh_add_triangle(&m, 0, 2, 3);
            least = 2;
        } else {
            geomlib_trimesh_init(&m, 12, 40);
            for (int i = 0; i < 12; ++i)
                geomlib_trimesh_add_vertex(&m, {geomlib_pcg32_nextf(&rng), geomlib_pcg32_nextf(&rng),
                                                (float)(kind % 3) * 0.1f * geomlib_pcg32_nextf(&rng)}, nullptr, nullptr);
            for (int i = 0; i < 40; ++i) {
                uint32_t v[3];
                for (uint32_t &x : v) x = geomlib_pcg32_next(&rng) % 12;
                geomlib_trimesh_add_triangle(&m, v[0], v[1], v[2]);
            }
        }
        const geomlib_aabb box = geomlib_trimesh_compute_aabb(&m);
        const float distance = 0.0101f * geomlib_vec3_length(geomlib_vec3_sub(box.max, box.min));
        geomlib_atlas_params params = geomlib_atlas_params_default();
        params.segmentation = GEOMLIB_ATLAS_SEG_PLANARITY;
        if (kind % 2) params.normal_threshold = 180.0f;
        geomlib_atlas a = geomlib_atlas_create(1);
        CHECK(geomlib_generate_atlas(&m, &params, &a) == GEOMLIB_MESH_SUCCESS, "a planarity atlas always succeeds");
        CHECK(a.chart_count >= least && a.chart_count <= most, "number of planarity charts");
        if (check_charts_have_boundary(m, a)) return 1;
        std::vector<int> uses(m.triangle_count, 0);
        for (size_t c = 0; c < a.chart_count; ++c) {
            const geomlib_atlas_chart &chart = a.charts[c];
            const geomlib_vec3 normal = geomlib_trimesh_triangle_normal(&m, chart.triangles[0]);
            const geomlib_vec3 origin = m.vertices[m.indices[chart.triangles[0] * 3]];
            for (size_t t = 0; t < chart.triangle_count; ++t) {
                uses[chart.triangles[t]]++;
                bool joined = t == 0;
                for (int k = 0; k < 3; ++k) {
                    uint32_t v = m.indices[chart.triangles[t] * 3 + k], w = m.indices[chart.triangles[t] * 3 + (k + 1) % 3];
                    CHECK(std::fabs(geomlib_vec3_dot(geomlib_vec3_sub(m.vertices[v], origin), normal)) <= distance,
                          "charts lie close to a plane");
                    for (size_t o = 0; o < t && !joined; ++o)
                        for (int j = 0; j < 3; ++j) {
                            uint32_t x = m.indices[chart.triangles[o] * 3 + j], y = m.indices[chart.triangles[o] * 3 + (j + 1) % 3];
                            if (x == w && y == v) joined = true;
                        }
                }
                CHECK(joined, "charts are connected across edges");
            }
        }
        for (int n : uses) CHECK(n == 1, "every triangle is in exactly one planarity chart");
        for (size_t v = 0; v < a.uv_count; ++v)
            CHECK(a.uvs[v].x >= -1e-5f && a.uvs[v].x <= 1.00001f && a.uvs[v].y >= -1e-5f && a.uvs[v].y <= 1.00001f,
                  "planarity UVs lie in the unit square");
        if (kind < 5) {
            std::printf("  planarity shape %d: %zu charts, max stretch %.3f\n", kind, a.chart_count, a.max_stretch);
            CHECK(a.max_stretch < 1.02f, "planarity charts are hardly stretched");
        }
        geomlib_atlas_free(&a);
        geomlib_trimesh_free(&m);
    }
    return 0;
}

int main() {
    std::printf("=== Atlas Test Suite ===\n\n");
    if (test_reference_charts() || test_planarity()) return 1;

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

    /* Charts lie apart from each other in the unit square, at one texel density. */
    for (int k = 0; k < 3; ++k) {
        for (int normalize = 0; normalize < 2; ++normalize) {
            geomlib_trimesh box;
            geomlib_create_box(&box, 4.0f, 1.0f, 0.3f);
            geomlib_atlas_params params = geomlib_atlas_params_default();
            params.packing = (geomlib_atlas_packing)k;
            params.normalize_charts = normalize != 0;
            geomlib_atlas a = geomlib_atlas_create(8);
            CHECK(geomlib_generate_atlas(&box, &params, &a) == GEOMLIB_MESH_SUCCESS && a.chart_count == 6,
                  "a box has six charts");
            for (size_t v = 0; v < box.vertex_count; ++v)
                CHECK(box.texcoords[v].x >= 0.0f && box.texcoords[v].x <= 1.0f &&
                      box.texcoords[v].y >= 0.0f && box.texcoords[v].y <= 1.0f, "UVs stay in the unit square");
            double lo = 1e30, hi = 0.0;
            for (size_t c = 0; c < a.chart_count; ++c) {
                const geomlib_atlas_chart &p = a.charts[c];
                float w = (p.uv_max.x - p.uv_min.x) * p.atlas_scale.x, h = (p.uv_max.y - p.uv_min.y) * p.atlas_scale.y;
                for (size_t d = 0; d < c; ++d) {
                    const geomlib_atlas_chart &q = a.charts[d];
                    float qw = (q.uv_max.x - q.uv_min.x) * q.atlas_scale.x, qh = (q.uv_max.y - q.uv_min.y) * q.atlas_scale.y;
                    float gap = std::fmax(std::fmax(p.atlas_offset.x - q.atlas_offset.x - qw, q.atlas_offset.x - p.atlas_offset.x - w),
                                          std::fmax(p.atlas_offset.y - q.atlas_offset.y - qh, q.atlas_offset.y - p.atlas_offset.y - h));
                    CHECK(gap > params.gutter_width - 1e-5f, "charts keep the gutter");
                }
                double uv = 0.0, area = 0.0;
                for (size_t t = 0; t < p.triangle_count; ++t) {
                    const uint32_t *v = &box.indices[p.triangles[t] * 3];
                    geomlib_vec2 x = box.texcoords[v[0]], y = box.texcoords[v[1]], z = box.texcoords[v[2]];
                    uv += 0.5 * std::fabs((y.x - x.x) * (z.y - x.y) - (y.y - x.y) * (z.x - x.x));
                    area += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(
                        geomlib_vec3_sub(box.vertices[v[1]], box.vertices[v[0]]),
                        geomlib_vec3_sub(box.vertices[v[2]], box.vertices[v[0]])));
                }
                lo = std::fmin(lo, uv / area); hi = std::fmax(hi, uv / area);
            }
            std::printf("  box packing %d normalize %d: density ratio %.3f, coverage %.1f%%\n", k, normalize, hi / lo, a.coverage);
            CHECK(normalize ? hi / lo < 1.01 : hi / lo > 1.5, "normalize_charts equalizes texel density");
            geomlib_atlas_free(&a);
            geomlib_trimesh_free(&box);
        }
    }

    /* Welded meshes: a vertex on a chart border gets one copy per chart, so every
     * corner has the UV its own chart gave it, and the surface stays the same. */
    for (int k = 0; k < 6; ++k) {
        geomlib_trimesh m;
        if (k % 3 == 0) geomlib_create_box(&m, 4.0f, 1.0f, 0.3f);
        else if (k % 3 == 1) geomlib_create_cylinder(&m, 0.5f, 1.0f, 24);
        else geomlib_create_sphere(&m, 1.0f, 24, 12);
        geomlib_remove_duplicate_vertices(&m, 1e-5f);
        geomlib_remove_degenerate_triangles(&m, 1e-12f);
        if (k < 3) geomlib_trimesh_compute_normals(&m);
        else { free(m.normals); m.normals = nullptr; free(m.texcoords); m.texcoords = nullptr; }
        const size_t before = m.vertex_count, corners = m.triangle_count * 3;
        std::vector<geomlib_vec3> position(corners), normal(corners);
        for (size_t i = 0; i < corners; ++i) {
            position[i] = m.vertices[m.indices[i]];
            if (m.normals) normal[i] = m.normals[m.indices[i]];
        }
        geomlib_atlas_params params = geomlib_atlas_params_default();
        geomlib_atlas a = geomlib_atlas_create(8);
        CHECK(geomlib_generate_atlas(&m, &params, &a) == GEOMLIB_MESH_SUCCESS && a.chart_count > 1,
              "a welded mesh gets several charts");
        size_t chart_vertices = 0;
        for (size_t c = 0; c < a.chart_count; ++c) chart_vertices += a.charts[c].vertex_count;
        CHECK(m.vertex_count == chart_vertices && m.vertex_count > before,
              "every chart has its own vertices");
        if (k % 3 == 0) CHECK(before == 8 && m.vertex_count == 24, "a welded box has 8 vertices, then 24");
        CHECK(m.triangle_count * 3 == corners && a.uv_count == m.vertex_count, "sizes match");
        for (size_t i = 0; i < corners; ++i) {
            CHECK(m.indices[i] < m.vertex_count, "indices are valid");
            CHECK(!std::memcmp(&position[i], &m.vertices[m.indices[i]], sizeof(geomlib_vec3)), "corners keep their positions");
            CHECK((m.normals != nullptr) == (k < 3), "normals are neither added nor dropped");
            if (m.normals)
                CHECK(!std::memcmp(&normal[i], &m.normals[m.indices[i]], sizeof(geomlib_vec3)), "corners keep their normals");
        }
        std::vector<int> owner(m.vertex_count, -1);
        for (size_t c = 0; c < a.chart_count; ++c) {
            const geomlib_atlas_chart &p = a.charts[c];
            for (size_t i = 0; i < p.vertex_count; ++i) {
                CHECK(owner[p.vertex_map[i]] == -1, "no vertex belongs to two charts");
                owner[p.vertex_map[i]] = (int)c;
                geomlib_vec2 uv = m.texcoords[p.vertex_map[i]];
                CHECK(std::fabs(uv.x - (p.uvs[i].x - p.uv_min.x) * p.atlas_scale.x - p.atlas_offset.x) < 1e-6f &&
                      std::fabs(uv.y - (p.uvs[i].y - p.uv_min.y) * p.atlas_scale.y - p.atlas_offset.y) < 1e-6f,
                      "vertices have the UVs of their chart");
            }
            for (size_t t = 0; t < p.triangle_count; ++t)
                for (int j = 0; j < 3; ++j)
                    CHECK(owner[m.indices[p.triangles[t] * 3 + j]] == (int)c, "triangles use the vertices of their chart");
        }
        const size_t split = m.vertex_count;
        CHECK(geomlib_atlas_apply_to_mesh(&m, &a) == GEOMLIB_MESH_SUCCESS && m.vertex_count == split,
              "applying again adds nothing");
        geomlib_vec2 uv = {0.5f, 0.5f};
        for (int i = 0; i < 100; ++i)
            CHECK(geomlib_trimesh_add_vertex(&m, {0, 0, 0}, nullptr, &uv) == GEOMLIB_MESH_SUCCESS, "the mesh can still grow");
        std::printf("  welded shape %d: %zu -> %zu vertices, max stretch %.2f\n", k, before, split, a.max_stretch);
        geomlib_atlas_free(&a);
        geomlib_trimesh_free(&m);
    }

    /* Flat charts are not distorted at all. */
    {
        geomlib_trimesh box;
        geomlib_create_box(&box, 4.0f, 1.0f, 0.3f);
        geomlib_atlas_params params = geomlib_atlas_params_default();
        geomlib_atlas a = geomlib_atlas_create(8);
        CHECK(geomlib_generate_atlas(&box, &params, &a) == GEOMLIB_MESH_SUCCESS, "box atlas succeeds");
        std::printf("  box stretch: avg %.4f, max %.4f\n", a.avg_stretch, a.max_stretch);
        CHECK(std::fabs(a.avg_stretch - 1.0f) < 1e-3f && a.max_stretch < 1.001f, "the faces of a box are not stretched");
        geomlib_atlas_free(&a);
        geomlib_trimesh_free(&box);
    }

    /* A closed tube with a cap cannot be unfolded by LSCM: the fallback starts
     * afresh and succeeds. */
    {
        geomlib_trimesh tube;
        geomlib_create_cylinder(&tube, 0.5f, 1.0f, 8);
        geomlib_remove_duplicate_vertices(&tube, 1e-5f);
        geomlib_remove_degenerate_triangles(&tube, 1e-12f);
        geomlib_atlas_params params = geomlib_atlas_params_default();
        params.segmentation = GEOMLIB_ATLAS_SEG_DISTORTION;
        params.parameterization = GEOMLIB_PARAM_HARMONIC;
        geomlib_atlas a = geomlib_atlas_create(4);
        int harmonic = geomlib_generate_atlas(&tube, &params, &a);
        geomlib_atlas_free(&a);
        params.parameterization = GEOMLIB_PARAM_LSCM;
        a = geomlib_atlas_create(4);
        int lscm = geomlib_generate_atlas(&tube, &params, &a);
        std::printf("  tube with distortion charts: harmonic rc %d, lscm rc %d\n", harmonic, lscm);
        CHECK(lscm == GEOMLIB_MESH_SUCCESS || lscm == harmonic, "lscm charts succeed where harmonic ones do");
        geomlib_atlas_free(&a);
        geomlib_trimesh_free(&tube);
    }

    /* A flat spiral ramp with two turns: LSCM lays its turns on top of each
     * other, so the atlas uses the harmonic map. */
    {
        const int n = 80;
        geomlib_trimesh ramp;
        geomlib_trimesh_init(&ramp, 2 * (n + 1), 2 * n);
        for (int i = 0; i <= n; ++i) {
            float angle = 4.0f * 3.14159265f * (float)i / n;
            for (int j = 0; j < 2; ++j)
                geomlib_trimesh_add_vertex(&ramp, {(1.0f + j) * std::cos(angle), (1.0f + j) * std::sin(angle), 0.002f * i}, nullptr, nullptr);
        }
        for (uint32_t i = 0; i < (uint32_t)n; ++i) {
            geomlib_trimesh_add_triangle(&ramp, 2 * i, 2 * i + 1, 2 * i + 3);
            geomlib_trimesh_add_triangle(&ramp, 2 * i, 2 * i + 3, 2 * i + 2);
        }
        geomlib_atlas_params params = geomlib_atlas_params_default();
        params.normalize_charts = false;
        params.optimize_rotation = false;
        geomlib_atlas lscm = geomlib_atlas_create(1), harmonic = geomlib_atlas_create(1);
        CHECK(geomlib_generate_atlas(&ramp, &params, &lscm) == GEOMLIB_MESH_SUCCESS && lscm.chart_count == 1, "ramp atlas succeeds");
        params.parameterization = GEOMLIB_PARAM_HARMONIC;
        CHECK(geomlib_generate_atlas(&ramp, &params, &harmonic) == GEOMLIB_MESH_SUCCESS, "harmonic ramp atlas succeeds");
        CHECK(!std::memcmp(lscm.uvs, harmonic.uvs, ramp.vertex_count * sizeof(geomlib_vec2)), "an overlapping chart uses the harmonic map");
        geomlib_atlas_free(&lscm);
        geomlib_atlas_free(&harmonic);
        geomlib_trimesh_free(&ramp);
    }

    std::printf("\n=== ALL TESTS PASSED ===\n");
    return 0;
}
