/* QEM decimation: edge collapses, boundary preservation, error limits. */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include "geomlib/geomlib.h"

#define CHECK(condition, message) do { \
    if (!(condition)) { std::printf("FAIL: %s (line %d)\n", message, __LINE__); return 1; } \
} while (0)

static void weld_mesh(geomlib_trimesh *mesh) {
    geomlib_weld_result result = geomlib_weld_vertices(mesh, 1e-5f);
    geomlib_apply_weld_result(mesh, &result);
    geomlib_weld_result_free(&result);
}

static double mesh_volume(const geomlib_trimesh *mesh) {
    double volume = 0.0;
    for (size_t i = 0; i < mesh->triangle_count; i++) {
        geomlib_vec3 a, b, c;
        geomlib_trimesh_get_triangle_vertices(mesh, i, &a, &b, &c);
        volume += geomlib_vec3_dot(a, geomlib_vec3_cross(b, c)) / 6.0;
    }
    return std::fabs(volume);
}

static bool edge_manifold(const geomlib_trimesh *mesh) {
    std::map<uint64_t, int> edges;
    std::set<std::array<uint32_t, 3>> faces;
    for (size_t i = 0; i < mesh->triangle_count; i++) {
        uint32_t v[3] = {mesh->indices[i * 3], mesh->indices[i * 3 + 1], mesh->indices[i * 3 + 2]};
        std::array<uint32_t, 3> key = {v[0], v[1], v[2]};
        std::sort(key.begin(), key.end());
        if (!faces.insert(key).second) return false;
        for (int j = 0; j < 3; j++) {
            uint32_t a = v[j], b = v[(j + 1) % 3];
            if (a > b) std::swap(a, b);
            edges[((uint64_t)a << 32) | b]++;
        }
    }
    for (const auto &entry : edges) if (entry.second > 2) return false;
    return true;
}

static geomlib_trimesh make_closed_sphere() {
    geomlib_trimesh mesh = {};
    geomlib_trimesh_init(&mesh, 6, 8);
    for (geomlib_vec3 p : {geomlib_vec3{1, 0, 0}, geomlib_vec3{0, 1, 0},
                           geomlib_vec3{-1, 0, 0}, geomlib_vec3{0, -1, 0},
                           geomlib_vec3{0, 0, 1}, geomlib_vec3{0, 0, -1}})
        geomlib_trimesh_add_vertex(&mesh, p, nullptr, nullptr);
    for (uint32_t i = 0; i < 4; i++) {
        geomlib_trimesh_add_triangle(&mesh, i, (i + 1) % 4, 4);
        geomlib_trimesh_add_triangle(&mesh, (i + 1) % 4, i, 5);
    }
    for (int level = 0; level < 4; level++) {
        geomlib_trimesh next = {};
        if (geomlib_subdivide_loop(&mesh, &next) != GEOMLIB_MESH_SUCCESS) {
            geomlib_trimesh_free(&mesh);
            return {};
        }
        geomlib_trimesh_free(&mesh);
        mesh = next;
    }
    for (size_t i = 0; i < mesh.vertex_count; i++) {
        float length = geomlib_vec3_length(mesh.vertices[i]);
        if (length > 1e-6f) mesh.vertices[i] = geomlib_vec3_mul(mesh.vertices[i], 1.0f / length);
    }
    return mesh;
}

static int test_sphere_decimation() {
    geomlib_trimesh mesh = make_closed_sphere();
    size_t original = mesh.triangle_count;
    double original_volume = mesh_volume(&mesh);
    CHECK(original > 900, "Sphere fixture has enough triangles");

    geomlib_decimation_stats stats;
    geomlib_decimation_params params = geomlib_decimation_params_default(0.0f);
    params.target_triangle_count = 120;
    CHECK(geomlib_decimate_qem(&mesh, &params, &stats) == GEOMLIB_MESH_SUCCESS,
          "QEM decimation succeeds");
    CHECK(mesh.triangle_count <= 130 && mesh.triangle_count > 0,
          "Decimation reaches the target triangle count");
    CHECK(stats.edges_collapsed > 0 && stats.final_triangles == mesh.triangle_count &&
          stats.original_triangles == original, "Statistics track the reduction");
    CHECK(edge_manifold(&mesh), "Decimated mesh stays free of duplicate faces");
    geomlib_manifold_analysis analysis = geomlib_analyze_manifold(&mesh);
    CHECK(analysis.is_closed && analysis.is_manifold, "Closed sphere stays closed and manifold");
    geomlib_manifold_analysis_free(&analysis);
    CHECK(std::fabs(mesh_volume(&mesh) - original_volume) < 0.2 * original_volume,
          "Decimation keeps the sphere volume within 20 percent");
    geomlib_trimesh_free(&mesh);
    return 0;
}

static int test_boundary_preservation() {
    geomlib_trimesh mesh = {};
    geomlib_create_plane(&mesh, 4.0f, 4.0f, 6);
    geomlib_boundary_loops before = geomlib_extract_boundary_loops(&mesh);
    size_t before_vertices = before.loop_count ? before.loops[0].vertex_count : 0;
    geomlib_boundary_loops_free(&before);
    CHECK(before_vertices >= 4, "Plane has a boundary loop");

    geomlib_decimation_params params = geomlib_decimation_params_default(0.0f);
    params.target_triangle_count = mesh.triangle_count / 2;
    params.preserve_boundaries = true;
    CHECK(geomlib_decimate_qem(&mesh, &params, NULL) == GEOMLIB_MESH_SUCCESS,
          "Boundary-preserving decimation succeeds");
    geomlib_boundary_loops after = geomlib_extract_boundary_loops(&mesh);
    CHECK(after.loop_count == 1 && after.loops[0].vertex_count == before_vertices,
          "Boundary loop is unchanged when preserving boundaries");
    /* The four corners must still exist. */
    for (int c = 0; c < 4; c++) {
        geomlib_vec3 corner = {(c & 1) ? 2.0f : -2.0f, 0.0f, (c & 2) ? 2.0f : -2.0f};
        bool found = false;
        for (size_t i = 0; i < mesh.vertex_count; i++)
            found |= geomlib_vec3_length(geomlib_vec3_sub(mesh.vertices[i], corner)) < 1e-4f;
        CHECK(found, "Boundary corners survive preserved decimation");
    }
    geomlib_boundary_loops_free(&after);
    geomlib_trimesh_free(&mesh);
    return 0;
}

static int test_error_limit() {
    geomlib_trimesh mesh = {};
    geomlib_create_sphere(&mesh, 1.0f, 16, 8);
    size_t original = mesh.triangle_count;
    geomlib_decimation_params params = geomlib_decimation_params_default(0.0f);
    params.target_triangle_count = original / 4;
    params.max_error = 1e-8f;
    CHECK(geomlib_decimate_qem(&mesh, &params, NULL) == GEOMLIB_MESH_SUCCESS,
          "Error-limited decimation succeeds");
    CHECK(mesh.triangle_count >= original / 2,
          "A very small error limit stops before aggressive reduction");
    geomlib_trimesh_free(&mesh);
    return 0;
}

/* Quick now; rebuilding all edges for every collapse took many minutes. */
static int test_large_mesh() {
    geomlib_trimesh mesh = {};
    geomlib_create_sphere(&mesh, 1.0f, 320, 160);
    weld_mesh(&mesh);
    geomlib_remove_degenerate_triangles(&mesh, 1e-12f);
    double volume = mesh_volume(&mesh);
    size_t target = mesh.triangle_count / 10;
    CHECK(mesh.triangle_count > 100000, "The large sphere has over 100,000 triangles");
    CHECK(geomlib_decimate_to_triangle_count(&mesh, target) == GEOMLIB_MESH_SUCCESS,
          "Large decimation succeeds");
    CHECK(mesh.triangle_count <= target && mesh.triangle_count + 2 >= target,
          "Large decimation reaches its target");
    CHECK(edge_manifold(&mesh), "Large decimation stays manifold");
    CHECK(mesh.triangle_count == 2 * mesh.vertex_count - 4, "A decimated sphere is still a closed sphere");
    CHECK(std::fabs(mesh_volume(&mesh) / volume - 1.0) < 1e-3, "Large decimation keeps the volume");
    geomlib_trimesh_free(&mesh);
    return 0;
}

/* Decimate as far as possible: a torus keeps its hole, and a sheet with a hole
 * keeps both borders even when they may move. */
static int test_topology_limit() {
    const int n = 24, m = 12;
    geomlib_trimesh torus = {}, sheet = {};
    geomlib_trimesh_init(&torus, n * m, 2 * n * m);
    for (int i = 0; i < n * m; i++) {
        float u = 6.2831853f * (float)(i / m) / n, v = 6.2831853f * (float)(i % m) / m;
        float r = 1.0f + 0.3f * std::cos(v);
        geomlib_trimesh_add_vertex(&torus, {r * std::cos(u), r * std::sin(u), 0.3f * std::sin(v)},
                                   nullptr, nullptr);
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++) {
            uint32_t a = i * m + j, b = (i + 1) % n * m + j;
            uint32_t c = (i + 1) % n * m + (j + 1) % m, d = i * m + (j + 1) % m;
            geomlib_trimesh_add_triangle(&torus, a, b, c);
            geomlib_trimesh_add_triangle(&torus, a, c, d);
        }
    geomlib_trimesh_init(&sheet, 121, 200);
    for (int i = 0; i < 121; i++)
        geomlib_trimesh_add_vertex(&sheet, {(float)(i % 11), (float)(i / 11), 0}, nullptr, nullptr);
    for (int i = 0; i < 100; i++) {
        uint32_t a = i / 10 * 11 + i % 10;
        if (i / 10 >= 4 && i / 10 < 6 && i % 10 >= 4 && i % 10 < 6) continue;
        geomlib_trimesh_add_triangle(&sheet, a, a + 1, a + 12);
        geomlib_trimesh_add_triangle(&sheet, a, a + 12, a + 11);
    }
    for (geomlib_trimesh *mesh : {&torus, &sheet}) {
        geomlib_decimation_params params = geomlib_decimation_params_default(1.0f);
        params.preserve_boundaries = false;
        CHECK(geomlib_decimate_qem(mesh, &params, nullptr) == GEOMLIB_MESH_SUCCESS,
              "Decimation to the limit succeeds");
        CHECK(mesh->triangle_count < 40, "Decimation goes far below the original");
        CHECK(edge_manifold(mesh), "Decimation to the limit stays manifold");
        std::map<uint64_t, int> edges;
        std::set<uint32_t> used;
        int border = 0;
        for (size_t i = 0; i < mesh->triangle_count * 3; i++) {
            uint32_t a = mesh->indices[i], b = mesh->indices[i % 3 == 2 ? i - 2 : i + 1];
            used.insert(a);
            if (a > b) std::swap(a, b);
            edges[((uint64_t)a << 32) | b]++;
        }
        for (const auto &e : edges) border += e.second == 1;
        long euler = (long)used.size() - (long)edges.size() + (long)mesh->triangle_count;
        CHECK(euler == 0, "The torus and the sheet with a hole keep Euler characteristic 0");
        CHECK((border == 0) == (mesh == &torus) && (mesh == &torus || border >= 6),
              "The torus stays closed and the sheet keeps two borders");
        geomlib_trimesh_free(mesh);
    }
    return 0;
}

/* With movable borders, boundary_weight decides how well the outline survives. */
static int test_boundary_weight() {
    const float pi = 3.14159265f;
    float area[2], total = 0;
    for (int k = 0; k < 2; k++) {
        geomlib_trimesh disk = {};
        geomlib_trimesh_init(&disk, 1 + 8 * 48, 15 * 48);
        geomlib_trimesh_add_vertex(&disk, {0, 0, 0}, nullptr, nullptr);
        for (int r = 1; r <= 8; r++)
            for (int i = 0; i < 48; i++) {
                float t = 2 * pi * i / 48;
                geomlib_trimesh_add_vertex(&disk, {r / 8.0f * std::cos(t), r / 8.0f * std::sin(t), 0},
                                           nullptr, nullptr);
            }
        for (uint32_t i = 0; i < 48; i++) {
            uint32_t j = (i + 1) % 48;
            geomlib_trimesh_add_triangle(&disk, 0, 1 + i, 1 + j);
            for (uint32_t r = 0; r < 7; r++) {
                uint32_t a = 1 + r * 48 + i, b = 1 + r * 48 + j;
                geomlib_trimesh_add_triangle(&disk, a, a + 48, b + 48);
                geomlib_trimesh_add_triangle(&disk, a, b + 48, b);
            }
        }
        geomlib_decimation_params params = geomlib_decimation_params_default(0.0f);
        params.target_triangle_count = 60;
        params.preserve_boundaries = false;
        params.boundary_weight = k ? 1000.0f : 0.0f;
        CHECK(geomlib_decimate_qem(&disk, &params, nullptr) == GEOMLIB_MESH_SUCCESS, "Disk decimation succeeds");
        /* Signed, so this is the area inside the outline. */
        area[k] = 0;
        for (size_t t = 0; t < disk.triangle_count; t++) {
            geomlib_vec3 a, b, c;
            geomlib_trimesh_get_triangle_vertices(&disk, t, &a, &b, &c);
            area[k] += 0.5f * geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a)).z;
        }
        total = geomlib_trimesh_surface_area(&disk);
        geomlib_trimesh_free(&disk);
    }
    std::printf("disk area: weight 0 %.4f, weight 1000 %.4f\n", area[0], area[1]);
    CHECK(area[1] > 0.99f * pi && area[1] < pi, "A weighted border keeps the outline");
    CHECK(std::fabs(total - area[1]) < 1e-4f, "No triangle folds over");
    CHECK(area[0] < 0.95f * pi, "Without the weight the outline shrinks");
    return 0;
}

/* A sheet of n x n squares over [-1, 1]^2, at the height given by `f`. */
template <typename F> static geomlib_trimesh make_sheet(int n, F f) {
    geomlib_trimesh mesh = {};
    geomlib_trimesh_init(&mesh, (size_t)(n + 1) * (n + 1), (size_t)n * n * 2);
    for (int i = 0; i < (n + 1) * (n + 1); i++) {
        float x = 2.0f * (i % (n + 1)) / n - 1, y = 2.0f * (i / (n + 1)) / n - 1;
        geomlib_trimesh_add_vertex(&mesh, {x, y, f(x, y)}, nullptr, nullptr);
    }
    for (int i = 0; i < n * n; i++) {
        uint32_t a = i / n * (n + 1) + i % n;
        geomlib_trimesh_add_triangle(&mesh, a, a + 1, a + n + 2);
        geomlib_trimesh_add_triangle(&mesh, a, a + n + 2, a + n + 1);
    }
    return mesh;
}

static size_t largest_degree(const geomlib_trimesh *mesh) {
    std::map<uint32_t, size_t> degree;
    size_t largest = 0;
    for (size_t i = 0; i < mesh->triangle_count * 3; i++)
        largest = std::max(largest, ++degree[mesh->indices[i]]);
    return largest;
}

/* On flat ground every collapse costs nothing. One vertex once took in all
 * others, which made this take minutes for large sheets. */
static int test_flat_sheet() {
    for (bool keep : {true, false}) {
        geomlib_trimesh mesh = make_sheet(128, [](float, float) { return 0.0f; });
        geomlib_decimation_params params = geomlib_decimation_params_default(0.0f);
        params.target_triangle_count = mesh.triangle_count / 10;
        params.preserve_boundaries = keep;
        CHECK(geomlib_decimate_qem(&mesh, &params, nullptr) == GEOMLIB_MESH_SUCCESS, "Flat decimation succeeds");
        std::printf("flat sheet, borders %s: %zu triangles, degree %zu\n", keep ? "kept" : "free",
                    mesh.triangle_count, largest_degree(&mesh));
        CHECK(mesh.triangle_count <= params.target_triangle_count, "Flat decimation reaches its target");
        CHECK(largest_degree(&mesh) <= 20, "No vertex takes in the whole sheet");
        CHECK(std::fabs(geomlib_trimesh_surface_area(&mesh) - 4.0f) < 1e-3f, "A flat sheet keeps its area");
        geomlib_trimesh_free(&mesh);
    }
    return 0;
}

int main() {
    std::printf("=== Decimation Test Suite ===\n\n");
    int failures = 0;
    failures += test_sphere_decimation();
    failures += test_boundary_preservation();
    failures += test_error_limit();
    failures += test_large_mesh();
    failures += test_topology_limit();
    failures += test_boundary_weight();
    failures += test_flat_sheet();
    if (!failures) std::printf("=== ALL TESTS PASSED ===\n");
    else std::printf("=== %d TESTS FAILED ===\n", failures);
    return failures;
}
