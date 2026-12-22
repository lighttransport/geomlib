/* Surface reconstruction: SDF marching cubes, alpha shape, empty-ball BPA, greedy projection. */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <map>
#include <set>
#include <vector>
#include "geomlib/geomlib.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define CHECK(condition, message) do { \
    if (!(condition)) { std::printf("FAIL: %s (line %d)\n", message, __LINE__); return 1; } \
} while (0)

static uint64_t edge_key(uint32_t a, uint32_t b) {
    if (a > b) std::swap(a, b);
    return ((uint64_t)a << 32) | b;
}

static bool manifold_faces(const geomlib_trimesh *mesh, bool require_closed) {
    std::map<uint64_t, int> edges;
    std::set<std::array<uint32_t, 3>> faces;
    for (size_t i = 0; i < mesh->triangle_count; i++) {
        uint32_t v[3] = {mesh->indices[i * 3], mesh->indices[i * 3 + 1], mesh->indices[i * 3 + 2]};
        std::array<uint32_t, 3> key = {v[0], v[1], v[2]};
        std::sort(key.begin(), key.end());
        if (!faces.insert(key).second) return false;
        for (int j = 0; j < 3; j++) edges[edge_key(v[j], v[(j + 1) % 3])]++;
    }
    for (const auto &entry : edges) {
        if (entry.second > 2) return false;
        if (require_closed && entry.second != 2) return false;
    }
    return true;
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

static geomlib_pointcloud make_plane_cloud(int n) {
    geomlib_pointcloud pc;
    geomlib_pointcloud_init(&pc, n * n);
    geomlib_vec3 normal = {0, 0, 1};
    for (int y = 0; y < n; y++)
        for (int x = 0; x < n; x++)
            geomlib_pointcloud_add_point(&pc, {(float)x, (float)y, 0.0f}, &normal, 1.0f);
    return pc;
}

static geomlib_pointcloud make_sphere_cloud(size_t count) {
    geomlib_pointcloud pc;
    geomlib_pointcloud_init(&pc, count);
    for (size_t i = 0; i < count; i++) {
        double phi = std::acos(1.0 - 2.0 * ((double)i + 0.5) / (double)count);
        double theta = M_PI * (1.0 + std::sqrt(5.0)) * (double)i;
        double jitter = 1.0 + 0.02 * std::sin(13.0 * (double)i);
        geomlib_vec3 p = {(float)(jitter * std::sin(phi) * std::cos(theta)),
                          (float)(jitter * std::sin(phi) * std::sin(theta)),
                          (float)(jitter * std::cos(phi))};
        geomlib_vec3 normal = {(float)(std::sin(phi) * std::cos(theta)),
                               (float)(std::sin(phi) * std::sin(theta)),
                               (float)std::cos(phi)};
        geomlib_pointcloud_add_point(&pc, p, &normal, 1.0f);
    }
    return pc;
}

static bool faces_normal_to(const geomlib_trimesh *mesh, geomlib_vec3 expected) {
    for (size_t i = 0; i < mesh->triangle_count; i++) {
        geomlib_vec3 a, b, c;
        geomlib_trimesh_get_triangle_vertices(mesh, i, &a, &b, &c);
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a));
        float length = geomlib_vec3_length(n);
        if (!(length > 1e-9f)) continue;
        if (std::fabs(geomlib_vec3_dot(geomlib_vec3_mul(n, 1.0f / length), expected)) < 0.99f)
            return false;
    }
    return true;
}

static int test_plane_methods() {
    geomlib_pointcloud pc = make_plane_cloud(6);
    geomlib_vec3 up = {0, 0, 1};

    geomlib_surface_params params = geomlib_surface_params_default(GEOMLIB_SURFACE_GREEDY_PROJECTION);
    geomlib_trimesh mesh = {};
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_SUCCESS &&
          mesh.triangle_count > 0, "Greedy projection produces triangles");
    CHECK(manifold_faces(&mesh, false), "Greedy output is edge-manifold without duplicate faces");
    CHECK(faces_normal_to(&mesh, up), "Greedy triangles follow the plane normal");
    geomlib_trimesh_free(&mesh);

    params = geomlib_surface_params_default(GEOMLIB_SURFACE_BALL_PIVOTING);
    params.ball_radius = 1.5f;
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_SUCCESS &&
          mesh.triangle_count > 0, "Ball pivoting produces triangles");
    CHECK(manifold_faces(&mesh, false), "Ball pivoting output is edge-manifold");
    CHECK(faces_normal_to(&mesh, up), "Ball pivoting triangles follow the plane normal");
    geomlib_trimesh_free(&mesh);

    params = geomlib_surface_params_default(GEOMLIB_SURFACE_MARCHING_CUBES);
    params.voxel_size = 0.25f;
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_SUCCESS &&
          mesh.triangle_count > 0, "Marching cubes extracts a surface");
    CHECK(manifold_faces(&mesh, false), "Marching cubes output is manifold");
    geomlib_trimesh_free(&mesh);

    params = geomlib_surface_params_default(GEOMLIB_SURFACE_ALPHA_SHAPE);
    params.alpha = 2.0f;
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_ERROR_DEGENERATE,
          "A coplanar cloud cannot form an alpha shape");
    geomlib_pointcloud_free(&pc);
    return 0;
}

static int test_sphere_methods() {
    geomlib_pointcloud pc = make_sphere_cloud(200);
    geomlib_trimesh mesh = {};

    geomlib_surface_params params = geomlib_surface_params_default(GEOMLIB_SURFACE_MARCHING_CUBES);
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_SUCCESS &&
          mesh.triangle_count > 0, "Marching cubes reconstructs the sphere");
    CHECK(manifold_faces(&mesh, true), "Sphere marching cubes is closed and manifold");
    double volume = mesh_volume(&mesh);
    CHECK(volume > 1.5 && volume < 8.0, "Sphere marching-cubes volume is in a plausible range");
    geomlib_trimesh_free(&mesh);

    params = geomlib_surface_params_default(GEOMLIB_SURFACE_ALPHA_SHAPE);
    params.alpha = 1.0f;
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_SUCCESS &&
          mesh.triangle_count > 0, "Alpha shape reconstructs the sphere");
    CHECK(manifold_faces(&mesh, false), "Alpha shape is edge-manifold");
    volume = mesh_volume(&mesh);
    CHECK(volume > 1.0 && volume < 8.0, "Alpha-shape volume is in a plausible range");
    geomlib_trimesh_free(&mesh);

    params = geomlib_surface_params_default(GEOMLIB_SURFACE_BALL_PIVOTING);
    params.ball_radius = 0.6f;
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_SUCCESS &&
          mesh.triangle_count > 0, "Ball pivoting reconstructs the sphere");
    CHECK(manifold_faces(&mesh, false), "Sphere ball pivoting is edge-manifold");
    geomlib_trimesh_free(&mesh);

    params = geomlib_surface_params_default(GEOMLIB_SURFACE_GREEDY_PROJECTION);
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_SUCCESS &&
          mesh.triangle_count > 0, "Greedy projection reconstructs the sphere");
    CHECK(manifold_faces(&mesh, false), "Sphere greedy projection is edge-manifold");
    geomlib_trimesh_free(&mesh);
    geomlib_pointcloud_free(&pc);
    return 0;
}

struct CloudResult {
    long chi = 0;
    size_t boundary = 0, unused = 0;
    double area = 0.0, volume = 0.0;
};

/* Reconstruct, and check what must hold for any cloud. */
static bool reconstruct(const geomlib_pointcloud &pc, geomlib_surface_method method,
                        bool use_normals, CloudResult *r) {
    geomlib_pointcloud input = pc;
    if (!use_normals) input.normals = nullptr;
    geomlib_surface_params params = geomlib_surface_params_default(method);
    geomlib_trimesh mesh = {};
    if (geomlib_reconstruct_surface(&input, &params, &mesh) != GEOMLIB_MESH_SUCCESS) return false;
    std::map<std::pair<uint32_t, uint32_t>, int> directed;
    std::vector<char> used(mesh.vertex_count, 0);
    bool ok = method == GEOMLIB_SURFACE_MARCHING_CUBES || mesh.vertex_count == pc.point_count;
    for (size_t i = 0; i < 3 * mesh.triangle_count; i++) {
        uint32_t a = mesh.indices[i], b = mesh.indices[i / 3 * 3 + (i % 3 + 1) % 3];
        used[a] = 1;
        ok = ok && ++directed[{a, b}] == 1;
    }
    *r = CloudResult();
    for (const auto &e : directed) r->boundary += !directed.count({e.first.second, e.first.first});
    for (char u : used) r->unused += !u;
    r->chi = (long)(mesh.vertex_count - r->unused) -
             (long)((directed.size() + r->boundary) / 2) + (long)mesh.triangle_count;
    r->area = geomlib_trimesh_surface_area(&mesh);
    r->volume = mesh_volume(&mesh);
    std::printf("  method %d: %zu points, F=%zu chi=%ld boundary=%zu unused=%zu area=%.3f\n",
                (int)method, pc.point_count, mesh.triangle_count, r->chi, r->boundary,
                r->unused, r->area);
    geomlib_trimesh_free(&mesh);
    return ok;
}

static geomlib_pointcloud make_torus_cloud(int nu, int nv) {
    geomlib_pointcloud pc;
    geomlib_pointcloud_init(&pc, (size_t)(nu * nv));
    for (int i = 0; i < nu; i++)
        for (int j = 0; j < nv; j++) {
            double a = 2.0 * M_PI * i / nu, b = 2.0 * M_PI * j / nv;
            geomlib_vec3 n = {(float)(std::cos(b) * std::cos(a)),
                              (float)(std::cos(b) * std::sin(a)), (float)std::sin(b)};
            geomlib_vec3 p = {(float)std::cos(a) + 0.4f * n.x, (float)std::sin(a) + 0.4f * n.y,
                              0.4f * n.z};
            geomlib_pointcloud_add_point(&pc, p, &n, 1.0f);
        }
    return pc;
}

/* Closed clouds must give closed, outward surfaces with default parameters. */
static int check_closed_clouds(geomlib_surface_method method, bool use_normals) {
    CloudResult r;
    /* An alpha shape may leave points just below the surface out. */
    const size_t spare = method == GEOMLIB_SURFACE_ALPHA_SHAPE ? 10 : SIZE_MAX;
    geomlib_pointcloud pc = make_sphere_cloud(500);
    CHECK(reconstruct(pc, method, use_normals, &r), "Sphere is an oriented manifold");
    CHECK(r.boundary == 0 && r.chi == 2 && (size_t)r.unused <= pc.point_count / spare,
          "Sphere is closed");
    CHECK(std::fabs(r.area - 12.566) < 0.6 && r.volume > 3.9 && r.volume < 4.4,
          "Sphere has the right area and volume, facing outward");
    geomlib_pointcloud_free(&pc);
    pc = make_torus_cloud(48, 20);
    CHECK(reconstruct(pc, method, use_normals, &r), "Torus is an oriented manifold");
    CHECK(r.boundary == 0 && r.chi == 0 && (size_t)r.unused <= pc.point_count / spare,
          "Torus is closed with one hole");
    CHECK(std::fabs(r.area - 15.791) < 0.8 && r.volume > 2.9 && r.volume < 3.3,
          "Torus has the right area and volume, facing outward");
    geomlib_pointcloud_free(&pc);
    return 0;
}

static int test_closed_clouds() {
    const geomlib_surface_method methods[] = {GEOMLIB_SURFACE_GREEDY_PROJECTION,
                                              GEOMLIB_SURFACE_BALL_PIVOTING,
                                              GEOMLIB_SURFACE_MARCHING_CUBES,
                                              GEOMLIB_SURFACE_ALPHA_SHAPE};
    for (geomlib_surface_method method : methods)
        for (int normals = 0; normals < 2; normals++)
            if (check_closed_clouds(method, normals != 0)) return 1;
    return 0;
}

/* The statistics must not depend on the C library's random state. */
static int test_cloud_stats() {
    geomlib_pointcloud pc = make_sphere_cloud(500);
    float first, second, density;
    std::srand(1);
    geomlib_pointcloud_get_stats(&pc, &first, &density);
    std::srand(12345);
    geomlib_pointcloud_get_stats(&pc, &second, NULL);
    CHECK(first == second && first > 0.05f && first < 0.3f && density > 0.0f,
          "Point statistics are repeatable");
    geomlib_pointcloud_free(&pc);
    return 0;
}

static int test_alpha_shape() {
    for (size_t count : {200, 5000}) {
        CloudResult r;
        geomlib_pointcloud pc = make_sphere_cloud(count);
        CHECK(reconstruct(pc, GEOMLIB_SURFACE_ALPHA_SHAPE, false, &r) && r.boundary == 0 &&
              r.chi == 2 && r.volume > 3.9 && r.volume < 4.4,
              "Automatic alpha gives a closed, outward sphere");
        geomlib_pointcloud_free(&pc);
    }
    geomlib_pointcloud pc = make_sphere_cloud(200);
    geomlib_surface_params params = geomlib_surface_params_default(GEOMLIB_SURFACE_ALPHA_SHAPE);
    geomlib_trimesh mesh = {};
    params.alpha = 1e-3f;
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_ERROR_DEGENERATE,
          "An alpha too small for any tetrahedron is reported");
    params.alpha = 100.0f;
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_SUCCESS &&
          mesh.triangle_count > 100, "A large alpha gives the convex hull");
    geomlib_trimesh_free(&mesh);
    geomlib_pointcloud_free(&pc);
    return 0;
}

/* Points without any surface are an error, not an empty success. */
static int test_no_surface() {
    const geomlib_surface_method methods[] = {GEOMLIB_SURFACE_GREEDY_PROJECTION,
                                              GEOMLIB_SURFACE_BALL_PIVOTING,
                                              GEOMLIB_SURFACE_MARCHING_CUBES,
                                              GEOMLIB_SURFACE_ALPHA_SHAPE};
    geomlib_pointcloud same = {}, line = {};
    geomlib_pointcloud_init(&same, 20);
    geomlib_pointcloud_init(&line, 20);
    for (int i = 0; i < 20; i++) {
        geomlib_pointcloud_add_point(&same, {1.0f, 2.0f, 3.0f}, NULL, 1.0f);
        geomlib_pointcloud_add_point(&line, {(float)i, 0.0f, 0.0f}, NULL, 1.0f);
    }
    for (geomlib_surface_method method : methods)
        for (const geomlib_pointcloud *pc : {&same, &line}) {
            geomlib_surface_params params = geomlib_surface_params_default(method);
            geomlib_trimesh mesh = {};
            int status = geomlib_reconstruct_surface(pc, &params, &mesh);
            CHECK(status != GEOMLIB_MESH_SUCCESS || mesh.triangle_count > 0,
                  "Success always comes with triangles");
            CHECK(status == GEOMLIB_MESH_SUCCESS || mesh.vertices == NULL,
                  "A failed reconstruction leaves no mesh behind");
            geomlib_trimesh_free(&mesh);
        }
    geomlib_pointcloud_free(&same);
    geomlib_pointcloud_free(&line);
    return 0;
}

/* Methods that connect the input points directly. */
static int test_open_and_repeated_clouds(geomlib_surface_method method) {
    for (int normals = 0; normals < 2; normals++) {
        CloudResult r;
        /* Includes 2% radial noise. */
        geomlib_pointcloud pc = make_sphere_cloud(500);
        /* Repeated points are left out without tearing the surface. */
        for (int i = 0; i < 100; i++) {
            geomlib_vec3 p = pc.points[3 * i], n = pc.normals[3 * i];
            geomlib_pointcloud_add_point(&pc, p, &n, 1.0f);
        }
        CHECK(reconstruct(pc, method, normals != 0, &r) && r.boundary == 0 && r.chi == 2 &&
              r.unused == 100,
              "Sphere with repeated points is closed");
        geomlib_pointcloud_free(&pc);

        /* A regular grid is cocircular everywhere. */
        pc = make_plane_cloud(12);
        CHECK(reconstruct(pc, method, normals != 0, &r),
              "Plane is an oriented manifold");
        CHECK(r.boundary == 44 && r.chi == 1 && r.unused == 0, "Plane is one full disk");
        geomlib_pointcloud_free(&pc);
    }

    geomlib_pointcloud pc = make_sphere_cloud(50);
    pc.points[7].y = NAN;
    CloudResult r;
    CHECK(!reconstruct(pc, method, true, &r), "Direct methods reject non-finite points");
    geomlib_pointcloud_free(&pc);
    return 0;
}

/* The estimate must match the exact nearest neighbors, also where many are tied. */
static int test_normal_estimation() {
    geomlib_pointcloud pc = make_sphere_cloud(5000);
    std::vector<geomlib_vec3> radial(pc.normals, pc.normals + pc.point_count);
    CHECK(geomlib_pointcloud_estimate_normals(&pc, 12) == GEOMLIB_MESH_SUCCESS,
          "Normals of a large sphere cloud can be estimated");
    float sign = geomlib_vec3_dot(pc.normals[0], radial[0]) < 0.0f ? -1.0f : 1.0f;
    bool aligned = true;
    for (size_t i = 0; i < pc.point_count; i++)
        aligned = aligned && sign * geomlib_vec3_dot(pc.normals[i], radial[i]) > 0.5f;
    CHECK(aligned, "Estimated sphere normals are radial with one sign");
    geomlib_pointcloud_free(&pc);

    /* All points coincide except the last three: only small indices are near. */
    geomlib_pointcloud_init(&pc, 20003);
    for (int i = 0; i < 20000; i++) geomlib_pointcloud_add_point(&pc, {0, 0, 0}, nullptr, 1.0f);
    geomlib_pointcloud_add_point(&pc, {1, 0, 0}, nullptr, 1.0f);
    geomlib_pointcloud_add_point(&pc, {1, 1, 0}, nullptr, 1.0f);
    geomlib_pointcloud_add_point(&pc, {1, 2, 0}, nullptr, 1.0f);
    CHECK(geomlib_pointcloud_estimate_normals(&pc, 3) == GEOMLIB_MESH_SUCCESS &&
          geomlib_vec3_length(pc.normals[0]) == 0.0f &&
          std::fabs(pc.normals[20001].z) > 0.999f,
          "Coincident points are handled");
    geomlib_pointcloud_free(&pc);
    return 0;
}

static int test_auto_target() {
    geomlib_pointcloud pc = make_sphere_cloud(200);
    geomlib_trimesh coarse = {}, fine = {};
    CHECK(geomlib_reconstruct_surface_auto(&pc, 100, &coarse) == GEOMLIB_MESH_SUCCESS &&
          coarse.triangle_count > 0, "Auto reconstruction with a small target succeeds");
    CHECK(geomlib_reconstruct_surface_auto(&pc, 800, &fine) == GEOMLIB_MESH_SUCCESS &&
          fine.triangle_count > 0, "Auto reconstruction with a large target succeeds");
    CHECK(coarse.triangle_count <= fine.triangle_count,
          "target_faces controls the reconstruction density");
    std::printf("  auto target 100 -> %zu triangles, 800 -> %zu triangles\n",
                coarse.triangle_count, fine.triangle_count);
    geomlib_trimesh_free(&coarse);
    geomlib_trimesh_free(&fine);
    geomlib_pointcloud_free(&pc);
    return 0;
}

static int test_invalid_inputs() {
    geomlib_pointcloud pc;
    geomlib_pointcloud_init(&pc, 0);
    geomlib_pointcloud_add_point(&pc, {0, 0, 0}, nullptr, 1.0f);
    geomlib_pointcloud_add_point(&pc, {1, 0, 0}, nullptr, 1.0f);
    geomlib_surface_params params =
        geomlib_surface_params_default(GEOMLIB_SURFACE_GREEDY_PROJECTION);
    geomlib_trimesh mesh = {};
    CHECK(geomlib_reconstruct_surface(&pc, &params, &mesh) == GEOMLIB_MESH_ERROR_INVALID,
          "Fewer than three points are rejected");
    geomlib_pointcloud_free(&pc);
    return 0;
}

int main() {
    std::printf("=== Reconstruction Test Suite ===\n\n");
    int failures = 0;
    failures += test_plane_methods();
    failures += test_sphere_methods();
    failures += test_closed_clouds();
    failures += test_cloud_stats();
    failures += test_no_surface();
    failures += test_alpha_shape();
    failures += test_open_and_repeated_clouds(GEOMLIB_SURFACE_GREEDY_PROJECTION);
    failures += test_open_and_repeated_clouds(GEOMLIB_SURFACE_BALL_PIVOTING);
    failures += test_normal_estimation();
    failures += test_auto_target();
    failures += test_invalid_inputs();
    if (!failures) std::printf("=== ALL TESTS PASSED ===\n");
    else std::printf("=== %d TESTS FAILED ===\n", failures);
    return failures;
}
