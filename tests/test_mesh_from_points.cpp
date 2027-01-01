#include "asset_fixtures.h"
#include "broken_fixtures.h"
#include "scan_fixtures.h"
#include "test_groups.h"
#include "../src/geomlib_reconstruction_smooth.h"
#include "geomlib/geomlib_mesh_from_points.h"

#include <cstdio>
#include <cstring>

TEST_GROUPS("points", "splats", "open", "limits");

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } } while (0)

/* Mean difference of colors from the true ones at these places */
static double color_error(const geomlib_vec3 *p, const float *color, size_t n)
{
    double sum = 0;
    for (size_t i = 0; i < n; ++i) {
        geomlib_vec3 c = scan::color_at(p[i]);
        sum += std::fabs(c.x - color[3 * i]) + std::fabs(c.y - color[3 * i + 1]) + std::fabs(c.z - color[3 * i + 2]);
    }
    return sum / (3.0 * (double)n);
}

/* A dense mesh with colors -> quads -> atlas -> baked color */
static int finish(const geomlib_trimesh &high, const float *colors)
{
    geomlib_quadremesh_params qp = geomlib_quadremesh_params_default();
    geomlib_quadmesh quads;
    geomlib_trimesh coarse, low, work;
    broken::soup copy;
    copy.add(high, 1, broken::v3(0, 0, 0));
    copy.mesh(&work);
    qp.target_edge_length = 0.12f;
    qp.output_mode = GEOMLIB_QUAD_OUTPUT_MIXED;
    qp.project_to_surface = 1;
    CHECK(geomlib_remesh_to_quads(&work, &qp, &quads) == 0, "quads");
    CHECK(geomlib_quadmesh_to_trimesh(&quads, &coarse) == 0, "triangles");
    CHECK(geomlib_soup_to_mesh(coarse.vertices, coarse.vertex_count, coarse.indices, 3 * coarse.triangle_count, 0,
                               &low) == 0, "weld");
    geomlib_trimesh_compute_normals(&low);
    geomlib_atlas_params ap = geomlib_atlas_params_quality();
    geomlib_atlas atlas = geomlib_atlas_create(0);
    ap.texture_size = 256;
    CHECK(geomlib_generate_atlas(&low, &ap, &atlas) == 0, "atlas");
    asset::uv_report u = asset::check_uvs(low, atlas, 256, (int)ap.padding_pixels);
    CHECK(!u.overlap && !u.flipped, "no overlaps or folds");
    geomlib_bake_params bp = geomlib_bake_params_default();
    geomlib_bake_result maps;
    bp.width = bp.height = 256;
    bp.maps = GEOMLIB_BAKE_ATTRIBUTE | GEOMLIB_BAKE_POSITION;
    bp.attribute_channels = 3;
    bp.vertex_attributes = colors;
    bp.cage_distance = 0.1f;
    bp.num_threads = 4;
    CHECK(geomlib_bake(&low, &high, &bp, &maps) == 0, "bake");
    std::vector<geomlib_vec3> at;
    std::vector<float> color;
    for (size_t t = 0; t < 256 * 256; ++t) {
        if (maps.coverage[t] != GEOMLIB_BAKE_COVERED) continue;
        at.push_back(broken::v3(maps.position[3 * t], maps.position[3 * t + 1], maps.position[3 * t + 2]));
        color.insert(color.end(), &maps.attribute[3 * t], &maps.attribute[3 * t] + 3);
    }
    double off = color_error(at.data(), color.data(), at.size());
    double all = (double)(maps.hits + maps.closest + maps.misses);
    std::printf("  %zu -> %zu faces, %zu charts, %.3f%% misses, baked color off by %.4f\n", high.triangle_count,
                low.triangle_count, atlas.chart_count, 100 * maps.misses / all, off);
    CHECK(maps.misses <= 0.02 * all, "the bake finds its source");
    CHECK(off < 0.03, "baked colors are close to the scanned ones");
    geomlib_bake_free(&maps); geomlib_atlas_free(&atlas); geomlib_quadmesh_free(&quads);
    geomlib_trimesh_free(&work); geomlib_trimesh_free(&coarse); geomlib_trimesh_free(&low);
    return 0;
}

static std::vector<float> flat(const std::vector<geomlib_vec3> &v)
{
    std::vector<float> out;
    for (geomlib_vec3 c : v) { out.push_back(c.x); out.push_back(c.y); out.push_back(c.z); }
    return out;
}

static int test_kind(bool splats)
{
    geomlib_from_points_params p = geomlib_from_points_params_default();
    p.num_threads = 4;
    p.clean.target_length = 0.06f;
    p.clean.max_error = 0.004f;
    for (const scan::shape &s : scan::shapes())
        for (const char *how : {"uneven", "outliers"}) {
            geomlib_pointcloud in;
            geomlib_from_points_stats st;
            geomlib_trimesh out;
            float *colors = NULL;
            int rc;
            if (splats) {
                if (!std::strcmp(how, "outliers")) continue;
                scan::splats c = scan::capture_splats(s, 15000);
                rc = geomlib_mesh_from_splats(c.position.data(), c.scale.data(), c.rotation.data(), c.opacity.data(),
                                              c.count(), c.color.data(), 3, &p, &out, &colors, &st);
            } else {
                scan::cloud c = scan::capture(s, how, 20000);
                std::vector<float> given = flat(c.colors);
                c.pointcloud(&in, false);
                rc = geomlib_mesh_from_points(&in, given.data(), 3, &p, &out, &colors, &st);
                geomlib_pointcloud_free(&in);
            }
            CHECK(rc == 0, "mesh");
            broken::report r = broken::check(out);
            double off = color_error(out.vertices, colors, out.vertex_count), mean = scan::compare(out, s).mean;
            std::printf("%-6s %-8s %zu points, noise %.4f, %zu faces, off by %.4f, color by %.4f\n", s.name,
                        splats ? "splats" : how, st.points_used, st.prepare.noise, out.triangle_count, mean, off);
            CHECK(r.clean() && r.parts == s.parts && r.chi == s.chi, "clean, with the right topology");
            CHECK(st.clean.remeshed && mean < 0.01, "remeshed and close");
            CHECK(off < 0.03, "colors came along");
            if (!std::strcmp(how, "uneven") && finish(out, colors)) return 1;
            free(colors);
            geomlib_trimesh_free(&out);
        }
    return 0;
}

static int test_smoothing()
{
    // Alternating noise beside a single-column ridge on an open patch.
    std::vector<geomlib_vec3> vertices;
    std::vector<uint32_t> faces;
    const uint32_t width = 11;
    for (uint32_t y = 0; y < width; ++y) {
        for (uint32_t x = 0; x < width; ++x) {
            float z = x == 7 ? 1.0f : ((x + y) % 2 ? 0.1f : -0.1f);
            vertices.push_back(broken::v3((float)x, (float)y, z));
            uint32_t i = y * width + x;
            if (x && y) faces.insert(faces.end(), {i - width - 1, i - width, i, i - width - 1, i, i - 1});
        }
    }
    geomlib_trimesh mesh = {};
    mesh.vertices = vertices.data();
    mesh.indices = faces.data();
    mesh.vertex_count = vertices.size();
    mesh.triangle_count = faces.size() / 3;
    auto before = vertices;
    CHECK(!smooth_reconstruction(&mesh, 0.25f, 0), "zero passes");
    CHECK(!std::memcmp(vertices.data(), before.data(), vertices.size() * sizeof(geomlib_vec3)), "identical");
    CHECK(!smooth_reconstruction(&mesh, 0.25f, 4), "smooth patch");
    for (size_t i = 0; i < vertices.size(); ++i) {
        size_t x = i % width, y = i / width;
        float shift = geomlib_vec3_length(geomlib_vec3_sub(vertices[i], before[i]));
        CHECK(shift <= 0.125f, "total displacement");
        if (!x || !y || x == width - 1 || y == width - 1) CHECK(!shift, "fixed boundary");
        if (x == 7) CHECK(vertices[i].z >= 0.875f, "ridge");
        if (x == 3 && y == 5) CHECK(std::fabs(vertices[i].z) < 0.05f, "reduced noise");
    }
    for (size_t i = 0; i < faces.size(); i += 3) {
        auto f = faces.data() + i;
        CHECK(geomlib_vec3_dot(reconstruction_area(before.data(), f),
                               reconstruction_area(vertices.data(), f)) > 0, "face orientation");
    }
    // Extra passes must not keep shrinking a small detached part.
    geomlib_vec3 island[] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    uint32_t triangles[] = {0, 2, 1, 0, 1, 3, 1, 2, 3, 2, 0, 3};
    geomlib_vec3 once[4];
    std::memcpy(once, island, sizeof(island));
    mesh.indices = triangles;
    mesh.vertex_count = mesh.triangle_count = 4;
    mesh.vertices = once;
    CHECK(!smooth_reconstruction(&mesh, 2, 1), "one pass on island");
    mesh.vertices = island;
    CHECK(!smooth_reconstruction(&mesh, 2, 4) && !std::memcmp(once, island, sizeof(island)),
          "tiny island gets one pass");

    // Two disjoint fans meet at the same vertex.
    vertices = {broken::v3(0, 0, 0), broken::v3(1, 0, 1), broken::v3(0, 1, 1), broken::v3(-1, -1, 1),
                broken::v3(1, 0, -2), broken::v3(-1, -1, -2), broken::v3(0, 1, -2)};
    faces = {0, 1, 2, 0, 2, 3, 0, 3, 1, 0, 4, 5, 0, 5, 6, 0, 6, 4};
    mesh.vertices = vertices.data();
    mesh.indices = faces.data();
    mesh.vertex_count = vertices.size();
    mesh.triangle_count = faces.size() / 3;
    CHECK(!smooth_reconstruction(&mesh, 1, 1) && vertices[0].z == 0, "pinched vertex");

    // A separate triangle just above the low center blocks its upward motion.
    vertices[4] = broken::v3(0.05f, 0, 0.26f);
    vertices[5] = broken::v3(-0.05f, -0.05f, 0.26f);
    vertices[6] = broken::v3(0, 0.05f, 0.26f);
    faces[9] = 4;
    faces[10] = 5;
    faces[11] = 6;
    mesh.triangle_count = 4;
    CHECK(!smooth_reconstruction(&mesh, 1, 1) && vertices[0].z == 0, "separate sheets");
    return 0;
}

static int test_open(int passes)
{
    scan::shape s = scan::shapes()[0];
    geomlib_pointcloud in;
    geomlib_from_points_params p = geomlib_from_points_params_default();
    geomlib_from_points_stats st;
    geomlib_trimesh out;
    size_t n = 0;
    scan::capture(s, "even", 20000).pointcloud(&in, true);
    for (size_t i = 0; i < in.point_count; ++i)
        if (in.points[i].z > 0) { in.points[n] = in.points[i]; in.normals[n++] = in.normals[i]; }
    in.point_count = n;
    p.num_threads = 4;
    CHECK(p.smoothing_iterations == 0, "default smoothing off");
    p.smoothing_iterations = -1;
    CHECK(geomlib_mesh_from_points(&in, NULL, 0, &p, &out, NULL, &st) != 0, "invalid iterations");
    p.smoothing_iterations = passes;
    p.poisson.trim = 1.6f;
    p.clean.target_length = 0.1f;
    CHECK(geomlib_mesh_from_points(&in, NULL, 0, &p, &out, NULL, &st) == 0, "open scan");
    broken::report r = broken::check(out);
    std::printf("open: %zu faces, %zu open edges, remeshed %d\n", out.triangle_count, r.open, st.clean.remeshed);
    CHECK(r.open > 0 && r.crowded + r.turned + r.pinched == 0 && r.parts == 1 && r.chi == 1, "still a disk");
    geomlib_trimesh_free(&out);
    geomlib_pointcloud_free(&in);
    return 0;
}

static int test_limits()
{
    /* Two sides of a thin wall: red above, blue below */
    std::vector<geomlib_vec3> points, normals, at, facing;
    std::vector<float> values, out;
    for (int i = 0; i < 2000; ++i) {
        float x = std::fmod(0.7548777f * i, 1.0f), y = std::fmod(0.5698403f * i, 1.0f);
        bool top = i % 2;
        points.push_back(broken::v3(x, y, top ? 0.005f : -0.005f));
        normals.push_back(broken::v3(0, 0, top ? 1.0f : -1.0f));
        values.push_back(top); values.push_back(!top);
    }
    for (int i = 0; i < 100; ++i) {
        at.push_back(broken::v3(0.1f + 0.008f * i, 0.5f, 0));
        facing.push_back(broken::v3(0, 0, i % 2 ? 1.0f : -1.0f));
    }
    out.resize(200);
    CHECK(geomlib_transfer_point_attributes(points.data(), normals.data(), 2000, values.data(), 2, at.data(),
                                            facing.data(), 100, 0, 4, out.data()) == 0, "transfer");
    for (int i = 0; i < 100; ++i) CHECK(out[2 * i] == (float)(i % 2) && out[2 * i + 1] == (float)!(i % 2), "sides");
    CHECK(geomlib_transfer_point_attributes(points.data(), NULL, 1, values.data(), 2, at.data(), NULL, 100, 8, 1,
                                            out.data()) == 0 && out[1] == 1.0f, "a single point");
    CHECK(geomlib_transfer_point_attributes(points.data(), NULL, 2000, values.data(), 0, at.data(), NULL, 100, 8, 1,
                                            out.data()) == GEOMLIB_MESH_ERROR_INVALID, "no channels");
    CHECK(geomlib_transfer_point_attributes(points.data(), NULL, 2000, values.data(), 2, at.data(), NULL, 100, 65, 1,
                                            out.data()) == GEOMLIB_MESH_ERROR_INVALID, "too many neighbors");

    scan::cloud c = scan::capture(scan::shapes()[1], "noise", 10000);
    std::vector<float> colors = flat(c.colors);
    geomlib_pointcloud in;
    geomlib_from_points_params p = geomlib_from_points_params_default();
    geomlib_trimesh a, b;
    float *ca = NULL, *cb = NULL;
    c.pointcloud(&in, false);
    p.num_threads = 4;
    CHECK(geomlib_mesh_from_points(&in, colors.data(), 3, &p, &a, &ca, NULL) == 0, "four threads");
    p.num_threads = 1;
    CHECK(geomlib_mesh_from_points(&in, colors.data(), 3, &p, &b, &cb, NULL) == 0, "one thread");
    CHECK(a.vertex_count == b.vertex_count && a.triangle_count == b.triangle_count &&
          !std::memcmp(a.vertices, b.vertices, a.vertex_count * sizeof(geomlib_vec3)) &&
          !std::memcmp(ca, cb, 3 * a.vertex_count * sizeof(float)), "threads do not matter");
    free(ca); free(cb);
    geomlib_trimesh_free(&a); geomlib_trimesh_free(&b);

    CHECK(geomlib_mesh_from_points(&in, NULL, 3, &p, &a, &ca, NULL) == GEOMLIB_MESH_ERROR_INVALID && !ca, "no values");

    /* One ball of two, by a region: only its points count, and values keep their rows */
    {
        const scan::shape pair = scan::shapes()[4];
        scan::cloud two = scan::capture(pair, "even", 12000);
        scan::splats flakes = scan::capture_splats(pair, 8000);
        std::vector<float> given = flat(two.colors);
        geomlib_from_points_params q = geomlib_from_points_params_default();
        geomlib_from_points_stats st;
        geomlib_pointcloud cloud;
        two.pointcloud(&cloud, true);
        q.num_threads = 4;
        q.crop = true;
        q.region.min = broken::v3(0, -10, -10);
        q.region.max = broken::v3(10, 10, 10);
        for (int splats = 0; splats < 2; ++splats) {
            int rc = splats ? geomlib_mesh_from_splats(flakes.position.data(), flakes.scale.data(),
                                                       flakes.rotation.data(), flakes.opacity.data(), flakes.count(),
                                                       flakes.color.data(), 3, &q, &a, &ca, &st)
                            : geomlib_mesh_from_points(&cloud, given.data(), 3, &q, &a, &ca, &st);
            CHECK(rc == 0, "cropped");
            broken::report r = broken::check(a);
            CHECK(r.clean() && r.parts == 1 && r.chi == 2, "one of two parts");
            CHECK(color_error(a.vertices, ca, a.vertex_count) < 0.03, "colors of the right points");
            free(ca);
            geomlib_trimesh_free(&a);
        }
        q.region.min.x = 9;
        CHECK(geomlib_mesh_from_points(&cloud, NULL, 0, &q, &a, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "empty region");
        geomlib_pointcloud_free(&cloud);
    }
    CHECK(geomlib_mesh_from_points(NULL, NULL, 0, &p, &a, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "no cloud");
    CHECK(geomlib_mesh_from_points(&in, NULL, 0, &p, NULL, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "no output");
    CHECK(geomlib_mesh_from_splats(NULL, NULL, NULL, NULL, 5, NULL, 0, &p, &a, NULL, NULL) != 0, "no splats");
    p.poisson.max_memory = 1000;
    CHECK(geomlib_mesh_from_points(&in, NULL, 0, &p, &a, NULL, NULL) == GEOMLIB_MESH_ERROR_MEMORY && !a.vertices,
          "limits of the steps come through");
    p = geomlib_from_points_params_default();
    p.clean.target_length = -1;
    CHECK(geomlib_mesh_from_points(&in, NULL, 0, &p, &a, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID && !a.vertices,
          "bad parameters of a step");
    geomlib_pointcloud_free(&in);
    return 0;
}

int main(int argc, char **argv)
{
    test_groups_init(argc, argv);
    if (test_group("points") && test_kind(false)) return 1;
    if (test_group("splats") && test_kind(true)) return 1;
    if (test_group("open") && (test_smoothing() || test_open(0) || test_open(1))) return 1;
    if (test_group("limits") && test_limits()) return 1;
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
