#include "broken_fixtures.h"
#include "scan_fixtures.h"
#include "test_groups.h"
#include "geomlib/geomlib_poisson.h"
#include "geomlib/geomlib_screened_poisson.h"

#include <cstdio>
#include <cstring>
#include <limits>

TEST_GROUPS("ball", "torus", "box", "plate", "pair", "open", "limits");

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } } while (0)

static bool same(const geomlib_trimesh &a, const geomlib_trimesh &b)
{
    return a.vertex_count == b.vertex_count && a.triangle_count == b.triangle_count &&
           !std::memcmp(a.vertices, b.vertices, a.vertex_count * sizeof(geomlib_vec3)) &&
           !std::memcmp(a.indices, b.indices, 3 * a.triangle_count * sizeof(uint32_t));
}

static int test_shape(const scan::shape &s)
{
    std::vector<std::string> all = scan::captures();
    all.push_back("splats");
    for (const std::string &how : all) {
        geomlib_pointcloud in, ready;
        geomlib_prepare_params pp = geomlib_prepare_params_default();
        geomlib_prepare_stats ps;
        geomlib_screened_poisson_params p = geomlib_screened_poisson_params_default();
        geomlib_screened_poisson_stats st;
        geomlib_trimesh out, again, old;
        pp.num_threads = p.num_threads = 4;
        if (how == "splats") {
            scan::splats c = scan::capture_splats(s, 20000);
            CHECK(geomlib_splats_to_points(c.position.data(), c.scale.data(), c.rotation.data(), c.opacity.data(),
                                           c.count(), NULL, &in, NULL) == 0, "splats to points");
            pp.normals = GEOMLIB_POINT_NORMALS_ORIENT;
        } else {
            scan::capture(s, how, 20000).pointcloud(&in, false);
        }
        CHECK(geomlib_prepare_points(&in, &pp, &ready, NULL, &ps) == 0, "prepare");
        p.min_cell = 3 * ps.noise;
        if (how == "noise" || how == "splats") p.screening = 1;
        CHECK(geomlib_reconstruct_screened_poisson(&ready, &p, &out, NULL, &st) == 0, "reconstruct");
        broken::report r = broken::check(out);
        scan::fit f = scan::compare(out, s);
        std::printf("%-6s %-9s depth %d, %zu faces, mean %.4f, worst %.4f, gap %.4f, cell %.4f\n", s.name, how.c_str(),
                    st.depth, out.triangle_count, f.mean, f.worst, f.gap, st.cell_size);
        CHECK(r.open + r.crowded + r.turned + r.pinched == 0, "closed and manifold");
        CHECK(r.crossing == 0 && st.crossing_pairs == 0, "no crossings");
        CHECK(r.parts == s.parts && r.chi == s.chi, "right topology");
        CHECK(f.mean < 0.25 * st.cell_size || how == "sheets", "close to the shape");
        if (how == "sheets") CHECK(f.mean < 0.5 * st.cell_size, "between the sheets");
        if (how == "noise") CHECK(f.mean < 0.01, "below the noise");

        /* Against the dense solver, both with 64 cells */
        p.depth = 6;
        CHECK(geomlib_reconstruct_screened_poisson(&ready, &p, &again, NULL, &st) == 0, "64 cells");
        geomlib_poisson_params op = geomlib_poisson_params_default();
        op.resolution = 64;
        if (geomlib_reconstruct_poisson(&ready, &op, &old) == 0) {
            scan::fit a = scan::compare(again, s), b = scan::compare(old, s);
            std::printf("       64 cells: mean %.4f, gap %.4f; dense solver: mean %.4f, gap %.4f\n", a.mean, a.gap,
                        b.mean, b.gap);
            CHECK(a.mean <= b.mean + 0.03 * st.cell_size, "no worse than the dense solver");
            geomlib_trimesh_free(&old);
        }
        geomlib_trimesh_free(&again);

        if (how == "uneven") {
            p.depth = 8;
            p.num_threads = 1;
            CHECK(geomlib_reconstruct_screened_poisson(&ready, &p, &again, NULL, NULL) == 0 && same(out, again),
                  "threads do not matter");
            geomlib_trimesh_free(&again);
        }
        geomlib_trimesh_free(&out);
        geomlib_pointcloud_free(&in);
        geomlib_pointcloud_free(&ready);
    }
    return 0;
}

/* The upper half of a ball */
static int test_open()
{
    scan::shape s = scan::shapes()[0];
    geomlib_pointcloud in;
    geomlib_screened_poisson_params p = geomlib_screened_poisson_params_default();
    geomlib_trimesh out;
    float *distance = NULL;
    size_t n = 0;
    scan::capture(s, "even", 20000).pointcloud(&in, true);
    for (size_t i = 0; i < in.point_count; ++i)
        if (in.points[i].z > 0) { in.points[n] = in.points[i]; in.normals[n++] = in.normals[i]; }
    in.point_count = n;
    p.num_threads = 4;
    CHECK(geomlib_reconstruct_screened_poisson(&in, &p, &out, NULL, NULL) == 0, "closed");
    broken::report r = broken::check(out);
    CHECK(r.open == 0 && r.parts == 1, "closed without trimming");
    geomlib_trimesh_free(&out);
    p.trim = 1.6f;
    CHECK(geomlib_reconstruct_screened_poisson(&in, &p, &out, &distance, NULL) == 0, "trimmed");
    r = broken::check(out);
    std::printf("open: %zu crowded, %zu turned, %zu pinched\n", r.crowded, r.turned, r.pinched);
    CHECK(r.open > 0 && r.crowded + r.turned + r.pinched == 0, "open and manifold");
    CHECK(r.parts == 1 && r.chi == 1, "a disk");
    float low = 0, top = 0, most = 0, off = 0;
    for (size_t v = 0; v < out.vertex_count; ++v) {
        low = std::fmin(low, out.vertices[v].z);
        top = std::fmax(top, out.vertices[v].z);
        most = std::fmax(most, distance[v]);
        off = std::fmax(off, std::fabs(s.distance(out.vertices[v])));
        float d = std::numeric_limits<float>::max();
        if (v % 997 == 0) {
            for (size_t i = 0; i < n; ++i)
                d = std::fmin(d, geomlib_vec3_length(geomlib_vec3_sub(in.points[i], out.vertices[v])));
            CHECK(std::fabs(d - distance[v]) < 1e-5f, "distance to the points");
        }
    }
    std::printf("open: %zu faces, z %.3f to %.3f, points at most %.3f away, off by %.4f\n", out.triangle_count, low, top,
                most, off);
    std::vector<float> spacing(n);
    CHECK(geomlib_point_spacing(in.points, n, 8, 4, spacing.data()) == 0, "spacing");
    CHECK(most <= 3 * 1.6f * *std::max_element(spacing.begin(), spacing.end()) + 1e-5f, "not beyond the limit");
    CHECK(low > -0.12f && low < 0.03f && top > 0.98f, "covers the points and little more");
    CHECK(off < 0.05f, "on the ball");
    std::free(distance);
    geomlib_trimesh_free(&out);
    geomlib_pointcloud_free(&in);
    return 0;
}

static int test_limits()
{
    scan::shape s = scan::shapes()[0];
    geomlib_pointcloud in;
    geomlib_screened_poisson_params d = geomlib_screened_poisson_params_default(), p = d;
    geomlib_screened_poisson_stats st;
    geomlib_trimesh out;
    float *distance;
    scan::capture(s, "even", 5000).pointcloud(&in, true);
#define REFUSED(field, value) do { p = d; p.field = value; \
        CHECK(geomlib_reconstruct_screened_poisson(&in, &p, &out, &distance, NULL) == GEOMLIB_MESH_ERROR_INVALID && \
              !out.vertices && !distance, "refuses " #field); } while (0)
    REFUSED(depth, 4);
    REFUSED(depth, 11);
    REFUSED(min_cell, -1.0f);
    REFUSED(samples_per_cell, 0.0f);
    REFUSED(screening, std::numeric_limits<float>::infinity());
    REFUSED(scale, 1.0f);
    REFUSED(trim, -1.0f);
    REFUSED(min_part, -1.0f);
    CHECK(geomlib_reconstruct_screened_poisson(NULL, NULL, &out, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "no cloud");
    CHECK(geomlib_reconstruct_screened_poisson(&in, NULL, NULL, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "no output");
    p = d;
    CHECK(geomlib_reconstruct_screened_poisson(&in, &p, &out, NULL, &st) == 0, "enough memory");
    geomlib_trimesh_free(&out);
    /* Every place that can run out must clean up. */
    for (int k = 1; k < 24; ++k) {
        p.max_memory = st.peak_memory * (size_t)k / 24;
        CHECK(geomlib_reconstruct_screened_poisson(&in, &p, &out, NULL, NULL) == GEOMLIB_MESH_ERROR_MEMORY &&
              !out.vertices, "stops at the memory limit");
    }
    p.max_memory = st.peak_memory;
    CHECK(geomlib_reconstruct_screened_poisson(&in, &p, &out, NULL, NULL) == 0, "the peak is enough");
    geomlib_trimesh_free(&out);

    geomlib_vec3 keep = in.points[7];
    in.points[7].x = std::numeric_limits<float>::quiet_NaN();
    CHECK(geomlib_reconstruct_screened_poisson(&in, NULL, &out, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "not finite");
    in.points[7] = keep;
    geomlib_vec3 *normals = in.normals;
    in.normals = NULL;
    CHECK(geomlib_reconstruct_screened_poisson(&in, NULL, &out, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "no normals");
    in.normals = normals;
    geomlib_pointcloud_free(&in);

    /* Two sheets 0.03 apart: the trusted one wins. */
    double mean[2];
    for (int trust = 0; trust < 2; ++trust) {
        geomlib_pointcloud two;
        scan::capture(s, "even", 20000).pointcloud(&two, true);
        if (!two.confidences) two.confidences = (float *)std::malloc(two.point_count * sizeof(float));
        for (size_t i = 0; i < two.point_count; ++i) {
            bool outer = i % 2;
            if (outer) two.points[i] = geomlib_vec3_add(two.points[i], geomlib_vec3_mul(two.normals[i], 0.03f));
            two.confidences[i] = outer && trust ? 0.05f : 1.0f;
        }
        p = d;
        p.depth = 6;
        CHECK(geomlib_reconstruct_screened_poisson(&two, &p, &out, NULL, NULL) == 0, "two sheets");
        mean[trust] = scan::compare(out, s).mean;
        geomlib_trimesh_free(&out);
        geomlib_pointcloud_free(&two);
    }
    std::printf("two sheets: off by %.4f, with trust %.4f\n", mean[0], mean[1]);
    CHECK(mean[1] < 0.4 * mean[0], "confidence counts");
    return 0;
}

int main(int argc, char **argv)
{
    test_groups_init(argc, argv);
    for (const scan::shape &s : scan::shapes())
        if (test_group(s.name) && test_shape(s)) return 1;
    if (test_group("open") && test_open()) return 1;
    if (test_group("limits") && test_limits()) return 1;
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
