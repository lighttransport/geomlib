#include "broken_fixtures.h"
#include "test_groups.h"

#include <cstdio>
#include <string>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } \
                         g_checks_run++; std::printf("PASS: %s\n", m); } while (0)

TEST_GROUPS("shapes", "mixed", "sharp", "thin", "limits", "soups");

static bool same(const geomlib_trimesh &a, const geomlib_trimesh &b)
{
    return a.vertex_count == b.vertex_count && a.triangle_count == b.triangle_count &&
           !std::memcmp(a.vertices, b.vertices, a.vertex_count * sizeof(geomlib_vec3)) &&
           !std::memcmp(a.indices, b.indices, 3 * a.triangle_count * sizeof(uint32_t));
}

static bool closed(const broken::report &r) { return !r.open && !r.crowded && !r.turned && !r.pinched; }

/* Largest distance from vertices and face centers of a to the surface of b */
static double distance(const geomlib_trimesh &a, const geomlib_trimesh &b)
{
    geomlib_accel *accel = geomlib_accel_create(&b, GEOMLIB_ACCEL_AUTO);
    double worst = 0;
    auto at = [&](geomlib_vec3 p) {
        geomlib_vec3 q; float d = 0; uint32_t t;
        geomlib_accel_closest_point(accel, p, &q, &d, &t);
        worst = std::max(worst, (double)d);
    };
    for (size_t i = 0; i < a.vertex_count; ++i) at(a.vertices[i]);
    for (size_t t = 0; t < a.triangle_count; ++t) {
        geomlib_vec3 p, q, r;
        geomlib_trimesh_get_triangle_vertices(&a, t, &p, &q, &r);
        at(geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(p, q), r), 1 / 3.f));
    }
    geomlib_accel_free(accel);
    return worst;
}

static int shapes()
{
    geomlib_trimesh m, out;
    geomlib_volume_repair_stats st;
    geomlib_volume_repair_params p = geomlib_volume_repair_params_default();
    p.num_threads = 4;
    p.cells = 48;

    /* Both ways to tell the sides apart, where they apply */
    for (const broken::shape &shape : broken::all()) {
        std::string name = shape.name;
        if (name == "holes" || name == "crumbs") continue;   /* below, after surface repair */
        for (int mode = 0; mode < 3; ++mode) {
            p.mode = (geomlib_volume_mode)mode;
            if (mode == GEOMLIB_VOLUME_WINDING && name == "flipped") continue;
            shape.build(24).mesh(&m);
            CHECK(geomlib_repair_volume(&m, &p, &out, &st) == 0, shape.name);
            broken::report r = broken::check(out);
            double d = distance(out, m);
            std::printf("  asked %d used %d: parts %d chi %d crossing %zu volume %.3f distance %.2f cells, "
                        "closed %zu thin %zu\n", mode, (int)st.mode, r.parts, r.chi, r.crossing, r.volume,
                        d / st.cell_size, st.closed_edges, st.thin_points);
            CHECK(closed(r) && r.volume > 0, "closed and manifold");
            CHECK(r.parts == shape.parts && r.chi == shape.chi, "one part of the right topology");
            CHECK(r.crossing == 0 && st.crossing_pairs == 0, "no faces cross");
            if (st.mode == GEOMLIB_VOLUME_WINDING) CHECK(d < st.cell_size, "within a cell of the input");
            if (mode == GEOMLIB_VOLUME_AUTO)
                CHECK(st.mode == (name == "flipped" ? GEOMLIB_VOLUME_WRAP : GEOMLIB_VOLUME_WINDING),
                      "the right mode is chosen");
            geomlib_trimesh_free(&m); geomlib_trimesh_free(&out);
        }
    }
    return 0;
}

static int mixed()
{
    geomlib_trimesh m, out;
    geomlib_volume_repair_stats st;
    geomlib_volume_repair_params p = geomlib_volume_repair_params_default();
    p.num_threads = 4;
    p.cells = 48;

    for (const char *name : {"holes", "crumbs"}) {
        for (const broken::shape &shape : broken::all()) {
            if (std::strcmp(shape.name, name)) continue;
            shape.build(24).mesh(&m);
            CHECK(geomlib_repair_surface(&m, NULL, NULL) == 0, name);
            p.mode = GEOMLIB_VOLUME_AUTO;
            CHECK(geomlib_repair_volume(&m, &p, &out, &st) == 0, "volume after surface repair");
            broken::report r = broken::check(out);
            CHECK(r.clean() && r.parts == 1 && r.chi == 2, "one clean part");
            geomlib_trimesh_free(&m); geomlib_trimesh_free(&out);
        }
    }
    return 0;
}

static int sharp()
{
    geomlib_trimesh m, out;
    geomlib_volume_repair_stats st;
    geomlib_volume_repair_params p = geomlib_volume_repair_params_default();
    p.num_threads = 4;
    p.cells = 48;

    /* A turned box: corners and edges stay sharp. A tip that falls between all grid lines is
     * cut, which happens once at 48 cells. */
    for (uint32_t cells : {24u, 37u, 48u, 64u}) {
        p.cells = cells;
        broken::soup s;
        const int one[3] = {1, 1, 1};
        broken::box(&s, broken::v3(1, 0.7f, 0.5f), broken::v3(0, 0, 0), one);
        const float c1 = std::cos(0.5f), s1 = std::sin(0.5f), c2 = std::cos(0.3f), s2 = std::sin(0.3f);
        for (auto &q : s.p) {
            q = broken::v3(c1 * q.x - s1 * q.y, s1 * q.x + c1 * q.y, q.z);
            q = broken::v3(q.x, c2 * q.y - s2 * q.z, s2 * q.y + c2 * q.z);
        }
        s.mesh(&m);
        p.mode = GEOMLIB_VOLUME_WINDING;
        CHECK(geomlib_repair_volume(&m, &p, &out, &st) == 0, "box");
        /* From points on the edges of the input to the output */
        broken::soup edges;
        for (size_t t = 0; t < s.tri.size(); t += 3) {
            geomlib_vec3 q[3] = {s.p[s.tri[t]], s.p[s.tri[t + 1]], s.p[s.tri[t + 2]]};
            for (int k = 0; k < 3; ++k) for (int i = 0; i <= 100; ++i)
                edges.p.push_back(geomlib_vec3_add(geomlib_vec3_mul(q[k], i / 100.f),
                                                   geomlib_vec3_mul(q[(k + 1) % 3], 1 - i / 100.f)));
        }
        geomlib_accel *accel = geomlib_accel_create(&out, GEOMLIB_ACCEL_AUTO);
        std::vector<double> off;
        for (auto &q : edges.p) {
            geomlib_vec3 c; float d = 0; uint32_t t;
            geomlib_accel_closest_point(accel, q, &c, &d, &t);
            off.push_back(d / st.cell_size);
        }
        geomlib_accel_free(accel);
        std::sort(off.begin(), off.end());
        broken::report r = broken::check(out);
        std::printf("  box: volume %.4f of 2.8, edges off by %.3f cells at most, %.3f for 95%%\n", r.volume,
                    off.back(), off[off.size() * 95 / 100]);
        CHECK(r.clean() && std::fabs(r.volume - 2.8) < 0.003, "volume of the box");
        CHECK(off.back() < (cells == 48 ? 0.2 : 0.05) && off[off.size() * 99 / 100] < 0.05, "edges are sharp");
        geomlib_trimesh_free(&m); geomlib_trimesh_free(&out);
    }
    return 0;
}

static int thin()
{
    geomlib_trimesh m, out;
    geomlib_volume_repair_stats st;
    geomlib_volume_repair_params p = geomlib_volume_repair_params_default();
    p.num_threads = 4;
    p.cells = 48;

    /* A sheet and a thin plate become closed shells in one piece */
    for (int thick = 0; thick < 2; ++thick) {
        broken::soup s;
        if (thick) {
            const int one[3] = {1, 1, 1};
            broken::box(&s, broken::v3(1, 1, 0.004f), broken::v3(0, 0, 0), one);
        } else {
            asset::scan_patch(40, &m);
            s.add(m, 1, broken::v3(0, 0, 0));
            geomlib_trimesh_free(&m);
        }
        for (auto &q : s.p) q = broken::v3(q.x * 0.9f - q.z * 0.43f, q.y, q.x * 0.43f + q.z * 0.9f);
        s.mesh(&m);
        for (int mode = 1; mode < 3; ++mode) {
            if (!thick && mode == 1) continue;
            p.mode = (geomlib_volume_mode)mode;
            CHECK(geomlib_repair_volume(&m, &p, &out, &st) == 0, thick ? "plate" : "sheet");
            broken::report r = broken::check(out);
            double d = distance(m, out) / st.cell_size, e = distance(out, m) / st.cell_size;
            std::printf("  parts %d chi %d crossing %zu thin %zu, distance %.2f and %.2f cells\n", r.parts, r.chi,
                        r.crossing, st.thin_points, d, e);
            CHECK(r.clean() && r.parts == 1 && r.chi == 2 && d < 2 && e < 2, "thin parts stay");
            geomlib_trimesh_free(&out);
        }
        p.keep_thin = false;
        p.mode = GEOMLIB_VOLUME_WRAP;
        int rc = geomlib_repair_volume(&m, &p, &out, &st);
        CHECK(rc != 0 || broken::check(out).volume < 0.02, "without keeping thin parts next to nothing is left");
        if (rc == 0) geomlib_trimesh_free(&out);
        p.keep_thin = true;
        geomlib_trimesh_free(&m);
    }
    return 0;
}

static int limits()
{
    geomlib_trimesh m, out;
    geomlib_volume_repair_stats st;
    geomlib_volume_repair_params p = geomlib_volume_repair_params_default();
    p.num_threads = 4;
    p.cells = 48;

    /* Cavities, threads, memory */
    broken::double_wall(24).mesh(&m);
    p.mode = GEOMLIB_VOLUME_WINDING;
    p.keep_cavities = true;
    CHECK(geomlib_repair_volume(&m, &p, &out, &st) == 0 && broken::check(out).parts == 2, "cavities can stay");
    geomlib_trimesh_free(&out);
    p.keep_cavities = false;
    CHECK(geomlib_repair_volume(&m, &p, &out, &st) == 0 && st.cavities == 1, "cavities are filled");
    {
        geomlib_trimesh one;
        p.num_threads = 1;
        CHECK(geomlib_repair_volume(&m, &p, &one, NULL) == 0 && same(one, out), "threads do not change the result");
        geomlib_trimesh_free(&one);
        size_t enough = st.peak_memory;
        for (size_t limit = 1000; limit < enough; limit *= 3) {
            p.max_memory = limit;
            if (geomlib_repair_volume(&m, &p, &one, &st) != GEOMLIB_MESH_ERROR_MEMORY || st.peak_memory > limit) {
                std::printf("FAIL: memory limit %zu\n", limit);
                return 1;
            }
        }
        std::printf("PASS: memory limits hold\n");
        p.max_memory = enough + 1;
        CHECK(geomlib_repair_volume(&m, &p, &one, &st) == 0, "the reported memory is enough");
        geomlib_trimesh_free(&one);
        p.max_memory = 0;
    }
    geomlib_trimesh_free(&out);
    p.cells = 4;
    CHECK(geomlib_repair_volume(&m, &p, &out, NULL) == GEOMLIB_MESH_ERROR_INVALID, "too few cells is an error");
    geomlib_trimesh_free(&m);
    return 0;
}

static int soups()
{
    geomlib_trimesh m, out;
    geomlib_volume_repair_stats st;
    geomlib_volume_repair_params p = geomlib_volume_repair_params_default();
    p.num_threads = 4;
    p.cells = 48;

    /* Soups: anything goes in, only closed manifolds come out */
    size_t made = 0, left = 0;
    for (uint32_t seed = 1; seed <= 120; ++seed) {
        broken::random r{seed * 7919u};
        broken::soup s;
        int n = 1 + (int)(40 * r());
        for (int i = 0; i < 3 * n; ++i) {
            s.p.push_back(seed % 2 ? broken::v3(r(), r(), r())
                                   : broken::v3(std::floor(5 * r()), std::floor(5 * r()), std::floor(5 * r())));
            s.tri.push_back((uint32_t)i);
        }
        s.mesh(&m);
        p.cells = 12 + seed % 20;
        p.mode = (geomlib_volume_mode)(seed % 3);
        int rc = geomlib_repair_volume(&m, &p, &out, &st);
        if (rc == 0) {
            broken::report q = broken::check(out);
            made++;
            left += q.crossing;
            if (!closed(q) || q.volume <= 0) {
                std::printf("FAIL: soup %u mode %d: open %zu crowded %zu turned %zu pinched %zu\n", seed, (int)p.mode,
                            q.open, q.crowded, q.turned, q.pinched);
                return 1;
            }
            geomlib_trimesh_free(&out);
        }
        geomlib_trimesh_free(&m);
    }
    std::printf("  %zu of 120 soups made, %zu crossing pairs left\n", made, left);
    CHECK(made > 110, "soups give closed manifolds");
    return 0;
}

int main(int argc, char **argv)
{
    test_groups_init(argc, argv);
    if (test_group("shapes") && shapes()) return 1;
    if (test_group("mixed") && mixed()) return 1;
    if (test_group("sharp") && sharp()) return 1;
    if (test_group("thin") && thin()) return 1;
    if (test_group("limits") && limits()) return 1;
    if (test_group("soups") && soups()) return 1;
    test_groups_report();
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
