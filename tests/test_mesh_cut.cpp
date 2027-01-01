#include "broken_fixtures.h"
#include "test_groups.h"
#include "geomlib/geomlib_clean_mesh.h"
#include "geomlib/geomlib_mesh_cut.h"

#include <array>
#include <chrono>
#include <cstdio>
#include <map>
#include <string>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } } while (0)
TEST_GROUPS("boxes", "random", "round", "merge", "local");

using broken::v3;

static geomlib_trimesh box(geomlib_vec3 lo, geomlib_vec3 hi)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 8, 12);
    for (int i = 0; i < 8; ++i)
        geomlib_trimesh_add_vertex(&m, v3(i & 1 ? hi.x : lo.x, i & 2 ? hi.y : lo.y, i & 4 ? hi.z : lo.z), NULL, NULL);
    const uint32_t q[6][4] = {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}};
    for (auto &f : q) {
        geomlib_trimesh_add_triangle(&m, f[0], f[1], f[2]);
        geomlib_trimesh_add_triangle(&m, f[0], f[2], f[3]);
    }
    return m;
}

static double volume(const geomlib_trimesh &m)
{
    double v = 0;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        double x[3][3];
        for (int k = 0; k < 3; ++k) {
            geomlib_vec3 p = m.vertices[m.indices[3 * t + k]];
            x[k][0] = p.x; x[k][1] = p.y; x[k][2] = p.z;
        }
        v += x[0][0] * (x[1][1] * x[2][2] - x[1][2] * x[2][1]) + x[0][1] * (x[1][2] * x[2][0] - x[1][0] * x[2][2]) +
             x[0][2] * (x[1][0] * x[2][1] - x[1][1] * x[2][0]);
    }
    return v / 6;
}

/* As many faces one way as the other along every edge */
static bool closed(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t, uint32_t>, int> n;
    for (size_t c = 0; c < 3 * m.triangle_count; ++c) {
        uint32_t a = m.indices[c], b = m.indices[c % 3 == 2 ? c - 2 : c + 1];
        if (a == b) return false;
        a < b ? n[{a, b}]++ : n[{b, a}]--;
    }
    for (auto &e : n) if (e.second) return false;
    return true;
}

static double area_total(const geomlib_trimesh &m)
{
    double a = 0;
    for (size_t t = 0; t < m.triangle_count; ++t) a += geomlib_trimesh_triangle_area(&m, (uint32_t)t);
    return a;
}

static int test_boxes()
{
    struct pair { const char *name; geomlib_trimesh a, b; double common; };
    const geomlib_vec3 o = v3(0, 0, 0), i = v3(1, 1, 1);
    pair list[] = {
        {"corner", box(o, i), box(v3(.5f, .25f, .5f), v3(2, 2, 2)), .5 * .75 * .5},
        {"through", box(o, i), box(v3(.25f, .25f, -1), v3(.75f, .5f, 2)), .5 * .25},
        {"flush", box(o, i), box(v3(.25f, .25f, .5f), v3(.75f, .5f, 1)), .5 * .25 * .5},
        {"face", box(o, i), box(v3(1, .25f, .25f), v3(2, .5f, .5f)), 0},
        {"same face", box(o, i), box(v3(1, 0, 0), v3(2, 1, 1)), 0},
        {"edge", box(o, i), box(v3(1, 1, 0), v3(2, 2, 1)), 0},
        {"vertex", box(o, i), box(v3(1, 1, 1), v3(2, 2, 2)), 0},
        {"equal", box(o, i), box(o, i), 1},
        {"inside", box(o, i), box(v3(.25f, .25f, .25f), v3(.5f, .5f, .5f)), 1. / 64},
        {"apart", box(o, i), box(v3(3, 3, 3), v3(4, 4, 4)), 0},
    };
    for (pair &p : list) {
        double va = volume(p.a), vb = volume(p.b), want[3] = {va + vb - p.common, p.common, va - p.common}, got[3];
        size_t faces[3];
        for (int op = 0; op < 3; ++op) {
            geomlib_trimesh out;
            geomlib_cut_stats st;
            CHECK(geomlib_mesh_cut(&p.a, &p.b, (geomlib_boolean_op)op, &out, &st) == 0, p.name);
            got[op] = volume(out);
            faces[op] = out.triangle_count;
            CHECK(closed(out), "closed");
            CHECK(std::fabs(got[op] - want[op]) < 1e-12, "exact volume");
            CHECK(st.crossing_pairs == 0, "no crossings");
            geomlib_trimesh_free(&out);
        }
        std::printf("%-9s volumes %.6f %.6f %.6f faces %zu %zu %zu\n", p.name, got[0], got[1], got[2], faces[0], faces[1], faces[2]);
        geomlib_trimesh_free(&p.a);
        geomlib_trimesh_free(&p.b);
    }
    return 0;
}

static uint32_t g_seed;
static float rnd() { g_seed = g_seed * 1664525u + 1013904223u; return (float)(g_seed >> 8) / 16777216.f; }

/* Solids with few faces. On a coarse grid, so that much of it touches and coincides. */
static geomlib_trimesh solid(int kind, bool coarse)
{
    auto at = [&](float a, float b) { float x = a + (b - a) * rnd(); return coarse ? std::floor(x * 4) / 4 : x; };
    geomlib_trimesh m;
    if (kind == 0) {
        geomlib_vec3 lo = v3(at(-.8f, .1f), at(-.8f, .1f), at(-.8f, .1f));
        return box(lo, v3(lo.x + .25f + at(0, 1), lo.y + .25f + at(0, 1), lo.z + .25f + at(0, 1)));
    }
    if (kind == 1) {
        geomlib_vec3 p[4];
        do { for (auto &q : p) q = v3(at(-1, 1.2f), at(-1, 1.2f), at(-1, 1.2f)); }
        while (std::fabs(geomlib_vec3_dot(geomlib_vec3_cross(geomlib_vec3_sub(p[1], p[0]), geomlib_vec3_sub(p[2], p[0])),
                                          geomlib_vec3_sub(p[3], p[0]))) < 1e-3f);
        if (geomlib_vec3_dot(geomlib_vec3_cross(geomlib_vec3_sub(p[1], p[0]), geomlib_vec3_sub(p[2], p[0])),
                             geomlib_vec3_sub(p[3], p[0])) > 0) std::swap(p[1], p[2]);
        geomlib_trimesh_init(&m, 4, 4);
        for (auto &q : p) geomlib_trimesh_add_vertex(&m, q, NULL, NULL);
        for (auto &f : {std::array<uint32_t, 3>{0, 1, 2}, {0, 3, 1}, {1, 3, 2}, {2, 3, 0}})
            geomlib_trimesh_add_triangle(&m, f[0], f[1], f[2]);
        return m;
    }
    /* A box turned by 45 degrees: its edges meet faces of others at odd places */
    m = solid(0, coarse);
    for (size_t v = 0; v < m.vertex_count; ++v) {
        geomlib_vec3 &q = m.vertices[v];
        float x = q.x, y = q.y;
        if (kind == 2) { q.x = (x - y) * .5f; q.y = (x + y) * .5f; }
        else { q.x = .8f * x - .6f * y; q.y = .6f * x + .8f * y; }
    }
    return m;
}

static void make_pair(int trial, geomlib_trimesh &a, geomlib_trimesh &b)
{
    bool coarse = trial % 4 != 3;
    g_seed = (uint32_t)trial * 7919u + 1;
    a = solid((int)(rnd() * 4), coarse);
    b = solid((int)(rnd() * 4), coarse);
}

/* Winding number from solid angles, independent of the library */
static double winding(const geomlib_trimesh &m, const double p[3])
{
    double sum = 0;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        double x[3][3], l[3];
        for (int k = 0; k < 3; ++k) {
            geomlib_vec3 q = m.vertices[m.indices[3 * t + k]];
            x[k][0] = q.x - p[0]; x[k][1] = q.y - p[1]; x[k][2] = q.z - p[2];
            l[k] = std::sqrt(x[k][0] * x[k][0] + x[k][1] * x[k][1] + x[k][2] * x[k][2]);
        }
        auto dot = [&](int i, int j) { return x[i][0] * x[j][0] + x[i][1] * x[j][1] + x[i][2] * x[j][2]; };
        double det = x[0][0] * (x[1][1] * x[2][2] - x[1][2] * x[2][1]) + x[0][1] * (x[1][2] * x[2][0] - x[1][0] * x[2][2]) +
                     x[0][2] * (x[1][0] * x[2][1] - x[1][1] * x[2][0]);
        sum += 2 * std::atan2(det, l[0] * l[1] * l[2] + dot(0, 1) * l[2] + dot(1, 2) * l[0] + dot(2, 0) * l[1]);
    }
    return sum / 12.566370614359172;
}

static int test_random()
{
    int count[2] = {0, 0}, crossing = 0, crowded = 0;
    double worst = 0;
    const char *env = std::getenv("GEOMLIB_CUT_TRIALS");   /* more, for a long run */
    const int trials = env ? std::atoi(env) : 1000;
    for (int trial = 0; trial < trials; ++trial) {
        geomlib_trimesh a, b, out;
        make_pair(trial, a, b);
        double v[3], va = volume(a), vb = volume(b), size = area_total(a) + area_total(b);
        for (int op = 0; op < 3; ++op) {
            geomlib_cut_stats st;
            int rc = geomlib_mesh_cut(&a, &b, (geomlib_boolean_op)op, &out, &st);
            if (rc || !closed(out)) { std::printf("trial %d op %d rc %d open %zu\n", trial, op, rc, st.open_edges); return 1; }
            v[op] = volume(out);
            for (int k = 0; k < 30; ++k) {
                double p[3] = {rnd() * 2.0 - .9, rnd() * 2.0 - .9, rnd() * 2.0 - .9};
                double wa = winding(a, p), wb = winding(b, p), w = winding(out, p);
                if (std::fabs(wa - std::round(wa)) + std::fabs(wb - std::round(wb)) > 1e-3) continue;
                bool ia = wa > .5, ib = wb > .5, in = op == 0 ? ia || ib : op == 1 ? ia && ib : ia && !ib;
                if (std::fabs(w - in) > 1e-2) { std::printf("trial %d op %d: a point with winding %g\n", trial, op, w); return 1; }
            }
            crossing += st.crossing_pairs != 0;
            if (trial == 999) CHECK(crossing <= 100, "bounded crossings in first 3000 rounded cuts");
            if (trial < 100 && (trial == 0 || st.crossing_pairs)) {
                geomlib_cut_stats checked;
                geomlib_trimesh result;
                int status = geomlib_mesh_cut_checked(&a, &b, (geomlib_boolean_op)op, &result, &checked);
                CHECK(checked.crossing_pairs == st.crossing_pairs, "checked diagnostics");
                if (st.crossing_pairs) {
                    CHECK(status == GEOMLIB_MESH_ERROR_DEGENERATE && !result.vertices && !result.indices &&
                          !result.triangle_count && !result.vertex_count, "reject residual crossing");
                } else {
                    CHECK(!status && result.triangle_count == out.triangle_count, "accept clear result");
                }
                geomlib_trimesh_free(&result);
            }
            broken::report r = broken::check(out, false);
            crowded += r.crowded != 0;
            geomlib_trimesh_free(&out);
        }
        double e = std::fmax(std::fabs(v[0] + v[1] - va - vb), std::fabs(v[2] + v[1] - va)) / size;
        if (e > 1e-6) { std::printf("trial %d: %g %g %g of %g %g\n", trial, v[0], v[1], v[2], va, vb); return 1; }
        worst = std::fmax(worst, e);
        ++count[v[1] > 1e-9];
        geomlib_trimesh_free(&a);
        geomlib_trimesh_free(&b);
    }
    std::printf("random: %d pairs overlap, %d do not; volumes add up to %.1e; %d of %d cross after rounding, %d touch along edges\n",
                count[1], count[0], worst, crossing, 3 * trials, crowded);
    return 0;
}

/* Baseline-flagged cases that the guarded local repair clears */
static int test_local()
{
    struct local_case { int trial, op; };
    const local_case cases[] = {{81, 0}, {529, 1}, {1430, 1}, {2594, 2}, {3545, 2}, {9814, 0}};
    for (const local_case &c : cases) {
        geomlib_trimesh a, b, pinned = {};
        make_pair(c.trial, a, b);
        double va = volume(a), vb = volume(b), size = area_total(a) + area_total(b), v[3];
        for (int op = 0; op < 3; ++op) {
            geomlib_trimesh out;
            geomlib_cut_stats st;
            CHECK(geomlib_mesh_cut(&a, &b, (geomlib_boolean_op)op, &out, &st) == 0, "local cut");
            CHECK(closed(out), "local closed");
            v[op] = volume(out);
            if (op == c.op) {
                CHECK(st.crossing_pairs == 0, "local crossing free");
                pinned = out;
            } else geomlib_trimesh_free(&out);
        }
        double e = std::fmax(std::fabs(v[0] + v[1] - va - vb), std::fabs(v[2] + v[1] - va)) / size;
        CHECK(e <= 1e-6, "local volumes add up");
        geomlib_trimesh checked;
        geomlib_cut_stats checked_st;
        CHECK(geomlib_mesh_cut_checked(&a, &b, (geomlib_boolean_op)c.op, &checked, &checked_st) == 0, "local checked accepts");
        CHECK(checked.triangle_count == pinned.triangle_count, "local same triangles");
        std::printf("local trial %d op %d: %zu faces, volume error %.1e\n", c.trial, c.op, pinned.triangle_count, e);
        geomlib_trimesh_free(&checked);
        geomlib_trimesh_free(&pinned);
        geomlib_trimesh_free(&a);
        geomlib_trimesh_free(&b);
    }
    return 0;
}

/* Finely meshed shapes, with many faces cut */
static int test_round()
{
    geomlib_trimesh a = broken::ball(48), b = broken::ball(48), out;
    for (size_t v = 0; v < b.vertex_count; ++v) b.vertices[v] = geomlib_vec3_add(b.vertices[v], v3(.5f, .31f, .17f));
    double v[3];
    for (int op = 0; op < 3; ++op) {
        geomlib_cut_stats st;
        auto t0 = std::chrono::steady_clock::now();
        CHECK(geomlib_mesh_cut(&a, &b, (geomlib_boolean_op)op, &out, &st) == 0 && closed(out), "balls");
        double time = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        broken::report r = broken::check(out);
        v[op] = volume(out);
        std::printf("balls of %zu faces, %d: %zu cut, %zu points, %zu faces, Euler %d, %zu cross, %.2f s\n", a.triangle_count, op,
                    st.cut_faces, st.new_points, out.triangle_count, r.chi, st.crossing_pairs, time);
        CHECK(r.parts == 1 && r.chi == 2 && !r.crowded && !r.open, "one ball again");
        geomlib_trimesh_free(&out);
    }
    CHECK(std::fabs(v[0] + v[1] - volume(a) - volume(b)) < 1e-5 && std::fabs(v[2] + v[1] - volume(a)) < 1e-5, "volumes add up");
    /* The same surface twice, and one slightly off */
    geomlib_cut_stats st;
    CHECK(geomlib_mesh_cut(&a, &a, GEOMLIB_BOOLEAN_DIFFERENCE, &out, &st) == 0 && !out.triangle_count, "nothing is left");
    geomlib_trimesh_free(&out);
    for (size_t k = 0; k < b.vertex_count; ++k) b.vertices[k] = geomlib_vec3_add(a.vertices[k], v3(1e-5f, 2e-5f, -1e-5f));
    CHECK(geomlib_mesh_cut(&a, &b, GEOMLIB_BOOLEAN_UNION, &out, &st) == 0 && closed(out), "almost the same");
    std::printf("almost the same: %zu cut, %zu cross after rounding, volume %.6f of %.6f\n", st.cut_faces, st.crossing_pairs, volume(out), volume(a));
    CHECK(std::fabs(volume(out) - volume(a)) < 1e-3, "volume");
    geomlib_trimesh_free(&out);
    geomlib_trimesh_free(&a);
    geomlib_trimesh_free(&b);
    return 0;
}

static int test_merge()
{
    /* Three boxes in one mesh, one of them inside */
    geomlib_trimesh list[3] = {box(v3(0, 0, 0), v3(1, 1, 1)), box(v3(.5f, .5f, .5f), v3(1.5f, 1.5f, 1.5f)),
                               box(v3(.1f, .1f, .1f), v3(.2f, .2f, .2f))}, m, out;
    geomlib_trimesh_init(&m, 24, 36);
    for (auto &b : list) {
        uint32_t base = (uint32_t)m.vertex_count;
        for (size_t v = 0; v < b.vertex_count; ++v) geomlib_trimesh_add_vertex(&m, b.vertices[v], NULL, NULL);
        for (size_t t = 0; t < b.triangle_count; ++t)
            geomlib_trimesh_add_triangle(&m, base + b.indices[3 * t], base + b.indices[3 * t + 1], base + b.indices[3 * t + 2]);
        geomlib_trimesh_free(&b);
    }
    geomlib_cut_stats st;
    CHECK(geomlib_resolve_crossings(&m, &out, &st) == 0, "resolve");
    broken::report r = broken::check(out);
    CHECK(closed(out) && r.clean() && r.parts == 1 && std::fabs(volume(out) - 1.875) < 1e-9, "one solid of both boxes");
    geomlib_trimesh_free(&out);
    CHECK(!geomlib_resolve_crossings_checked(&m, &out, NULL) && closed(out), "checked union without stats");
    geomlib_trimesh_free(&out);
    /* In the one-call function, for the broken shapes that cross */
    for (const broken::shape &shape : broken::all()) {
        const std::string name = shape.name;
        if (name != "overlap" && name != "handle" && name != "cad") continue;
        geomlib_trimesh w;
        geomlib_clean_params cp = geomlib_clean_params_default();
        geomlib_clean_stats cs;
        cp.allow_cut = true;
        shape.build(32).mesh(&w);
        CHECK(geomlib_make_clean_mesh(&w, &cp, &cs) == 0, "clean");
        r = broken::check(w);
        std::printf("%s: cut %d grid %d, %zu faces, %zu crossings left by rounding\n", shape.name, cs.used_cut, cs.used_volume,
                    w.triangle_count, cs.cut.crossing_pairs);
        CHECK(cs.used_cut && !cs.used_volume && r.clean() && r.parts == shape.parts && r.chi == shape.chi, "without the grid");
        geomlib_trimesh_free(&w);
    }
    /* Refused */
    m.triangle_count--;
    CHECK(geomlib_resolve_crossings(&m, &out, &st) == GEOMLIB_MESH_ERROR_INVALID && st.open_edges, "open input");
    CHECK(geomlib_mesh_cut(&m, NULL, GEOMLIB_BOOLEAN_UNION, &out, NULL) == GEOMLIB_MESH_ERROR_INVALID, "no mesh");
    geomlib_trimesh_free(&m);
    return 0;
}

int main(int argc, char **argv)
{
    test_groups_init(argc, argv);
    if (test_group("boxes") && test_boxes()) return 1;
    if (test_group("random") && test_random()) return 1;
    if (test_group("round") && test_round()) return 1;
    if (test_group("merge") && test_merge()) return 1;
    if (test_group("local") && test_local()) return 1;
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
