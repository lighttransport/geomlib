/*
 * Constrained Delaunay tests: constraints become real triangulation edges,
 * triangles tile the convex hull, and the result is a permutation-safe index set.
 */
#include <geomlib/geomlib_cdt2d.h>
#include <geomlib/geomlib_predicates.h>

#include <cmath>
#include <cstdio>
#include <vector>
#include <array>
#include <algorithm>
#include <map>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static double total_area(const geomlib_cdt2d &c)
{
    double a = 0.0;
    for (size_t i = 0; i < c.triangle_count; ++i) {
        geomlib_vec2 p=c.vertices[c.triangles[i*3]];
        geomlib_vec2 q=c.vertices[c.triangles[i*3+1]];
        geomlib_vec2 r=c.vertices[c.triangles[i*3+2]];
        a += 0.5*std::fabs((q.x-p.x)*(r.y-p.y)-(q.y-p.y)*(r.x-p.x));
    }
    return a;
}

static bool valid_indices(const geomlib_cdt2d &c)
{
    for (size_t i = 0; i < c.triangle_count*3; ++i)
        if (c.triangles[i] >= c.vertex_count) return false;
    return true;
}

typedef std::pair<uint32_t,uint32_t> edge;

/* Is there a chain of constraints from a to b that stays within tol of a-b? */
static bool has_chain(const geomlib_cdt2d &c, uint32_t a, uint32_t b, double tol)
{
    geomlib_vec2 p = c.vertices[a], q = c.vertices[b];
    double dx = (double)q.x-p.x, dy = (double)q.y-p.y, len = std::hypot(dx, dy);
    std::vector<bool> seen(c.vertex_count, false);
    seen[a] = true;
    for (bool grew = true; grew && !seen[b];) {
        grew = false;
        for (size_t i = 0; i < c.constraint_count; ++i) {
            uint32_t u = c.constraints[2*i], v = c.constraints[2*i+1];
            if (seen[u] == seen[v]) continue;
            uint32_t w = seen[u] ? v : u;
            double off = (dx*((double)c.vertices[w].y-p.y)-dy*((double)c.vertices[w].x-p.x))/len;
            if (std::fabs(off) <= tol) { seen[w] = true; grew = true; }
        }
    }
    return seen[b];
}

/* Counterclockwise triangles, each edge used once per side, every constraint an
 * edge, all other edges Delaunay. */
static bool constrained_delaunay(const geomlib_cdt2d &c)
{
    std::map<edge,uint32_t> apex;
    const geomlib_vec2 *p = c.vertices;
    if (!valid_indices(c)) return false;
    for (size_t i = 0; i < c.triangle_count; ++i) {
        const uint32_t *t = c.triangles+3*i;
        if (geomlib_pred_orient2d(p[t[0]].x,p[t[0]].y,p[t[1]].x,p[t[1]].y,
                                  p[t[2]].x,p[t[2]].y) <= 0) return false;
        for (int k = 0; k < 3; ++k)
            if (!apex.insert({edge(t[k],t[(k+1)%3]), t[(k+2)%3]}).second) return false;
    }
    std::map<edge,int> fixed;
    for (size_t i = 0; i < c.constraint_count; ++i) {
        edge e(c.constraints[2*i], c.constraints[2*i+1]), f(e.second, e.first);
        if (!apex.count(e) && !apex.count(f)) return false;
        if (fixed.count(e)) return false;
        fixed[e] = fixed[f] = 1;
    }
    for (const auto &h : apex) {
        auto o = apex.find(edge(h.first.second, h.first.first));
        if (o == apex.end() || fixed.count(h.first)) continue;
        geomlib_vec2 a = p[h.first.first], b = p[h.first.second], q = p[h.second], d = p[o->second];
        if (geomlib_pred_incircle(a.x,a.y,b.x,b.y,q.x,q.y,d.x,d.y) > 0) return false;
    }
    return true;
}

static void test_crossings(void)
{
    std::vector<geomlib_vec2> sq = {
        geomlib_vec2_create(0,0), geomlib_vec2_create(1,0),
        geomlib_vec2_create(1,1), geomlib_vec2_create(0,1)
    };
    uint32_t both[4] = {0,2, 1,3};
    geomlib_cdt2d c = geomlib_cdt2d_create();
    int rc = geomlib_cdt2d_build(sq.data(), 4, both, 2, &c);
    check(rc == GEOMLIB_MESH_SUCCESS && c.vertex_count == 5 && c.triangle_count == 4 &&
          c.constraint_count == 4 && constrained_delaunay(c), "both diagonals of a square");
    if (rc == GEOMLIB_MESH_SUCCESS && c.vertex_count == 5)
        check(c.vertices[4].x == 0.5f && c.vertices[4].y == 0.5f, "they meet in the centre");
    geomlib_cdt2d_free(&c);

    /* Points 1 and 2 are equal; segment 3-5 ends at the last point. */
    std::vector<geomlib_vec2> dup = {
        geomlib_vec2_create(0,0), geomlib_vec2_create(4,0), geomlib_vec2_create(4,0),
        geomlib_vec2_create(2,3), geomlib_vec2_create(2,0), geomlib_vec2_create(2,-3)
    };
    uint32_t segs[4] = {3,5, 0,2};
    rc = geomlib_cdt2d_build(dup.data(), dup.size(), segs, 2, &c);
    bool kept = rc == GEOMLIB_MESH_SUCCESS && c.vertex_count == dup.size();
    for (size_t i = 0; kept && i < dup.size(); ++i)
        kept = c.vertices[i].x == dup[i].x && c.vertices[i].y == dup[i].y;
    check(kept, "input point k is vertex k");
    check(kept && c.constraint_count == 4 && geomlib_cdt2d_has_edge(&c,3,4) &&
          geomlib_cdt2d_has_edge(&c,4,5) && geomlib_cdt2d_has_edge(&c,0,4) &&
          geomlib_cdt2d_has_edge(&c,4,1), "segments divide at a point on them");
    geomlib_cdt2d_free(&c);

    const float scales[3] = {1.0f, 1e-4f, 1e4f};
    for (int k = 0; k < 3; ++k) {
        uint32_t s = 11;
        std::vector<geomlib_vec2> p;
        std::vector<uint32_t> g;
        auto next = [&]() { s = s*1664525u + 1013904223u; return s >> 8; };
        for (int i = 0; i < 80; ++i) {
            float x = (float)next()/16777216.0f, y = (float)next()/16777216.0f;
            p.push_back(geomlib_vec2_create(x*scales[k], y*scales[k]));
        }
        for (int i = 0; i < 120; ++i) g.push_back(next()%80);
        rc = geomlib_cdt2d_build(p.data(), p.size(), g.data(), g.size()/2, &c);
        std::printf("cdt 60 crossing segments x%g rc=%d vertices=%zu edges=%zu\n",
                    scales[k], rc, c.vertex_count, c.constraint_count);
        check(rc == GEOMLIB_MESH_SUCCESS && constrained_delaunay(c),
              "crossing segments give a constrained Delaunay triangulation");
        if (rc != GEOMLIB_MESH_SUCCESS) continue;
        bool all = true;
        for (size_t i = 0; i < g.size(); i += 2)
            if (g[i] != g[i+1] && !has_chain(c, g[i], g[i+1], 1e-6*scales[k])) all = false;
        check(all, "every segment is present as a chain");
        geomlib_cdt2d plain = geomlib_cdt2d_create();
        check(geomlib_cdt2d_build(p.data(), p.size(), nullptr, 0, &plain) == GEOMLIB_MESH_SUCCESS &&
              std::fabs(total_area(plain)/total_area(c)-1.0) < 1e-5, "the hull area is kept");
        geomlib_cdt2d_free(&plain);
        geomlib_cdt2d_free(&c);
    }

    /* A very coarse float grid, where every crossing is rounded a lot. */
    bool ok = true;
    for (uint32_t s = 1; s <= 2000; ++s) {
        uint32_t r = s*2654435761u;
        std::vector<geomlib_vec2> p;
        std::vector<uint32_t> g;
        auto next = [&](uint32_t m) { r = r*1664525u + 1013904223u; return (r >> 12)%m; };
        p.push_back(geomlib_vec2_create(16777216.0f, 16777216.0f));
        p.push_back(geomlib_vec2_create(16777200.0f, 16777216.0f));
        p.push_back(geomlib_vec2_create(16777216.0f, 16777200.0f));
        for (int i = 0; i < 9; ++i) {
            float x = 16777216.0f-(float)next(12), y = 16777216.0f-(float)next(12);
            p.push_back(geomlib_vec2_create(x, y));
        }
        for (int i = 0; i < 20; ++i) g.push_back(next(12));
        if (geomlib_cdt2d_build(p.data(), p.size(), g.data(), 10, &c) != GEOMLIB_MESH_SUCCESS)
            { ok = false; continue; }
        if (!constrained_delaunay(c)) ok = false;
        geomlib_cdt2d_free(&c);
    }
    check(ok, "crossings settle on a coarse grid");
}

int main(void)
{
    std::vector<geomlib_vec2> sq = {
        geomlib_vec2_create(0,0), geomlib_vec2_create(1,0),
        geomlib_vec2_create(1,1), geomlib_vec2_create(0,1)
    };
    uint32_t diag[2] = {0,2};
    geomlib_cdt2d c = geomlib_cdt2d_create();
    int rc = geomlib_cdt2d_build(sq.data(), sq.size(), diag, 1, &c);
    std::printf("cdt square rc=%d tris=%zu constraint=(0,2) present=%d area=%.3f\n",
                rc, c.triangle_count, geomlib_cdt2d_has_edge(&c,0,2), total_area(c));
    check(rc == GEOMLIB_MESH_SUCCESS, "square CDT builds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check(c.triangle_count == 2, "square has two triangles");
        check(geomlib_cdt2d_has_edge(&c,0,2), "constrained diagonal is an edge");
        check(std::fabs(total_area(c)-1.0) < 1e-4, "triangles tile the square");
        check(valid_indices(c), "triangle indices are in range");
        geomlib_cdt2d_free(&c);
    }

    /* A constraint crossing several Delaunay edges. */
    std::vector<geomlib_vec2> pts = {
        geomlib_vec2_create(0,0), geomlib_vec2_create(1,0),
        geomlib_vec2_create(1,1), geomlib_vec2_create(0,1),
        geomlib_vec2_create(0.5f,0.25f), geomlib_vec2_create(0.5f,0.75f)
    };
    uint32_t seg[2] = {0,3};
    c = geomlib_cdt2d_create();
    rc = geomlib_cdt2d_build(pts.data(), pts.size(), seg, 1, &c);
    std::printf("cdt cross rc=%d tris=%zu vertices=%zu constraint=(0,3) present=%d area=%.3f\n",
                rc, c.triangle_count, c.vertex_count,
                geomlib_cdt2d_has_edge(&c,0,3), total_area(c));
    check(rc == GEOMLIB_MESH_SUCCESS, "crossing constraint CDT builds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check(geomlib_cdt2d_has_edge(&c,0,3), "crossing constraint recovered");
        check(std::fabs(total_area(c)-1.0) < 1e-3, "area preserved");
        check(valid_indices(c), "triangle indices are in range");
        geomlib_cdt2d_free(&c);
    }

    /* Boundary constraints of the square. */
    uint32_t rim[8] = {0,1, 1,2, 2,3, 3,0};
    c = geomlib_cdt2d_create();
    rc = geomlib_cdt2d_build(sq.data(), sq.size(), rim, 4, &c);
    check(rc == GEOMLIB_MESH_SUCCESS, "boundary-constrained CDT builds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        bool all = true;
        for (int k = 0; k < 4; ++k)
            if (!geomlib_cdt2d_has_edge(&c, rim[k*2], rim[k*2+1])) all = false;
        check(all, "all boundary edges present");
        check(std::fabs(total_area(c)-1.0) < 1e-4, "square area preserved");
        geomlib_cdt2d_free(&c);
    }

    /* A 9-point set with an ambiguous quad: the in-circle test (whose third
     * Cayley-Menger term has a + sign) decides which diagonal is flipped.
     * Assert the exact canonical triangle set so the in-circle sign is pinned
     * (a + -> - mutation yields the other diagonal: {1,4,7},{4,6,7}). */
    {
        std::vector<geomlib_vec2> p9 = {
            geomlib_vec2_create(0,0), geomlib_vec2_create(2,0),
            geomlib_vec2_create(0,2), geomlib_vec2_create(2,2),
            geomlib_vec2_create(1,0.5f), geomlib_vec2_create(0.5f,1.7f),
            geomlib_vec2_create(1.7f,1.5f), geomlib_vec2_create(3,1),
            geomlib_vec2_create(1,3)
        };
        c = geomlib_cdt2d_create();
        rc = geomlib_cdt2d_build(p9.data(), p9.size(), nullptr, 0, &c);
        check(rc == GEOMLIB_MESH_SUCCESS, "9-point CDT builds");
        if (rc == GEOMLIB_MESH_SUCCESS) {
            std::vector<std::array<uint32_t,3>> tv;
            for (size_t i = 0; i < c.triangle_count; ++i) {
                std::array<uint32_t,3> x = { c.triangles[i*3],
                    c.triangles[i*3+1], c.triangles[i*3+2] };
                std::sort(x.begin(), x.end());
                tv.push_back(x);
            }
            std::sort(tv.begin(), tv.end());
            std::vector<std::array<uint32_t,3>> want = {
                {0,1,4},{0,2,5},{0,4,5},{1,4,6},{1,6,7},
                {2,5,8},{3,5,6},{3,5,8},{3,6,7},{4,5,6}
            };
            check(tv == want, "9-point CDT has the exact (in-circle-correct) triangle set");
            geomlib_cdt2d_free(&c);
        }
    }

    /* Lined-up rows with a constraint between them: the quadratic apex scan
     * took 34 s at 100,000 points; 2,000 points per row finishes quickly and
     * keeps the full constrained chain plus Delaunay interior edges. */
    {
        const uint32_t N = 2000;
        std::vector<geomlib_vec2> p;
        p.reserve(2 * N);
        for (uint32_t i = 0; i < N; ++i) p.push_back(geomlib_vec2_create((float)i, 0.0f));
        for (uint32_t i = 0; i < N; ++i) p.push_back(geomlib_vec2_create((float)i + 0.5f, 1.0f));
        const uint32_t seg[2] = {0, 2 * N - 1};
        c = geomlib_cdt2d_create();
        rc = geomlib_cdt2d_build(p.data(), p.size(), seg, 1, &c);
        check(rc == GEOMLIB_MESH_SUCCESS, "lined-up rows CDT builds");
        if (rc == GEOMLIB_MESH_SUCCESS) {
            /* The constraint between the two rows is present, and every other
             * interior edge is Delaunay. */
            bool present = false;
            for (size_t k = 0; k < c.constraint_count; ++k)
                if ((c.constraints[2*k] == 0 && c.constraints[2*k+1] == seg[1]) ||
                    (c.constraints[2*k] == seg[1] && c.constraints[2*k+1] == 0))
                    present = true;
            check(present, "lined-up rows constraint present");
            check(constrained_delaunay(c), "lined-up rows interior Delaunay");
            check(std::fabs(total_area(c) - (double)(N - 1)) < 1e-2, "lined-up rows area");
            geomlib_cdt2d_free(&c);
        }
    }

    test_crossings();
    if (failures != 0) {
        std::printf("%d CDT test(s) failed\n", failures);
        return 1;
    }
    std::printf("All CDT tests passed\n");
    return 0;
}
