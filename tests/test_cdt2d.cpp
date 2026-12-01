/*
 * Constrained Delaunay tests: constraints become real triangulation edges,
 * triangles tile the convex hull, and the result is a permutation-safe index set.
 */
#include <geomlib/geomlib_cdt2d.h>

#include <cmath>
#include <cstdio>
#include <vector>
#include <array>
#include <algorithm>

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

    if (failures != 0) {
        std::printf("%d CDT test(s) failed\n", failures);
        return 1;
    }
    std::printf("All CDT tests passed\n");
    return 0;
}
