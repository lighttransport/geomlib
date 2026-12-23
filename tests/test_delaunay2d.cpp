/*
 * 2D Delaunay tests: square gives two triangles; random points satisfy the
 * empty circumcircle property.
 */
#include <geomlib/geomlib_delaunay2d.h>
#include <geomlib/geomlib_predicates.h>

#include <cmath>
#include <cstdio>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static bool empty_circle(const geomlib_vec2 *pts,
                         const geomlib_delaunay2d_result &r, size_t t, size_t p)
{
    geomlib_vec2 a=pts[r.triangles[t*3]], b=pts[r.triangles[t*3+1]], c=pts[r.triangles[t*3+2]];
    if (p==r.triangles[t*3] || p==r.triangles[t*3+1] || p==r.triangles[t*3+2]) return true;
    int orient = geomlib_pred_orient2d(a.x,a.y,b.x,b.y,c.x,c.y);
    if (orient > 0)
        return geomlib_pred_incircle(a.x,a.y,b.x,b.y,c.x,c.y,pts[p].x,pts[p].y) <= 0;
    return geomlib_pred_incircle(a.x,a.y,c.x,c.y,b.x,b.y,pts[p].x,pts[p].y) <= 0;
}

static float unit(uint32_t &s)
{
    s = s*1664525u + 1013904223u;
    return (float)(s >> 8)/16777216.0f;
}

static double cross(geomlib_vec2 a, geomlib_vec2 b, geomlib_vec2 c)
{
    return ((double)b.x-a.x)*((double)c.y-a.y) - ((double)b.y-a.y)*((double)c.x-a.x);
}

/* Twice the area of the convex hull (gift wrapping around the lowest point). */
static double hull_area2(const std::vector<geomlib_vec2> &p)
{
    size_t start = 0, at;
    double area = 0.0;
    for (size_t i = 1; i < p.size(); ++i)
        if (p[i].y < p[start].y || (p[i].y == p[start].y && p[i].x < p[start].x)) start = i;
    at = start;
    for (size_t guard = 0; guard <= p.size(); ++guard) {
        size_t to = at;
        for (size_t i = 0; i < p.size(); ++i) {
            if (p[i].x == p[at].x && p[i].y == p[at].y) continue;
            if (to == at) { to = i; continue; }
            int o = geomlib_pred_orient2d(p[at].x,p[at].y,p[to].x,p[to].y,p[i].x,p[i].y);
            if (o < 0 || (o == 0 && std::hypot(p[i].x-p[at].x, p[i].y-p[at].y) >
                                    std::hypot(p[to].x-p[at].x, p[to].y-p[at].y))) to = i;
        }
        area += cross(p[start], p[at], p[to]);
        at = to;
        if (p[at].x == p[start].x && p[at].y == p[start].y) break;
    }
    return area;
}

/* Full check with exact predicates; returns the triangle count. */
static size_t verify(const std::vector<geomlib_vec2> &p, const char *name)
{
    geomlib_delaunay2d_result r = geomlib_delaunay2d_result_create();
    bool ok = geomlib_delaunay2d(p.data(), p.size(), &r) == GEOMLIB_MESH_SUCCESS;
    double area = 0.0, hull = hull_area2(p);
    size_t n = r.triangle_count;
    for (size_t t = 0; t < n && ok; ++t) {
        const uint32_t *v = r.triangles+3*t;
        geomlib_vec2 a, b, c;
        ok = v[0] < p.size() && v[1] < p.size() && v[2] < p.size();
        if (!ok) break;
        a = p[v[0]]; b = p[v[1]]; c = p[v[2]];
        ok = geomlib_pred_orient2d(a.x,a.y,b.x,b.y,c.x,c.y) > 0;
        area += cross(a, b, c);
        for (size_t q = 0; q < p.size() && ok; ++q) ok = empty_circle(p.data(), r, t, q);
    }
    if (!(std::fabs(area-hull) <= 1e-9*hull)) ok = false;
    std::printf("%s: %zu points, %zu triangles, area/hull=%.12f\n",
                name, p.size(), n, area/hull);
    check(ok, name);
    geomlib_delaunay2d_result_free(&r);
    return n;
}

static void test_exact(void)
{
    std::vector<geomlib_vec2> p;
    size_t counts[4];
    const float scales[4] = {1.0f, 1e-2f, 1e-4f, 1e4f};
    for (int k = 0; k < 4; ++k) {
        uint32_t s = 7;
        p.clear();
        for (int i = 0; i < 200; ++i) {
            float x = unit(s), y = unit(s);
            p.push_back(geomlib_vec2_create(x*scales[k], y*scales[k]));
        }
        counts[k] = verify(p, "random points");
    }
    check(counts[0] == counts[1] && counts[0] == counts[2] && counts[0] == counts[3],
          "the triangle count does not depend on the scale");

    p.clear();
    for (int i = 0; i < 15; ++i)
        for (int j = 0; j < 15; ++j) p.push_back(geomlib_vec2_create(i*0.1f, j*0.1f));
    check(verify(p, "grid") == 392, "a 15x15 grid has 392 triangles");
    p.insert(p.begin(), 3, p[100]);
    check(verify(p, "grid with duplicates") == 392, "duplicates do not shift indices");

    p.clear();
    for (int x = -65; x <= 65; ++x)
        for (int y = -65; y <= 65; ++y)
            if (x*x+y*y == 4225) p.push_back(geomlib_vec2_create((float)x, (float)y));
    check(verify(p, "cocircular points") == p.size()-2, "a circle has n-2 triangles");

    p.clear();
    for (int i = 0; i < 200; ++i)
        p.push_back(geomlib_vec2_create(i*0.1f, i*0.1f*0.3333f));
    verify(p, "nearly collinear points");

    geomlib_delaunay2d_result r = geomlib_delaunay2d_result_create();
    for (int i = 0; i < 200; ++i) p[(size_t)i].y = p[(size_t)i].x;
    check(geomlib_delaunay2d(p.data(), p.size(), &r) == GEOMLIB_MESH_SUCCESS &&
          r.triangle_count == 0, "collinear points give no triangles");
    geomlib_delaunay2d_result_free(&r);
    p[5].x = NAN;
    check(geomlib_delaunay2d(p.data(), p.size(), &r) == GEOMLIB_MESH_ERROR_INVALID,
          "a NaN is rejected");

    /* Quadratic time would take minutes here. */
    uint32_t s = 9;
    p.clear();
    for (int i = 0; i < 100000; ++i) {
        float x = unit(s), y = unit(s);
        p.push_back(geomlib_vec2_create(x, y));
    }
    check(geomlib_delaunay2d(p.data(), p.size(), &r) == GEOMLIB_MESH_SUCCESS &&
          r.triangle_count > 199900 && r.triangle_count < 200000, "100,000 points");
    geomlib_delaunay2d_result_free(&r);
}

int main(void)
{
    geomlib_vec2 square[4] = {{0,0},{1,0},{1,1},{0,1}};
    geomlib_delaunay2d_result r = geomlib_delaunay2d_result_create();
    int rc = geomlib_delaunay2d(square, 4, &r);
    std::printf("square rc=%d triangles=%zu\n", rc, r.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS && r.triangle_count == 2,
          "square triangulates into two triangles");
    geomlib_delaunay2d_result_free(&r);

    std::vector<geomlib_vec2> pts;
    for (int i = 0; i < 40; ++i) {
        float a = i*0.618033f*6.283185f;
        float rr = 0.3f + 0.7f*((i*11)%17)/16.0f;
        pts.push_back(geomlib_vec2_create(rr*cosf(a), rr*sinf(a)));
    }
    r = geomlib_delaunay2d_result_create();
    rc = geomlib_delaunay2d(pts.data(), pts.size(), &r);
    std::printf("random rc=%d triangles=%zu\n", rc, r.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS && r.triangle_count > 30,
          "random points produce a triangulation");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        bool empty = true;
        for (size_t t = 0; t < r.triangle_count && empty; ++t)
            for (size_t p = 0; p < pts.size(); ++p)
                if (!empty_circle(pts.data(), r, t, p)) { empty = false; break; }
        check(empty, "empty circumcircle property holds");
    }
    geomlib_delaunay2d_result_free(&r);
    test_exact();
    if (failures != 0) {
        std::printf("%d 2D Delaunay test(s) failed\n", failures);
        return 1;
    }
    std::printf("All 2D Delaunay tests passed\n");
    return 0;
}
