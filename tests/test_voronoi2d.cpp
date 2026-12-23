/*
 * Voronoi tests: cells tile the bounding box, vertices are equidistant to
 * their site and no closer to another site, and locate agrees with containment.
 */
#include <geomlib/geomlib_voronoi2d.h>

#include <cmath>
#include <cstdio>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static bool in_cell(const geomlib_voronoi2d &v, size_t i, geomlib_vec2 q)
{
    size_t a = v.offsets[i], b = v.offsets[i+1];
    if (b < a+3) return false;
    for (size_t n = a; n < b; ++n) {
        size_t m = (n+1 < b) ? n+1 : a;
        double ax=v.cells[n].x, ay=v.cells[n].y;
        double bx=v.cells[m].x, by=v.cells[m].y;
        double cross = (bx-ax)*((double)q.y-ay) - (by-ay)*((double)q.x-ax);
        if (cross < -1e-3) return false;
    }
    return true;
}

/* Area of cell i when the box is clipped by every other site. */
static double brute_area(const std::vector<geomlib_vec2> &s, size_t i, double size)
{
    std::vector<double> x = {0,size,size,0}, y = {0,0,size,size};
    for (size_t j = 0; j < s.size(); ++j) {
        std::vector<double> u, v;
        if (j == i) continue;
        double nx = (double)s[j].x-s[i].x, ny = (double)s[j].y-s[i].y;
        double mx = 0.5*((double)s[j].x+s[i].x), my = 0.5*((double)s[j].y+s[i].y);
        for (size_t a = 0; a < x.size(); ++a) {
            size_t b = (a+1)%x.size();
            double fa = nx*(x[a]-mx)+ny*(y[a]-my), fb = nx*(x[b]-mx)+ny*(y[b]-my);
            if (fa <= 0) { u.push_back(x[a]); v.push_back(y[a]); }
            if ((fa <= 0) != (fb <= 0)) {
                double t = fa/(fa-fb);
                u.push_back(x[a]+t*(x[b]-x[a])); v.push_back(y[a]+t*(y[b]-y[a]));
            }
        }
        x = u; y = v;
    }
    double area = 0.0;
    for (size_t a = 1; a+1 < x.size(); ++a)
        area += 0.5*((x[a]-x[0])*(y[a+1]-y[0])-(y[a]-y[0])*(x[a+1]-x[0]));
    return area;
}

static void test_random_sites(void)
{
    const float scales[3] = {1.0f, 1e-4f, 1e4f};
    for (int k = 0; k < 3; ++k) {
        uint32_t s = 5;
        std::vector<geomlib_vec2> p;
        auto next = [&]() { s = s*1664525u + 1013904223u; return (float)(s >> 8)/16777216.0f; };
        for (int i = 0; i < 400; ++i) {
            float x = next(), y = next();
            p.push_back(geomlib_vec2_create(x*scales[k], y*scales[k]));
        }
        geomlib_vec2 lo = geomlib_vec2_create(0,0), hi = geomlib_vec2_create(scales[k],scales[k]);
        geomlib_voronoi2d v = geomlib_voronoi2d_create();
        int rc = geomlib_compute_voronoi2d(p.data(), p.size(), lo, hi, &v);
        double box = (double)scales[k]*scales[k], sum = 0.0, worst = 0.0;
        check(rc == GEOMLIB_MESH_SUCCESS && v.site_count == p.size(), "random sites build");
        if (rc != GEOMLIB_MESH_SUCCESS) continue;
        for (size_t i = 0; i < v.site_count; ++i) {
            double a = geomlib_voronoi2d_cell_area(&v, i), b = brute_area(p, i, scales[k]);
            sum += a;
            worst = std::fmax(worst, std::fabs(a-b)/b);
        }
        std::printf("random sites x%g: area/box=%.8f worst cell %.1e\n", scales[k], sum/box, worst);
        check(std::fabs(sum/box-1.0) < 1e-5, "random cells tile the box");
        check(worst < 1e-5, "a clip by all other sites gives the same cells");
        int bad = 0;
        for (int i = 0; i < 500; ++i) {
            float x = next(), y = next();
            geomlib_vec2 q = geomlib_vec2_create(x*scales[k], y*scales[k]);
            size_t at = geomlib_voronoi2d_locate(&v, q);
            double d = std::hypot((double)q.x-v.sites[at].x, (double)q.y-v.sites[at].y);
            for (size_t j = 0; j < v.site_count; ++j)
                if (std::hypot((double)q.x-v.sites[j].x, (double)q.y-v.sites[j].y) < d*(1-1e-9)) bad++;
        }
        check(bad == 0, "locate finds the nearest site");
        geomlib_voronoi2d_free(&v);
    }

    /* Collinear and repeated sites. */
    geomlib_vec2 line[5] = {{0.7f,0.7f},{0.1f,0.1f},{0.4f,0.4f},{0.1f,0.1f},{0.9f,0.9f}};
    geomlib_voronoi2d v = geomlib_voronoi2d_create();
    int rc = geomlib_compute_voronoi2d(line, 5, geomlib_vec2_create(0,0),
                                       geomlib_vec2_create(1,1), &v);
    double sum = 0.0;
    for (size_t i = 0; i < v.site_count; ++i) sum += geomlib_voronoi2d_cell_area(&v, i);
    check(rc == GEOMLIB_MESH_SUCCESS && v.site_count == 4 && std::fabs(sum-1.0) < 1e-5,
          "collinear sites tile the box");
    geomlib_voronoi2d_free(&v);
}

int main(void)
{
    std::vector<geomlib_vec2> pts;
    for (int gy = 0; gy < 5; ++gy)
        for (int gx = 0; gx < 5; ++gx)
            pts.push_back(geomlib_vec2_create(
                0.15f + 0.18f*gx, 0.15f + 0.18f*gy));
    geomlib_vec2 bmin = geomlib_vec2_create(0.0f, 0.0f);
    geomlib_vec2 bmax = geomlib_vec2_create(1.0f, 1.0f);

    geomlib_voronoi2d v = geomlib_voronoi2d_create();
    int rc = geomlib_compute_voronoi2d(pts.data(), pts.size(), bmin, bmax, &v);
    std::printf("voronoi rc=%d sites=%zu vertices=%zu\n",
                rc, v.site_count, v.vertex_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "voronoi builds");
    if (rc != GEOMLIB_MESH_SUCCESS) return 1;
    check(v.site_count == pts.size(), "one cell per site");

    double area = 0.0;
    for (size_t i = 0; i < v.site_count; ++i) area += geomlib_voronoi2d_cell_area(&v, i);
    std::printf("voronoi total area=%.6f (box=1)\n", area);
    check(std::fabs(area-1.0) < 1e-3, "cells tile the bounding box");

    int bad = 0, mismatch = 0, tested = 0;
    for (size_t i = 0; i < v.site_count; ++i) {
        size_t a = v.offsets[i], b = v.offsets[i+1];
        for (size_t n = a; n < b; ++n) {
            geomlib_vec2 p = v.cells[n];
            double dself = std::hypot((double)p.x-v.sites[i].x,
                                      (double)p.y-v.sites[i].y);
            for (size_t j = 0; j < v.site_count; ++j) {
                if (j == i) continue;
                double dj = std::hypot((double)p.x-v.sites[j].x,
                                       (double)p.y-v.sites[j].y);
                if (dj < dself-2e-3) bad++;
            }
        }
    }
    for (int k = 0; k < 400; ++k) {
        geomlib_vec2 q = geomlib_vec2_create(
            ((k*37)%101)/100.0f, ((k*73)%97)/100.0f);
        size_t near = geomlib_voronoi2d_locate(&v, q);
        int contained = -1;
        for (size_t i = 0; i < v.site_count; ++i)
            if (in_cell(v, i, q)) { contained = (int)i; break; }
        if (contained >= 0) { tested++; if ((size_t)contained != near) mismatch++; }
    }
    std::printf("voronoi vertex violations=%d locate mismatches=%d/%d\n",
                bad, mismatch, tested);
    check(bad == 0, "cell vertices are nearest to their own site");
    check(mismatch == 0, "locate agrees with cell containment");

    geomlib_voronoi2d_free(&v);
    test_random_sites();
    if (failures != 0) {
        std::printf("%d voronoi test(s) failed\n", failures);
        return 1;
    }
    std::printf("All Voronoi tests passed\n");
    return 0;
}
