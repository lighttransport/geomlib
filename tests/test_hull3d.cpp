/*
 * Robust 3D convex hull tests: brute-force exact containment of every input
 * point, Euler characteristic 2, closed 2-manifold edge pairing, outward
 * winding, input-index mapping and degenerate inputs.
 */
#include <geomlib/geomlib_hull3d.h>
#include <geomlib/geomlib_predicates.h>
#include <geomlib/geomlib_random.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

static int failures = 0;
#define CHECK(cond, name)                                         \
    do {                                                          \
        if (!(cond)) { std::printf("FAIL %s\n", name); failures++; } \
    } while (0)

static int orient(const geomlib_vec3 &a, const geomlib_vec3 &b, const geomlib_vec3 &c,
                  const geomlib_vec3 &d)
{
    return geomlib_pred_orient3d(a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z, d.x, d.y, d.z);
}

static double volume(const geomlib_trimesh &m)
{
    double v = 0.0;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        const geomlib_vec3 &a = m.vertices[m.indices[3 * t]];
        const geomlib_vec3 &b = m.vertices[m.indices[3 * t + 1]];
        const geomlib_vec3 &c = m.vertices[m.indices[3 * t + 2]];
        v += ((double)a.x * ((double)b.y * c.z - (double)b.z * c.y) -
              (double)a.y * ((double)b.x * c.z - (double)b.z * c.x) +
              (double)a.z * ((double)b.x * c.y - (double)b.y * c.x)) / 6.0;
    }
    return v;
}

/* Verify a hull against its input; returns true if every invariant holds. */
static bool verify(const std::vector<geomlib_vec3> &pts, const geomlib_hull3d &h, const char *tag)
{
    const geomlib_trimesh &m = h.mesh;
    bool ok = m.triangle_count >= 4 && m.vertex_count >= 4;
    for (size_t i = 0; ok && i < m.vertex_count; ++i) {
        uint32_t s = h.input_index[i];
        const geomlib_vec3 &a = m.vertices[i], &b = pts[s];
        if (s >= pts.size() || a.x != b.x || a.y != b.y || a.z != b.z) ok = false;
    }
    CHECK(ok, "input index mapping");
    bool inside = true;
    for (size_t t = 0; t < m.triangle_count && inside; ++t) {
        const geomlib_vec3 &a = m.vertices[m.indices[3 * t]];
        const geomlib_vec3 &b = m.vertices[m.indices[3 * t + 1]];
        const geomlib_vec3 &c = m.vertices[m.indices[3 * t + 2]];
        for (const auto &p : pts)
            if (orient(a, b, c, p) > 0) { inside = false; break; }
    }
    CHECK(inside, "every point on or inside every face");
    /* each directed edge appears once and its reverse once */
    std::vector<std::pair<uint32_t, uint32_t>> e;
    for (size_t t = 0; t < m.triangle_count; ++t)
        for (int j = 0; j < 3; ++j)
            e.push_back({m.indices[3 * t + j], m.indices[3 * t + (j + 1) % 3]});
    std::sort(e.begin(), e.end());
    bool closed = std::adjacent_find(e.begin(), e.end()) == e.end();
    for (const auto &x : e)
        if (!std::binary_search(e.begin(), e.end(), std::make_pair(x.second, x.first))) closed = false;
    CHECK(closed, "closed consistently oriented 2-manifold");
    long V = (long)m.vertex_count, E = (long)e.size() / 2, F = (long)m.triangle_count;
    CHECK(V - E + F == 2, "Euler characteristic 2");
    double vol = volume(m);
    CHECK(vol > 0.0, "outward winding (positive volume)");
    std::printf("%s: n=%zu V=%ld E=%ld F=%ld vol=%.6f\n", tag, pts.size(), V, E, F, vol);
    return ok && inside && closed && V - E + F == 2 && vol > 0.0;
}

static void run(const std::vector<geomlib_vec3> &pts, const char *tag)
{
    geomlib_hull3d h;
    geomlib_hull3d_init(&h);
    int rc = geomlib_hull3d_compute(pts.data(), pts.size(), &h);
    CHECK(rc == GEOMLIB_HULL3D_SUCCESS, tag);
    CHECK(h.degeneracy == GEOMLIB_HULL3D_DEGEN_NONE, "non-degenerate flag");
    if (rc == GEOMLIB_HULL3D_SUCCESS) verify(pts, h, tag);
    geomlib_hull3d_free(&h);
}

int main(void)
{
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 42u, 7u);
    for (int trial = 0; trial < 5; ++trial) {
        std::vector<geomlib_vec3> pts;
        size_t n = 100 + 400 * (size_t)trial;
        for (size_t i = 0; i < n; ++i)
            pts.push_back(geomlib_vec3_create(geomlib_pcg32_nextf(&rng) * 2 - 1,
                                              geomlib_pcg32_nextf(&rng) * 2 - 1,
                                              geomlib_pcg32_nextf(&rng) * 2 - 1));
        run(pts, "random cube");
    }
    { /* points on a sphere: almost all are hull vertices */
        std::vector<geomlib_vec3> pts;
        for (int i = 0; i < 2000; ++i) {
            float z = geomlib_pcg32_nextf(&rng) * 2 - 1, t = geomlib_pcg32_nextf(&rng) * 6.2831853f;
            float r = std::sqrt(std::max(0.0f, 1 - z * z));
            pts.push_back(geomlib_vec3_create(r * std::cos(t), r * std::sin(t), z));
        }
        run(pts, "random sphere");
    }
    { /* integer grid: massive coplanarity, plus duplicates */
        std::vector<geomlib_vec3> pts;
        for (int x = 0; x < 6; ++x)
            for (int y = 0; y < 6; ++y)
                for (int z = 0; z < 6; ++z) pts.push_back(geomlib_vec3_create((float)x, (float)y, (float)z));
        for (int i = 0; i < 50; ++i) pts.push_back(pts[(size_t)i * 3]);
        geomlib_hull3d h;
        geomlib_hull3d_init(&h);
        CHECK(geomlib_hull3d_compute(pts.data(), pts.size(), &h) == GEOMLIB_HULL3D_SUCCESS, "grid hull");
        if (h.mesh.vertex_count) {
            verify(pts, h, "grid 6^3 + dups");
            CHECK(h.mesh.vertex_count == 8, "grid hull keeps only the 8 corners");
            CHECK(std::fabs(volume(h.mesh) - 125.0) < 1e-9, "grid hull volume 125");
        }
        geomlib_hull3d_free(&h);
    }
    { /* degenerate inputs */
        geomlib_hull3d h;
        geomlib_hull3d_init(&h);
        std::vector<geomlib_vec3> same(5, geomlib_vec3_create(1, 2, 3));
        CHECK(geomlib_hull3d_compute(same.data(), same.size(), &h) == GEOMLIB_HULL3D_ERROR_DEGENERATE &&
                  h.degeneracy == GEOMLIB_HULL3D_DEGEN_POINT, "coincident points");
        std::vector<geomlib_vec3> line;
        for (int i = 0; i < 6; ++i) line.push_back(geomlib_vec3_create((float)i, 2.0f * i, 3.0f * i));
        CHECK(geomlib_hull3d_compute(line.data(), line.size(), &h) == GEOMLIB_HULL3D_ERROR_DEGENERATE &&
                  h.degeneracy == GEOMLIB_HULL3D_DEGEN_COLLINEAR, "collinear points");
        std::vector<geomlib_vec3> plane;
        for (int i = 0; i < 30; ++i)
            plane.push_back(geomlib_vec3_create(geomlib_pcg32_nextf(&rng), geomlib_pcg32_nextf(&rng), 0.5f));
        CHECK(geomlib_hull3d_compute(plane.data(), plane.size(), &h) == GEOMLIB_HULL3D_ERROR_DEGENERATE &&
                  h.degeneracy == GEOMLIB_HULL3D_DEGEN_PLANAR && h.mesh.triangle_count == 0, "planar points");
        CHECK(geomlib_hull3d_compute(plane.data(), 3, &h) == GEOMLIB_HULL3D_ERROR_INVALID, "too few points");
        CHECK(geomlib_hull3d_compute(NULL, 10, &h) == GEOMLIB_HULL3D_ERROR_INVALID, "null points");
        geomlib_hull3d_free(&h);
    }
    { /* near-degenerate: a tetrahedron's face with many almost-coplanar points */
        std::vector<geomlib_vec3> pts = {geomlib_vec3_create(0, 0, 0), geomlib_vec3_create(1, 0, 0),
                                         geomlib_vec3_create(0, 1, 0), geomlib_vec3_create(0, 0, 1)};
        for (int i = 0; i < 500; ++i) {
            float u = geomlib_pcg32_nextf(&rng), v = geomlib_pcg32_nextf(&rng) * (1 - u);
            pts.push_back(geomlib_vec3_create(u, v, 1 - u - v)); /* rounded onto x+y+z=1 */
        }
        run(pts, "near-coplanar face");
    }
    std::printf("%s (%d failures)\n", failures ? "FAILED" : "ALL PASSED", failures);
    return failures ? 1 : 0;
}
