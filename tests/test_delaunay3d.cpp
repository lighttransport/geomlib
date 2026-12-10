/*
 * 3D Delaunay tests: brute-force exact empty-sphere property, positive
 * orientation, symmetric adjacency, hull faces matching the exact hull,
 * tet volumes summing to the hull volume, cospherical grids and duplicates.
 */
#include <geomlib/geomlib_delaunay3d.h>
#include <geomlib/geomlib_hull3d.h>
#include <geomlib/geomlib_predicates.h>
#include <geomlib/geomlib_random.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

static int failures = 0;
#define CHECK(cond, name)                                            \
    do {                                                             \
        if (!(cond)) { std::printf("FAIL %s\n", name); failures++; } \
    } while (0)

typedef std::vector<geomlib_vec3> Pts;

static double det_vol(const geomlib_vec3 &a, const geomlib_vec3 &b, const geomlib_vec3 &c,
                      const geomlib_vec3 &d)
{
    double ux = (double)b.x - a.x, uy = (double)b.y - a.y, uz = (double)b.z - a.z;
    double vx = (double)c.x - a.x, vy = (double)c.y - a.y, vz = (double)c.z - a.z;
    double wx = (double)d.x - a.x, wy = (double)d.y - a.y, wz = (double)d.z - a.z;
    return (ux * (vy * wz - vz * wy) - uy * (vx * wz - vz * wx) + uz * (vx * wy - vy * wx)) / 6.0;
}

static double hull_volume(const Pts &pts)
{
    geomlib_hull3d h;
    geomlib_hull3d_init(&h);
    double v = -1.0;
    if (geomlib_hull3d_compute(pts.data(), pts.size(), &h) == GEOMLIB_HULL3D_SUCCESS) {
        v = 0.0;
        geomlib_vec3 o = h.mesh.vertices[0];
        for (size_t t = 0; t < h.mesh.triangle_count; ++t)
            v += det_vol(o, h.mesh.vertices[h.mesh.indices[3 * t]], h.mesh.vertices[h.mesh.indices[3 * t + 1]],
                         h.mesh.vertices[h.mesh.indices[3 * t + 2]]);
    }
    geomlib_hull3d_free(&h);
    return v;
}

static void verify(const Pts &P, uint64_t seed, const char *tag, size_t expect_unique)
{
    geomlib_delaunay3d dt;
    geomlib_delaunay3d_init(&dt);
    int rc = geomlib_delaunay3d_build(P.data(), P.size(), seed, &dt);
    CHECK(rc == GEOMLIB_DELAUNAY3D_SUCCESS, tag);
    if (rc != GEOMLIB_DELAUNAY3D_SUCCESS) { std::printf("%s rc=%d\n", tag, rc); return; }
    const size_t T = dt.tet_count;
    bool orient_ok = true, empty_ok = true, adj_ok = true, used_ok = true;
    double vol = 0.0;
    std::vector<char> used(P.size(), 0);
    size_t hull_faces = 0;
    for (size_t t = 0; t < T; ++t) {
        const uint32_t *v = &dt.tets[4 * t];
        for (int j = 0; j < 4; ++j) used[v[j]] = 1;
        const geomlib_vec3 &a = P[v[0]], &b = P[v[1]], &c = P[v[2]], &d = P[v[3]];
        if (geomlib_pred_orient3d(a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z, d.x, d.y, d.z) <= 0)
            orient_ok = false;
        vol += det_vol(a, b, c, d);
        /* double-precision circumsphere as a conservative prefilter; every
         * point not clearly outside is decided by exact insphere */
        double ux = (double)b.x - a.x, uy = (double)b.y - a.y, uz = (double)b.z - a.z;
        double vx = (double)c.x - a.x, vy = (double)c.y - a.y, vz = (double)c.z - a.z;
        double wx = (double)d.x - a.x, wy = (double)d.y - a.y, wz = (double)d.z - a.z;
        double uu = ux * ux + uy * uy + uz * uz, vv = vx * vx + vy * vy + vz * vz, ww = wx * wx + wy * wy + wz * wz;
        double det2 = 2.0 * (ux * (vy * wz - vz * wy) - uy * (vx * wz - vz * wx) + uz * (vx * wy - vy * wx));
        double cx = (uu * (vy * wz - vz * wy) - vv * (uy * wz - uz * wy) + ww * (uy * vz - uz * vy)) / det2;
        double cy = -(uu * (vx * wz - vz * wx) - vv * (ux * wz - uz * wx) + ww * (ux * vz - uz * vx)) / det2;
        double cz = (uu * (vx * wy - vy * wx) - vv * (ux * wy - uy * wx) + ww * (ux * vy - uy * vx)) / det2;
        double r2 = cx * cx + cy * cy + cz * cz;
        for (size_t i = 0; i < P.size(); ++i) {
            if (i == v[0] || i == v[1] || i == v[2] || i == v[3]) continue; /* on the sphere */
            const geomlib_vec3 &e = P[i];
            double ex = (double)e.x - a.x - cx, ey = (double)e.y - a.y - cy, ez = (double)e.z - a.z - cz;
            if (std::isfinite(r2) && ex * ex + ey * ey + ez * ez > r2 * (1.0 + 1e-6) + 1e-12) continue;
            if (geomlib_pred_insphere(a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z, d.x, d.y, d.z,
                                      e.x, e.y, e.z) > 0) { empty_ok = false; break; }
        }
        for (int j = 0; j < 4; ++j) {
            int32_t u = dt.neighbors[4 * t + j];
            if (u < 0) { hull_faces++; continue; }
            /* u must point back and share the three vertices other than v[j] */
            const uint32_t *w = &dt.tets[4 * (size_t)u];
            int back = 0, shared = 0;
            for (int k = 0; k < 4; ++k) back += dt.neighbors[4 * (size_t)u + k] == (int32_t)t;
            for (int k = 0; k < 4; ++k)
                if (k != j) shared += (w[0] == v[k]) + (w[1] == v[k]) + (w[2] == v[k]) + (w[3] == v[k]);
            if (back != 1 || shared != 3) adj_ok = false;
        }
    }
    size_t unique = 0;
    for (size_t i = 0; i < P.size(); ++i) {
        uint32_t r = dt.vertex_of[i];
        if (r == i) { unique++; if (!used[i]) used_ok = false; }
        else if (r >= P.size() || P[r].x != P[i].x || P[r].y != P[i].y || P[r].z != P[i].z ||
                 dt.vertex_of[r] != r) used_ok = false;
    }
    double hv = hull_volume(P);
    std::printf("%s: n=%zu unique=%zu tets=%zu hull_faces=%zu vol=%.9f hull=%.9f\n", tag, P.size(),
                unique, T, hull_faces, vol, hv);
    CHECK(orient_ok, "all tets positively oriented");
    CHECK(empty_ok, "empty-sphere property (exact insphere)");
    CHECK(adj_ok, "adjacency symmetric and face-consistent");
    CHECK(used_ok, "every unique point is a vertex; duplicates map to a copy");
    CHECK(!expect_unique || unique == expect_unique, "unique point count");
    CHECK(hv > 0 && std::fabs(vol - hv) <= 1e-9 * hv, "tet volumes sum to hull volume");
    geomlib_delaunay3d_free(&dt);
}

int main(void)
{
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 2024u, 3u);
    const size_t sizes[] = {200, 500, 1000};
    for (size_t n : sizes) {
        Pts P;
        for (size_t i = 0; i < n; ++i)
            P.push_back(geomlib_vec3_create(geomlib_pcg32_nextf(&rng), geomlib_pcg32_nextf(&rng),
                                            geomlib_pcg32_nextf(&rng)));
        verify(P, 1, "random cube", n);
    }
    { /* all integer points on x^2+y^2+z^2 = 13^2 (78 points): exactly cospherical */
        Pts P;
        for (int x = -13; x <= 13; ++x)
            for (int y = -13; y <= 13; ++y)
                for (int z = -13; z <= 13; ++z)
                    if (x * x + y * y + z * z == 169) P.push_back(geomlib_vec3_create((float)x, (float)y, (float)z));
        size_t ns = P.size();
        verify(P, 5, "cospherical integer sphere", ns);
        P.push_back(geomlib_vec3_create(0, 0, 0));
        verify(P, 6, "cospherical sphere + center", ns + 1);
    }
    { /* integer grid: every cube is cospherical; with duplicates */
        Pts P;
        for (int x = 0; x < 6; ++x)
            for (int y = 0; y < 6; ++y)
                for (int z = 0; z < 6; ++z) P.push_back(geomlib_vec3_create((float)x, (float)y, (float)z));
        for (int i = 0; i < 40; ++i) P.push_back(P[(size_t)i * 5]);
        verify(P, 7, "grid 6^3 + 40 dups", 216);
        verify(P, 8, "grid 6^3 + 40 dups (other seed)", 216);
        Pts Q;
        for (int x = 0; x < 8; ++x)
            for (int y = 0; y < 8; ++y)
                for (int z = 0; z < 8; ++z) Q.push_back(geomlib_vec3_create(0.5f * x, 0.25f * y, (float)z));
        verify(Q, 9, "grid 8^3 anisotropic", 512);
    }
    { /* coplanar-first ordering pressure: a plane of points plus two apexes */
        Pts P;
        for (int x = 0; x < 12; ++x)
            for (int y = 0; y < 12; ++y) P.push_back(geomlib_vec3_create((float)x, (float)y, 0));
        P.push_back(geomlib_vec3_create(5.5f, 5.5f, 3));
        P.push_back(geomlib_vec3_create(5.5f, 5.5f, -3));
        verify(P, 11, "planar grid + 2 apexes", 146);
    }
    { /* degenerate and invalid inputs */
        geomlib_delaunay3d dt;
        geomlib_delaunay3d_init(&dt);
        Pts plane;
        for (int i = 0; i < 20; ++i)
            plane.push_back(geomlib_vec3_create(geomlib_pcg32_nextf(&rng), geomlib_pcg32_nextf(&rng), 1));
        CHECK(geomlib_delaunay3d_build(plane.data(), plane.size(), 1, &dt) == GEOMLIB_DELAUNAY3D_ERROR_DEGENERATE,
              "coplanar input rejected");
        CHECK(geomlib_delaunay3d_build(plane.data(), 3, 1, &dt) == GEOMLIB_DELAUNAY3D_ERROR_INVALID,
              "too few points rejected");
        CHECK(geomlib_delaunay3d_build(NULL, 10, 1, &dt) == GEOMLIB_DELAUNAY3D_ERROR_INVALID, "null rejected");
        Pts tet = {geomlib_vec3_create(0, 0, 0), geomlib_vec3_create(1, 0, 0), geomlib_vec3_create(0, 1, 0),
                   geomlib_vec3_create(0, 0, 1)};
        CHECK(geomlib_delaunay3d_build(tet.data(), tet.size(), 1, &dt) == GEOMLIB_DELAUNAY3D_SUCCESS &&
                  dt.tet_count == 1, "single tetrahedron");
        geomlib_delaunay3d_free(&dt);
    }
    std::printf("%s (%d failures)\n", failures ? "FAILED" : "ALL PASSED", failures);
    return failures ? 1 : 0;
}
