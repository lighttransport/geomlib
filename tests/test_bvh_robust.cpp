/* BVH robustness: scale-independent ray hits and exact closest points. */
#include <geomlib/geomlib.h>
extern "C" {
#include "../src/geomlib_closest_internal.h"
}
#include <math.h>
#include <stdio.h>
#include <float.h>
#include <initializer_list>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

int main() {
    /* At a shared vertex several triangles attain zero. A hint must
     * not override the original traversal's first hit. */
    {
        geomlib_trimesh m;
        geomlib_create_sphere(&m, 1.0f, 8, 4);
        geomlib_bvh bvh;
        CHECK(geomlib_bvh_build(&bvh, &m, GEOMLIB_BVH_QUALITY_MEDIUM) == 0);
        for (size_t i = 0; i < m.triangle_count; ++i) {
            geomlib_vec3 q = m.vertices[m.indices[3 * i]], c, h;
            uint32_t prim, hint = (uint32_t)i;
            CHECK(geomlib_bvh_closest_point(&bvh, q, &c, NULL, &prim));
            CHECK(geomlib_bvh_project_hint(&bvh, q, &h, &hint));
            CHECK(prim == hint && c.x == h.x && c.y == h.y && c.z == h.z);
        }
        geomlib_bvh_free(&bvh);
        geomlib_trimesh_free(&m);
    }
    /* Tiny geometry (1e-4 units) and a short, unnormalized ray direction:
     * the old absolute parallel test (|a| < 1e-8) rejected every hit. */
    for (float s : {1e-4f, 1.0f, 1e4f}) {
        geomlib_trimesh m;
        geomlib_create_sphere(&m, s, 64, 32);
        geomlib_bvh bvh;
        CHECK(geomlib_bvh_build(&bvh, &m, GEOMLIB_BVH_QUALITY_MEDIUM) == 0);
        geomlib_pcg32 rng;
        geomlib_pcg32_init(&rng, 9u, 2u);
        int hits = 0, n = 2000, bad_cp = 0;
        for (int i = 0; i < n; ++i) {
            geomlib_vec3 o = geomlib_vec3_mul(geomlib_sample_sphere_uniform(&rng), 3.0f * s);
            geomlib_vec3 t = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 0.5f * s);
            geomlib_ray r;
            r.origin = o;
            r.direction = geomlib_vec3_mul(geomlib_vec3_sub(t, o), 1e-3f); /* short */
            r.t_min = 0.0f;
            r.t_max = 1e30f;
            geomlib_ray_hit h;
            if (geomlib_bvh_trace_ray(&bvh, &r, &h)) {
                ++hits;
                /* Hit point lies on the sphere (within tessellation error). */
                float rad = geomlib_vec3_length(h.position);
                if (fabsf(rad - s) > 0.01f * s) ++bad_cp;
            }
            /* Closest point equals brute force over all triangles. */
            if (i < 200) {
                geomlib_vec3 q = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 2.0f * s), c;
                float d = 0.0f, best = INFINITY;
                uint32_t prim;
                CHECK(geomlib_bvh_closest_point(&bvh, q, &c, &d, &prim));
                for (uint32_t hint : {prim, (uint32_t)i, UINT32_MAX}) {
                    geomlib_vec3 hinted;
                    CHECK(geomlib_bvh_project_hint(&bvh, q, &hinted, &hint));
                    CHECK(hint == prim && hinted.x == c.x && hinted.y == c.y && hinted.z == c.z);
                }
                for (size_t k = 0; k < m.triangle_count; ++k) {
                    const uint32_t *tri = &m.indices[3 * k];
                    geomlib_vec3 p = geomlib_closest_point_triangle(q, m.vertices[tri[0]], m.vertices[tri[1]],
                                                                    m.vertices[tri[2]]);
                    float e = geomlib_vec3_length(geomlib_vec3_sub(p, q));
                    if (e < best) best = e;
                }
                if (fabsf(d - best) > 1e-5f * s) ++bad_cp;
            }
        }
        printf("scale %g: hits %d/%d, mismatches %d\n", s, hits, n, bad_cp);
        CHECK(hits == n); /* every ray aims inside the sphere */
        CHECK(bad_cp == 0);
        geomlib_bvh_free(&bvh);
        geomlib_trimesh_free(&m);
    }
    /* Needle triangles: the float Voronoi determinants cancel on long thin
     * triangles, so compare against an independent double reference. */
    {
        struct D3 { double x, y, z; };
        auto dsub = [](D3 a, D3 b) { return D3{a.x - b.x, a.y - b.y, a.z - b.z}; };
        auto dadd = [](D3 a, D3 b) { return D3{a.x + b.x, a.y + b.y, a.z + b.z}; };
        auto dmul = [](D3 a, double s) { return D3{a.x * s, a.y * s, a.z * s}; };
        auto ddot = [](D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; };
        auto dist = [&](D3 a, D3 b) { return sqrt(ddot(dsub(a, b), dsub(a, b))); };
        auto toD = [](geomlib_vec3 v) { return D3{v.x, v.y, v.z}; };
        auto ref_triangle = [&](D3 p, D3 a, D3 b, D3 c) {
            /* Independent long-double explicit projection onto all three edges
             * and the face plane; avoids the Voronoi determinant cancellation. */
            long double A[3] = {a.x, a.y, a.z}, B[3] = {b.x, b.y, b.z}, C[3] = {c.x, c.y, c.z};
            long double P[3] = {p.x, p.y, p.z};
            auto ldot = [](const long double *u, const long double *v) {
                return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
            };
            long double best = 1e300L, qx = A[0], qy = A[1], qz = A[2];
            auto consider = [&](long double x, long double y, long double z) {
                long double dx = P[0] - x, dy = P[1] - y, dz = P[2] - z;
                long double dd = dx * dx + dy * dy + dz * dz;
                if (dd < best) { best = dd; qx = x; qy = y; qz = z; }
            };
            consider(A[0], A[1], A[2]);
            consider(B[0], B[1], B[2]);
            consider(C[0], C[1], C[2]);
            long double E[3][3] = {{A[0], A[1], A[2]}, {B[0], B[1], B[2]}, {C[0], C[1], C[2]}};
            for (int i = 0; i < 3; ++i) {
                long double u[3] = {E[(i + 1) % 3][0] - E[i][0],
                                    E[(i + 1) % 3][1] - E[i][1],
                                    E[(i + 1) % 3][2] - E[i][2]};
                long double uu = ldot(u, u);
                long double t = uu > 0 ? ldot((const long double[3]){P[0] - E[i][0], P[1] - E[i][1], P[2] - E[i][2]}, u) / uu : 0;
                if (t < 0) t = 0;
                if (t > 1) t = 1;
                consider(E[i][0] + t * u[0], E[i][1] + t * u[1], E[i][2] + t * u[2]);
            }
            long double ab[3] = {B[0] - A[0], B[1] - A[1], B[2] - A[2]};
            long double ac[3] = {C[0] - A[0], C[1] - A[1], C[2] - A[2]};
            long double ap[3] = {P[0] - A[0], P[1] - A[1], P[2] - A[2]};
            long double d00 = ldot(ab, ab), d01 = ldot(ab, ac), d11 = ldot(ac, ac);
            long double d20 = ldot(ap, ab), d21 = ldot(ap, ac);
            long double den = d00 * d11 - d01 * d01;
            if (den > 0) {
                long double v = (d11 * d20 - d01 * d21) / den;
                long double w = (d00 * d21 - d01 * d20) / den;
                if (v >= 0 && w >= 0 && v + w <= 1)
                    consider(A[0] + ab[0] * v + ac[0] * w,
                             A[1] + ab[1] * v + ac[1] * w,
                             A[2] + ab[2] * v + ac[2] * w);
            }
            return D3{(double)qx, (double)qy, (double)qz};
        };
        double sizes[] = {10.0, 1000.0, 100000.0};
        double widths[] = {0.01, 0.001, 1e-5};
        for (double L : sizes) for (double W : widths) {
            geomlib_trimesh m;
            geomlib_trimesh_init(&m, 16, 16);
            geomlib_vec3 a = {0, 0, 0}, b = {(float)L, 0, 0}, c = {(float)L, (float)W, 0};
            geomlib_vec3 d = {0, (float)W, 0}, e = {(float)(L * 0.5), (float)(-W), 0};
            geomlib_trimesh_add_vertex(&m, a, NULL, NULL);
            geomlib_trimesh_add_vertex(&m, b, NULL, NULL);
            geomlib_trimesh_add_vertex(&m, c, NULL, NULL);
            geomlib_trimesh_add_vertex(&m, d, NULL, NULL);
            geomlib_trimesh_add_vertex(&m, e, NULL, NULL);
            geomlib_trimesh_add_triangle(&m, 0, 1, 2);
            geomlib_trimesh_add_triangle(&m, 0, 2, 3);
            geomlib_trimesh_add_triangle(&m, 0, 1, 4);
            geomlib_bvh bvh;
            CHECK(geomlib_bvh_build(&bvh, &m, GEOMLIB_BVH_QUALITY_MEDIUM) == 0);
            D3 v[5] = {toD(a), toD(b), toD(c), toD(d), toD(e)};
            int tris[3][3] = {{0, 1, 2}, {0, 2, 3}, {0, 1, 4}};
            /* Float vertex coordinates quantize the triangle itself by ~eps*L;
             * allow that representation scale plus double-kernel rounding. */
            double tol = 64.0 * L * FLT_EPSILON;
            int bad = 0;
            for (int i = 0; i < 120; ++i) {
                double qx = ((double)i / 119.0) * L;
                double qy[] = {0.0, W * 0.5, W * 1.01, -W * 0.25};
                double qz[] = {0.0, W * 0.37, -W * 0.13};
                for (int iy = 0; iy < 4; ++iy) for (int iz = 0; iz < 3; ++iz) {
                    geomlib_vec3 q = {(float)qx, (float)qy[iy], (float)qz[iz]};
                    D3 p = toD(q);
                    double best = 1e300;
                    for (int t = 0; t < 3; ++t)
                        best = fmin(best, dist(p, ref_triangle(p, v[tris[t][0]], v[tris[t][1]], v[tris[t][2]])));
                    geomlib_vec3 cp;
                    float dout = 0.0f;
                    CHECK(geomlib_bvh_closest_point(&bvh, q, &cp, &dout, NULL));
                    double dbvh = dist(p, toD(cp));
                    if (fabs(dbvh - best) > tol) ++bad;
                    if (fabs((double)dout - dbvh) > 1e-6 * (1.0 + dbvh)) ++bad;
                }
            }
            CHECK(bad == 0);
            geomlib_bvh_free(&bvh);
            geomlib_trimesh_free(&m);
        }
    }
    if (g_fail) { fprintf(stderr, "%d failures\n", g_fail); return 1; }
    printf("test_bvh_robust: all passed\n");
    return 0;
}
