/* Regression: closest point on triangle vs dense brute-force sampling. */
#include <geomlib/geomlib.h>
#include <math.h>
#include <stdio.h>
#include <float.h>

static float d(geomlib_vec3 a, geomlib_vec3 b) { return geomlib_vec3_length(geomlib_vec3_sub(a, b)); }

int main() {
    int fail = 0;
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 3u, 5u);
    /* Reported case: query above the interior of a face. */
    {
        geomlib_vec3 a = {-1, -0.5f, -0.4f}, b = {1, -0.5f, -0.4f}, c = {1, -0.5f, 0.4f};
        geomlib_vec3 q = {-0.375f, -0.333f, -0.15f};
        geomlib_vec3 p = geomlib_closest_point_triangle(q, a, b, c);
        if (fabsf(d(p, q) - 0.167f) > 1e-3f) { fprintf(stderr, "face case %g\n", d(p, q)); ++fail; }
    }
    for (int it = 0; it < 2000; ++it) {
        geomlib_vec3 v[3], q;
        for (int k = 0; k < 3; ++k) v[k] = geomlib_sample_sphere_volume(&rng);
        q = geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 2.0f);
        geomlib_vec3 p = geomlib_closest_point_triangle(q, v[0], v[1], v[2]);
        float best = 1e30f;
        const int N = 200;
        for (int i = 0; i <= N; ++i)
            for (int j = 0; i + j <= N; ++j) {
                float s = (float)i / N, t = (float)j / N;
                geomlib_vec3 x = geomlib_vec3_add(v[0], geomlib_vec3_add(
                    geomlib_vec3_mul(geomlib_vec3_sub(v[1], v[0]), s),
                    geomlib_vec3_mul(geomlib_vec3_sub(v[2], v[0]), t)));
                float e = d(x, q);
                if (e < best) best = e;
            }
        /* Result must not be farther than the best sample, nor (much) nearer
         * than the true minimum, which is within one grid step of it. */
        if (d(p, q) > best + 1e-4f || d(p, q) < best - 0.02f) { ++fail; if (fail < 5) fprintf(stderr, "it %d got %g brute %g\n", it, d(p, q), best); }
    }
    /* Needle triangles (aspect ratio 1e3..1e7): float Voronoi determinants
     * cancel, so compare against an independent double reference. */
    {
        struct D3 { double x, y, z; };
        auto dsub = [](D3 a, D3 b) { return D3{a.x - b.x, a.y - b.y, a.z - b.z}; };
        auto dadd = [](D3 a, D3 b) { return D3{a.x + b.x, a.y + b.y, a.z + b.z}; };
        auto dmul = [](D3 a, double s) { return D3{a.x * s, a.y * s, a.z * s}; };
        auto ddot = [](D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; };
        auto dist = [&](D3 a, D3 b) { return sqrt(ddot(dsub(a, b), dsub(a, b))); };
        auto toD = [](geomlib_vec3 v) { return D3{v.x, v.y, v.z}; };
        auto ref = [&](D3 p, D3 a, D3 b, D3 c) {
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
                long double bp[3] = {P[0] - E[i][0], P[1] - E[i][1], P[2] - E[i][2]};
                long double t = uu > 0 ? ldot(bp, u) / uu : 0;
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
            geomlib_vec3 a = {0, 0, 0}, b = {(float)L, 0, 0}, c = {(float)L, (float)W, 0};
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
                    geomlib_vec3 p = geomlib_closest_point_triangle(q, a, b, c);
                    double truth = dist(toD(q), ref(toD(q), toD(a), toD(b), toD(c)));
                    if (fabs((double)dist(toD(q), toD(p)) - truth) > tol) ++bad;
                }
            }
            if (bad) { fprintf(stderr, "needle L=%g W=%g: %d failures\n", L, W, bad); fail += bad; }
        }
    }
    if (fail) { fprintf(stderr, "%d failures\n", fail); return 1; }
    printf("test_closest_point_triangle: all passed\n");
    return 0;
}
