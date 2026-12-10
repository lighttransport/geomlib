/* GJK / EPA / box manifold tests against analytic and brute-force values. */
#include <geomlib/geomlib_gjk.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <vector>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)
#define NEAR(a, b, tol) do { double a_ = (a), b_ = (b); if (!(fabs(a_ - b_) <= (tol))) { \
    fprintf(stderr, "FAIL %s:%d %s=%.12g vs %s=%.12g\n", __FILE__, __LINE__, #a, a_, #b, b_); ++g_fail; } } while (0)

static geomlib_vec3d V(double x, double y, double z) { geomlib_vec3d r = {x, y, z}; return r; }
static geomlib_vec3d sub(geomlib_vec3d a, geomlib_vec3d b) { return V(a.x - b.x, a.y - b.y, a.z - b.z); }
static double dot(geomlib_vec3d a, geomlib_vec3d b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static double len(geomlib_vec3d a) { return sqrt(dot(a, a)); }
static double rnd() { return rand() / (double)RAND_MAX; }

static geomlib_quat axis_angle(double x, double y, double z, double ang) {
    double l = sqrt(x * x + y * y + z * z), s = sin(ang / 2);
    geomlib_quat q = {cos(ang / 2), x / l * s, y / l * s, z / l * s};
    return q;
}

/* Witness consistency for separated results. */
static void check_witness(const geomlib_gjk_result &r) {
    if (r.distance > 1e-9) {
        NEAR(len(sub(r.point_b, r.point_a)), r.distance, 1e-7);
        geomlib_vec3d d = sub(r.point_b, r.point_a);
        NEAR(dot(d, r.normal), r.distance, 1e-7);
    }
}

static void test_spheres() {
    geomlib_gjk_shape a, b;
    geomlib_gjk_result r;
    geomlib_gjk_shape_sphere(&a, 1.0);
    geomlib_gjk_shape_sphere(&b, 0.5);
    geomlib_quat id = {1, 0, 0, 0};
    geomlib_gjk_shape_set_pose(&a, id, V(0, 0, 0));
    geomlib_gjk_shape_set_pose(&b, id, V(3, 4, 0));
    CHECK(geomlib_gjk_distance(&a, &b, &r) == GEOMLIB_GJK_SUCCESS);
    NEAR(r.distance, 3.5, 1e-9);
    NEAR(r.normal.x, 0.6, 1e-9);
    NEAR(r.point_a.x, 0.6, 1e-9);
    check_witness(r);
    CHECK(!geomlib_gjk_intersect(&a, &b));
    /* overlap through margins only */
    geomlib_gjk_shape_set_pose(&b, id, V(1.2, 0, 0));
    CHECK(geomlib_gjk_penetration(&a, &b, &r) == GEOMLIB_GJK_SUCCESS);
    CHECK(r.intersecting);
    NEAR(r.depth, 0.3, 1e-9);
    NEAR(r.normal.x, 1.0, 1e-9);
    /* concentric */
    geomlib_gjk_shape_set_pose(&b, id, V(0, 0, 0));
    CHECK(geomlib_gjk_penetration(&a, &b, &r) == GEOMLIB_GJK_SUCCESS);
    NEAR(r.depth, 1.5, 1e-9);
}

static void test_boxes() {
    geomlib_gjk_shape a, b;
    geomlib_gjk_result r;
    geomlib_gjk_shape_box(&a, V(1, 1, 1));
    geomlib_gjk_shape_box(&b, V(0.5, 0.5, 0.5));
    geomlib_quat id = {1, 0, 0, 0};
    /* face-face along x */
    geomlib_gjk_shape_set_pose(&b, id, V(3, 0.2, -0.1));
    CHECK(geomlib_gjk_distance(&a, &b, &r) == GEOMLIB_GJK_SUCCESS);
    NEAR(r.distance, 1.5, 1e-9);
    check_witness(r);
    /* corner-corner diagonal */
    geomlib_gjk_shape_set_pose(&b, id, V(3, 3, 3));
    geomlib_gjk_distance(&a, &b, &r);
    NEAR(r.distance, sqrt(3.0) * 1.5, 1e-9);
    check_witness(r);
    /* rotated B: 45deg about z, vertex points to -x; centre at x=3 */
    geomlib_gjk_shape_set_pose(&b, axis_angle(0, 0, 1, M_PI / 4), V(3, 0, 0));
    geomlib_gjk_distance(&a, &b, &r);
    NEAR(r.distance, 2.0 - 0.5 * sqrt(2.0), 1e-9);
    check_witness(r);
    /* EPA: overlap along x by 0.25 (b centre at 1.25: min x 0.75) */
    geomlib_gjk_shape_set_pose(&b, id, V(1.25, 0.1, 0.0));
    CHECK(geomlib_gjk_penetration(&a, &b, &r) == GEOMLIB_GJK_SUCCESS);
    CHECK(r.intersecting);
    NEAR(r.depth, 0.25, 1e-8);
    NEAR(r.normal.x, 1.0, 1e-8);
    NEAR(r.point_a.x - r.point_b.x, 0.25, 1e-8);
    /* EPA on deeper overlap along z */
    geomlib_gjk_shape_set_pose(&b, id, V(0.1, -0.2, -0.9));
    geomlib_gjk_penetration(&a, &b, &r);
    NEAR(r.depth, 0.6, 1e-8);
    NEAR(r.normal.z, -1.0, 1e-8);
    /* rotated overlap: B rotated 45 about z, vertex penetrates by 0.1 */
    geomlib_gjk_shape_set_pose(&b, axis_angle(0, 0, 1, M_PI / 4), V(1.0 + 0.5 * sqrt(2.0) - 0.1, 0, 0));
    geomlib_gjk_penetration(&a, &b, &r);
    NEAR(r.depth, 0.1, 1e-8);
    /* Moving B by depth*normal must give a touching pair. */
    {
        geomlib_gjk_shape c = b;
        c.pos.x += r.normal.x * (r.depth + 1e-6);
        c.pos.y += r.normal.y * (r.depth + 1e-6);
        c.pos.z += r.normal.z * (r.depth + 1e-6);
        geomlib_gjk_result r2;
        geomlib_gjk_distance(&a, &c, &r2);
        CHECK(!r2.intersecting);
        CHECK(r2.distance < 1e-5);
    }
}

static void test_capsules() {
    geomlib_gjk_shape a, b, s;
    geomlib_gjk_result r;
    geomlib_quat id = {1, 0, 0, 0};
    geomlib_gjk_shape_capsule(&a, V(0, 0, -1), V(0, 0, 1), 0.25);
    geomlib_gjk_shape_capsule(&b, V(-1, 0, 0), V(1, 0, 0), 0.5);
    /* crossing capsules: distance between axes 2 along y */
    geomlib_gjk_shape_set_pose(&b, id, V(0, 2, 0.3));
    geomlib_gjk_distance(&a, &b, &r);
    NEAR(r.distance, 2.0 - 0.75, 1e-9);
    check_witness(r);
    /* parallel capsule end-to-end */
    geomlib_gjk_shape_set_pose(&b, axis_angle(0, 1, 0, M_PI / 2), V(0, 0, 3));
    geomlib_gjk_distance(&a, &b, &r);
    NEAR(r.distance, 3.0 - 1.0 - 1.0 - 0.75, 1e-9);
    /* capsule vs sphere near middle */
    geomlib_gjk_shape_sphere(&s, 0.5);
    geomlib_gjk_shape_set_pose(&s, id, V(2, 1, 0.5));
    geomlib_gjk_distance(&a, &s, &r);
    NEAR(r.distance, sqrt(5.0) - 0.75, 1e-9);
    /* overlapping core segments (crossing axes): depth = rA + rB */
    geomlib_gjk_shape_set_pose(&b, id, V(0, 0, 0));
    geomlib_gjk_penetration(&a, &b, &r);
    NEAR(r.depth, 0.75, 1e-8);
    /* capsule vs box */
    geomlib_gjk_shape box;
    geomlib_gjk_shape_box(&box, V(1, 1, 1));
    geomlib_gjk_shape_set_pose(&box, id, V(0, 3, 0));
    geomlib_gjk_distance(&a, &box, &r);
    NEAR(r.distance, 2.0 - 0.25, 1e-9);
}

/* ---- brute force distance from origin to conv(D) ---- */
static double pt_tri(geomlib_vec3d p, geomlib_vec3d a, geomlib_vec3d b, geomlib_vec3d c) {
    geomlib_vec3d ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
    double d00 = dot(ab, ab), d01 = dot(ab, ac), d11 = dot(ac, ac);
    double d20 = dot(ap, ab), d21 = dot(ap, ac), den = d00 * d11 - d01 * d01;
    double best = 1e300;
    if (den > 1e-14) {
        double v = (d11 * d20 - d01 * d21) / den, w = (d00 * d21 - d01 * d20) / den;
        if (v >= 0 && w >= 0 && v + w <= 1) {
            geomlib_vec3d q = V(a.x + ab.x * v + ac.x * w, a.y + ab.y * v + ac.y * w, a.z + ab.z * v + ac.z * w);
            best = len(sub(p, q));
        }
    }
    geomlib_vec3d e[3][2] = {{a, b}, {b, c}, {c, a}};
    for (int i = 0; i < 3; ++i) {
        geomlib_vec3d d = sub(e[i][1], e[i][0]);
        double dd = dot(d, d), t = dd > 0 ? dot(sub(p, e[i][0]), d) / dd : 0;
        t = t < 0 ? 0 : (t > 1 ? 1 : t);
        geomlib_vec3d q = V(e[i][0].x + d.x * t, e[i][0].y + d.y * t, e[i][0].z + d.z * t);
        double l = len(sub(p, q));
        if (l < best) best = l;
    }
    return best;
}

static void test_random_polytopes() {
    srand(1234);
    int checked = 0;
    for (int trial = 0; trial < 60; ++trial) {
        std::vector<geomlib_vec3d> P(7), Q(6);
        for (auto &p : P) p = V(rnd() * 2 - 1, rnd() * 2 - 1, rnd() * 2 - 1);
        for (auto &q : Q) q = V(rnd() * 1.5 - 0.75, rnd() * 1.5 - 0.75, rnd() * 1.5 - 0.75);
        geomlib_gjk_shape a, b;
        geomlib_gjk_shape_points(&a, P.data(), P.size());
        geomlib_gjk_shape_points(&b, Q.data(), Q.size());
        geomlib_gjk_shape_set_pose(&a, axis_angle(rnd(), rnd(), rnd() + 0.1, rnd() * 6), V(0, 0, 0));
        double off = 0.5 + 3.0 * rnd();
        geomlib_gjk_shape_set_pose(&b, axis_angle(rnd() + 0.1, rnd(), rnd(), rnd() * 6),
                                   V(off * (rnd() - 0.5) * 2, off, off * (rnd() - 0.5)));
        /* world points and Minkowski difference */
        std::vector<geomlib_vec3d> D;
        std::vector<geomlib_vec3d> WP, WQ;
        for (auto &p : P) {
            const double *R = a.rot;
            WP.push_back(V(R[0] * p.x + R[1] * p.y + R[2] * p.z + a.pos.x, R[3] * p.x + R[4] * p.y + R[5] * p.z + a.pos.y,
                           R[6] * p.x + R[7] * p.y + R[8] * p.z + a.pos.z));
        }
        for (auto &p : Q) {
            const double *R = b.rot;
            WQ.push_back(V(R[0] * p.x + R[1] * p.y + R[2] * p.z + b.pos.x, R[3] * p.x + R[4] * p.y + R[5] * p.z + b.pos.y,
                           R[6] * p.x + R[7] * p.y + R[8] * p.z + b.pos.z));
        }
        for (auto &p : WP)
            for (auto &q : WQ) D.push_back(sub(p, q));
        geomlib_gjk_result r;
        CHECK(geomlib_gjk_penetration(&a, &b, &r) == GEOMLIB_GJK_SUCCESS);
        if (r.intersecting) {
            /* depth: min over directions of support - verify translation separates */
            geomlib_gjk_shape c = b;
            c.pos.x += r.normal.x * (r.depth + 1e-7);
            c.pos.y += r.normal.y * (r.depth + 1e-7);
            c.pos.z += r.normal.z * (r.depth + 1e-7);
            geomlib_gjk_result r2;
            geomlib_gjk_distance(&a, &c, &r2);
            CHECK(!r2.intersecting && r2.distance < 1e-5);
            /* the face normal's support gap equals depth: no shallower axis
             * among sampled directions */
            for (int k = 0; k < 200; ++k) {
                geomlib_vec3d d = V(rnd() - 0.5, rnd() - 0.5, rnd() - 0.5);
                double l = len(d);
                d = V(d.x / l, d.y / l, d.z / l);
                double mx = -1e300;
                for (auto &w : D) mx = fmax(mx, dot(w, d));
                CHECK(mx >= r.depth - 1e-7);
            }
            continue;
        }
        double best = 1e300;
        size_t n = D.size();
        for (size_t i = 0; i < n; ++i)
            for (size_t j = i + 1; j < n; ++j)
                for (size_t k = j + 1; k < n; ++k) best = fmin(best, pt_tri(V(0, 0, 0), D[i], D[j], D[k]));
        NEAR(r.distance, best, 1e-7);
        check_witness(r);
        ++checked;
    }
    CHECK(checked > 20);
}

static void test_manifold() {
    geomlib_gjk_shape a, b;
    geomlib_gjk_contact c[4];
    geomlib_quat id = {1, 0, 0, 0};
    geomlib_gjk_shape_box(&a, V(2, 2, 0.5));
    geomlib_gjk_shape_box(&b, V(0.5, 0.5, 0.5));
    /* box resting on a slab, sunk by 0.01 */
    geomlib_gjk_shape_set_pose(&b, id, V(0.3, -0.2, 0.99));
    int n = geomlib_gjk_box_manifold(&a, &b, 1e-4, c);
    CHECK(n == 4);
    for (int i = 0; i < n; ++i) {
        NEAR(c[i].depth, 0.01, 1e-8);
        NEAR(c[i].normal.z, 1.0, 1e-8);
        NEAR(c[i].point.z, 0.495, 1e-8);
        CHECK(fabs(fabs(c[i].point.x - 0.3) - 0.5) < 1e-8 && fabs(fabs(c[i].point.y + 0.2) - 0.5) < 1e-8);
    }
    /* rotated 45 degrees about z: still a face contact with 4 points */
    geomlib_gjk_shape_set_pose(&b, axis_angle(0, 0, 1, M_PI / 4), V(0, 0, 0.98));
    n = geomlib_gjk_box_manifold(&a, &b, 1e-4, c);
    CHECK(n == 4);
    for (int i = 0; i < n; ++i) NEAR(c[i].depth, 0.02, 1e-8);
    /* edge hanging over the slab border: clipped polygon */
    geomlib_gjk_shape_set_pose(&b, id, V(2.0, 0, 0.99));
    n = geomlib_gjk_box_manifold(&a, &b, 1e-4, c);
    CHECK(n == 4);
    for (int i = 0; i < n; ++i) CHECK(c[i].point.x <= 2.0 + 1e-9 && c[i].point.x >= 1.5 - 1e-9);
    /* separated far: no contacts */
    geomlib_gjk_shape_set_pose(&b, id, V(0, 0, 3));
    CHECK(geomlib_gjk_box_manifold(&a, &b, 1e-3, c) == 0);
}

int main() {
    test_spheres();
    test_boxes();
    test_capsules();
    test_random_polytopes();
    test_manifold();
    if (g_fail) { fprintf(stderr, "test_gjk: %d failures\n", g_fail); return 1; }
    printf("test_gjk: all passed\n");
    return 0;
}
