/* Continuous collision detection tests: analytic TOIs, randomized dense
 * time-sampling (no misses), degenerate cases, mesh-mesh and conservative
 * advancement. */
#include <geomlib/geomlib_ccd.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <vector>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

typedef geomlib_vec3d v3;
static v3 V(double x, double y, double z) { v3 r = {x, y, z}; return r; }
static v3 add(v3 a, v3 b) { return V(a.x + b.x, a.y + b.y, a.z + b.z); }
static v3 sub(v3 a, v3 b) { return V(a.x - b.x, a.y - b.y, a.z - b.z); }
static v3 scl(v3 a, double s) { return V(a.x * s, a.y * s, a.z * s); }
static double dot(v3 a, v3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static double len(v3 a) { return sqrt(dot(a, a)); }
static v3 lerp(v3 a, v3 b, double t) { return add(a, scl(sub(b, a), t)); }
static double rnd() { return rand() / (double)RAND_MAX; }
static v3 rv(double s) { return V((rnd() * 2 - 1) * s, (rnd() * 2 - 1) * s, (rnd() * 2 - 1) * s); }

/* ---- reference distances ---- */
static double pt_seg(v3 p, v3 a, v3 b) {
    v3 d = sub(b, a);
    double dd = dot(d, d), t = dd > 0 ? dot(sub(p, a), d) / dd : 0;
    t = t < 0 ? 0 : (t > 1 ? 1 : t);
    return len(sub(p, add(a, scl(d, t))));
}
static double pt_tri(v3 p, v3 a, v3 b, v3 c) {
    v3 ab = sub(b, a), ac = sub(c, a), ap = sub(p, a);
    double d00 = dot(ab, ab), d01 = dot(ab, ac), d11 = dot(ac, ac);
    double d20 = dot(ap, ab), d21 = dot(ap, ac), den = d00 * d11 - d01 * d01;
    double best = fmin(pt_seg(p, a, b), fmin(pt_seg(p, b, c), pt_seg(p, c, a)));
    if (den > 1e-18) {
        double v = (d11 * d20 - d01 * d21) / den, w = (d00 * d21 - d01 * d20) / den;
        if (v >= 0 && w >= 0 && v + w <= 1) best = fmin(best, len(sub(p, add(a, add(scl(ab, v), scl(ac, w))))));
    }
    return best;
}
static double seg_seg(v3 a0, v3 a1, v3 b0, v3 b1) {
    double best = fmin(fmin(pt_seg(a0, b0, b1), pt_seg(a1, b0, b1)), fmin(pt_seg(b0, a0, a1), pt_seg(b1, a0, a1)));
    v3 d1 = sub(a1, a0), d2 = sub(b1, b0), r = sub(a0, b0);
    double a = dot(d1, d1), e = dot(d2, d2), b = dot(d1, d2), c = dot(d1, r), f = dot(d2, r);
    double den = a * e - b * b;
    if (den > 1e-14 * a * e) {
        double s = (b * f - c * e) / den, t = (a * f - b * c) / den;
        if (s >= 0 && s <= 1 && t >= 0 && t <= 1) best = fmin(best, len(sub(add(a0, scl(d1, s)), add(b0, scl(d2, t)))));
    }
    return best;
}
static double dist_at(const v3 x0[4], const v3 x1[4], int ee, double t) {
    v3 x[4];
    for (int i = 0; i < 4; ++i) x[i] = lerp(x0[i], x1[i], t);
    return ee ? seg_seg(x[0], x[1], x[2], x[3]) : pt_tri(x[0], x[1], x[2], x[3]);
}

static geomlib_ccd_options opts(double thickness) {
    geomlib_ccd_options o;
    geomlib_ccd_options_default(&o);
    o.thickness = thickness;
    return o;
}

static void test_analytic() {
    geomlib_ccd_options o = opts(0.0);
    double toi = -1;
    /* point falling through a triangle in z = 0 */
    v3 x0[4] = {V(0.2, 0.2, 1), V(0, 0, 0), V(1, 0, 0), V(0, 1, 0)};
    v3 x1[4] = {V(0.2, 0.2, -1), V(0, 0, 0), V(1, 0, 0), V(0, 1, 0)};
    CHECK(geomlib_ccd_vertex_face(x0, x1, &o, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.5 && toi >= 0.5 - 1e-5);
    /* with thickness: contact when z = 0.1 */
    geomlib_ccd_options ot = opts(0.1);
    CHECK(geomlib_ccd_vertex_face(x0, x1, &ot, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.45 && toi >= 0.45 - 1e-5);
    /* triangle rising to meet a static point at z = 0.5: t = 0.25 */
    v3 y0[4] = {V(0.3, 0.3, 0.5), V(0, 0, 0), V(1, 0, 0), V(0, 1, 0)};
    v3 y1[4] = {V(0.3, 0.3, 0.5), V(0, 0, 2), V(1, 0, 2), V(0, 1, 2)};
    CHECK(geomlib_ccd_vertex_face(y0, y1, &o, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.25 && toi >= 0.25 - 1e-5);
    /* miss: passes outside the triangle */
    x0[0] = V(0.8, 0.8, 1); x1[0] = V(0.8, 0.8, -1);
    CHECK(geomlib_ccd_vertex_face(x0, x1, &o, &toi) == GEOMLIB_CCD_NO_HIT);
    /* initial contact */
    x0[0] = V(0.2, 0.2, 0); x1[0] = V(0.2, 0.2, 1);
    CHECK(geomlib_ccd_vertex_face(x0, x1, &o, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi == 0.0);

    /* crossing edges: A along x at z: 1 -> -1, B along y at z = 0 */
    v3 e0[4] = {V(-1, 0.1, 1), V(1, 0.1, 1), V(0.2, -1, 0), V(0.2, 1, 0)};
    v3 e1[4] = {V(-1, 0.1, -1), V(1, 0.1, -1), V(0.2, -1, 0), V(0.2, 1, 0)};
    CHECK(geomlib_ccd_edge_edge(e0, e1, &o, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.5 && toi >= 0.5 - 1e-5);
    CHECK(geomlib_ccd_edge_edge(e0, e1, &ot, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.45 && toi >= 0.45 - 1e-5);
    /* rotating edge sweeping past: A spins in z=0 plane? use offset miss */
    e1[0] = V(-1, 0.1, -1); e1[1] = V(1, 0.1, -1);
    e0[2] = V(3, -1, 0); e0[3] = V(3, 1, 0);
    e1[2] = V(3, -1, 0); e1[3] = V(3, 1, 0);
    CHECK(geomlib_ccd_edge_edge(e0, e1, &o, &toi) == GEOMLIB_CCD_NO_HIT);
}

static void test_degenerate() {
    geomlib_ccd_options o = opts(0.0);
    double toi = -1;
    /* parallel coplanar edges approaching inside their common plane: the
     * coplanarity cubic vanishes identically. Contact at y = 0: t = 0.5. */
    v3 a0[4] = {V(0, 1, 0), V(1, 1, 0), V(0.5, 0, 0), V(2, 0, 0)};
    v3 a1[4] = {V(0, -1, 0), V(1, -1, 0), V(0.5, 0, 0), V(2, 0, 0)};
    CHECK(geomlib_ccd_edge_edge(a0, a1, &o, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.5 && toi >= 0.5 - 1e-5);
    /* parallel edges in different planes, static: never touch */
    v3 b0[4] = {V(0, 0, 1), V(1, 0, 1), V(0, 0, 0), V(1, 0, 0)};
    CHECK(geomlib_ccd_edge_edge(b0, b0, &o, &toi) == GEOMLIB_CCD_NO_HIT);
    /* parallel edges sliding along each other with a gap */
    v3 b1[4] = {V(5, 0, 1), V(6, 0, 1), V(0, 0, 0), V(1, 0, 0)};
    CHECK(geomlib_ccd_edge_edge(b0, b1, &o, &toi) == GEOMLIB_CCD_NO_HIT);
    /* point sliding inside the plane of a static triangle, outside it */
    v3 c0[4] = {V(-1, -1, 0), V(0, 0, 0), V(1, 0, 0), V(0, 1, 0)};
    v3 c1[4] = {V(-1, 3, 0), V(0, 0, 0), V(1, 0, 0), V(0, 1, 0)};
    CHECK(geomlib_ccd_vertex_face(c0, c1, &o, &toi) == GEOMLIB_CCD_NO_HIT);
    /* point sliding in-plane into the triangle: enters at x=-1+... use path
     * y = 0.25 from x = -1 to x = 1; enters at x = 0 -> t = 0.5 */
    c0[0] = V(-1, 0.25, 0); c1[0] = V(1, 0.25, 0);
    CHECK(geomlib_ccd_vertex_face(c0, c1, &o, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.5 && toi >= 0.5 - 1e-5);
    /* degenerate (zero-area) triangle: point passing through its segment */
    v3 d0[4] = {V(0.5, 0, 1), V(0, 0, 0), V(1, 0, 0), V(0.5, 0, 0)};
    v3 d1[4] = {V(0.5, 0, -1), V(0, 0, 0), V(1, 0, 0), V(0.5, 0, 0)};
    CHECK(geomlib_ccd_vertex_face(d0, d1, &o, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.5 && toi >= 0.5 - 1e-5);
    /* degenerate edge (zero length) = point vs edge */
    v3 f0[4] = {V(0.3, 1, 0), V(0.3, 1, 0), V(0, 0, 0), V(1, 0, 0)};
    v3 f1[4] = {V(0.3, -1, 0), V(0.3, -1, 0), V(0, 0, 0), V(1, 0, 0)};
    CHECK(geomlib_ccd_edge_edge(f0, f1, &o, &toi) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.5 && toi >= 0.5 - 1e-5);
    /* static everything */
    CHECK(geomlib_ccd_vertex_face(c0, c0, &o, &toi) == GEOMLIB_CCD_NO_HIT);
    /* coplanarity intervals of a degenerate cubic cover [0,1] */
    double iv[4][2];
    int n = geomlib_ccd_coplanarity_intervals(a0, a1, 1e-6, iv, 4);
    CHECK(n == 1 && iv[0][0] == 0.0 && iv[0][1] == 1.0);
    n = geomlib_ccd_coplanarity_intervals(b0, b1, 1e-6, iv, 4);
    CHECK(n >= 1);
}

/* Earliest time of dist <= thr via dense sampling (+bisection refine). */
static double sample_first(const v3 x0[4], const v3 x1[4], int ee, double thr, int N) {
    double prev = 0.0;
    if (dist_at(x0, x1, ee, 0.0) <= thr) return 0.0;
    for (int i = 1; i <= N; ++i) {
        double t = (double)i / N;
        if (dist_at(x0, x1, ee, t) <= thr) {
            double lo = prev, hi = t;
            for (int k = 0; k < 60; ++k) {
                double m = 0.5 * (lo + hi);
                if (dist_at(x0, x1, ee, m) <= thr) hi = m; else lo = m;
            }
            return hi;
        }
        prev = t;
    }
    return 2.0;
}

static void test_random() {
    srand(42);
    int hits = 0, total = 0;
    for (int ee = 0; ee < 2; ++ee)
        for (int trial = 0; trial < 400; ++trial) {
            v3 x0[4], x1[4];
            for (int i = 0; i < 4; ++i) {
                x0[i] = rv(1.0);
                x1[i] = add(x0[i], rv(1.0));
            }
            /* bias toward hits: move the first primitive through the second */
            if (trial % 2 == 0) {
                v3 c = scl(add(add(x0[1], x0[2]), x0[3]), 1.0 / 3.0);
                v3 sh = sub(c, x0[0]);
                for (int i = 0; i < (ee ? 2 : 1); ++i) {
                    x0[i] = sub(x0[i], scl(sh, 0.3 + rnd()));
                    x1[i] = add(x0[i], scl(sh, 2.0 + rnd()));
                }
            }
            double thick = (trial % 3 == 0) ? 0.0 : 0.02 + 0.05 * rnd();
            geomlib_ccd_options o = opts(thick);
            double toi = 2.0;
            int r = ee ? geomlib_ccd_edge_edge(x0, x1, &o, &toi) : geomlib_ccd_vertex_face(x0, x1, &o, &toi);
            CHECK(r >= 0);
            /* ground truth by dense sampling; for zero thickness use a tiny
             * threshold (true crossings pass through it). */
            double thr = thick > 0 ? thick : 1e-9;
            double ts = sample_first(x0, x1, ee, thr, 4000);
            ++total;
            if (ts <= 1.0) {
                ++hits;
                if (r != GEOMLIB_CCD_HIT) {
                    fprintf(stderr, "  miss ee=%d trial=%d ts=%g thick=%g\n", ee, trial, ts, thick);
                    CHECK(0);
                } else if (!(toi <= ts + 1e-6)) {
                    fprintf(stderr, "  late ee=%d trial=%d toi=%.9g ts=%.9g\n", ee, trial, toi, ts);
                    CHECK(0);
                }
            }
            if (r == GEOMLIB_CCD_HIT) {
                /* not wildly early: within sqrt(3)*thickness (cube vs ball)
                 * plus the resolution at the reported time */
                double d = dist_at(x0, x1, ee, toi);
                if (!(d <= sqrt(3.0) * thick + 1e-4)) {
                    fprintf(stderr, "  early ee=%d trial=%d toi=%g d=%g thick=%g\n", ee, trial, toi, d, thick);
                    CHECK(0);
                }
            }
        }
    CHECK(hits > 100);
    printf("  random: %d/%d sampled hits\n", hits, total);
}

/* ---- mesh-mesh ---- */
static void cube(std::vector<v3> &v, std::vector<uint32_t> &t, v3 c, double h) {
    uint32_t base = (uint32_t)v.size();
    for (int i = 0; i < 8; ++i) v.push_back(V(c.x + ((i & 1) ? h : -h), c.y + ((i & 2) ? h : -h), c.z + ((i & 4) ? h : -h)));
    static const uint32_t f[12][3] = {{0, 2, 1}, {1, 2, 3}, {4, 5, 6}, {5, 7, 6}, {0, 1, 4}, {1, 5, 4},
                                      {2, 6, 3}, {3, 6, 7}, {0, 4, 2}, {2, 4, 6}, {1, 3, 5}, {3, 7, 5}};
    for (auto &x : f) for (int k = 0; k < 3; ++k) t.push_back(base + x[k]);
}

static void test_mesh() {
    std::vector<v3> a0, a1, b;
    std::vector<uint32_t> ta, tb;
    cube(a0, ta, V(0.1, 0.2, 1.5), 0.5); /* bottom at z = 1 */
    for (auto &p : a0) a1.push_back(add(p, V(0, 0, -2)));
    b = {V(-2, -2, 0), V(2, -2, 0), V(2, 2, 0), V(-2, 2, 0)};
    tb = {0, 1, 2, 0, 2, 3};
    geomlib_ccd_options o = opts(0.0);
    geomlib_ccd_mesh_hit h;
    int r = geomlib_ccd_mesh_mesh(a0.data(), a1.data(), a0.size(), ta.data(), ta.size() / 3, b.data(), b.data(),
                                  b.size(), tb.data(), tb.size() / 3, &o, &h);
    CHECK(r == GEOMLIB_CCD_HIT);
    CHECK(h.toi <= 0.5 && h.toi >= 0.5 - 1e-5);
    /* thickness 0.05 */
    geomlib_ccd_options ot = opts(0.05);
    r = geomlib_ccd_mesh_mesh(a0.data(), a1.data(), a0.size(), ta.data(), ta.size() / 3, b.data(), b.data(),
                              b.size(), tb.data(), tb.size() / 3, &ot, &h);
    CHECK(r == GEOMLIB_CCD_HIT);
    CHECK(h.toi <= 0.475 && h.toi >= 0.475 - 1e-5);
    /* cube moving sideways above the plane: no hit */
    a1.clear();
    for (auto &p : a0) a1.push_back(add(p, V(1, 0, -0.5)));
    r = geomlib_ccd_mesh_mesh(a0.data(), a1.data(), a0.size(), ta.data(), ta.size() / 3, b.data(), b.data(),
                              b.size(), tb.data(), tb.size() / 3, &o, &h);
    CHECK(r == GEOMLIB_CCD_NO_HIT);
    /* edge-edge dominated: cube B rotated 45deg about z, A rotated about x,
     * edges cross. Two cubes approaching along x with edge-on orientation. */
    std::vector<v3> c0, c1, d;
    std::vector<uint32_t> tc, td;
    cube(c0, tc, V(0, 0, 0), 0.5);
    cube(d, td, V(0, 0, 0), 0.5);
    double s = sqrt(0.5);
    for (auto &p : c0) p = V(s * (p.x - p.y) - 2.0, s * (p.x + p.y), p.z);   /* edge along z at x = -2 + 0.707 */
    for (auto &p : d) p = V(s * (p.x - p.z) + 2.0, p.y, s * (p.x + p.z));    /* edge along y at x = 2 - 0.707 */
    for (auto &p : c0) c1.push_back(add(p, V(4, 0, 0)));
    r = geomlib_ccd_mesh_mesh(c0.data(), c1.data(), c0.size(), tc.data(), tc.size() / 3, d.data(), d.data(), d.size(),
                              td.data(), td.size() / 3, &o, &h);
    double expect;
    expect = (4.0 - sqrt(2.0)) / 4.0;
    CHECK(r == GEOMLIB_CCD_HIT);
    CHECK(h.toi <= expect + 1e-9 && h.toi >= expect - 1e-5);
    CHECK(h.type == GEOMLIB_CCD_EE || h.toi <= expect);
}

/* ---- conservative advancement ---- */
static void test_ca() {
    geomlib_gjk_shape s, box;
    geomlib_quat id = {1, 0, 0, 0};
    geomlib_gjk_shape_sphere(&s, 0.5);
    geomlib_gjk_shape_box(&box, V(1, 1, 1));
    geomlib_gjk_shape_set_pose(&s, id, V(-3, 0.3, 0));
    geomlib_ccd_motion ms = {V(4, 0, 0), V(0, 0, 0)};
    geomlib_ccd_options o = opts(0.0);
    double toi = -1;
    geomlib_gjk_result c;
    CHECK(geomlib_ccd_conservative_advancement(&s, &ms, &box, NULL, &o, &toi, &c) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.375 && toi >= 0.375 - 1e-5);
    /* moving away */
    ms.linear = V(-4, 0, 0);
    CHECK(geomlib_ccd_conservative_advancement(&s, &ms, &box, NULL, &o, &toi, &c) == GEOMLIB_CCD_NO_HIT);
    /* too short */
    ms.linear = V(1, 0, 0);
    CHECK(geomlib_ccd_conservative_advancement(&s, &ms, &box, NULL, &o, &toi, &c) == GEOMLIB_CCD_NO_HIT);
    /* spinning rod sweeps into a static sphere */
    geomlib_gjk_shape rod, ball;
    geomlib_gjk_shape_box(&rod, V(2, 0.1, 0.1));
    geomlib_gjk_shape_sphere(&ball, 0.2);
    geomlib_gjk_shape_set_pose(&ball, id, V(0, 1.5, 0));
    geomlib_ccd_motion mr = {V(0, 0, 0), V(0, 0, M_PI / 2)};
    CHECK(geomlib_ccd_conservative_advancement(&rod, &mr, &ball, NULL, &o, &toi, &c) == GEOMLIB_CCD_HIT);
    /* dense sampling: no contact strictly before toi; contact shortly after */
    double first = 2.0;
    for (int i = 0; i <= 20000; ++i) {
        double t = i / 20000.0;
        geomlib_gjk_shape r2;
        geomlib_gjk_result g;
        geomlib_ccd_shape_at(&rod, &mr, t, &r2);
        geomlib_gjk_distance(&r2, &ball, &g);
        if (g.intersecting) { first = t; break; }
    }
    CHECK(first <= 1.0);
    CHECK(toi <= first);
    CHECK(c.distance <= 1e-5);
    /* thickness */
    geomlib_ccd_options ot = opts(0.1);
    ms.linear = V(4, 0, 0);
    CHECK(geomlib_ccd_conservative_advancement(&s, &ms, &box, NULL, &ot, &toi, &c) == GEOMLIB_CCD_HIT);
    CHECK(toi <= 0.35 && toi >= 0.35 - 1e-5);
    /* initially overlapping */
    geomlib_gjk_shape_set_pose(&s, id, V(0.5, 0, 0));
    CHECK(geomlib_ccd_conservative_advancement(&s, &ms, &box, NULL, &o, &toi, &c) == GEOMLIB_CCD_HIT);
    CHECK(toi == 0.0);
}

int main() {
    test_analytic();
    test_degenerate();
    test_random();
    test_mesh();
    test_ca();
    if (g_fail) { fprintf(stderr, "test_ccd: %d failures\n", g_fail); return 1; }
    printf("test_ccd: all passed\n");
    return 0;
}
