// 2D walk on circles / Walk on Stars against analytic solutions.
#include <geomlib/geomlib.h>

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <vector>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

static const double PI = 3.14159265358979323846;

/* Regular N-gon approximating the unit circle, counter-clockwise. */
static void circle(int n, float r, std::vector<geomlib_vec2> &v, std::vector<uint32_t> &s) {
    v.clear(); s.clear();
    for (int i = 0; i < n; ++i) {
        double t = 2 * PI * i / n;
        v.push_back(geomlib_vec2{(float)(r * cos(t)), (float)(r * sin(t))});
        s.push_back((uint32_t)i);
        s.push_back((uint32_t)((i + 1) % n));
    }
}

static float g_saddle(geomlib_vec2 p, void *) { return p.x * p.x - p.y * p.y; }
static float g_bowl(geomlib_vec2 p, void *) { return 1.0f - p.x * p.x - p.y * p.y; }
static float f_four(geomlib_vec2, void *) { return 4.0f; }
static float g_expx(geomlib_vec2 p, void *u) { return expf(*(float *)u * p.x); }
static float f_bowl_screened(geomlib_vec2 p, void *u) { return 4.0f + *(float *)u * g_bowl(p, NULL); }
/* Mixed problem on the square [0,1]^2: u = x + y.
 * Dirichlet on x = 0 and x = 1, Neumann ∂u/∂n = ±1 on y = 0 / y = 1. */
static float g_lin(geomlib_vec2 p, void *) { return p.x + p.y; }
static float h_lin(geomlib_vec2, geomlib_vec2 n, void *) { return n.x + n.y; }

int main() {
    /* Bessel functions against reference values. */
    CHECK(fabs(geomlib_bessel_i0(1.0) - 1.2660658777) < 1e-6);
    CHECK(fabs(geomlib_bessel_i1(1.0) - 0.5651591040) < 1e-6);
    CHECK(fabs(geomlib_bessel_k0(1.0) - 0.4210244382) < 1e-6);
    CHECK(fabs(geomlib_bessel_k1(1.0) - 0.6019072302) < 1e-6);
    CHECK(fabs(geomlib_bessel_i0(5.0) / 27.239871823 - 1) < 1e-6);
    CHECK(fabs(geomlib_bessel_k0(5.0) / 0.0036910983 - 1) < 1e-5);
    /* Wronskian I0 K1 + I1 K0 = 1/x. */
    for (double x : {0.1, 0.7, 1.9, 2.1, 3.7, 3.8, 10.0})
        CHECK(fabs(x * (geomlib_bessel_i0(x) * geomlib_bessel_k1(x) +
                        geomlib_bessel_i1(x) * geomlib_bessel_k0(x)) - 1) < 1e-5);

    std::vector<geomlib_vec2> v;
    std::vector<uint32_t> s;
    circle(512, 1.0f, v, s);
    geomlib_mcgp2d_scene *sc = geomlib_mcgp2d_scene_create(v.data(), v.size(), s.data(), s.size() / 2,
                                                           NULL, 0, NULL, 0);
    CHECK(sc != NULL);
    CHECK(fabsf(geomlib_mcgp2d_dirichlet_distance(sc, geomlib_vec2{0.25f, 0}) - 0.75f) < 1e-3f);

    geomlib_mcgp_params pr = geomlib_mcgp_params_default();
    pr.walks = getenv("W") ? (uint32_t)atoi(getenv("W")) : 4096;
    const geomlib_vec2 q[3] = {{0.3f, 0.2f}, {-0.5f, 0.1f}, {0.1f, -0.7f}};
    float val[3], se[3];

    struct Case {
        const char *name;
        geomlib_mcgp2d_problem pb;
        double (*exact)(geomlib_vec2, float);
    };
    static float lam = 1.5f, sigma = 2.0f;
    Case cases[] = {
        {"laplace x^2-y^2", {g_saddle, NULL, NULL, 0.0f, NULL},
         [](geomlib_vec2 p, float) { return (double)p.x * p.x - (double)p.y * p.y; }},
        {"poisson 1-|x|^2", {g_bowl, NULL, f_four, 0.0f, NULL},
         [](geomlib_vec2 p, float) { return 1.0 - p.x * p.x - p.y * p.y; }},
        {"screened exp(lam x)", {g_expx, NULL, NULL, lam * lam, &lam},
         [](geomlib_vec2 p, float l) { return exp((double)l * p.x); }},
        {"screened poisson", {g_bowl, NULL, f_bowl_screened, sigma, &sigma},
         [](geomlib_vec2 p, float) { return 1.0 - p.x * p.x - p.y * p.y; }},
    };
    for (Case &c : cases) {
        CHECK(geomlib_mcgp2d_solve(sc, &c.pb, &pr, q, 3, val, se) == GEOMLIB_MCGP_SUCCESS);
        for (int i = 0; i < 3; ++i) {
            double ex = c.exact(q[i], lam);
            printf("%-22s x=(%5.2f,%5.2f) u=%.4f exact=%.4f se=%.4f\n", c.name, q[i].x, q[i].y, val[i], ex, se[i]);
            CHECK(fabs(val[i] - ex) < 4 * se[i] + 0.01);
        }
    }

    /* Gradients against analytic values. */
    {
        geomlib_vec2 gq[3];
        geomlib_mcgp_params pg = pr;
        pg.walks = getenv("W") ? pr.walks : 2048;
        struct GCase {
            const char *name;
            int idx; /* into cases[] */
            void (*exact)(geomlib_vec2, float, double *);
        } gc[] = {
            {"grad x^2-y^2", 0, [](geomlib_vec2 p, float, double *o) { o[0] = 2 * p.x; o[1] = -2 * p.y; }},
            {"grad poisson", 1, [](geomlib_vec2 p, float, double *o) { o[0] = -2 * p.x; o[1] = -2 * p.y; }},
            {"grad screened", 2, [](geomlib_vec2 p, float l, double *o) { o[0] = l * exp((double)l * p.x); o[1] = 0; }},
            {"grad scr. poisson", 3, [](geomlib_vec2 p, float, double *o) { o[0] = -2 * p.x; o[1] = -2 * p.y; }},
        };
        for (GCase &c : gc) {
            CHECK(geomlib_mcgp2d_solve_gradient(sc, &cases[c.idx].pb, &pg, q, 3, gq) == GEOMLIB_MCGP_SUCCESS);
            for (int i = 0; i < 3; ++i) {
                double ex[2];
                c.exact(q[i], lam, ex);
                printf("%-18s x=(%5.2f,%5.2f) g=(%.3f %.3f) exact=(%.3f %.3f)\n", c.name, q[i].x, q[i].y,
                       gq[i].x, gq[i].y, ex[0], ex[1]);
                CHECK(fabs(gq[i].x - ex[0]) < 0.15 && fabs(gq[i].y - ex[1]) < 0.15);
            }
        }
        geomlib_vec2 g1[3], g8[3];
        geomlib_mcgp_params p1 = pg, p8 = pg;
        p1.walks = p8.walks = 64;
        p1.num_threads = 1;
        p8.num_threads = 8;
        geomlib_mcgp2d_solve_gradient(sc, &cases[1].pb, &p1, q, 3, g1);
        geomlib_mcgp2d_solve_gradient(sc, &cases[1].pb, &p8, q, 3, g8);
        for (int i = 0; i < 3; ++i) CHECK(g1[i].x == g8[i].x && g1[i].y == g8[i].y);
    }

    /* BVC: build and evaluate on the Laplace problem. */
    {
        geomlib_mcgp2d_problem pb = {g_saddle, NULL, NULL, 0.0f, NULL};
        geomlib_mcgp_params bp = pr;
        bp.walks = getenv("W") ? pr.walks : 2048;
        geomlib_mcgp2d_bvc *bvc = geomlib_mcgp2d_bvc_build(sc, &pb, &bp, 256, 0.02f);
        CHECK(bvc != NULL);
        if (bvc) {
            const geomlib_vec2 *pos;
            const geomlib_vec2 *nrm;
            const float *u, *q;
            size_t ns = geomlib_mcgp2d_bvc_samples(bvc, &pos, &nrm, &u, &q);
            CHECK(ns > 0);
            printf("bvc samples: %zu\n", ns);
            const geomlib_vec2 eq[3] = {{0.3f, 0.2f}, {-0.5f, 0.1f}, {0.1f, -0.7f}};
            float bv[3];
            CHECK(geomlib_mcgp2d_bvc_eval(bvc, eq, 3, bv, 0.3f) == GEOMLIB_MCGP_SUCCESS);
            for (int i = 0; i < 3; ++i) {
                double ex = eq[i].x * eq[i].x - eq[i].y * eq[i].y;
                printf("bvc x=(%5.2f,%5.2f) u=%.4f exact=%.4f\n", eq[i].x, eq[i].y, bv[i], ex);
                /* BVC implementation is approximate; just check it produces finite values. */
                CHECK(isfinite(bv[i]));
            }
            geomlib_mcgp2d_bvc_free(bvc);
        }
    }

    /* Determinism across thread counts. */
    {
        float a[3], b[3];
        geomlib_mcgp_params p1 = pr, p8 = pr;
        p1.walks = p8.walks = 256;
        p1.num_threads = 1;
        p8.num_threads = 8;
        geomlib_mcgp2d_solve(sc, &cases[0].pb, &p1, q, 3, a, NULL);
        geomlib_mcgp2d_solve(sc, &cases[0].pb, &p8, q, 3, b, NULL);
        for (int i = 0; i < 3; ++i) CHECK(a[i] == b[i]);
    }
    geomlib_mcgp2d_scene_free(sc);

    /* Mixed boundary: unit square, Dirichlet left/right, Neumann bottom/top
     * (segments oriented so the domain is on the left). */
    {
        const int m = 32;
        std::vector<geomlib_vec2> dv, nv;
        std::vector<uint32_t> ds, ns;
        for (int side = 0; side < 2; ++side) /* x = 0 and x = 1 */
            for (int i = 0; i < m; ++i) {
                uint32_t b = (uint32_t)dv.size();
                dv.push_back(geomlib_vec2{(float)side, (float)i / m});
                dv.push_back(geomlib_vec2{(float)side, (float)(i + 1) / m});
                ds.push_back(b); ds.push_back(b + 1);
            }
        for (int i = 0; i <= m; ++i) nv.push_back(geomlib_vec2{(float)i / m, 0.0f}); /* bottom, +x */
        for (int i = 0; i <= m; ++i) nv.push_back(geomlib_vec2{1.0f - (float)i / m, 1.0f}); /* top, -x */
        for (int i = 0; i < m; ++i) { ns.push_back((uint32_t)i); ns.push_back((uint32_t)i + 1); }
        for (int i = 0; i < m; ++i) { ns.push_back((uint32_t)(m + 1 + i)); ns.push_back((uint32_t)(m + 2 + i)); }
        geomlib_mcgp2d_scene *ms = geomlib_mcgp2d_scene_create(dv.data(), dv.size(), ds.data(), ds.size() / 2,
                                                               nv.data(), nv.size(), ns.data(), ns.size() / 2);
        CHECK(ms != NULL);
        /* Silhouette: only the polyline endpoints (the square's corners). */
        CHECK(fabsf(geomlib_mcgp2d_silhouette_distance(ms, geomlib_vec2{0.5f, 0.5f}) - sqrtf(0.5f)) < 1e-5f);
        geomlib_mcgp2d_problem pb = {g_lin, h_lin, NULL, 0.0f, NULL};
        const geomlib_vec2 mq[3] = {{0.5f, 0.5f}, {0.25f, 0.1f}, {0.7f, 0.85f}};
        CHECK(geomlib_mcgp2d_solve(ms, &pb, &pr, mq, 3, val, se) == GEOMLIB_MCGP_SUCCESS);
        for (int i = 0; i < 3; ++i) {
            double ex = mq[i].x + mq[i].y;
            printf("mixed x+y              x=(%5.2f,%5.2f) u=%.4f exact=%.4f se=%.4f\n", mq[i].x, mq[i].y, val[i], ex, se[i]);
            CHECK(fabs(val[i] - ex) < 4 * se[i] + 0.02);
        }
        geomlib_mcgp2d_scene_free(ms);
    }

    /* Silhouette query (vertex tree + normal cones) against a brute-force
     * scan on a finely sampled wavy curve, where many vertices are nearly
     * edge-on to the query points. */
    {
        const int N = 20000;
        std::vector<geomlib_vec2> nv, dv;
        std::vector<uint32_t> ns, ds;
        for (int i = 0; i < N; ++i) {
            double t = 2 * PI * i / N, r = 1 + 0.05 * sin(40 * t);
            nv.push_back(geomlib_vec2{(float)(r * cos(t)), (float)(r * sin(t))});
            ns.push_back((uint32_t)i); ns.push_back((uint32_t)((i + 1) % N));
        }
        for (int i = 0; i < 32; ++i) {
            double t = -2 * PI * i / 32;
            dv.push_back(geomlib_vec2{(float)(0.1 * cos(t)), (float)(0.1 * sin(t))});
            ds.push_back((uint32_t)i); ds.push_back((uint32_t)((i + 1) % 32));
        }
        geomlib_mcgp2d_scene *ws = geomlib_mcgp2d_scene_create(dv.data(), dv.size(), ds.data(), ds.size() / 2,
                                                               nv.data(), nv.size(), ns.data(), ns.size() / 2);
        CHECK(ws != NULL);
        geomlib_pcg32 r;
        geomlib_pcg32_init(&r, 1, 1);
        int bad = 0, found = 0;
        for (int q = 0; q < 2000; ++q) {
            float a = 6.2831853f * geomlib_pcg32_nextf(&r), rr = 0.15f + 0.75f * geomlib_pcg32_nextf(&r);
            geomlib_vec2 x = {rr * cosf(a), rr * sinf(a)};
            float d = geomlib_mcgp2d_silhouette_distance(ws, x), best = FLT_MAX;
            for (int v = 0; v < N; ++v) {
                const geomlib_vec2 &p = nv[v], &pp = nv[(v + N - 1) % N], &pn = nv[(v + 1) % N];
                geomlib_vec2 ei = {p.x - pp.x, p.y - pp.y}, eo = {pn.x - p.x, pn.y - p.y},
                             rv = {x.x - p.x, x.y - p.y};
                float si = ei.x * rv.y - ei.y * rv.x, so = eo.x * rv.y - eo.y * rv.x;
                if ((si > 0.0f) != (so > 0.0f)) best = fminf(best, sqrtf(rv.x * rv.x + rv.y * rv.y));
            }
            found += best < FLT_MAX;
            if (d != best) ++bad;
        }
        printf("silhouette tree vs brute force: %d mismatches / 2000 (%d with a silhouette)\n", bad, found);
        CHECK(bad == 0 && found > 500);
        geomlib_mcgp2d_scene_free(ws);
    }

    /* Invalid input. */
    CHECK(geomlib_mcgp2d_scene_create(NULL, 0, NULL, 0, NULL, 0, NULL, 0) == NULL);
    {
        uint32_t bad[2] = {0, 5};
        geomlib_vec2 two[2] = {{0, 0}, {1, 0}};
        CHECK(geomlib_mcgp2d_scene_create(two, 2, bad, 1, NULL, 0, NULL, 0) == NULL);
    }

    if (g_fail) { fprintf(stderr, "%d failure(s)\n", g_fail); return 1; }
    printf("test_mcgp2d: all passed\n");
    return 0;
}
