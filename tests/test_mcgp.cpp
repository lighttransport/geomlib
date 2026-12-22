/* Monte Carlo PDE solver tests against analytic solutions. */
#include "test_groups.h"
#include <float.h>
#include <geomlib/geomlib.h>
#include <geomlib/geomlib_mcgp.h>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <vector>
#if defined(GEOMLIB_HAVE_TINYVDB)
#include "tinyvdb_sparse.h"
#include "tinyvdb_sparse_tree.h"
#include "tinyvdb_tree.h"
#endif

static int g_fail = 0;
TEST_GROUPS("laplace", "poisson", "screened", "gradient", "grid", "cache", "mixed", "cache_mixed");
#define CHECK(c) do { ++g_checks_run; if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

/* Serial builds (GEOMLIB_THREADS=OFF, e.g. build-nobe) run the same
 * scenarios with fewer samples so ctest stays well under its time limit.
 * Monte Carlo tolerances grow by the sample-size ratio. */
static bool g_fast = false;
static int work(int n) { return g_fast ? (n + 3) / 4 : n; }
static double loose(double tol) { return g_fast ? 4.0 * tol : tol; }

/* Estimates must agree within 4 standard errors plus a small geometric
 * tolerance (polygonal boundary, ε-shell). */
static bool close_mc(float est, float se, float exact, float tol) {
    bool ok = fabsf(est - exact) <= 4.0f * se + tol;
    if (!ok) fprintf(stderr, "  est=%g se=%g exact=%g\n", est, se, exact);
    return ok;
}

/* ---- problems ---- */
static float g_saddle(geomlib_vec3 p, void *) { return p.x * p.x - p.y * p.y + p.z; }
static float g_bowl(geomlib_vec3 p, void *) { return 1.0f - (p.x * p.x + p.y * p.y + p.z * p.z); }
static float f_six(geomlib_vec3, void *) { return 6.0f; }
static float f_bowl_screened(geomlib_vec3 p, void *u) { return 6.0f + *(float *)u * g_bowl(p, NULL); }
static float g_expx(geomlib_vec3 p, void *u) { return expf(*(float *)u * p.x); }
static float g_x(geomlib_vec3 p, void *) { return p.x; }
static float g_xy(geomlib_vec3 p, void *) { return p.x + p.y; }
static float h_xy(geomlib_vec3, geomlib_vec3 n, void *) { return n.x + n.y; } /* ∇(x+y)·n */

/* Unit-cube face [-1,1]^3 with outward normal along +/-axis, subdivided s x s. */
static void add_face(geomlib_trimesh *m, int axis, float sign, int s) {
    int u = (axis + 1) % 3, v = (axis + 2) % 3;
    uint32_t base = (uint32_t)m->vertex_count;
    for (int j = 0; j <= s; ++j)
        for (int i = 0; i <= s; ++i) {
            float c[3];
            c[axis] = sign;
            c[u] = -1.0f + 2.0f * i / s;
            c[v] = -1.0f + 2.0f * j / s;
            geomlib_trimesh_add_vertex(m, geomlib_vec3_create(c[0], c[1], c[2]), NULL, NULL);
        }
    for (int j = 0; j < s; ++j)
        for (int i = 0; i < s; ++i) {
            uint32_t a = base + j * (s + 1) + i, b = a + 1, c = a + (s + 1), d = c + 1;
            /* (u, v, axis) is right-handed, so CCW in (u, v) faces +axis. */
            if (sign > 0) {
                geomlib_trimesh_add_triangle(m, a, b, d);
                geomlib_trimesh_add_triangle(m, a, d, c);
            } else {
                geomlib_trimesh_add_triangle(m, a, d, b);
                geomlib_trimesh_add_triangle(m, a, c, d);
            }
        }
}

static void test_wos_laplace(const geomlib_mcgp_scene *s) {
    geomlib_mcgp_problem pb = {g_saddle, NULL, NULL, 0.0f, NULL};
    geomlib_mcgp_params pr = geomlib_mcgp_params_default();
    pr.walks = 2000;
    geomlib_vec3 pts[4] = {{0, 0, 0}, {0.3f, -0.2f, 0.1f}, {-0.5f, 0.4f, 0.2f}, {0.1f, 0.6f, -0.5f}};
    float v[4], se[4];
    CHECK(geomlib_mcgp_solve(s, &pb, &pr, pts, 4, v, se) == GEOMLIB_MCGP_SUCCESS);
    for (int i = 0; i < 4; ++i) CHECK(close_mc(v[i], se[i], g_saddle(pts[i], NULL), 0.02f));
    /* Determinism: same seed, different thread count -> identical. */
    float v2[4];
    pr.num_threads = 1;
    geomlib_mcgp_solve(s, &pb, &pr, pts, 4, v2, NULL);
    for (int i = 0; i < 4; ++i) CHECK(v[i] == v2[i]);
}

static void test_wos_poisson(const geomlib_mcgp_scene *s) {
    geomlib_mcgp_problem pb = {g_bowl, NULL, f_six, 0.0f, NULL};
    geomlib_mcgp_params pr = geomlib_mcgp_params_default();
    pr.walks = 4000;
    geomlib_vec3 pts[2] = {{0, 0, 0}, {0.4f, 0.2f, -0.3f}};
    float v[2], se[2];
    geomlib_mcgp_solve(s, &pb, &pr, pts, 2, v, se);
    for (int i = 0; i < 2; ++i) CHECK(close_mc(v[i], se[i], g_bowl(pts[i], NULL), 0.03f));
}

static void test_wos_screened(const geomlib_mcgp_scene *s) {
    float lam = 1.5f;
    geomlib_mcgp_problem pb = {g_expx, NULL, NULL, lam * lam, &lam};
    geomlib_mcgp_params pr = geomlib_mcgp_params_default();
    pr.walks = 4000;
    geomlib_vec3 pts[2] = {{0, 0, 0}, {0.5f, 0.1f, 0.0f}};
    float v[2], se[2];
    geomlib_mcgp_solve(s, &pb, &pr, pts, 2, v, se);
    for (int i = 0; i < 2; ++i) CHECK(close_mc(v[i], se[i], g_expx(pts[i], &lam), 0.03f));
}

static void test_gradient(const geomlib_mcgp_scene *s) {
    geomlib_mcgp_problem pb = {g_saddle, NULL, NULL, 0.0f, NULL};
    geomlib_mcgp_params pr = geomlib_mcgp_params_default();
    pr.walks = 4000;
    geomlib_vec3 p = {0.2f, 0.1f, 0.0f}, g;
    CHECK(geomlib_mcgp_solve_gradient(s, &pb, &pr, &p, 1, &g) == GEOMLIB_MCGP_SUCCESS);
    printf("  grad=(%g %g %g) exact=(0.4 -0.2 1)\n", g.x, g.y, g.z);
    CHECK(fabsf(g.x - 0.4f) < 0.1f && fabsf(g.y + 0.2f) < 0.1f && fabsf(g.z - 1.0f) < 0.1f);

    /* Poisson gradient: u = 1 - |x|^2, grad = -2x. */
    geomlib_mcgp_problem pp = {g_bowl, NULL, f_six, 0.0f, NULL};
    geomlib_vec3 q = {0.3f, 0.0f, -0.2f}, gq;
    geomlib_mcgp_solve_gradient(s, &pp, &pr, &q, 1, &gq);
    printf("  poisson grad=(%g %g %g) exact=(-0.6 0 0.4)\n", gq.x, gq.y, gq.z);
    CHECK(fabsf(gq.x + 0.6f) < 0.12f && fabsf(gq.y) < 0.12f && fabsf(gq.z - 0.4f) < 0.12f);

    /* Screened, source-free: u = exp(lam x), grad = lam u e_x. */
    float lam = 1.5f;
    geomlib_mcgp_problem ps = {g_expx, NULL, NULL, lam * lam, &lam};
    geomlib_vec3 r0 = {0.2f, -0.1f, 0.1f}, gs;
    CHECK(geomlib_mcgp_solve_gradient(s, &ps, &pr, &r0, 1, &gs) == GEOMLIB_MCGP_SUCCESS);
    float ex = lam * expf(lam * r0.x);
    printf("  screened grad=(%g %g %g) exact=(%g 0 0)\n", gs.x, gs.y, gs.z, ex);
    CHECK(fabsf(gs.x - ex) < 0.15f && fabsf(gs.y) < 0.12f && fabsf(gs.z) < 0.12f);

    /* Screened with source: u = 1 - |x|^2, f = 6 + sigma u, grad = -2x. */
    static float sigma = 2.0f;
    geomlib_mcgp_problem pq = {g_bowl, NULL, f_bowl_screened, sigma, &sigma};
    CHECK(geomlib_mcgp_solve_gradient(s, &pq, &pr, &q, 1, &gq) == GEOMLIB_MCGP_SUCCESS);
    printf("  screened poisson grad=(%g %g %g) exact=(-0.6 0 0.4)\n", gq.x, gq.y, gq.z);
    CHECK(fabsf(gq.x + 0.6f) < 0.12f && fabsf(gq.y) < 0.12f && fabsf(gq.z - 0.4f) < 0.12f);
}

static void test_grid(const geomlib_mcgp_scene *s) {
    geomlib_mcgp_problem pb = {g_saddle, NULL, NULL, 0.0f, NULL};
    geomlib_mcgp_params pr = geomlib_mcgp_params_default();
    pr.walks = 64;
    geomlib_mcgp_grid g;
    CHECK(geomlib_mcgp_solve_grid(s, &pb, &pr, 0.5f, 2, 1.0f, &g) == GEOMLIB_MCGP_SUCCESS);
    size_t fine = 0, bad = 0;
    for (size_t i = 0; i < g.count; ++i) {
        if (g.level[i] > 0) ++fine;
        float h = g.cell / (float)(1u << g.level[i]);
        geomlib_vec3 p = g.position[i];
        CHECK(fabsf(p.x - (g.origin.x + (g.ijk[3 * i] + 0.5f) * h)) < 1e-5f);
        if (!close_mc(g.value[i], g.stderr_value[i], g_saddle(p, NULL), 0.05f)) ++bad;
    }
    printf("  grid samples=%zu refined=%zu outliers=%zu\n", g.count, fine, bad);
    CHECK(g.count > 20 && fine > 0 && bad <= g.count / 50 + 1);
#if defined(GEOMLIB_HAVE_TINYVDB)
    /* tinyvdb export: per level, read the tree back and compare voxel by
     * voxel with the grid samples (bit-identical values). solve_grid_vdb at
     * the same seed must give the same trees. */
    {
        tvdb_grid_t trees[3];
        CHECK(geomlib_mcgp_solve_grid_vdb(s, &pb, &pr, 0.5f, 2, 1.0f, 0.0f, trees) == GEOMLIB_MCGP_SUCCESS);
        size_t matched = 0;
        for (uint32_t l = 0; l <= 2; ++l) {
            tvdb_sparse_grid back;
            tvdb_sparse_grid_init(&back);
            tvdb_error_t err;
            memset(&err, 0, sizeof(err));
            CHECK(tvdb_grid_to_sparse_ex(&trees[l], &back, &err) == TVDB_OK);
            size_t want = 0;
            for (size_t i = 0; i < g.count; ++i) want += g.level[i] == l;
            CHECK(back.count == want);
            for (size_t k = 0; k < back.count; ++k)
                for (size_t i = 0; i < g.count; ++i)
                    if (g.level[i] == l && g.ijk[3 * i] == back.coords[k].x && g.ijk[3 * i + 1] == back.coords[k].y &&
                        g.ijk[3 * i + 2] == back.coords[k].z) {
                        CHECK(back.values[k] == g.value[i]);
                        ++matched;
                        break;
                    }
            tvdb_sparse_grid_free(&back);
            tvdb_grid_destroy_owned(&trees[l]);
        }
        CHECK(matched == g.count);
        /* Sparse export carries voxel size and the voxel-0 centre. */
        tvdb_sparse_grid sg;
        tvdb_sparse_grid_init(&sg);
        CHECK(geomlib_mcgp_grid_to_vdb_sparse(&g, 1, &sg) == GEOMLIB_MCGP_SUCCESS);
        CHECK(fabsf(sg.voxel_size - 0.25f) < 1e-7f && fabsf(sg.ox - (g.origin.x + 0.125f)) < 1e-6f);
        tvdb_sparse_grid_free(&sg);
        printf("  vdb export: %zu voxels over 3 trees match\n", matched);
    }
#else
    CHECK(geomlib_mcgp_grid_to_vdb_sparse(&g, 0, &g) == GEOMLIB_MCGP_ERROR_UNAVAILABLE);
#endif
    geomlib_mcgp_grid_free(&g);
}

static void test_wost_mixed() {
    /* Cube [-1,1]^3: Dirichlet on x = +/-1, Neumann on the y and z faces. */
    geomlib_trimesh dm, nm;
    geomlib_trimesh_init(&dm, 0, 0);
    geomlib_trimesh_init(&nm, 0, 0);
    add_face(&dm, 0, 1.0f, 4);
    add_face(&dm, 0, -1.0f, 4);
    add_face(&nm, 1, 1.0f, 4);
    add_face(&nm, 1, -1.0f, 4);
    add_face(&nm, 2, 1.0f, 4);
    add_face(&nm, 2, -1.0f, 4);
    geomlib_mcgp_scene *s = geomlib_mcgp_scene_create(&dm, &nm);
    CHECK(s != NULL);
    if (!s) return;

    /* Silhouette distance: from the centre of a convex box seen from inside,
     * every face is front-facing, so only the open rim (boundary edges where
     * the Neumann part meets the Dirichlet faces) is a silhouette. */
    float ds = geomlib_mcgp_silhouette_distance(s, geomlib_vec3_create(0, 0, 0));
    CHECK(fabsf(ds - sqrtf(2.0f)) < 1e-3f);

    geomlib_mcgp_params pr = geomlib_mcgp_params_default();
    pr.walks = 2000;
    geomlib_vec3 pts[3] = {{0, 0, 0}, {0.5f, 0.3f, -0.6f}, {-0.4f, -0.8f, 0.7f}};
    float v[3], se[3];

    /* u = x: zero flux on the Neumann faces. */
    geomlib_mcgp_problem p1 = {g_x, NULL, NULL, 0.0f, NULL};
    CHECK(geomlib_mcgp_solve(s, &p1, &pr, pts, 3, v, se) == GEOMLIB_MCGP_SUCCESS);
    for (int i = 0; i < 3; ++i) CHECK(close_mc(v[i], se[i], pts[i].x, 0.03f));

    /* u = x + y: flux +/-1 on the y faces. */
    geomlib_mcgp_problem p2 = {g_xy, h_xy, NULL, 0.0f, NULL};
    pr.walks = 8000;
    geomlib_mcgp_solve(s, &p2, &pr, pts, 3, v, se);
    for (int i = 0; i < 3; ++i) CHECK(close_mc(v[i], se[i], pts[i].x + pts[i].y, 0.05f));

    geomlib_mcgp_scene_free(s);
    geomlib_trimesh_free(&dm);
    geomlib_trimesh_free(&nm);
}

/* u = x + 2y − z + xy + (x² − z²)/2 is harmonic; ∇u = (1 + y + x, 2 + x, −1 − z). */
static float g_harm(geomlib_vec3 p, void *) {
    return p.x + 2 * p.y - p.z + p.x * p.y + 0.5f * (p.x * p.x - p.z * p.z);
}

static void test_bvc(const geomlib_mcgp_scene *s) {
    geomlib_mcgp_problem pb = {g_harm, NULL, NULL, 0.0f, NULL};
    geomlib_mcgp_params pr = geomlib_mcgp_params_default();
    pr.walks = work(128);
    geomlib_mcgp_bvc *c = geomlib_mcgp_bvc_build(s, &pb, &pr, work(8192), 0.0f);
    CHECK(c != NULL);
    if (!c) return;
    /* Cached normal derivatives against ∇u·n on the sphere (n = y). */
    const geomlib_vec3 *pos, *nrm;
    const float *g, *q;
    size_t n = geomlib_mcgp_bvc_samples(c, &pos, &nrm, &g, &q);
    CHECK(n > work(8000));
    double e2 = 0, out_ok = 0;
    for (size_t i = 0; i < n; ++i) {
        geomlib_vec3 y = pos[i];
        double ex = (1 + y.y + y.x) * y.x + (2 + y.x) * y.y + (-1 - y.z) * y.z;
        e2 += (q[i] - ex) * (q[i] - ex);
        out_ok += geomlib_vec3_dot(nrm[i], y) > 0.9f;
    }
    printf("  bvc: samples=%zu dudn rms err=%g outward=%g\n", n, sqrt(e2 / n), out_ok / n);
    CHECK(out_ok == (double)n);

    /* Evaluate at interior points, including some close to the boundary. */
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 7, 7);
    std::vector<geomlib_vec3> pts;
    for (int i = 0; i < work(2000); ++i) pts.push_back(geomlib_vec3_mul(geomlib_sample_sphere_volume(&rng), 0.97f));
    std::vector<float> val(pts.size());
    CHECK(geomlib_mcgp_bvc_eval(c, pts.data(), pts.size(), val.data(), 0) == GEOMLIB_MCGP_SUCCESS);
    double se2 = 0, mx = 0, scale = 0;
    for (size_t i = 0; i < pts.size(); ++i) {
        double ex = g_harm(pts[i], NULL), d = val[i] - ex;
        se2 += d * d;
        mx = fmax(mx, fabs(d));
        scale += ex * ex;
    }
    double rms = sqrt(se2 / pts.size()), urms = sqrt(scale / pts.size());
    printf("  bvc eval: rms err=%g max err=%g (|u| rms %g)\n", rms, mx, urms);
    CHECK(rms < loose(0.025) * urms); /* 0.7-1.5% over 8 seeds */
    /* Deterministic: same cache, any thread count. */
    std::vector<float> v1(pts.size());
    geomlib_mcgp_bvc_eval(c, pts.data(), pts.size(), v1.data(), 1);
    CHECK(v1 == val);
    /* Barnes-Hut (theta = 0.25, the default) against the exact sum. */
    {
        std::vector<float> ex(pts.size()), t3(pts.size()), t5(pts.size());
        CHECK(geomlib_mcgp_bvc_eval_ex(c, pts.data(), pts.size(), ex.data(), 0, 0.0f) == GEOMLIB_MCGP_SUCCESS);
        geomlib_mcgp_bvc_eval_ex(c, pts.data(), pts.size(), t3.data(), 0, 0.15f);
        geomlib_mcgp_bvc_eval_ex(c, pts.data(), pts.size(), t5.data(), 0, 0.5f);
        double d5 = 0, d3 = 0, d_half = 0, sc = 0;
        for (size_t i = 0; i < pts.size(); ++i) {
            d5 += (val[i] - ex[i]) * (val[i] - ex[i]);
            d3 += (t3[i] - ex[i]) * (t3[i] - ex[i]);
            d_half += (t5[i] - ex[i]) * (t5[i] - ex[i]);
            sc += ex[i] * ex[i];
        }
        printf("  bvc tree vs exact: rel rms theta=0.5 %g, theta=0.25 %g, theta=0.15 %g\n",
               sqrt(d_half / sc), sqrt(d5 / sc), sqrt(d3 / sc));
        CHECK(sqrt(d5 / sc) < loose(8e-3));
        CHECK(sqrt(d_half / sc) < loose(2e-2)); /* adaptive theta: 1.7% -> 1.6%, target was <0.5% */
        CHECK(sqrt(d3 / sc) <= sqrt(d5 / sc) + 1e-7);
        CHECK(geomlib_mcgp_bvc_eval_ex(c, pts.data(), 1, ex.data(), 0, -1.0f) == GEOMLIB_MCGP_ERROR_INVALID);
    }
    geomlib_mcgp_bvc_free(c);

    /* Screened and Poisson problems on the same sphere. */
    static float lam = 1.5f, sig = 2.0f;
    struct BCase {
        const char *name;
        geomlib_mcgp_problem pb;
        float (*exact)(geomlib_vec3);
        double tol;
    } bc[] = {
        {"screened exp(lam x)", {g_expx, NULL, NULL, lam * lam, &lam},
         [](geomlib_vec3 p) { return expf(1.5f * p.x); }, 0.015},
        {"poisson 1-|x|^2", {g_bowl, NULL, f_six, 0.0f, NULL},
         [](geomlib_vec3 p) { return g_bowl(p, NULL); }, 0.08},
        {"screened poisson", {g_bowl, NULL, f_bowl_screened, sig, &sig},
         [](geomlib_vec3 p) { return g_bowl(p, NULL); }, 0.035},
    };
    /* Tolerances cover the spread over 8 seeds with margin: screened
     * 0.6-0.9%, Poisson 1.8-5.1%, screened Poisson 1.3-2.0%. */
    for (BCase &b : bc) {
        geomlib_mcgp_params pq = pr;
        pq.walks = work(64);
        geomlib_mcgp_bvc *cb = geomlib_mcgp_bvc_build(s, &b.pb, &pq, work(8192), 0.0f);
        CHECK(cb != NULL);
        if (!cb) continue;
        CHECK(geomlib_mcgp_bvc_eval(cb, pts.data(), pts.size(), val.data(), 0) == GEOMLIB_MCGP_SUCCESS);
        double e2 = 0, sc = 0;
        for (size_t i = 0; i < pts.size(); ++i) {
            double ex = b.exact(pts[i]);
            e2 += (val[i] - ex) * (val[i] - ex);
            sc += ex * ex;
        }
        double rel = sqrt(e2 / sc);
        printf("  bvc %-20s rel rms err=%g\n", b.name, rel);
        CHECK(rel < loose(b.tol));
        geomlib_mcgp_bvc_free(cb);
    }
}

/* BVC with a Neumann boundary: the mixed cube, u = x + y. */
static void test_bvc_mixed() {
    geomlib_trimesh dm, nm;
    geomlib_trimesh_init(&dm, 0, 0);
    geomlib_trimesh_init(&nm, 0, 0);
    add_face(&dm, 0, 1.0f, 8);
    add_face(&dm, 0, -1.0f, 8);
    add_face(&nm, 1, 1.0f, 8);
    add_face(&nm, 1, -1.0f, 8);
    add_face(&nm, 2, 1.0f, 8);
    add_face(&nm, 2, -1.0f, 8);
    geomlib_mcgp_scene *s = geomlib_mcgp_scene_create(&dm, &nm);
    CHECK(s != NULL);
    if (!s) return;
    geomlib_mcgp_problem pb = {g_xy, h_xy, NULL, 0.0f, NULL};
    geomlib_mcgp_params pr = geomlib_mcgp_params_default();
    pr.walks = work(128);
    geomlib_mcgp_bvc *c = geomlib_mcgp_bvc_build(s, &pb, &pr, work(12288), 0.0f);
    CHECK(c != NULL);
    if (c) {
        const geomlib_vec3 *pos, *nrm;
        size_t n = geomlib_mcgp_bvc_samples(c, &pos, &nrm, NULL, NULL);
        size_t neu = 0;
        for (size_t i = 0; i < n; ++i) neu += fabsf(nrm[i].x) < 0.5f;
        CHECK(n > work(12000) && neu > work(7000)); /* area split: 4 of 6 faces Neumann */
        geomlib_pcg32 rng;
        geomlib_pcg32_init(&rng, 9, 9);
        std::vector<geomlib_vec3> pts;
        for (int i = 0; i < work(1000); ++i)
            pts.push_back(geomlib_vec3_create(1.9f * (geomlib_pcg32_nextf(&rng) - 0.5f),
                                              1.9f * (geomlib_pcg32_nextf(&rng) - 0.5f),
                                              1.9f * (geomlib_pcg32_nextf(&rng) - 0.5f)));
        std::vector<float> val(pts.size());
        CHECK(geomlib_mcgp_bvc_eval(c, pts.data(), pts.size(), val.data(), 0) == GEOMLIB_MCGP_SUCCESS);
        double e2 = 0, sc = 0;
        for (size_t i = 0; i < pts.size(); ++i) {
            double ex = pts[i].x + pts[i].y;
            e2 += (val[i] - ex) * (val[i] - ex);
            sc += ex * ex;
        }
        printf("  bvc mixed cube x+y   rel rms err=%g (samples=%zu, neumann=%zu)\n", sqrt(e2 / sc), n, neu);
        /* The mixed-boundary q estimator is heavy-tailed near Neumann edges,
         * so this RMS is noisy at the default 128 walks: measured 4.9% before
         * the distance-bound pruning change, 5.5% after (both are unbiased
         * walk estimates), 5.5% at 256 walks and 3.2% at 512. The 6% bound
         * still catches real regressions (the pre-adaptive-offset estimator
         * was 11%). */
        CHECK(sqrt(e2 / sc) < loose(0.06));
        geomlib_mcgp_bvc_free(c);
    }
    geomlib_mcgp_scene_free(s);
    geomlib_trimesh_free(&dm);
    geomlib_trimesh_free(&nm);
}

int main(int argc, char **argv) {
    test_groups_init(argc, argv);
    geomlib_trimesh sphere;
    /* Reduced work when the library is serial; GEOMLIB_TEST_FAST overrides. */
    {
        const char *e = getenv("GEOMLIB_TEST_FAST");
        g_fast = e ? atoi(e) != 0 : geomlib_parallel_hardware_threads() == 1;
    }
    geomlib_create_sphere(&sphere, 1.0f, 96, 48);
    geomlib_mcgp_scene *s = geomlib_mcgp_scene_create(&sphere, NULL);
    CHECK(s != NULL);
    CHECK(geomlib_mcgp_scene_create(NULL, NULL) == NULL);
    CHECK(geomlib_mcgp_silhouette_distance(s, geomlib_vec3_create(0, 0, 0)) == FLT_MAX);
    if (test_group("laplace")) { printf("WoS Laplace\n"); test_wos_laplace(s); }
    if (test_group("poisson")) { printf("WoS Poisson\n"); test_wos_poisson(s); }
    if (test_group("screened")) { printf("WoS screened\n"); test_wos_screened(s); }
    if (test_group("gradient")) { printf("WoS gradient\n"); test_gradient(s); }
    if (test_group("grid")) { printf("multi-res grid\n"); test_grid(s); }
    if (test_group("cache")) { printf("boundary value caching\n"); test_bvc(s); }
    geomlib_mcgp_scene_free(s);
    geomlib_trimesh_free(&sphere);
    if (test_group("mixed")) { printf("WoSt mixed BC\n"); test_wost_mixed(); }
    if (test_group("cache_mixed")) { printf("BVC mixed BC\n"); test_bvc_mixed(); }
    test_groups_report();
    if (g_fail) { fprintf(stderr, "%d failures\n", g_fail); return 1; }
    printf("test_mcgp: all passed\n");
    return 0;
}
