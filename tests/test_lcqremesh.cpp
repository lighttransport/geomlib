/*
 * LCQRemesh building-block tests.
 *
 * Coverage:
 *  - open cylinder quad grid: closed loops are the interior rings,
 *    one loop family, variety of that family,
 *  - wrapped cylinder grid (torus topology): every edge lies on a closed
 *    loop, two direction families,
 *  - cube (no valence-4 vertices: no loops), duplicated-face
 *    (non-manifold) input, remeshed sphere sanity, invalid arguments,
 *  - per-face direction field from a per-vertex orientation field
 *    (unit, tangent, sign-flip robust) on triangles and quads.
 */
#include <geomlib/geomlib_lcqremesh.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static const float kPi = 3.14159265358979323846f;

/* Open tube (wrap_rows=false) or tube wrapped in both directions
 * (wrap_rows=true, torus topology). N columns, R rings. */
static geomlib_quadmesh make_tube(int N, int R, bool wrap_rows)
{
    geomlib_quadmesh m = {};
    int rows_pairs = wrap_rows ? R : R - 1;
    m.vertex_count = (size_t)(N * R);
    m.quad_count = (size_t)(N * rows_pairs);
    m.vertices = (geomlib_vec3 *)malloc(m.vertex_count * sizeof(geomlib_vec3));
    m.quads = (uint32_t *)malloc(m.quad_count * 4 * sizeof(uint32_t));
    for (int r = 0; r < R; ++r)
        for (int i = 0; i < N; ++i) {
            float a = 2.0f * kPi * (float)i / (float)N;
            m.vertices[r * N + i] =
                geomlib_vec3_create(std::cos(a), std::sin(a), 0.5f * (float)r);
        }
    size_t q = 0;
    for (int r = 0; r < rows_pairs; ++r) {
        int r2 = wrap_rows ? (r + 1) % R : r + 1;
        for (int i = 0; i < N; ++i) {
            int i2 = (i + 1) % N;
            uint32_t a = (uint32_t)(r * N + i);
            uint32_t b = (uint32_t)(r * N + i2);
            uint32_t c = (uint32_t)(r2 * N + i);
            uint32_t d = (uint32_t)(r2 * N + i2);
            m.quads[q * 4 + 0] = a;
            m.quads[q * 4 + 1] = b;
            m.quads[q * 4 + 2] = d;
            m.quads[q * 4 + 3] = c;
            ++q;
        }
    }
    return m;
}

static geomlib_quadmesh make_box(void)
{
    geomlib_quadmesh m = {};
    const float c[8][3] = {{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
                           {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
    const uint32_t f[6][4] = {{0,3,2,1},{4,5,6,7},{0,1,5,4},
                              {3,7,6,2},{0,4,7,3},{1,2,6,5}};
    m.vertex_count = 8;
    m.quad_count = 6;
    m.vertices = (geomlib_vec3 *)malloc(8 * sizeof(geomlib_vec3));
    m.quads = (uint32_t *)malloc(6 * 4 * sizeof(uint32_t));
    for (int i = 0; i < 8; ++i)
        m.vertices[i] = geomlib_vec3_create(c[i][0], c[i][1], c[i][2]);
    for (int i = 0; i < 24; ++i) m.quads[i] = f[i / 4][i % 4];
    return m;
}

static void test_errors(void)
{
    geomlib_quad_loops loops = {};
    geomlib_quad_loop_families_result fam = {};
    geomlib_quadmesh empty = {};
    check(geomlib_quadmesh_trace_closed_loops(NULL, &loops) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "trace: NULL mesh rejected");
    check(geomlib_quadmesh_trace_closed_loops(&empty, NULL) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "trace: NULL out rejected");
    check(geomlib_quadmesh_trace_closed_loops(&empty, &loops) ==
              GEOMLIB_MESH_SUCCESS,
          "trace: empty mesh succeeds");
    check(loops.loop_count == 0 && loops.edge_count == 0 &&
              loops.loop_edge_fraction == 0.0f,
          "trace: empty mesh has no loops");
    check(loops.offsets != NULL && loops.offsets[0] == 0,
          "trace: empty mesh offsets are valid");

    check(geomlib_quad_loop_families(NULL, &loops, 3, &fam) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "families: NULL mesh rejected");
    check(geomlib_quad_loop_families(&empty, NULL, 3, &fam) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "families: NULL loops rejected");
    check(geomlib_quad_loop_families(&empty, &loops, 3, &fam) ==
              GEOMLIB_MESH_SUCCESS,
          "families: empty loops succeed");
    check(fam.family_count == 0 && fam.loop_count == 0,
          "families: empty loops have no families");
    check(geomlib_quad_loop_families_variety(NULL) == 0.0,
          "variety: NULL is zero");
    check(geomlib_quad_loop_families_variety(&fam) == 0.0,
          "variety: empty is zero");

    check(std::fabs(geomlib_quad_family_variety_term(0) - 0.0) < 1e-12,
          "variety term: size 0");
    check(std::fabs(geomlib_quad_family_variety_term(3) - 3.0) < 1e-12,
          "variety term: size 3");
    check(std::fabs(geomlib_quad_family_variety_term(5) - 5.0) < 1e-12,
          "variety term: size 5");
    check(std::fabs(geomlib_quad_family_variety_term(6) - 5.1) < 1e-9,
          "variety term: size 6");
    check(std::fabs(geomlib_quad_family_variety_term(15) - 6.0) < 1e-9,
          "variety term: size 15");

    geomlib_face_field ff = geomlib_face_field_create(4);
    check(ff.face_count == 4 && ff.directions != NULL && ff.confidence != NULL,
          "face field create");
    check(ff.directions[0].x == 0.0f && ff.confidence[0] == 0.0f,
          "face field create zeroes");
    geomlib_face_field_free(&ff);
    check(ff.directions == NULL && ff.face_count == 0, "face field free zero");
    geomlib_face_field_free(NULL);
    geomlib_quad_loops_free(NULL);
    geomlib_quad_loop_families_free(NULL);
    geomlib_quad_loops_free(&loops);
    geomlib_quad_loop_families_free(&fam);
}

static void test_open_tube(void)
{
    const int N = 8, R = 6;
    geomlib_quadmesh tube = make_tube(N, R, false);
    geomlib_quad_loops loops = {};
    int rc = geomlib_quadmesh_trace_closed_loops(&tube, &loops);
    std::printf("open tube: rc=%d loops=%zu edges=%zu straight=%zu frac=%.4f\n",
                rc, loops.loop_count, loops.edge_count,
                loops.straight_edge_count, (double)loops.loop_edge_fraction);
    check(rc == GEOMLIB_MESH_SUCCESS, "open tube: trace succeeds");
    check(loops.loop_count == (size_t)(R - 2),
          "open tube: closed loops are the interior rings");
    check(loops.edge_count == (size_t)(2 * R * N - N),
          "open tube: edge count");
    check(loops.straight_edge_count == loops.edge_count - 2 * (size_t)N,
          "open tube: straight edges exclude boundary rings");
    check(std::fabs((double)loops.loop_edge_fraction - 32.0 / 88.0) < 1e-5,
          "open tube: loop edge fraction");
    bool ring_ok = true;
    for (size_t li = 0; li < loops.loop_count; ++li) {
        size_t s = loops.offsets[li], t = loops.offsets[li + 1];
        if (t - s != (size_t)N) ring_ok = false;
        uint32_t ring = loops.vertices[s] / (uint32_t)N;
        for (size_t k = s; k < t; ++k)
            if (loops.vertices[k] / (uint32_t)N != ring) ring_ok = false;
    }
    check(ring_ok, "open tube: each loop is one ring of N vertices");

    geomlib_quad_loop_families_result fam = {};
    rc = geomlib_quad_loop_families(&tube, &loops, 3, &fam);
    check(rc == GEOMLIB_MESH_SUCCESS, "open tube: families succeed");
    std::printf("open tube: families=%zu variety=%.3f\n", fam.family_count,
                geomlib_quad_loop_families_variety(&fam));
    check(fam.family_count == 1, "open tube: one loop family");
    check(fam.family_sizes != NULL && fam.family_sizes[0] == (size_t)(R - 2),
          "open tube: family size is the loop count");
    check(std::fabs(geomlib_quad_loop_families_variety(&fam) - (double)(R - 2)) <
              1e-9,
          "open tube: variety");

    /* Re-tracing into the same struct overwrites cleanly. */
    geomlib_quadmesh wrapped = make_tube(N, R, true);
    rc = geomlib_quadmesh_trace_closed_loops(&wrapped, &loops);
    check(rc == GEOMLIB_MESH_SUCCESS && loops.loop_count == (size_t)(R + N),
          "re-trace: wrapped tube overwrites previous loops");
    geomlib_quad_loop_families_free(&fam);
    geomlib_quad_loops_free(&loops);
    geomlib_quadmesh_free(&tube);
    geomlib_quadmesh_free(&wrapped);
}

static void test_wrapped_tube(void)
{
    const int N = 8, R = 6;
    geomlib_quadmesh tube = make_tube(N, R, true);
    geomlib_quad_loops loops = {};
    int rc = geomlib_quadmesh_trace_closed_loops(&tube, &loops);
    std::printf("wrapped tube: rc=%d loops=%zu edges=%zu frac=%.4f\n", rc,
                loops.loop_count, loops.edge_count,
                (double)loops.loop_edge_fraction);
    check(rc == GEOMLIB_MESH_SUCCESS, "wrapped tube: trace succeeds");
    check(loops.loop_count == (size_t)(R + N),
          "wrapped tube: loops are rows plus columns");
    check(loops.loop_edge_fraction > 0.9f,
          "wrapped tube: loop edge fraction above 0.9");
    check(loops.edge_count == (size_t)(2 * R * N), "wrapped tube: edge count");

    geomlib_quad_loop_families_result fam = {};
    rc = geomlib_quad_loop_families(&tube, &loops, 3, &fam);
    check(rc == GEOMLIB_MESH_SUCCESS, "wrapped tube: families succeed");
    std::printf("wrapped tube: families=%zu sizes=%zu,%zu variety=%.3f\n",
                fam.family_count,
                fam.family_count > 0 ? fam.family_sizes[0] : (size_t)0,
                fam.family_count > 1 ? fam.family_sizes[1] : (size_t)0,
                geomlib_quad_loop_families_variety(&fam));
    check(fam.family_count == 2, "wrapped tube: two direction families");
    if (fam.family_count == 2) {
        size_t lo = std::min(fam.family_sizes[0], fam.family_sizes[1]);
        size_t hi = std::max(fam.family_sizes[0], fam.family_sizes[1]);
        check(lo == (size_t)R && hi == (size_t)N,
              "wrapped tube: family sizes are rows and columns");
    }
    check(std::fabs(geomlib_quad_loop_families_variety(&fam) - 10.4) < 1e-9,
          "wrapped tube: variety");

    /* Reach 0: every loop is its own family. */
    geomlib_quad_loop_families_result fam0 = {};
    rc = geomlib_quad_loop_families(&tube, &loops, 0, &fam0);
    check(rc == GEOMLIB_MESH_SUCCESS && fam0.family_count == loops.loop_count,
          "wrapped tube: reach zero isolates every loop");
    geomlib_quad_loop_families_free(&fam0);

    geomlib_quad_loop_families_free(&fam);
    geomlib_quad_loops_free(&loops);
    geomlib_quadmesh_free(&tube);
}

static void test_box_nonmanifold_sphere(void)
{
    geomlib_quadmesh box = make_box();
    geomlib_quad_loops loops = {};
    int rc = geomlib_quadmesh_trace_closed_loops(&box, &loops);
    check(rc == GEOMLIB_MESH_SUCCESS, "box: trace succeeds");
    check(loops.loop_count == 0, "box: valence-3 corners give no loops");
    check(loops.edge_count == 12, "box: 12 edges");
    check(loops.loop_edge_fraction == 0.0f, "box: loop fraction is zero");
    geomlib_quad_loop_families_result fam = {};
    check(geomlib_quad_loop_families(&box, &loops, 3, &fam) ==
              GEOMLIB_MESH_SUCCESS &&
              fam.family_count == 0,
          "box: no families");
    geomlib_quad_loop_families_free(&fam);
    geomlib_quad_loops_free(&loops);
    geomlib_quadmesh_free(&box);

    /* Duplicated face: its edges become non-manifold and break the two
     * ring loops through its interior corners; tracing still succeeds. */
    geomlib_quadmesh tube = make_tube(8, 6, false);
    tube.quads = (uint32_t *)std::realloc(tube.quads,
                                          (tube.quad_count + 1) * 4 *
                                              sizeof(uint32_t));
    for (int i = 0; i < 4; ++i)
        tube.quads[tube.quad_count * 4 + i] = tube.quads[i];
    tube.quad_count += 1;
    rc = geomlib_quadmesh_trace_closed_loops(&tube, &loops);
    std::printf("duplicated face: rc=%d loops=%zu\n", rc, loops.loop_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "non-manifold: trace succeeds");
    check(loops.loop_count == 3, "non-manifold: broken ring drops out");
    geomlib_quad_loops_free(&loops);
    geomlib_quadmesh_free(&tube);

    /* Remeshed sphere: quad output traces without crashing. */
    geomlib_trimesh sphere = {};
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh sq = {};
    rc = geomlib_remesh_to_quads(&sphere, &p, &sq);
    check(rc == GEOMLIB_MESH_SUCCESS, "sphere: remesh succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        rc = geomlib_quadmesh_trace_closed_loops(&sq, &loops);
        std::printf("sphere quads: Q=%zu T=%zu loops=%zu frac=%.3f\n",
                    sq.quad_count, sq.triangle_count, loops.loop_count,
                    (double)loops.loop_edge_fraction);
        check(rc == GEOMLIB_MESH_SUCCESS, "sphere: loops trace");
        geomlib_quad_loops_free(&loops);
        geomlib_quadmesh_free(&sq);
    }
    geomlib_trimesh_free(&sphere);
}

static void test_face_field(void)
{
    /* Sphere with a real orientation field -> per-triangle field. */
    geomlib_trimesh sphere = {};
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_orientation_field of = geomlib_orientation_field_create(0);
    check(geomlib_compute_orientation_field(&sphere, &of) ==
              GEOMLIB_MESH_SUCCESS,
          "face field: orientation field succeeds");
    geomlib_face_field ff = geomlib_face_field_create(0);
    int rc = geomlib_face_field_from_vertex_field(&sphere, &of, &ff);
    check(rc == GEOMLIB_MESH_SUCCESS, "face field: conversion succeeds");
    std::printf("face field: faces=%zu (tris=%zu)\n", ff.face_count,
                sphere.triangle_count);
    check(ff.face_count == sphere.triangle_count, "face field: face count");
    bool unit = true, tangent = true, conf_ok = true;
    size_t skipped = 0;
    for (size_t t = 0; t < ff.face_count; ++t) {
        float len = geomlib_vec3_length(ff.directions[t]);
        if (std::fabs(len - 1.0f) > 1e-3f) unit = false;
        if (!(ff.confidence[t] >= 0.0f && ff.confidence[t] <= 1.0f))
            conf_ok = false;
        geomlib_vec3 a = sphere.vertices[sphere.indices[3 * t]];
        geomlib_vec3 b = sphere.vertices[sphere.indices[3 * t + 1]];
        geomlib_vec3 c = sphere.vertices[sphere.indices[3 * t + 2]];
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(b, a),
                                            geomlib_vec3_sub(c, a));
        float nl = geomlib_vec3_length(n);
        if (nl < 1e-9f) { ++skipped; continue; }
        n = geomlib_vec3_div(n, nl);
        if (std::fabs(geomlib_vec3_dot(ff.directions[t], n)) > 0.01f)
            tangent = false;
    }
    check(unit, "face field: directions are unit length");
    check(tangent, "face field: directions are tangent");
    check(conf_ok, "face field: confidences in [0,1]");
    if (skipped) std::printf("face field: %zu degenerate faces skipped\n",
                              skipped);

    /* Invalid conversions. */
    check(geomlib_face_field_from_vertex_field(NULL, &of, &ff) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "face field: NULL mesh rejected");
    check(geomlib_face_field_from_vertex_field(&sphere, NULL, &ff) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "face field: NULL field rejected");
    check(geomlib_face_field_from_vertex_field(&sphere, &of, NULL) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "face field: NULL out rejected");
    geomlib_orientation_field short_field = geomlib_orientation_field_create(2);
    check(geomlib_face_field_from_vertex_field(&sphere, &short_field, &ff) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "face field: short field rejected");
    geomlib_orientation_field_free(&short_field);
    geomlib_orientation_field_free(&of);
    geomlib_trimesh_free(&sphere);

    /* Sign-flipped, non-unit corner directions still average sensibly. */
    {
        geomlib_trimesh tri = {};
        geomlib_trimesh_init(&tri, 3, 1);
        geomlib_trimesh_add_vertex(&tri, geomlib_vec3_create(0, 0, 0), NULL, NULL);
        geomlib_trimesh_add_vertex(&tri, geomlib_vec3_create(1, 0, 0), NULL, NULL);
        geomlib_trimesh_add_vertex(&tri, geomlib_vec3_create(0, 1, 0), NULL, NULL);
        geomlib_trimesh_add_triangle(&tri, 0, 1, 2);
        geomlib_orientation_field tof = geomlib_orientation_field_create(3);
        tof.directions[0] = geomlib_vec3_create(1.0f, 0.0f, 0.0f);
        tof.directions[1] = geomlib_vec3_create(-2.0f, -0.1f, 0.0f); /* flipped */
        tof.directions[2] = geomlib_vec3_create(1.0f, 0.02f, 0.0f);
        geomlib_face_field tff = geomlib_face_field_create(0);
        rc = geomlib_face_field_from_vertex_field(&tri, &tof, &tff);
        check(rc == GEOMLIB_MESH_SUCCESS, "face field: triangle sign-flip");
        check(tff.face_count == 1 &&
                  geomlib_vec3_dot(tff.directions[0],
                                   geomlib_vec3_create(1, 0, 0)) > 0.98f,
              "face field: sign-aligned average direction");
        check(std::fabs(tff.directions[0].z) < 1e-4f,
              "face field: triangle direction is in-plane");
        check(tff.confidence[0] > 0.8f,
              "face field: aligned corners give high confidence");
        geomlib_face_field_free(&tff);
        geomlib_orientation_field_free(&tof);
        geomlib_trimesh_free(&tri);
    }

    /* Quad-mesh variant: circumferential directions on the wrapped tube. */
    {
        const int N = 8, R = 6;
        geomlib_quadmesh tube = make_tube(N, R, true);
        geomlib_orientation_field cof =
            geomlib_orientation_field_create(tube.vertex_count);
        for (size_t vi = 0; vi < tube.vertex_count; ++vi) {
            int i = (int)(vi % (size_t)N);
            float a = 2.0f * kPi * (float)i / (float)N;
            cof.directions[vi] =
                geomlib_vec3_create(-std::sin(a), std::cos(a), 0.0f);
        }
        geomlib_face_field qff = geomlib_face_field_create(0);
        rc = geomlib_face_field_from_vertex_field_quadmesh(&tube, &cof, &qff);
        check(rc == GEOMLIB_MESH_SUCCESS, "face field: quad conversion");
        check(qff.face_count == tube.quad_count, "face field: quad count");
        bool ok = true, conf_ok2 = true;
        for (size_t qi = 0; qi < qff.face_count; ++qi) {
            uint32_t v0 = tube.quads[4 * qi];
            int i = (int)(v0 % (size_t)N);
            float a = 2.0f * kPi * (float)i / (float)N;
            geomlib_vec3 want =
                geomlib_vec3_create(-std::sin(a), std::cos(a), 0.0f);
            if (std::fabs(geomlib_vec3_length(qff.directions[qi]) - 1.0f) >
                    1e-3f ||
                geomlib_vec3_dot(qff.directions[qi], want) < 0.9f)
                ok = false;
            if (qff.confidence[qi] < 0.85f) conf_ok2 = false;
        }
        check(ok, "face field: quad directions follow the circumferential");
        check(conf_ok2, "face field: quad confidences are high");
        /* Overwrite with a different mesh reuses the struct cleanly. */
        check(geomlib_face_field_from_vertex_field_quadmesh(&tube, &cof,
                                                            &qff) ==
                  GEOMLIB_MESH_SUCCESS,
              "face field: conversion overwrites previous result");
        geomlib_face_field_free(&qff);
        geomlib_orientation_field_free(&cof);
        geomlib_quadmesh_free(&tube);
    }

    geomlib_face_field_free(&ff);
}

/* Mean unsigned-axis angle between two per-face fields. */
static float mean_axis_angle(const geomlib_face_field &a,
                             const geomlib_face_field &b)
{
    double total = 0.0;
    size_t n = 0;
    for (size_t i = 0; i < a.face_count; ++i) {
        float d = std::fabs(geomlib_vec3_dot(a.directions[i],
                                             b.directions[i]));
        if (d > 1.0f) d = 1.0f;
        total += std::acos((double)d);
        ++n;
    }
    return n ? (float)(total / (double)n) : 0.0f;
}

static void test_face_field_smooth(void)
{
    geomlib_trimesh sphere = {};
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_orientation_field of = geomlib_orientation_field_create(0);
    check(geomlib_compute_orientation_field(&sphere, &of) ==
              GEOMLIB_MESH_SUCCESS,
          "smooth: orientation field succeeds");
    geomlib_face_field orig = geomlib_face_field_create(0);
    geomlib_face_field ff = geomlib_face_field_create(0);
    check(geomlib_face_field_from_vertex_field(&sphere, &of, &orig) ==
              GEOMLIB_MESH_SUCCESS,
          "smooth: base field succeeds");
    check(geomlib_face_field_from_vertex_field(&sphere, &of, &ff) ==
              GEOMLIB_MESH_SUCCESS,
          "smooth: working field succeeds");

    /* Spike a single face by 0.8 rad toward its in-face perpendicular.
     * (A checkerboard perturbation would just diffuse under Jacobi
     * averaging; a spike must be removed locally.) */
    {
        size_t t = 10;
        geomlib_vec3 a = sphere.vertices[sphere.indices[3 * t]];
        geomlib_vec3 b = sphere.vertices[sphere.indices[3 * t + 1]];
        geomlib_vec3 c = sphere.vertices[sphere.indices[3 * t + 2]];
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(b, a),
                                            geomlib_vec3_sub(c, a));
        float nl = geomlib_vec3_length(n);
        check(nl > 1e-9f, "smooth: spike face non-degenerate");
        n = geomlib_vec3_div(n, nl);
        geomlib_vec3 d = ff.directions[t];
        geomlib_vec3 perp = geomlib_vec3_cross(n, d);
        perp = geomlib_vec3_div(perp, geomlib_vec3_length(perp));
        float ang = 0.8f;
        ff.directions[t] = geomlib_vec3_add(
            geomlib_vec3_mul(d, std::cos(ang)),
            geomlib_vec3_mul(perp, std::sin(ang)));
    }
    float spike_before = std::acos(
        std::min(1.0f, std::fabs(geomlib_vec3_dot(ff.directions[10],
                                                  orig.directions[10]))));
    check(geomlib_face_field_smooth(&sphere, &ff, 10) ==
              GEOMLIB_MESH_SUCCESS,
          "smooth: smoothing succeeds");
    float spike_after = std::acos(
        std::min(1.0f, std::fabs(geomlib_vec3_dot(ff.directions[10],
                                                  orig.directions[10]))));
    std::printf("smooth: spike angle before=%.4f after=%.4f rad\n",
                spike_before, spike_after);
    check(spike_after < spike_before * 0.5f,
          "smooth: spike pulled back toward neighbours");
    float global_after = mean_axis_angle(ff, orig);
    std::printf("smooth: global mean angle after=%.4f rad\n", global_after);
    /* 10 Jacobi sweeps also diffuse the (singular-bearing) base field a
     * little; measured global mean change is ~0.09 rad. */
    check(global_after < 0.15f, "smooth: rest of field stays close");
    bool unit = true;
    for (size_t t = 0; t < ff.face_count; ++t)
        if (std::fabs(geomlib_vec3_length(ff.directions[t]) - 1.0f) > 1e-3f)
            unit = false;
    check(unit, "smooth: directions stay unit");

    /* A zero direction adopts its neighbours' average. */
    ff.directions[10] = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    check(geomlib_face_field_smooth(&sphere, &ff, 1) ==
              GEOMLIB_MESH_SUCCESS,
          "smooth: zero-fill succeeds");
    check(geomlib_vec3_length(ff.directions[10]) > 0.9f,
          "smooth: zero direction adopted neighbours");

    check(geomlib_face_field_smooth(&sphere, &ff, 0) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "smooth: zero iterations rejected");
    check(geomlib_face_field_smooth(nullptr, &ff, 1) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "smooth: NULL mesh rejected");
    ff.face_count = 1; /* lie about the count */
    check(geomlib_face_field_smooth(&sphere, &ff, 1) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "smooth: count mismatch rejected");
    ff.face_count = sphere.triangle_count;

    geomlib_face_field_free(&orig);
    geomlib_face_field_free(&ff);
    geomlib_orientation_field_free(&of);
    geomlib_trimesh_free(&sphere);
}

static void test_rosy(void)
{
    const char *path = "test_lcqremesh_tmp.rosy";
    geomlib_face_field f = geomlib_face_field_create(3);
    geomlib_face_field back = geomlib_face_field_create(0);
    check(f.directions != nullptr, "rosy: create");
    f.directions[0] = geomlib_vec3_create(2.0f, 0.0f, 0.0f); /* non-unit */
    f.directions[1] = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    f.directions[2] = geomlib_vec3_create(0.0f, 3.0f, 4.0f);
    check(geomlib_face_field_write_rosy(path, &f) == GEOMLIB_MESH_SUCCESS,
          "rosy: write");
    check(geomlib_face_field_read_rosy(path, 3, &back) ==
              GEOMLIB_MESH_SUCCESS,
          "rosy: read back");
    check(back.face_count == 3, "rosy: face count round-trips");
    check(std::fabs(back.directions[0].x - 1.0f) < 1e-5f &&
              back.confidence[0] == 1.0f,
          "rosy: direction normalized on read");
    check(back.confidence[1] == 0.0f, "rosy: zero direction confidence 0");
    check(std::fabs(geomlib_vec3_length(back.directions[2]) - 1.0f) < 1e-5f,
          "rosy: third direction unit");
    /* Count mismatch and malformed files are rejected. */
    check(geomlib_face_field_read_rosy(path, 4, &back) !=
              GEOMLIB_MESH_SUCCESS,
          "rosy: expected_faces mismatch rejected");
    {
        FILE *fp = std::fopen(path, "w");
        check(fp != nullptr, "rosy: reopen for corruption");
        if (fp) {
            std::fputs("2\n2\n1 0 0\n0 1 0\n", fp);
            std::fclose(fp);
        }
        check(geomlib_face_field_read_rosy(path, 0, &back) !=
                  GEOMLIB_MESH_SUCCESS,
              "rosy: non-4 symmetry rejected");
        fp = std::fopen(path, "w");
        if (fp) {
            std::fputs("2\n4\n1 0 0\n", fp);
            std::fclose(fp);
        }
        check(geomlib_face_field_read_rosy(path, 0, &back) !=
                  GEOMLIB_MESH_SUCCESS,
              "rosy: truncated file rejected");
    }
    check(geomlib_face_field_read_rosy(path, 0, nullptr) !=
              GEOMLIB_MESH_SUCCESS,
          "rosy: NULL out rejected");
    std::remove(path);
    geomlib_face_field_free(&f);
    geomlib_face_field_free(&back);
}

int main(void)
{
    test_errors();
    test_open_tube();
    test_wrapped_tube();
    test_box_nonmanifold_sphere();
    test_face_field();
    test_face_field_smooth();
    test_rosy();

    if (failures != 0) {
        std::printf("%d lcqremesh test(s) failed\n", failures);
        return 1;
    }
    std::printf("All lcqremesh tests passed\n");
    return 0;
}
