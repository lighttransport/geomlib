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
#include <geomlib/geomlib_topology.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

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

/* Open triangulated cylinder: N around, R rings, axis +z, radius 1. */
static geomlib_trimesh make_open_cylinder(int N, int R)
{
    geomlib_trimesh m = {};
    m.vertex_count = (size_t)(N * R);
    m.triangle_count = (size_t)(2 * N * (R - 1));
    m.vertices = (geomlib_vec3 *)malloc(m.vertex_count * sizeof(geomlib_vec3));
    m.indices = (uint32_t *)malloc(3 * m.triangle_count * sizeof(uint32_t));
    for (int r = 0; r < R; ++r)
        for (int i = 0; i < N; ++i) {
            float a = 2.0f * kPi * (float)i / (float)N;
            m.vertices[r * N + i] =
                geomlib_vec3_create(std::cos(a), std::sin(a), 0.4f * (float)r);
        }
    size_t t = 0;
    for (int r = 0; r < R - 1; ++r)
        for (int i = 0; i < N; ++i) {
            uint32_t a = (uint32_t)(r * N + i);
            uint32_t b = (uint32_t)(r * N + (i + 1) % N);
            uint32_t c = (uint32_t)((r + 1) * N + i);
            uint32_t d = (uint32_t)((r + 1) * N + (i + 1) % N);
            m.indices[t++] = a; m.indices[t++] = b; m.indices[t++] = c;
            m.indices[t++] = b; m.indices[t++] = d; m.indices[t++] = c;
        }
    return m;
}

static geomlib_vec3 face_centroid(const geomlib_trimesh &m, size_t t)
{
    return geomlib_vec3_div(
        geomlib_vec3_add(
            geomlib_vec3_add(m.vertices[m.indices[3 * t]],
                             m.vertices[m.indices[3 * t + 1]]),
            m.vertices[m.indices[3 * t + 2]]),
        3.0f);
}

static float circumferential_dot(geomlib_vec3 dir, geomlib_vec3 centroid)
{
    float len = std::sqrt(centroid.x * centroid.x + centroid.y * centroid.y);
    geomlib_vec3 circ;
    if (len < 1e-9f) return 0.0f;
    circ = geomlib_vec3_create(-centroid.y / len, centroid.x / len, 0.0f);
    return std::fabs(geomlib_vec3_dot(dir, circ));
}

static void test_boundary_align(void)
{
    const int N = 16, R = 6;
    geomlib_trimesh cyl = make_open_cylinder(N, R);
    geomlib_face_field ff = geomlib_face_field_create(cyl.triangle_count);
    for (size_t i = 0; i < ff.face_count; ++i) {
        ff.directions[i] = geomlib_vec3_create(0.0f, 0.0f, 1.0f); /* axial */
        ff.confidence[i] = 1.0f;
    }
    geomlib_lcq_boundary_options opts = {};
    opts.h = 0.4;
    opts.near_steps = 2.0;
    opts.far_weight = 10.0;
    opts.near_weight = 0.01;
    opts.rim_weight = 1e4;
    check(geomlib_face_field_align_boundary(&cyl, &ff, &opts) ==
              GEOMLIB_MESH_SUCCESS,
          "align: succeeds on open cylinder");
    float rim_min = 1.0f, far_axial_min = 1.0f;
    for (size_t t = 0; t < ff.face_count; ++t) {
        geomlib_vec3 c = face_centroid(cyl, t);
        /* Rim face = has an edge with both endpoints on a boundary ring. */
        bool rim = false;
        for (int k = 0; k < 3; ++k) {
            int r0 = cyl.indices[3 * t + k] / (uint32_t)N;
            int r1 = cyl.indices[3 * t + (k + 1) % 3] / (uint32_t)N;
            if ((r0 == 0 && r1 == 0) || (r0 == R - 1 && r1 == R - 1)) rim = true;
        }
        bool far = !rim && c.z > 0.61f && c.z < 1.39f;
        if (rim) {
            float d = circumferential_dot(ff.directions[t], c);
            if (d < rim_min) rim_min = d;
        } else if (far) {
            float d = std::fabs(ff.directions[t].z);
            if (d < far_axial_min) far_axial_min = d;
        }
    }
    std::printf("align: rim circumferential min=%.3f far axial min=%.3f\n",
                rim_min, far_axial_min);
    check(rim_min > 0.9f, "align: rim faces follow the boundary");
    check(far_axial_min > 0.5f, "align: far faces stay axial");

    /* Invalid h rejected, field untouched. */
    geomlib_vec3 before = ff.directions[0];
    opts.h = 0.0;
    check(geomlib_face_field_align_boundary(&cyl, &ff, &opts) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "align: h<=0 rejected");
    check(ff.directions[0].x == before.x && ff.directions[0].z == before.z,
          "align: field untouched on error");
    check(geomlib_face_field_align_boundary(&cyl, &ff, nullptr) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "align: NULL opts rejected");

    /* Closed mesh: no-op. */
    geomlib_trimesh sphere = {};
    geomlib_create_sphere(&sphere, 1.0f, 8, 6);
    geomlib_face_field sf = geomlib_face_field_create(sphere.triangle_count);
    for (size_t i = 0; i < sf.face_count; ++i)
        sf.directions[i] = geomlib_vec3_create(1.0f, 0.0f, 0.0f);
    opts.h = 0.3;
    check(geomlib_face_field_align_boundary(&sphere, &sf, &opts) ==
              GEOMLIB_MESH_SUCCESS,
          "align: closed mesh succeeds");
    check(sf.directions[0].x == 1.0f && sf.directions[0].y == 0.0f,
          "align: closed mesh unchanged");
    geomlib_face_field_free(&sf);
    geomlib_trimesh_free(&sphere);
    geomlib_face_field_free(&ff);
    geomlib_trimesh_free(&cyl);
}

static void test_curvature_blend(void)
{
    const int N = 16, R = 6;
    geomlib_trimesh cyl = make_open_cylinder(N, R);
    /* Raw curvature field on the cylinder: circumferential principal dirs. */
    geomlib_face_field curv = geomlib_face_field_create(0);
    check(geomlib_face_field_curvature(&cyl, &curv, 5, 1e6) ==
              GEOMLIB_MESH_SUCCESS,
          "curvature: succeeds on cylinder");
    check(curv.face_count == cyl.triangle_count, "curvature: face count");
    /* On a cylinder the dihedral tensor's dominant eigenvector is axial:
     * edges along the axis are the ones across which the normal turns. */
    float axial_mean = 0.0f;
    std::vector<float> certs;
    for (size_t t = 0; t < curv.face_count; ++t) {
        axial_mean += std::fabs(curv.directions[t].z);
        certs.push_back(curv.confidence[t]);
        check(curv.confidence[t] >= 0.0f && curv.confidence[t] <= 1.0f,
              "curvature: certainty in [0,1]");
    }
    axial_mean /= (float)curv.face_count;
    std::sort(certs.begin(), certs.end());
    float cert_med = certs[certs.size() / 2];
    std::printf("curvature: mean |axial|=%.3f median certainty=%.3f\n",
                axial_mean, cert_med);
    check(axial_mean > 0.8f, "curvature: principal dirs are axial");
    check(cert_med > 0.2f, "curvature: median certainty positive");
    geomlib_face_field_free(&curv);

    /* Blend: circumferential input field, low confidence in the middle
     * band; taken faces must switch to the axial curvature directions. */
    geomlib_face_field ff = geomlib_face_field_create(cyl.triangle_count);
    std::vector<geomlib_vec3> orig_dirs;
    size_t band = 0;
    for (size_t t = 0; t < ff.face_count; ++t) {
        geomlib_vec3 c = face_centroid(cyl, t);
        float len = std::sqrt(c.x * c.x + c.y * c.y);
        geomlib_vec3 circ = len > 1e-9f
                                ? geomlib_vec3_create(-c.y / len, c.x / len, 0.0f)
                                : geomlib_vec3_create(1.0f, 0.0f, 0.0f);
        ff.directions[t] = circ;
        orig_dirs.push_back(circ);
        bool mid = c.z > 0.81f && c.z < 1.21f;
        ff.confidence[t] = mid ? 0.1f : 1.0f;
        if (mid) ++band;
    }
    std::vector<uint8_t> taken(ff.face_count, 0);
    size_t taken_count = 0;
    check(geomlib_face_field_blend_curvature(&cyl, &ff, 0.15f, 5,
                                             taken.data(), &taken_count) ==
              GEOMLIB_MESH_SUCCESS,
          "blend: succeeds");
    check(taken_count == band, "blend: taken count equals band");
    bool band_axial = true, rest_same = true;
    for (size_t t = 0; t < ff.face_count; ++t) {
        if (taken[t]) {
            if (std::fabs(ff.directions[t].z) < 0.75f) band_axial = false;
        } else {
            if (!(ff.directions[t].x == orig_dirs[t].x &&
                  ff.directions[t].y == orig_dirs[t].y &&
                  ff.directions[t].z == orig_dirs[t].z))
                rest_same = false;
        }
    }
    check(band_axial, "blend: taken faces become axial (curvature)");
    check(rest_same, "blend: untaken faces bitwise unchanged");

    /* share==0 no-op; missing confidence rejected. */
    geomlib_face_field axial = geomlib_face_field_create(cyl.triangle_count);
    for (size_t i = 0; i < axial.face_count; ++i) {
        axial.directions[i] = geomlib_vec3_create(0.0f, 0.0f, 1.0f);
        axial.confidence[i] = 0.5f;
    }
    size_t tc = 99;
    check(geomlib_face_field_blend_curvature(&cyl, &axial, 0.0f, 5, nullptr,
                                             &tc) == GEOMLIB_MESH_SUCCESS &&
              tc == 0,
          "blend: share 0 is a no-op");
    free(axial.confidence);
    axial.confidence = nullptr;
    check(geomlib_face_field_blend_curvature(&cyl, &axial, 0.25f, 5, nullptr,
                                             nullptr) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "blend: missing confidence rejected");
    geomlib_face_field_free(&axial);

    /* Sphere (umbilic): no crash, confidences sane. */
    geomlib_trimesh sphere = {};
    geomlib_create_sphere(&sphere, 1.0f, 8, 6);
    geomlib_face_field sc = geomlib_face_field_create(0);
    check(geomlib_face_field_curvature(&sphere, &sc, 3, 1e6) ==
              GEOMLIB_MESH_SUCCESS,
          "curvature: sphere does not crash");
    bool unit_or_zero = true;
    for (size_t t = 0; t < sc.face_count; ++t) {
        float len = geomlib_vec3_length(sc.directions[t]);
        if (len > 1e-3f && std::fabs(len - 1.0f) > 1e-3f) unit_or_zero = false;
        if (!(sc.confidence[t] >= 0.0f && sc.confidence[t] <= 1.0f))
            unit_or_zero = false;
    }
    check(unit_or_zero, "curvature: sphere dirs unit-or-zero, conf in range");
    geomlib_face_field_free(&sc);
    geomlib_trimesh_free(&sphere);

    check(geomlib_lcq_target_edge_length(&cyl, 160) > 0.2 &&
              geomlib_lcq_target_edge_length(&cyl, 160) < 0.35,
          "target edge length sane");
    check(geomlib_lcq_target_edge_length(nullptr, 10) == 0.0,
          "target edge length NULL mesh");

    geomlib_face_field_free(&ff);
    geomlib_trimesh_free(&cyl);
}

static void test_collar(void)
{
    const int N = 16, R = 6;
    geomlib_trimesh cyl = make_open_cylinder(N, R);
    geomlib_boundary_loops loops = geomlib_extract_boundary_loops(&cyl);
    check(loops.loop_count == 2, "collar: two rim loops");
    geomlib_lcq_collar_source sources[2] = {};
    for (size_t l = 0; l < loops.loop_count && l < 2; ++l) {
        sources[l].vertices = loops.loops[l].vertices;
        sources[l].vertex_count = loops.loops[l].vertex_count;
        sources[l].levels = 1;
    }
    geomlib_lcq_collar collar = {};
    check(geomlib_lcq_collar_build(&cyl, sources, 2, nullptr, 1.0,
                                   &collar) == GEOMLIB_MESH_SUCCESS,
          "collar: build succeeds");
    check(collar.face_count == cyl.triangle_count, "collar: face count");
    check(collar.band_count > 0, "collar: band non-empty");
    check(collar.margin_count > 0, "collar: margin non-empty");
    bool near_rim = true;
    for (size_t t = 0; t < cyl.triangle_count; ++t) {
        if (!collar.band[t]) continue;
        geomlib_vec3 c = face_centroid(cyl, t);
        if (c.z > 1.0f && c.z < 0.4f * (float)(R - 1) - 1.0f) near_rim = false;
    }
    std::printf("collar: band=%zu margin=%zu\n", collar.band_count,
                collar.margin_count);
    check(near_rim, "collar: band hugs the rims");

    /* Through align: axial field turns circumferential inside the band;
     * collar NULL is exactly align_boundary; levels 0 is a no-op. */
    geomlib_lcq_boundary_options opts = {};
    opts.h = 0.4;
    opts.near_steps = 0.0; /* keep align's own near band out of the way */
    opts.far_weight = 10.0;
    opts.near_weight = 0.01;
    opts.rim_weight = 1e4;
    geomlib_face_field fa = geomlib_face_field_create(cyl.triangle_count);
    geomlib_face_field fb = geomlib_face_field_create(cyl.triangle_count);
    geomlib_face_field fc = geomlib_face_field_create(cyl.triangle_count);
    for (size_t i = 0; i < fa.face_count; ++i) {
        fa.directions[i] = geomlib_vec3_create(0.0f, 0.0f, 1.0f);
        fa.confidence[i] = 1.0f;
    }
    memcpy(fb.directions, fa.directions, fa.face_count * sizeof(geomlib_vec3));
    memcpy(fc.directions, fa.directions, fa.face_count * sizeof(geomlib_vec3));
    check(geomlib_face_field_align_boundary_collars(&cyl, &fa, &opts, nullptr,
                                                     0.0) ==
              GEOMLIB_MESH_SUCCESS,
          "collar: align with NULL collar succeeds");
    check(geomlib_face_field_align_boundary(&cyl, &fb, &opts) ==
              GEOMLIB_MESH_SUCCESS,
          "collar: plain align succeeds");
    bool same = true;
    for (size_t i = 0; i < fa.face_count; ++i)
        if (fa.directions[i].x != fb.directions[i].x ||
            fa.directions[i].y != fb.directions[i].y ||
            fa.directions[i].z != fb.directions[i].z)
            same = false;
    check(same, "collar: NULL collar matches align_boundary bitwise");

    check(geomlib_face_field_align_boundary_collars(&cyl, &fc, &opts, &collar,
                                                     100.0) ==
              GEOMLIB_MESH_SUCCESS,
          "collar: align with collar succeeds");
    float band_circ = 1.0f;
    for (size_t t = 0; t < cyl.triangle_count; ++t)
        if (collar.band[t])
            band_circ = std::min(
                band_circ, circumferential_dot(fc.directions[t],
                                               face_centroid(cyl, t)));
    std::printf("collar: band circumferential min=%.3f\n", band_circ);
    check(band_circ > 0.9f, "collar: band faces follow the rings");

    geomlib_lcq_collar zero = {};
    check(geomlib_lcq_collar_build(&cyl, sources, 0, nullptr, 1.0, &zero) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "collar: zero sources rejected");
    check(geomlib_lcq_collar_build(&cyl, sources, 2, nullptr, 0.0, &zero) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "collar: non-positive smoothing rejected");
    geomlib_lcq_collar_source bad = sources[0];
    bad.vertices = nullptr;
    check(geomlib_lcq_collar_build(&cyl, &bad, 1, nullptr, 1.0, &zero) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "collar: NULL source vertices rejected");
    check(geomlib_face_field_align_boundary_collars(&cyl, &fc, &opts, &collar,
                                                    -1.0) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "collar: negative collar weight rejected");

    geomlib_lcq_collar_free(&collar);
    geomlib_face_field_free(&fa);
    geomlib_face_field_free(&fb);
    geomlib_face_field_free(&fc);
    geomlib_boundary_loops_free(&loops);
    geomlib_trimesh_free(&cyl);
}

static geomlib_trimesh make_torus(int nu, int nv, float r, float tube)
{
    geomlib_trimesh m = {};
    geomlib_trimesh_init(&m, (size_t)nu * nv, (size_t)nu * nv * 2);
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            float a = 2.0f * kPi * (float)i / (float)nu;
            float b = 2.0f * kPi * (float)j / (float)nv;
            float rr = r + tube * std::cos(b);
            geomlib_trimesh_add_vertex(&m,
                geomlib_vec3_create(rr * std::cos(a), rr * std::sin(a),
                                    tube * std::sin(b)), 0, 0);
        }
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            uint32_t a = (uint32_t)(j * nu + i);
            uint32_t b = (uint32_t)(j * nu + (i + 1) % nu);
            uint32_t c = (uint32_t)(((j + 1) % nv) * nu + (i + 1) % nu);
            uint32_t d = (uint32_t)(((j + 1) % nv) * nu + i);
            geomlib_trimesh_add_triangle(&m, a, b, c);
            geomlib_trimesh_add_triangle(&m, a, c, d);
        }
    return m;
}

static void test_matching_index(void)
{
    /* Closed sphere: indices sum to 4*chi = 8. */
    geomlib_trimesh sphere = {};
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_orientation_field of = geomlib_orientation_field_create(0);
    check(geomlib_compute_orientation_field(&sphere, &of) ==
              GEOMLIB_MESH_SUCCESS,
          "matching: sphere field succeeds");
    geomlib_face_field ff = geomlib_face_field_create(0);
    check(geomlib_face_field_from_vertex_field(&sphere, &of, &ff) ==
              GEOMLIB_MESH_SUCCESS,
          "matching: sphere face field");
    geomlib_lcq_matching mt = {};
    check(geomlib_lcq_field_matching(&sphere, &ff, &mt) ==
              GEOMLIB_MESH_SUCCESS,
          "matching: sphere succeeds");
    check(mt.face_count == sphere.triangle_count &&
              mt.vertex_count == sphere.vertex_count,
          "matching: sizes");
    long sum = 0;
    for (size_t v = 0; v < mt.vertex_count; ++v) sum += mt.index[v];
    std::printf("matching: sphere index sum=%ld (4*chi=8)\n", sum);
    check(sum == 8, "matching: sphere sum is 8");
    /* Antisymmetry of the matching across every interior half-edge. */
    bool antisym = true;
    for (size_t f = 0; f < mt.face_count; ++f)
        for (int k = 0; k < 3; ++k) {
            uint32_t a = sphere.indices[3 * f + k];
            uint32_t b = sphere.indices[3 * f + (k + 1) % 3];
            for (size_t g = f + 1; g < mt.face_count; ++g)
                for (int l = 0; l < 3; ++l) {
                    uint32_t c = sphere.indices[3 * g + l];
                    uint32_t d = sphere.indices[3 * g + (l + 1) % 3];
                    if (a == d && b == c &&
                        mt.matching[3 * f + k] != -mt.matching[3 * g + l])
                        antisym = false;
                }
        }
    check(antisym, "matching: antisymmetric across edges");

    /* move_index: route one quarter turn from a singular vertex to a
     * regular one; only those two indices change. */
    {
        int32_t *orig = (int32_t *)malloc(3 * mt.face_count * sizeof(int32_t));
        memcpy(orig, mt.matching, 3 * mt.face_count * sizeof(int32_t));
        size_t a = sphere.vertex_count, b = sphere.vertex_count;
        for (size_t v = 0; v < mt.vertex_count; ++v) {
            if (a == sphere.vertex_count && mt.index[v] != 0) a = v;
            if (b == sphere.vertex_count && v != a && mt.index[v] == 0) b = v;
        }
        check(a < sphere.vertex_count && b < sphere.vertex_count,
              "move: found a singular and a regular vertex");
        int32_t *delta = (int32_t *)calloc(mt.vertex_count, sizeof(int32_t));
        delta[a] = 1;
        delta[b] = -1;
        geomlib_lcq_index_move *moves = nullptr;
        size_t nm = 0;
        check(geomlib_lcq_move_index(&sphere, mt.matching, delta, &moves, &nm) ==
                  GEOMLIB_MESH_SUCCESS,
              "move: succeeds");
        check(nm >= 1 && moves && moves[0].quarters == 1,
              "move: one recorded move");
        check(delta[a] == 0 && delta[b] == 0, "move: delta is consumed");
        int32_t *moved_index = nullptr;
        check(geomlib_lcq_field_index(&sphere, &ff, mt.matching, &moved_index) ==
                  GEOMLIB_MESH_SUCCESS,
              "move: index recomputed");
        bool only_pair = true;
        long moved_sum = 0;
        for (size_t v = 0; v < mt.vertex_count; ++v) {
            moved_sum += moved_index[v];
            int32_t want = mt.index[v] + (v == a ? -1 : 0) + (v == b ? 1 : 0);
            if (moved_index[v] != want) only_pair = false;
        }
        std::printf("move: %zu edges, index %d->%d at %zu, %d->%d at %zu, sum %ld\n",
                    moves ? moves[0].edges : 0, mt.index[a], moved_index[a], (size_t)a,
                    mt.index[b], moved_index[b], (size_t)b, moved_sum);
        check(only_pair, "move: only the two indices change");
        check(moved_sum == 8, "move: index sum preserved");
        size_t changed = 0;
        for (size_t h = 0; h < 3 * mt.face_count; ++h)
            changed += (size_t)std::abs(mt.matching[h] - orig[h]);
        check(changed == 2 * (moves ? moves[0].edges : 0),
              "move: matching stepped exactly along the path");
        delta[a] = 1; /* nonzero sum */
        check(geomlib_lcq_move_index(&sphere, mt.matching, delta, nullptr,
                                     nullptr) == GEOMLIB_MESH_ERROR_INVALID,
              "move: nonzero delta sum rejected");
        free(delta);
        free(orig);
        free(moves);
        free(moved_index);
    }
    geomlib_lcq_matching_free(&mt);

    /* Torus: sum 0. */
    geomlib_trimesh torus = make_torus(24, 16, 1.0f, 0.35f);
    geomlib_orientation_field tof = geomlib_orientation_field_create(0);
    geomlib_face_field tff = geomlib_face_field_create(0);
    geomlib_lcq_matching tmt = {};
    if (geomlib_compute_orientation_field(&torus, &tof) ==
            GEOMLIB_MESH_SUCCESS &&
        geomlib_face_field_from_vertex_field(&torus, &tof, &tff) ==
            GEOMLIB_MESH_SUCCESS &&
        geomlib_lcq_field_matching(&torus, &tff, &tmt) == GEOMLIB_MESH_SUCCESS) {
        long tsum = 0;
        for (size_t v = 0; v < tmt.vertex_count; ++v) tsum += tmt.index[v];
        std::printf("matching: torus index sum=%ld (4*chi=0)\n", tsum);
        check(tsum == 0, "matching: torus sum is 0");
    } else {
        check(false, "matching: torus pipeline succeeds");
    }
    geomlib_lcq_matching_free(&tmt);
    geomlib_face_field_free(&tff);
    geomlib_orientation_field_free(&tof);
    geomlib_trimesh_free(&torus);

    /* Open cylinder: every rim vertex reads index 0. */
    geomlib_trimesh cyl = make_open_cylinder(16, 6);
    geomlib_orientation_field cof = geomlib_orientation_field_create(0);
    geomlib_face_field cff = geomlib_face_field_create(0);
    geomlib_lcq_matching cmt = {};
    if (geomlib_compute_orientation_field(&cyl, &cof) ==
            GEOMLIB_MESH_SUCCESS &&
        geomlib_face_field_from_vertex_field(&cyl, &cof, &cff) ==
            GEOMLIB_MESH_SUCCESS &&
        geomlib_lcq_field_matching(&cyl, &cff, &cmt) == GEOMLIB_MESH_SUCCESS) {
        bool rim_zero = true;
        for (int r = 0; r < 6; r += 5)
            for (int i = 0; i < 16; ++i)
                if (cmt.index[r * 16 + i] != 0) rim_zero = false;
        check(rim_zero, "matching: rim vertices have index 0");
    } else {
        check(false, "matching: cylinder pipeline succeeds");
    }
    geomlib_lcq_matching_free(&cmt);
    geomlib_face_field_free(&cff);
    geomlib_orientation_field_free(&cof);
    geomlib_trimesh_free(&cyl);

    check(geomlib_lcq_field_matching(&sphere, nullptr, &mt) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "matching: NULL field rejected");
    geomlib_face_field_free(&ff);
    geomlib_orientation_field_free(&of);
    geomlib_trimesh_free(&sphere);
}

/* Smooth cylinder field with the faces round vertex v replaced by the
 * in-plane radial direction: a controlled cone/dipole to clear. */
static geomlib_face_field make_radial_cone_field(const geomlib_trimesh &m,
                                                 size_t v)
{
    geomlib_orientation_field of = geomlib_orientation_field_create(0);
    geomlib_face_field ff = geomlib_face_field_create(0);
    geomlib_compute_orientation_field(&m, &of);
    geomlib_face_field_from_vertex_field(&m, &of, &ff);
    for (size_t t = 0; t < m.triangle_count; ++t) {
        bool touch = false;
        for (int k = 0; k < 3; ++k)
            if (m.indices[3 * t + k] == v) touch = true;
        if (!touch) continue;
        geomlib_vec3 c = face_centroid(m, t);
        geomlib_vec3 d = geomlib_vec3_sub(c, m.vertices[v]);
        geomlib_vec3 a = geomlib_vec3_sub(m.vertices[m.indices[3 * t + 1]],
                                         m.vertices[m.indices[3 * t]]);
        geomlib_vec3 b = geomlib_vec3_sub(m.vertices[m.indices[3 * t + 2]],
                                         m.vertices[m.indices[3 * t]]);
        geomlib_vec3 n = geomlib_vec3_cross(a, b);
        float nl = geomlib_vec3_length(n);
        if (nl > 1e-9f) {
            n = geomlib_vec3_div(n, nl);
            d = geomlib_vec3_sub(d, geomlib_vec3_mul(n, geomlib_vec3_dot(d, n)));
        }
        float dl = geomlib_vec3_length(d);
        if (dl > 1e-9f) ff.directions[t] = geomlib_vec3_div(d, dl);
    }
    geomlib_orientation_field_free(&of);
    return ff;
}

static void test_clear_rims(void)
{
    /* Closed sphere: no rim, no-op success with the field untouched. */
    {
        geomlib_trimesh sphere = {};
        geomlib_create_sphere(&sphere, 1.0f, 16, 8);
        geomlib_orientation_field of = geomlib_orientation_field_create(0);
        geomlib_face_field ff = geomlib_face_field_create(0);
        check(geomlib_compute_orientation_field(&sphere, &of) ==
                  GEOMLIB_MESH_SUCCESS,
              "clear: sphere field succeeds");
        check(geomlib_face_field_from_vertex_field(&sphere, &of, &ff) ==
                  GEOMLIB_MESH_SUCCESS,
              "clear: sphere face field");
        std::vector<geomlib_vec3> before(ff.directions,
                                        ff.directions + ff.face_count);
        size_t moved = 99, failed = 99;
        check(geomlib_lcq_clear_rims(&sphere, &ff, 0.3, 1.0, 1.5, 6, &moved,
                                     &failed) == GEOMLIB_MESH_SUCCESS,
              "clear: closed sphere succeeds");
        check(moved == 0 && failed == 0, "clear: closed sphere is a no-op");
        bool same = true;
        for (size_t i = 0; i < ff.face_count; ++i)
            if (ff.directions[i].x != before[i].x ||
                ff.directions[i].y != before[i].y ||
                ff.directions[i].z != before[i].z)
                same = false;
        check(same, "clear: closed sphere field unchanged");
        geomlib_face_field_free(&ff);
        geomlib_orientation_field_free(&of);
        geomlib_trimesh_free(&sphere);
    }

    const int N = 16, R = 6;
    const double h = 0.5;
    geomlib_trimesh cyl = make_open_cylinder(N, R);
    geomlib_face_field f = make_radial_cone_field(cyl, 0);
    geomlib_lcq_matching mt = {};
    check(geomlib_lcq_field_matching(&cyl, &f, &mt) == GEOMLIB_MESH_SUCCESS,
          "clear: cylinder matching");
    size_t near = 0;
    for (size_t v = 0; v < cyl.vertex_count; ++v) {
        int r = (int)(v / (size_t)N);
        if (r == 0 || r == R - 1) continue; /* boundary */
        double z = 0.4 * (double)r;
        double d = std::min(z, 0.4 * (double)(R - 1) - z);
        if (mt.index[v] != 0 && d < 1.0 * h) ++near;
    }
    std::printf("clear: injected singulars near rim=%zu (h=%.2f)\n", near, h);
    check(near > 0, "clear: injected singularity near the rim");

    std::vector<geomlib_vec3> before(f.directions, f.directions + f.face_count);
    size_t moved = 0, failed = 0;
    check(geomlib_lcq_clear_rims(&cyl, &f, h, 1.0, 1.5, 6, &moved, &failed) ==
              GEOMLIB_MESH_SUCCESS,
          "clear: cylinder succeeds");
    std::printf("clear: moved=%zu failed=%zu\n", moved, failed);
    check(moved + failed == near, "clear: every near-rim singularity handled");
    check(moved > 0, "clear: at least one singularity moved");

    geomlib_lcq_matching after = {};
    check(geomlib_lcq_field_matching(&cyl, &f, &after) ==
              GEOMLIB_MESH_SUCCESS,
          "clear: matching after");
    long sum = 0, sum_before = 0;
    size_t near_after = 0, band_singular = 0;
    bool rim_zero = true;
    for (size_t v = 0; v < cyl.vertex_count; ++v) {
        int r = (int)(v / (size_t)N);
        double z = 0.4 * (double)r;
        double d = std::min(z, 0.4 * (double)(R - 1) - z);
        sum += after.index[v];
        sum_before += mt.index[v];
        if ((r == 0 || r == R - 1) && after.index[v] != 0) rim_zero = false;
        if (r != 0 && r != R - 1 && after.index[v] != 0) {
            if (d < 1.0 * h) ++near_after;
            if (d >= 1.5 * h && d < 2.0 * h) ++band_singular;
        }
    }
    check(rim_zero, "clear: boundary vertices keep index 0");
    check(sum == sum_before, "clear: index sum preserved");
    check(near_after == 0, "clear: no singularity left within clearance");
    check(band_singular > 0, "clear: singularity lands in the band");

    /* No band (h too large): reported as failed, field untouched. */
    geomlib_face_field g = make_radial_cone_field(cyl, 0);
    std::vector<geomlib_vec3> g_before(g.directions,
                                      g.directions + g.face_count);
    size_t moved2 = 0, failed2 = 0;
    check(geomlib_lcq_clear_rims(&cyl, &g, 1.0, 1.0, 1.5, 6, &moved2,
                                 &failed2) == GEOMLIB_MESH_SUCCESS,
          "clear: empty band still succeeds");
    std::printf("clear: empty band moved=%zu failed=%zu\n", moved2, failed2);
    check(moved2 == 0 && failed2 == near,
          "clear: empty band reports the singularities failed");
    bool g_same = true;
    for (size_t i = 0; i < g.face_count; ++i)
        if (g.directions[i].x != g_before[i].x ||
            g.directions[i].y != g_before[i].y ||
            g.directions[i].z != g_before[i].z)
            g_same = false;
    check(g_same, "clear: field untouched when nothing is accepted");

    check(geomlib_lcq_clear_rims(NULL, &f, h, 1.0, 1.5, 6, NULL, NULL) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "clear: NULL mesh rejected");
    check(geomlib_lcq_clear_rims(&cyl, NULL, h, 1.0, 1.5, 6, NULL, NULL) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "clear: NULL field rejected");
    check(geomlib_lcq_clear_rims(&cyl, &f, 0.0, 1.0, 1.5, 6, NULL, NULL) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "clear: h<=0 rejected");
    check(geomlib_lcq_clear_rims(&cyl, &f, h, 1.0, 1.5, 0, NULL, NULL) ==
              GEOMLIB_MESH_ERROR_INVALID,
          "clear: no candidates rejected");

    geomlib_lcq_matching_free(&after);
    geomlib_lcq_matching_free(&mt);
    geomlib_face_field_free(&g);
    geomlib_face_field_free(&f);
    geomlib_trimesh_free(&cyl);
}

static size_t singular_count(const geomlib_lcq_matching &mt)
{
    size_t n = 0;
    for (size_t v = 0; v < mt.vertex_count; ++v)
        if (mt.index[v] != 0) ++n;
    return n;
}

static long index_sum(const geomlib_lcq_matching &mt)
{
    long s = 0;
    for (size_t v = 0; v < mt.vertex_count; ++v) s += mt.index[v];
    return s;
}

static void test_cancel_dipoles(void)
{
    /* Closed sphere: no dipole to cancel, the count cannot grow and the
     * index sum stays 4*chi = 8. */
    {
        geomlib_trimesh sphere = {};
        geomlib_create_sphere(&sphere, 1.0f, 16, 8);
        geomlib_orientation_field of = geomlib_orientation_field_create(0);
        geomlib_face_field ff = geomlib_face_field_create(0);
        check(geomlib_compute_orientation_field(&sphere, &of) ==
                  GEOMLIB_MESH_SUCCESS &&
                  geomlib_face_field_from_vertex_field(&sphere, &of, &ff) ==
                      GEOMLIB_MESH_SUCCESS,
              "cancel: sphere field");
        geomlib_lcq_matching before = {};
        check(geomlib_lcq_field_matching(&sphere, &ff, &before) ==
                  GEOMLIB_MESH_SUCCESS,
              "cancel: sphere matching before");
        size_t pairs = 99, failed = 99;
        check(geomlib_lcq_cancel_dipoles(&sphere, &ff, 0.0, 2.0, &pairs,
                                         &failed) == GEOMLIB_MESH_SUCCESS,
              "cancel: sphere succeeds");
        geomlib_lcq_matching after = {};
        check(geomlib_lcq_field_matching(&sphere, &ff, &after) ==
                  GEOMLIB_MESH_SUCCESS,
              "cancel: sphere matching after");
        std::printf("cancel: sphere singulars %zu -> %zu sum %ld -> %ld "
                    "(pairs=%zu failed=%zu)\n",
                    singular_count(before), singular_count(after),
                    index_sum(before), index_sum(after), pairs, failed);
        check(singular_count(after) <= singular_count(before),
              "cancel: sphere singular count does not increase");
        check(index_sum(after) == index_sum(before),
              "cancel: sphere index sum preserved");
        check(index_sum(before) == 8, "cancel: sphere index sum is 8");
        geomlib_lcq_matching_free(&after);
        geomlib_lcq_matching_free(&before);
        geomlib_face_field_free(&ff);
        geomlib_orientation_field_free(&of);
        geomlib_trimesh_free(&sphere);
    }

    /* Synthetic close +1/-1 dipoles on the open cylinder: a radial cone
     * field at a vertex leaves one dipole (two singulars) for v = 0 and two
     * (four singulars) for v = 34. Cancellation must remove them all. */
    {
        const int N = 16, R = 6;
        geomlib_trimesh cyl = make_open_cylinder(N, R);
        const size_t sources[2] = {0, 34};
        const size_t expect_singular[2] = {2, 4};
        for (int s = 0; s < 2; ++s) {
            geomlib_face_field f = make_radial_cone_field(cyl, sources[s]);
            geomlib_lcq_matching before = {};
            check(geomlib_lcq_field_matching(&cyl, &f, &before) ==
                      GEOMLIB_MESH_SUCCESS,
                  "cancel: injected matching before");
            std::printf("cancel: inject %zu singulars=%zu\n", sources[s],
                        singular_count(before));
            check(singular_count(before) == expect_singular[s],
                  "cancel: injected dipole pair(s)");
            bool has_pos = false, has_neg = false;
            for (size_t v = 0; v < cyl.vertex_count; ++v) {
                if (before.index[v] > 0) has_pos = true;
                if (before.index[v] < 0) has_neg = true;
            }
            check(has_pos && has_neg, "cancel: injected + and - vertices");
            size_t pairs = 0, failed = 0;
            check(geomlib_lcq_cancel_dipoles(&cyl, &f, 0.4, 2.0, &pairs,
                                             &failed) ==
                      GEOMLIB_MESH_SUCCESS,
                  "cancel: cylinder succeeds");
            geomlib_lcq_matching after = {};
            check(geomlib_lcq_field_matching(&cyl, &f, &after) ==
                      GEOMLIB_MESH_SUCCESS,
                  "cancel: injected matching after");
            std::printf("cancel: inject %zu -> pairs=%zu failed=%zu "
                        "singulars=%zu sum=%ld\n",
                        sources[s], pairs, failed, singular_count(after),
                        index_sum(after));
            check(pairs > 0, "cancel: at least one dipole cancelled");
            check(singular_count(after) < singular_count(before),
                  "cancel: dipole cancellation reduces singulars");
            check(index_sum(after) == index_sum(before),
                  "cancel: cylinder index sum preserved");
            bool rim_zero = true;
            for (int r = 0; r < R; r += R - 1)
                for (int i = 0; i < N; ++i)
                    if (after.index[r * N + i] != 0) rim_zero = false;
            check(rim_zero, "cancel: boundary vertices keep index 0");
            geomlib_lcq_matching_free(&after);
            geomlib_lcq_matching_free(&before);
            geomlib_face_field_free(&f);
        }
        geomlib_trimesh_free(&cyl);
    }

    /* max_units == 0 is a no-op success; invalid arguments are rejected. */
    {
        geomlib_trimesh cyl = make_open_cylinder(8, 4);
        geomlib_face_field f = make_radial_cone_field(cyl, 0);
        std::vector<geomlib_vec3> before(f.directions,
                                        f.directions + f.face_count);
        size_t pairs = 99, failed = 99;
        check(geomlib_lcq_cancel_dipoles(&cyl, &f, 0.0, 0.0, &pairs,
                                         &failed) == GEOMLIB_MESH_SUCCESS,
              "cancel: zero reach succeeds");
        check(pairs == 0 && failed == 0, "cancel: zero reach cancels nothing");
        bool same = true;
        for (size_t i = 0; i < f.face_count; ++i)
            if (f.directions[i].x != before[i].x ||
                f.directions[i].y != before[i].y ||
                f.directions[i].z != before[i].z)
                same = false;
        check(same, "cancel: zero reach leaves the field unchanged");
        check(geomlib_lcq_cancel_dipoles(NULL, &f, 0.0, 2.0, NULL, NULL) ==
                  GEOMLIB_MESH_ERROR_INVALID,
              "cancel: NULL mesh rejected");
        check(geomlib_lcq_cancel_dipoles(&cyl, NULL, 0.0, 2.0, NULL, NULL) ==
                  GEOMLIB_MESH_ERROR_INVALID,
              "cancel: NULL field rejected");
        check(geomlib_lcq_cancel_dipoles(&cyl, &f, -1.0, 2.0, NULL, NULL) ==
                  GEOMLIB_MESH_ERROR_INVALID,
              "cancel: negative h rejected");
        check(geomlib_lcq_cancel_dipoles(&cyl, &f, 0.0, -1.0, NULL, NULL) ==
                  GEOMLIB_MESH_ERROR_INVALID,
              "cancel: negative max_units rejected");
        check(geomlib_lcq_cancel_dipoles(&cyl, &f, std::nan(""), 2.0, NULL,
                                         NULL) == GEOMLIB_MESH_ERROR_INVALID,
              "cancel: NaN h rejected");
        geomlib_face_field_free(&f);
        geomlib_trimesh_free(&cyl);
    }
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
    test_boundary_align();
    test_curvature_blend();
    test_collar();
    test_matching_index();
    test_clear_rims();
    test_cancel_dipoles();
    test_rosy();

    if (failures != 0) {
        std::printf("%d lcqremesh test(s) failed\n", failures);
        return 1;
    }
    std::printf("All lcqremesh tests passed\n");
    return 0;
}
