/*
 * ACVD remeshing: the output must keep the input's topology, boundary loops
 * and orientation, reach the target vertex count and stay near the surface.
 */
#include <geomlib/geomlib_acvd.h>
#include <geomlib/geomlib_quality_flip.h>
#include <geomlib/geomlib_topology.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <utility>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *label, const char *what)
{
    if (!ok) { std::printf("FAIL %s: %s\n", label, what); failures++; }
}

struct Topology {
    size_t boundary = 0, nonmanifold = 0, misoriented = 0, unused = 0;
    long chi = 0;
};

static Topology topology(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t, uint32_t>, int> undirected, directed;
    std::vector<char> used(m.vertex_count, 0);
    Topology t;
    for (size_t i = 0; i < 3 * m.triangle_count; ++i) {
        uint32_t a = m.indices[i], b = m.indices[i / 3 * 3 + (i % 3 + 1) % 3];
        used[a] = 1;
        directed[{a, b}]++;
        undirected[{std::min(a, b), std::max(a, b)}]++;
    }
    for (const auto &e : undirected) {
        t.boundary += e.second == 1;
        t.nonmanifold += e.second > 2;
    }
    for (const auto &e : directed) t.misoriented += e.second > 1;
    for (char u : used) t.unused += !u;
    t.chi = (long)(m.vertex_count - t.unused) - (long)undirected.size() +
            (long)m.triangle_count;
    return t;
}

static float signed_volume(const geomlib_trimesh &m)
{
    double v = 0.0;
    for (size_t i = 0; i < m.triangle_count; ++i) {
        const uint32_t *f = &m.indices[3 * i];
        v += geomlib_vec3_dot(m.vertices[f[0]], geomlib_vec3_cross(m.vertices[f[1]],
                                                                   m.vertices[f[2]])) / 6.0;
    }
    return (float)v;
}

/* Remesh and check everything that holds for any input; frees the input. */
static void run(const char *label, geomlib_trimesh in, uint32_t target, long chi, bool closed,
                float feature_angle = 0.0f, double area_tolerance = 0.06)
{
    geomlib_acvd_params params = geomlib_acvd_params_default(target);
    params.feature_angle = feature_angle;
    geomlib_trimesh out = {}, again = {};
    int rc = geomlib_remesh_acvd(&in, &params, &out);
    check(rc == GEOMLIB_MESH_SUCCESS, label, "succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        Topology t = topology(out);
        double a0 = geomlib_trimesh_surface_area(&in), a1 = geomlib_trimesh_surface_area(&out);
        std::printf("%s: V=%zu F=%zu chi=%ld boundary=%zu area %.4f -> %.4f min angle %.1f\n",
                    label, out.vertex_count, out.triangle_count, t.chi, t.boundary, a0, a1,
                    geomlib_mesh_min_angle(&out) * 57.29578f);
        check(out.vertex_count == target, label, "vertex count is the target");
        check(t.unused == 0, label, "no unused vertices");
        check(t.nonmanifold == 0, label, "edge-manifold");
        check(t.misoriented == 0, label, "consistently oriented");
        check(t.chi == chi, label, "Euler characteristic is kept");
        check((t.boundary == 0) == closed, label, "boundary is kept");
        check(std::fabs(a1 - a0) < area_tolerance * a0, label, "area is near the input");
        if (closed)
            check((signed_volume(in) > 0.0f) == (signed_volume(out) > 0.0f), label,
                  "orientation is kept");
        check(geomlib_mesh_min_angle(&out) * 57.29578f > 15.0f, label, "no slivers");

        check(geomlib_remesh_acvd(&in, &params, &again) == GEOMLIB_MESH_SUCCESS &&
                  again.triangle_count == out.triangle_count &&
                  std::equal(out.indices, out.indices + 3 * out.triangle_count, again.indices),
              label, "deterministic");
        geomlib_trimesh_free(&again);
        geomlib_trimesh_free(&out);
    }
    geomlib_trimesh_free(&in);
}

static geomlib_trimesh make_torus(int nu, int nv)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, (size_t)(nu * nv), (size_t)(2 * nu * nv));
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            float a = 6.2831853f * (float)i / (float)nu, b = 6.2831853f * (float)j / (float)nv;
            float r = 1.0f + 0.35f * std::cos(b);
            geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(r * std::cos(a), r * std::sin(a),
                                                               0.35f * std::sin(b)), NULL, NULL);
        }
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            uint32_t a = (uint32_t)(j * nu + i), b = (uint32_t)(j * nu + (i + 1) % nu);
            uint32_t c = (uint32_t)((j + 1) % nv * nu + (i + 1) % nu);
            uint32_t d = (uint32_t)((j + 1) % nv * nu + i);
            geomlib_trimesh_add_triangle(&t, a, b, c);
            geomlib_trimesh_add_triangle(&t, a, c, d);
        }
    return t;
}

int main(void)
{
    geomlib_trimesh m;
    geomlib_create_sphere(&m, 1.0f, 32, 16);
    run("sphere", m, 500, 2, true);
    /* Coarser input than output, and the reverse. */
    geomlib_create_sphere(&m, 1.0f, 8, 6);
    run("sphere refine", m, 800, 2, true);
    geomlib_create_sphere(&m, 1.0f, 64, 32);
    run("sphere coarsen", m, 100, 2, true);
    run("torus", make_torus(48, 24), 400, 0, true);
    /* One disconnected quad per side: closed only after welding. */
    geomlib_create_box(&m, 1.0f, 1.0f, 1.0f);
    run("box soup", m, 600, 2, true);
    geomlib_create_plane(&m, 2.0f, 2.0f, 6);
    run("plane", m, 300, 1, false);

    /* Creases, corners and open edges are kept exactly where they are straight. */
    geomlib_create_box(&m, 1.0f, 1.0f, 1.0f);
    run("sharp box", m, 600, 2, true, 40.0f, 1e-4);
    geomlib_create_box(&m, 1.0f, 1.0f, 1.0f);
    run("sharp box, few vertices", m, 20, 2, true, 40.0f, 1e-4);
    geomlib_create_plane(&m, 2.0f, 2.0f, 6);
    run("sharp plane", m, 300, 1, false, 40.0f, 1e-4);
    /* Two closed crease lines without corners. */
    geomlib_create_cylinder(&m, 0.5f, 2.0f, 64);
    run("sharp cylinder", m, 500, 2, true, 40.0f, 0.006);

    /* A reversed input stays reversed. */
    geomlib_create_sphere(&m, 1.0f, 16, 8);
    for (size_t i = 0; i < m.triangle_count; ++i) std::swap(m.indices[3 * i], m.indices[3 * i + 1]);
    run("reversed sphere", m, 200, 2, true);

    {
        geomlib_trimesh out = {};
        geomlib_acvd_params p = geomlib_acvd_params_default(100);
        geomlib_create_sphere(&m, 1.0f, 8, 6);
        m.vertices[3].x = std::numeric_limits<float>::quiet_NaN();
        check(geomlib_remesh_acvd(&m, &p, &out) == GEOMLIB_MESH_ERROR_INVALID, "invalid",
              "NaN vertex is rejected");
        m.vertices[3].x = 0.0f;
        m.indices[5] = (uint32_t)m.vertex_count;
        check(geomlib_remesh_acvd(&m, &p, &out) == GEOMLIB_MESH_ERROR_INVALID, "invalid",
              "out-of-range index is rejected");
        check(out.vertices == NULL, "invalid", "output is untouched");
        geomlib_trimesh_free(&m);
    }

    if (failures != 0) {
        std::printf("%d acvd test(s) failed\n", failures);
        return 1;
    }
    std::printf("All acvd tests passed\n");
    return 0;
}
