/*
 * field_bench - quality table for the two quad remeshing paths.
 *
 * For each fixture it runs the triangle-pairing path and the field-aligned
 * pipeline and reports the same metrics for both, so a change to the field
 * pipeline can be compared against the pairing baseline and across runs.
 *
 * Usage: field_bench [fixture-name ...]
 */
#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_optimize.h>
#include <geomlib/geomlib_quadremesh.h>

#include "metrics.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

struct Fixture {
    std::string name;
    geomlib_trimesh mesh;
};

static geomlib_trimesh make_torus(int nu, int nv) {
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, (size_t)nu * nv, (size_t)nu * nv * 2);
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            float a = 6.2831853f * i / nu, b = 6.2831853f * j / nv;
            float rr = 1.0f + 0.35f * cosf(b);
            geomlib_trimesh_add_vertex(
                &t, geomlib_vec3_create(rr * cosf(a), rr * sinf(a), 0.35f * sinf(b)), 0, 0);
        }
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            uint32_t a = (uint32_t)(j * nu + i), b = (uint32_t)(j * nu + (i + 1) % nu);
            uint32_t c = (uint32_t)(((j + 1) % nv) * nu + (i + 1) % nu);
            uint32_t d = (uint32_t)(((j + 1) % nv) * nu + i);
            geomlib_trimesh_add_triangle(&t, a, b, c);
            geomlib_trimesh_add_triangle(&t, a, c, d);
        }
    return t;
}

/* Welded unit cube (geomlib_create_box returns a per-face soup). */
static geomlib_trimesh make_cube(void) {
    geomlib_trimesh soup;
    geomlib_create_box(&soup, 1.0f, 1.0f, 1.0f);
    geomlib_weld_result wr = geomlib_weld_vertices(&soup, 1e-6f);
    if (wr.unique_vertex_count == 0 || geomlib_apply_weld_result(&soup, &wr) != GEOMLIB_MESH_SUCCESS)
        std::fprintf(stderr, "field_bench: cube weld failed, using the soup\n");
    geomlib_weld_result_free(&wr);
    return soup;
}

static void report(const char *fixture, const char *path, geomlib_quadmesh *q,
                   const geomlib_trimesh *input) {
    CompareResult r;
    r.method = path;
    r.input = fixture;
    r.input_triangles = input->triangle_count;
    geomlib_quadmesh_compute_stats(q, &r.stats);
    add_hausdorff(r, *input, *q);
    const geomlib_quadmesh_stats &st = r.stats;
    std::printf("%-14s %-7s Q=%4zu T=%3zu jac=%.3f/%.3f plan=%.5f hd=%.3f(%.3f) "
                "irr=%3zu bnd=%4zu nm=%zu chi=%2d",
                fixture, path, q->quad_count, q->triangle_count, st.min_scaled_jacobian,
                st.mean_scaled_jacobian, st.mean_planarity_error, r.hausdorff_lower,
                r.hausdorff_upper, st.irregular_vertices, st.boundary_edges,
                st.nonmanifold_edges, st.euler_characteristic);
    geomlib_quadmesh_stats vst = {};
    if (geomlib_quadmesh_validate(q, &vst) != GEOMLIB_MESH_SUCCESS)
        std::printf(" INVALID");
    std::printf("\n");
}

static void run(const Fixture &fx) {
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh q = {};
    if (geomlib_remesh_to_quads(&fx.mesh, &p, &q) == GEOMLIB_MESH_SUCCESS) {
        report(fx.name.c_str(), "pair", &q, &fx.mesh);
        geomlib_quadmesh_free(&q);
    } else {
        std::printf("%-14s pair    (failed)\n", fx.name.c_str());
    }
    q = {};
    if (geomlib_quadrangulate_field(&fx.mesh, &p, &q) == GEOMLIB_MESH_SUCCESS) {
        report(fx.name.c_str(), "field", &q, &fx.mesh);
        geomlib_quadmesh_free(&q);
    } else {
        std::printf("%-14s field   (failed)\n", fx.name.c_str());
    }
}

int main(int argc, char **argv) {
    std::vector<Fixture> fixtures;
    {
        Fixture fx;
        fx.name = "cube";
        fx.mesh = make_cube();
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "sphere-16x8";
        geomlib_create_sphere(&fx.mesh, 1.0f, 16, 8);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "sphere-64x32";
        geomlib_create_sphere(&fx.mesh, 1.0f, 64, 32);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "torus-16x8";
        fx.mesh = make_torus(16, 8);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "torus-64x32";
        fx.mesh = make_torus(64, 32);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "cylinder";
        geomlib_create_cylinder(&fx.mesh, 0.5f, 1.0f, 32);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "plane";
        geomlib_create_plane(&fx.mesh, 1.0f, 1.0f, 8);
        fixtures.push_back(fx);
    }
    std::printf("fixture        path    metrics (min/mean scaled Jacobian, mean planarity, "
                "Hausdorff lower(upper), irregular, boundary, nonmanifold, Euler)\n");
    for (const Fixture &fx : fixtures) {
        bool selected = argc <= 1;
        for (int i = 1; i < argc; ++i)
            if (fx.name == argv[i]) selected = true;
        if (selected) run(fx);
    }
    for (Fixture &fx : fixtures) geomlib_trimesh_free(&fx.mesh);
    return 0;
}
