/*
 * Dense solvers and surface parameterization.
 *
 * Solvers are checked against a 2x2 system with an exact answer, a power
 * iteration for the dominant eigenpair, and a least-squares line fit.
 *
 * Parameterization: pin functions place boundary vertices at a known radius
 * (circle: 0.5 around (0.5,0.5); square: on the [0,1] perimeter), harmonic and
 * LSCM must succeed on a curved open disc (they used to fail because the CG
 * tolerance was 1e-11, below the reachable residual), and normalize_uvs maps
 * to [0,1].
 */
#include <geomlib/geomlib_solver.h>
#include <geomlib/geomlib_parameterization.h>
#include <geomlib/geomlib_mesh.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}
static bool near(double a, double b, double e = 1e-6) { return std::fabs(a - b) <= e; }

/* Curved open disc: lower half of a sphere (has one boundary loop). */
static geomlib_trimesh make_disc(void)
{
    geomlib_trimesh s;
    geomlib_trimesh_init(&s, 0, 0);
    geomlib_trimesh d;
    geomlib_trimesh_init(&d, 0, 0);
    if (geomlib_create_sphere(&s, 1.0f, 16, 8) != GEOMLIB_MESH_SUCCESS) return d;
    for (size_t i = 0; i < s.vertex_count; ++i)
        geomlib_trimesh_add_vertex(&d, s.vertices[i], NULL, NULL);
    for (size_t t = 0; t < s.triangle_count; ++t) {
        geomlib_vec3 a = s.vertices[s.indices[t*3]];
        geomlib_vec3 b = s.vertices[s.indices[t*3+1]];
        geomlib_vec3 c = s.vertices[s.indices[t*3+2]];
        if ((a.z + b.z + c.z) / 3.0f > 0.0f) continue; /* keep the lower cap */
        geomlib_trimesh_add_triangle(&d, s.indices[t*3], s.indices[t*3+1], s.indices[t*3+2]);
    }
    geomlib_trimesh_free(&s);
    return d;
}

int main(void)
{
    /* --- 2x2 solve: A=[[4,1],[1,3]], b=[1,2] -> x=[1/11, 7/11] --- */
    {
        double A[4] = {4, 1, 1, 3};
        double b[2] = {1, 2};
        int rc = geomlib_solve_gauss_d(2, A, b);
        check(rc == 0 && near(b[0], 1.0/11.0) && near(b[1], 7.0/11.0),
              "solve_gauss_d solves the 2x2 system");

        double LU[4] = {4, 1, 1, 3};
        int piv[2];
        check(geomlib_lu_decompose_d(2, LU, piv) == 0, "lu_decompose_d succeeds");
        double bx[2] = {1, 2};
        check(geomlib_lu_solve_d(2, LU, piv, bx) == 0, "lu_solve_d succeeds");
        check(near(bx[0], 1.0/11.0) && near(bx[1], 7.0/11.0), "LU solve matches");

        double Acg[4] = {4, 1, 1, 3};
        double bcg[2] = {1, 2}, xcg[2] = {0, 0};
        geomlib_solve_cg_d(2, Acg, bcg, xcg, 100, 1e-12, NULL);
        check(near(xcg[0], 1.0/11.0, 1e-5) && near(xcg[1], 7.0/11.0, 1e-5),
              "cg_d solves the SPD system");

        double Aja[4] = {4, 1, 1, 3};
        double bja[2] = {1, 2}, xja[2] = {0, 0};
        geomlib_solve_jacobi_d(2, Aja, bja, xja, 200, 1e-12, NULL);
        check(near(xja[0], 1.0/11.0, 1e-4), "jacobi_d approaches the solution");
    }

    /* --- Power iteration: diag(2,1) -> eigenvalue 2, eigenvector ~ (1,0) --- */
    {
        double A[4] = {2, 0, 0, 1};
        double ev = 0.0;
        double vec[2] = {1, 1};
        int rc = geomlib_eigen_power_d(2, A, &ev, vec, 1000, 1e-10);
        std::printf("eigen_power_d: rc=%d eig=%.4f vec=(%.3f,%.3f)\n", rc, ev, vec[0], vec[1]);
        check(rc == 0 && near(ev, 2.0, 1e-4), "power iteration finds dominant eigenvalue 2");
        check(std::fabs(vec[0]) > 0.9, "dominant eigenvector aligns with +x");
    }

    /* --- Least squares: fit y = 2x + 1 through (0,1),(1,3),(2,5) --- */
    {
        double A[6] = {0, 1, 1, 1, 2, 1}; /* rows [x, 1] */
        double b[3] = {1, 3, 5};
        double x[2];
        int rc = geomlib_solve_least_squares_d(3, 2, A, b, x);
        std::printf("least_squares_d: rc=%d m=%.4f c=%.4f\n", rc, x[0], x[1]);
        check(rc == 0 && near(x[0], 2.0, 1e-5) && near(x[1], 1.0, 1e-5),
              "least squares recovers slope 2, intercept 1");
    }

    /* --- Pin functions --- */
    {
        geomlib_trimesh p;
        if (geomlib_create_plane(&p, 2.0f, 2.0f, 6) == GEOMLIB_MESH_SUCCESS) {
            uint32_t *bv = NULL;
            size_t bc = 0;
            check(geomlib_find_boundary_loop(&p, &bv, &bc) == GEOMLIB_MESH_SUCCESS && bc > 0,
                  "find_boundary_loop finds the plane boundary");

            std::vector<geomlib_vec2> uv(p.vertex_count, geomlib_vec2{0, 0});
            geomlib_pin_boundary_circle(bv, bc, uv.data());
            size_t on_circle = 0;
            for (size_t i = 0; i < bc; ++i) {
                float dx = uv[bv[i]].x - 0.5f, dy = uv[bv[i]].y - 0.5f;
                if (near(std::sqrt(dx*dx + dy*dy), 0.5f, 1e-3f)) on_circle++;
            }
            std::printf("pin_boundary_circle: %zu/%zu on radius-0.5 circle\n", on_circle, bc);
            check(on_circle == bc, "circle pin places boundary on radius 0.5");

            std::fill(uv.begin(), uv.end(), geomlib_vec2{0, 0});
            geomlib_pin_boundary_square(bv, bc, uv.data());
            size_t on_square = 0;
            for (size_t i = 0; i < bc; ++i) {
                float x = uv[bv[i]].x, y = uv[bv[i]].y;
                if (near(x, 0.0f, 1e-3f) || near(x, 1.0f, 1e-3f) ||
                    near(y, 0.0f, 1e-3f) || near(y, 1.0f, 1e-3f)) on_square++;
            }
            std::printf("pin_boundary_square: %zu/%zu on unit-square perimeter\n", on_square, bc);
            check(on_square == bc, "square pin places boundary on the [0,1] perimeter");
            std::free(bv);
            geomlib_trimesh_free(&p);
        }
    }

    /* --- Harmonic and LSCM on a curved disc (regression: used to fail) --- */
    {
        geomlib_trimesh d = make_disc();
        if (d.triangle_count > 0) {
            geomlib_uv_coords uv = geomlib_uv_coords_create(d.vertex_count, d.triangle_count);
            int rc = geomlib_parameterize_harmonic(&d, GEOMLIB_BOUNDARY_CIRCLE, &uv);
            std::printf("harmonic on curved disc rc=%d\n", rc);
            check(rc == GEOMLIB_MESH_SUCCESS, "harmonic parameterization succeeds on a curved disc");
            bool finite = true;
            for (size_t i = 0; i < uv.vertex_count; ++i)
                if (!std::isfinite(uv.uvs[i].x) || !std::isfinite(uv.uvs[i].y)) finite = false;
            check(finite, "harmonic UVs are finite");
            geomlib_uv_coords_free(&uv);

            geomlib_uv_coords uvl = geomlib_uv_coords_create(d.vertex_count, d.triangle_count);
            int rl = geomlib_parameterize_lscm(&d, GEOMLIB_BOUNDARY_CIRCLE, &uvl);
            std::printf("lscm on curved disc rc=%d\n", rl);
            check(rl == GEOMLIB_MESH_SUCCESS, "LSCM parameterization succeeds");
            geomlib_uv_coords_free(&uvl);
            geomlib_trimesh_free(&d);
        }
    }

    /* --- normalize_uvs maps into [0,1] --- */
    {
        geomlib_trimesh p;
        if (geomlib_create_plane(&p, 2.0f, 2.0f, 4) == GEOMLIB_MESH_SUCCESS) {
            geomlib_uv_coords uv = geomlib_uv_coords_create(p.vertex_count, p.triangle_count);
            geomlib_param_params pp = geomlib_param_params_default(GEOMLIB_PARAM_HARMONIC);
            int rc = geomlib_parameterize(&p, &pp, &uv);
            check(rc == GEOMLIB_MESH_SUCCESS, "parameterize (harmonic) succeeds");
            float mnx = 1e9f, mxx = -1e9f, mny = 1e9f, mxy = -1e9f;
            for (size_t i = 0; i < uv.vertex_count; ++i) {
                if (uv.uvs[i].x < mnx) mnx = uv.uvs[i].x;
                if (uv.uvs[i].x > mxx) mxx = uv.uvs[i].x;
                if (uv.uvs[i].y < mny) mny = uv.uvs[i].y;
                if (uv.uvs[i].y > mxy) mxy = uv.uvs[i].y;
            }
            std::printf("uv range x[%.3f,%.3f] y[%.3f,%.3f]\n", mnx, mxx, mny, mxy);
            check(mnx >= -1e-4f && mxx <= 1.0f + 1e-4f, "normalized u in [0,1]");
            check(mny >= -1e-4f && mxy <= 1.0f + 1e-4f, "normalized v in [0,1]");
            geomlib_compute_param_distortion(&p, &uv);
            geomlib_uv_coords_free(&uv);
            geomlib_trimesh_free(&p);
        }
    }

    if (failures != 0) {
        std::printf("%d solver/parameterization test(s) failed\n", failures);
        return 1;
    }
    std::printf("All solver/parameterization tests passed\n");
    return 0;
}
