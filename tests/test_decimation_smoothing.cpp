/*
 * Mesh decimation (QEM) and smoothing.
 *
 * Decimation: the quadric error function is exact for a plane (zero on the
 * plane, d^2 at distance d, additive), and QEM decimation must reduce the count
 * while keeping a closed manifold closed.
 *
 * Smoothing: Laplacian smoothing must reduce a smooth height bump (measured
 * along the plane's *normal* axis, which for geomlib_create_plane is +y - the
 * plane lies in xz), Taubin must shrink volume far less than Laplacian, and
 * preserve_boundaries must freeze boundary vertices.
 */
#include <geomlib/geomlib_decimation.h>
#include <geomlib/geomlib_smoothing.h>
#include <geomlib/geomlib_healing.h>
#include <geomlib/geomlib_mesh.h>

#include <cmath>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}
static bool near(double a, double b, double eps) { return std::fabs(a - b) <= eps; }

/* Boundary vertices: incident to an edge used by exactly one triangle. */
static std::vector<char> boundary_mask(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t,uint32_t>,int> ec;
    for (size_t t = 0; t < m.triangle_count; ++t)
        for (int k = 0; k < 3; ++k) {
            uint32_t a = m.indices[t*3+k], b = m.indices[t*3+(k+1)%3];
            if (a > b) std::swap(a, b);
            ec[std::make_pair(a,b)]++;
        }
    std::vector<char> b(m.vertex_count, 0);
    for (std::map<std::pair<uint32_t,uint32_t>,int>::iterator it = ec.begin(); it != ec.end(); ++it)
        if (it->second == 1) { b[it->first.first] = 1; b[it->first.second] = 1; }
    return b;
}

int main(void)
{
    /* --- Quadric error function is exact for a plane --- */
    {
        geomlib_quadric q = geomlib_quadric_from_plane(0, 0, 1, 0); /* z = 0 */
        check(near(geomlib_quadric_error(q, geomlib_vec3{5, 7, 0}), 0.0, 1e-5),
              "QEF is zero on the plane");
        check(near(geomlib_quadric_error(q, geomlib_vec3{0, 0, 3}), 9.0, 1e-3),
              "QEF is d^2 at distance d=3");
        geomlib_quadric q2 = geomlib_quadric_add(q, q);
        check(near(geomlib_quadric_error(q2, geomlib_vec3{0, 0, 3}), 18.0, 1e-3),
              "QEF add doubles the error");
        /* An oblique plane exercises the b (y) and d coefficients, which the
         * z=0 plane above leaves zero: plane y=2 is (0,1,0,-2), and the error
         * at y=5 is (5-2)^2 = 9. */
        geomlib_quadric qy = geomlib_quadric_from_plane(0, 1, 0, -2);
        check(near(geomlib_quadric_error(qy, geomlib_vec3{0, 5, 0}), 9.0, 1e-3),
              "QEF for plane y=2 at y=5 is 9 (exercises b/d terms)");
        check(near(geomlib_quadric_error(qy, geomlib_vec3{7, 2, 9}), 0.0, 1e-5),
              "QEF is zero anywhere on the plane y=2");
        /* Plane (a,b,c,d)=(1,1,0,-2), i.e. x + y - 2 = 0 (unnormalised). The
         * error at (1,0,0) is (1+0-2)^2 = 1; a point with x != 0 exercises the
         * linear ad*x term. */
        geomlib_quadric qxy = geomlib_quadric_from_plane(1, 1, 0, -2);
        check(near(geomlib_quadric_error(qxy, geomlib_vec3{1, 0, 0}), 1.0, 1e-4),
              "QEF for x+y=2 at (1,0,0) is 1 (exercises ad term)");
        check(near(geomlib_quadric_error(qxy, geomlib_vec3{0, 0, 0}), 4.0, 1e-4),
              "QEF for x+y=2 at origin is 4");
    }

    /* --- QEM decimation: reduces count, keeps closed manifold closed --- */
    {
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            size_t v0 = s.vertex_count, t0 = s.triangle_count;
            geomlib_decimation_stats st;
            geomlib_decimation_params p = geomlib_decimation_params_default(0.5f);
            int rc = geomlib_decimate_qem(&s, &p, &st);
            geomlib_mesh_issues is;
            geomlib_analyze_mesh_topology(&s, &is);
            std::printf("decimate_qem 50%%: rc=%d V %zu->%zu T %zu->%zu reduction=%.2f\n",
                        rc, v0, s.vertex_count, t0, s.triangle_count, st.reduction_ratio);
            check(rc == GEOMLIB_MESH_SUCCESS, "decimate_qem succeeds");
            check(s.vertex_count < v0 && s.triangle_count < t0, "decimation reduced the mesh");
            check(is.boundary_edges == 0 && is.non_manifold_edges == 0,
                  "decimation keeps the sphere closed and manifold");
            geomlib_trimesh_free(&s);
        }
    }

    /* --- Target-count wrappers hit their targets --- */
    {
        geomlib_trimesh a;
        if (geomlib_create_sphere(&a, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            size_t v0 = a.vertex_count;
            int rc = geomlib_decimate_to_vertex_count(&a, 60);
            check(rc == GEOMLIB_MESH_SUCCESS && a.vertex_count <= v0,
                  "decimate_to_vertex_count reduces vertices");
            check(a.vertex_count == 60, "hits the target vertex count exactly");
            geomlib_trimesh_free(&a);
        }
        geomlib_trimesh b;
        if (geomlib_create_sphere(&b, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            size_t t0 = b.triangle_count;
            int rc = geomlib_decimate_to_triangle_count(&b, 120);
            check(rc == GEOMLIB_MESH_SUCCESS && b.triangle_count <= t0,
                  "decimate_to_triangle_count reduces triangles");
            check(b.triangle_count == 120, "hits the target triangle count exactly");
            geomlib_trimesh_free(&b);
        }
        geomlib_trimesh c;
        if (geomlib_create_sphere(&c, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            size_t v0 = c.vertex_count;
            int rc = geomlib_decimate_to_ratio(&c, 0.5f);
            check(rc == GEOMLIB_MESH_SUCCESS && c.vertex_count < v0,
                  "decimate_to_ratio reduces vertices");
            geomlib_trimesh_free(&c);
        }
    }

    /* --- Laplacian smoothing damps a smooth height bump --- */
    {
        geomlib_trimesh p;
        if (geomlib_create_plane(&p, 2.0f, 2.0f, 10) == GEOMLIB_MESH_SUCCESS) {
            std::vector<char> bnd = boundary_mask(p);
            /* create_plane lies in xz, normal = +y; bump along y. */
            for (size_t i = 0; i < p.vertex_count; ++i) {
                if (bnd[i]) continue;
                float x = p.vertices[i].x, z = p.vertices[i].z;
                p.vertices[i].y = 0.3f * std::exp(-5.0f * (x * x + z * z));
            }
            double peak0 = 0.0, tv0 = 0.0;
            for (size_t i = 0; i < p.vertex_count; ++i) {
                if (bnd[i]) continue;
                if (std::fabs(p.vertices[i].y) > peak0) peak0 = std::fabs(p.vertices[i].y);
                tv0 += (double)p.vertices[i].y * p.vertices[i].y;
            }
            int rc = geomlib_smooth_laplacian(&p, 0.5f, 5);
            double peak1 = 0.0, tv1 = 0.0;
            for (size_t i = 0; i < p.vertex_count; ++i) {
                if (bnd[i]) continue;
                if (std::fabs(p.vertices[i].y) > peak1) peak1 = std::fabs(p.vertices[i].y);
                tv1 += (double)p.vertices[i].y * p.vertices[i].y;
            }
            std::printf("laplacian bump peak %.4f->%.4f, energy %.5f->%.5f\n",
                        peak0, peak1, tv0, tv1);
            check(rc == GEOMLIB_MESH_SUCCESS, "laplacian smoothing succeeds");
            check(peak1 < peak0, "laplacian reduces the bump peak");
            check(tv1 < tv0, "laplacian reduces the bump energy");
            geomlib_trimesh_free(&p);
        }
    }

    /* --- Laplacian shrinks volume; Taubin preserves it --- */
    {
        geomlib_trimesh a;
        if (geomlib_create_sphere(&a, 1.0f, 24, 12) == GEOMLIB_MESH_SUCCESS) {
            float v0 = geomlib_trimesh_volume(&a);
            geomlib_smooth_laplacian(&a, 0.5f, 20);
            float v1 = geomlib_trimesh_volume(&a);
            geomlib_trimesh_free(&a);

            geomlib_trimesh b;
            geomlib_create_sphere(&b, 1.0f, 24, 12);
            float w0 = geomlib_trimesh_volume(&b);
            geomlib_smooth_taubin(&b, 0.5f, -0.53f, 20);
            float w1 = geomlib_trimesh_volume(&b);
            geomlib_trimesh_free(&b);

            double lap_shrink = std::fabs(v1 - v0) / v0;
            double tau_shrink = std::fabs(w1 - w0) / w0;
            std::printf("volume change: laplacian %.1f%%, taubin %.1f%%\n",
                        100.0 * lap_shrink, 100.0 * tau_shrink);
            check(v1 < v0, "laplacian smoothing shrinks the sphere");
            check(tau_shrink < lap_shrink, "taubin preserves volume better than laplacian");
        }
    }

    /* --- preserve_boundaries freezes boundary vertices --- */
    {
        geomlib_trimesh p;
        if (geomlib_create_plane(&p, 2.0f, 2.0f, 8) == GEOMLIB_MESH_SUCCESS) {
            std::vector<char> bnd = boundary_mask(p);
            std::vector<geomlib_vec3> before(p.vertex_count);
            for (size_t i = 0; i < p.vertex_count; ++i) before[i] = p.vertices[i];
            geomlib_smoothing_params sp = geomlib_smoothing_params_default(GEOMLIB_SMOOTH_LAPLACIAN);
            sp.preserve_boundaries = true;
            sp.lambda = 0.5f;
            sp.iterations = 5;
            int rc = geomlib_smooth_mesh(&p, &sp);
            size_t moved = 0;
            for (size_t i = 0; i < p.vertex_count; ++i)
                if (bnd[i] && geomlib_vec3_length(geomlib_vec3_sub(p.vertices[i], before[i])) > 1e-5f)
                    moved++;
            std::printf("preserve_boundaries: %zu boundary vertices moved\n", moved);
            check(rc == GEOMLIB_MESH_SUCCESS, "smooth_mesh succeeds");
            check(moved == 0, "preserve_boundaries does not move boundary vertices");
            geomlib_trimesh_free(&p);
        }
    }

    /* --- smooth_normals runs --- */
    {
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_trimesh_compute_normals(&s);
            check(geomlib_smooth_normals(&s, 3) == GEOMLIB_MESH_SUCCESS,
                  "smooth_normals succeeds");
            geomlib_trimesh_free(&s);
        }
    }

    if (failures != 0) {
        std::printf("%d decimation/smoothing test(s) failed\n", failures);
        return 1;
    }
    std::printf("All decimation/smoothing tests passed\n");
    return 0;
}
