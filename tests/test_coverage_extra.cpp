/*
 * Wider coverage: half-edge stats, hole filling variants, remeshing utilities,
 * SDF voxel-size build, sparse defaults, point clouds, Monte Carlo helpers,
 * closest-point queries, geodesic all-pairs, harmonics result, and metric
 * interpolation.
 *
 * All expectations are analytic where possible. The Monte Carlo variance is in
 * estimator units (f/pdf), matching geomlib_mc_estimate_surface_integral.
 */
#include <geomlib/geomlib_healing.h>
#include <geomlib/geomlib_holefill.h>
#include <geomlib/geomlib_harmonics.h>
#include <geomlib/geomlib_geodesic.h>
#include <geomlib/geomlib_metric.h>
#include <geomlib/geomlib_montecarlo.h>
#include <geomlib/geomlib_remeshing.h>
#include <geomlib/geomlib_sdf.h>
#include <geomlib/geomlib_sparse.h>
#include <geomlib/geomlib_surface.h>
#include <geomlib/geomlib_mesh.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}
static bool near(double a, double b, double e) { return std::fabs(a - b) <= e; }

/* Flat plate with a square hole (outer ring + inner ring). */
static geomlib_trimesh make_plate(void)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 8, 8);
    geomlib_vec3 outer[4] = {{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0}};
    geomlib_vec3 inner[4] = {{-0.5f,-0.5f,0},{0.5f,-0.5f,0},{0.5f,0.5f,0},{-0.5f,0.5f,0}};
    for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, outer[i], NULL, NULL);
    for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, inner[i], NULL, NULL);
    for (int i = 0; i < 4; ++i) {
        uint32_t o0 = i, o1 = (i+1)%4, i0 = 4+i, i1 = 4+(i+1)%4;
        geomlib_trimesh_add_triangle(&m, o0, o1, i0);
        geomlib_trimesh_add_triangle(&m, o1, i1, i0);
    }
    return m;
}

static geomlib_trimesh copy_mesh(const geomlib_trimesh &s)
{
    geomlib_trimesh d;
    geomlib_trimesh_init(&d, s.vertex_count, s.triangle_count);
    for (size_t i = 0; i < s.vertex_count; ++i) geomlib_trimesh_add_vertex(&d, s.vertices[i], NULL, NULL);
    for (size_t t = 0; t < s.triangle_count; ++t)
        geomlib_trimesh_add_triangle(&d, s.indices[t*3], s.indices[t*3+1], s.indices[t*3+2]);
    return d;
}

int main(void)
{
    geomlib_trimesh sphere = {};
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);

    /* --- Half-edge build/stats on a closed sphere --- */
    {
        geomlib_halfedge_mesh he;
        int rc = geomlib_halfedge_build(&he, &sphere);
        size_t bnd = 1;
        bool man = false;
        int genus = -1;
        geomlib_halfedge_get_stats(&he, &bnd, &man, &genus);
        std::printf("halfedge: rc=%d boundary=%zu manifold=%d genus=%d\n", rc, bnd, (int)man, genus);
        check(rc == GEOMLIB_MESH_SUCCESS, "halfedge_build succeeds");
        check(bnd == 0, "sphere has no boundary half-edges");
        check(man, "sphere is manifold");
        check(genus == 0, "sphere genus 0");
        geomlib_halfedge_free(&he);
    }

    /* --- detect_face_orientation returns a bounded vote --- */
    {
        int o = geomlib_detect_face_orientation(&sphere, 0, NULL, 16);
        std::printf("detect_face_orientation face0 = %d\n", o);
        check(o >= -16 && o <= 16, "orientation vote is bounded by ray samples");
    }

    /* --- Hole filling variants all close the plate's inner hole --- */
    {
        geomlib_trimesh plate = make_plate();
        geomlib_holes holes = geomlib_detect_holes(&plate);
        check(holes.hole_count == 2, "plate has inner hole + outer boundary");

        const char *names[3] = {"advancing_front", "minimal_surface", "tangent_plane"};
        (void)names;
        for (int which = 0; which < 3; ++which) {
            geomlib_trimesh m = copy_mesh(plate);
            geomlib_fill_params fp = geomlib_fill_params_default(GEOMLIB_FILL_ADVANCING_FRONT);
            /* hole 0 is the inner square hole. */
            const geomlib_hole *hole = &holes.holes[0];
            geomlib_vec3 n = geomlib_hole_normal(&m, hole);
            check(near(geomlib_vec3_length(n), 1.0, 1e-3), "hole normal is unit length");
            /* The plate lies in the z=0 plane; its hole normal must point +z
             * (consistent with the outward surface winding), not -z. Reversing
             * the boundary-loop traversal flips the sign. */
            check(n.z > 0.9f, "hole normal points in +z for the flat plate");

            int rc;
            size_t t0 = m.triangle_count;
            if (which == 0) rc = geomlib_fill_advancing_front(&m, hole, &fp);
            else if (which == 1) rc = geomlib_fill_minimal_surface(&m, hole, &fp);
            else rc = geomlib_fill_tangent_plane(&m, hole, &fp);
            std::printf("fill variant %d: rc=%d T %zu->%zu\n", which, rc, t0, m.triangle_count);
            check(rc == GEOMLIB_MESH_SUCCESS, "hole fill variant succeeds");
            check(m.triangle_count > t0, "hole fill adds triangles");
            geomlib_trimesh_free(&m);
        }
        geomlib_holes_free(&holes);
        geomlib_trimesh_free(&plate);
    }

    /* --- Remeshing utilities on the sphere --- */
    {
        float mean = geomlib_compute_mean_edge_length(&sphere);
        float target = geomlib_compute_target_edge_length(&sphere, 60);
        geomlib_remeshing_params rp = geomlib_remeshing_params_default(GEOMLIB_REMESH_UNIFORM, 0.2f);
        geomlib_remeshing_stats rs;
        geomlib_compute_remeshing_stats(&sphere, &rs);
        std::printf("remesh utils: mean=%.4f target=%.4f min_edge=%.4f min_angle=%.1f\n",
                    mean, target, rs.min_edge_length, rs.min_angle);
        check(mean > 0.0f, "mean edge length positive");
        check(target > 0.0f, "target edge length positive");
        check(rs.min_edge_length <= rs.max_edge_length, "edge-length range ordered");
        check(rp.target_edge_length > 0.0f, "remeshing params default target > 0");
    }

    /* --- SDF voxel-size build and gradient --- */
    {
        geomlib_sdf sdf = geomlib_mesh_to_sdf_voxel_size(&sphere, 0.2f);
        std::printf("mesh_to_sdf_voxel_size res=%u\n", sdf.resolution[0]);
        check(sdf.resolution[0] > 0, "mesh_to_sdf_voxel_size produces a grid");
        geomlib_vec3 g = geomlib_sdf_query_gradient(&sdf, geomlib_vec3{1.05f, 0, 0});
        check(g.x > 0.5f, "SDF gradient points outward near +x surface");
        geomlib_sdf_free(&sdf);
    }

    /* --- Sparse solve params default --- */
    {
        geomlib_sparse_solve_params p = geomlib_sparse_solve_params_default();
        check(p.tolerance > 0.0, "sparse solve params default tolerance > 0");
    }

    /* --- Point clouds --- */
    {
        float pos[6] = {0,0,0, 1,1,1};
        geomlib_pointcloud pc;
        std::memset(&pc, 0, sizeof(pc));
        int rc = geomlib_gaussians_to_pointcloud(pos, 2, &pc);
        check(rc == GEOMLIB_MESH_SUCCESS && pc.point_count == 2,
              "gaussians_to_pointcloud converts 2 gaussians");
        geomlib_aabb bb = geomlib_pointcloud_bounds(&pc);
        check(bb.min.x <= 0.0f && bb.max.x >= 1.0f, "point-cloud bounds cover the points");
        float spacing = 0, density = 0;
        geomlib_pointcloud_get_stats(&pc, &spacing, &density);
        check(spacing > 0.0f && density > 0.0f, "point-cloud stats are positive");
        geomlib_pointcloud_free(&pc);

        float scales[6] = {0.1f,0.1f,0.1f, 0.1f,0.1f,0.1f};
        float rots[8] = {1,0,0,0, 1,0,0,0};
        geomlib_pointcloud pcs;
        std::memset(&pcs, 0, sizeof(pcs));
        int rcs = geomlib_gaussians_sample_points(pos, scales, rots, 2, 4, &pcs);
        std::printf("gaussians_sample_points count=%zu\n", pcs.point_count);
        check(rcs == GEOMLIB_MESH_SUCCESS && pcs.point_count >= 2,
              "gaussians_sample_points produces points");
        geomlib_pointcloud_free(&pcs);
    }

    /* --- Monte Carlo variance (estimator units) --- */
    {
        float v[4] = {2,2,2,2};
        check(near(geomlib_mc_estimate_variance(v, NULL, 4, 2.0), 0.0, 1e-9),
              "constant samples (no pdf) have zero variance");
        float pdf[4] = {0.25f,0.25f,0.25f,0.25f};
        check(near(geomlib_mc_estimate_variance(v, pdf, 4, 8.0), 0.0, 1e-9),
              "constant samples (pdf) have zero variance in f/pdf units");
        float vv[4] = {1,2,3,4};
        check(near(geomlib_mc_estimate_variance(vv, NULL, 4, 2.5), 5.0/3.0, 1e-6),
              "sample variance of 1,2,3,4 = 5/3");
    }

    /* --- Closest point on the sphere --- */
    {
        float dist = 0;
        geomlib_vec3 cp = geomlib_closest_point_mesh(geomlib_vec3{2,0,0}, &sphere, &dist);
        std::printf("closest_point_mesh dist=%.3f at (%.2f,%.2f,%.2f)\n", dist, cp.x, cp.y, cp.z);
        check(near(dist, 1.0, 0.1), "closest point on sphere is ~1 away");
        check(near(cp.x, 1.0, 0.2), "closest point is near +x surface");
    }

    /* --- Geodesic all-pairs matrix --- */
    {
        float *ap = NULL;
        int rc = geomlib_compute_geodesic_all_pairs(&sphere, &ap);
        std::printf("geodesic_all_pairs rc=%d\n", rc);
        check(rc == GEOMLIB_MESH_SUCCESS, "geodesic_all_pairs succeeds");
        if (ap) std::free(ap);
    }

    /* --- Harmonics result create/free --- */
    {
        geomlib_harmonics_result hr = geomlib_harmonics_result_create(4, 10);
        std::printf("harmonics_result count=%zu vertices=%zu\n", hr.count, hr.vertex_count);
        check(hr.count == 4 && hr.vertex_count == 10 &&
              hr.eigenvalues != NULL && hr.eigenvectors != NULL,
              "harmonics_result_create allocates count x vertices");
        geomlib_harmonics_result_free(&hr);
    }

    /* --- Metric interpolation midpoint --- */
    {
        geomlib_metric3 A = {{{1,0,0},{0,1,0},{0,0,1}}};
        geomlib_metric3 B = {{{2,0,0},{0,2,0},{0,0,2}}};
        geomlib_metric3 M = geomlib_metric_interpolate(A, B, 0.5);
        check(near(M.m[0][0], 1.5, 1e-6) && near(M.m[2][2], 1.5, 1e-6),
              "metric_interpolate at t=0.5 is the midpoint");
    }

    geomlib_trimesh_free(&sphere);

    if (failures != 0) {
        std::printf("%d coverage test(s) failed\n", failures);
        return 1;
    }
    std::printf("All coverage tests passed\n");
    return 0;
}
