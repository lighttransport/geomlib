/*
 * Extras: small constructors/defaults and geometry helpers across many modules.
 *
 * Each block checks a documented, analyzable property: constructors produce
 * empty objects, solid angle of a cube face seen from the center is 4*pi/6,
 * quaternion dot is the plain dot product, midpoint subdivision quadruples
 * triangles, spatial sort returns a permutation, and so on.
 */
#include <geomlib/geomlib.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}
static bool near(double a, double b, double e) { return std::fabs(a - b) <= e; }

int main(void)
{
    /* --- Constructors / defaults return usable, empty objects --- */
    {
        geomlib_sample_set ss = geomlib_sample_set_create(16);
        check(ss.count == 0, "sample_set_create yields an empty set");
        geomlib_sample_set_free(&ss);

        geomlib_icp_plane_params ip = geomlib_icp_plane_params_default();
        check(ip.max_iterations > 0, "icp_plane_params_default max_iterations > 0");

        geomlib_intersection is = geomlib_intersection_create();
        check(is.segment_count == 0, "intersection_create is empty");
        geomlib_intersection_free(&is);

        geomlib_mesh_bilateral_params bp = geomlib_mesh_bilateral_params_default();
        check(bp.iterations > 0, "bilateral params default iterations > 0");

        geomlib_octree_params op = geomlib_octree_params_default();
        check(op.max_depth > 0, "octree_params_default max_depth > 0");

        geomlib_polygon_with_holes pwh = geomlib_polygon_with_holes_create();
        check(pwh.vertices == NULL || pwh.hole_count == 0, "polygon_with_holes_create empty");

        geomlib_detected_shape ds = geomlib_detected_shape_create();
        check(ds.inlier_count == 0, "detected_shape_create is empty");
        geomlib_detected_shape_free(&ds);

        geomlib_spmat sp = geomlib_spmat_create(3, 3, 8);
        check(sp.nrows == 3 && sp.ncols == 3, "spmat_create has requested shape");
        geomlib_spmat_free(&sp);
    }

    /* --- Quaternion dot --- */
    {
        geomlib_quat a = {1, 2, 3, 4}, b = {4, 3, 2, 1};
        check(near(geomlib_quat_dot(a, b), 20.0, 1e-9), "quat_dot = 20");
    }

    /* --- Solid angle of a cube face seen from the center = 4*pi/6 --- */
    {
        geomlib_vec3 face[4] = {{-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
        geomlib_vec3 center = {0,0,0};
        double omega = geomlib_solid_angle_polygon(face, 4, center);
        std::printf("solid angle of cube face = %.5f (expect %.5f)\n", omega, 4.0*M_PI/6.0);
        check(near(omega, 4.0*M_PI/6.0, 1e-3), "cube face solid angle = 4pi/6");
    }

    /* --- Loop beta in (0,1) --- */
    {
        check(geomlib_loop_beta(6) > 0.0f && geomlib_loop_beta(6) < 1.0f,
              "loop_beta(6) in (0,1)");
        check(geomlib_loop_beta(3) > 0.0f, "loop_beta(3) positive");
        /* Pin the exact Loop weights: beta(3)=3/16 and beta(6)=1/16 are the
         * canonical values; a wrong subdivision angle (2*pi/n vs 2/pi/n) keeps
         * them in (0,1) but changes the numbers. */
        check(near(geomlib_loop_beta(3), 0.1875, 1e-6), "loop_beta(3) = 3/16");
        check(near(geomlib_loop_beta(6), 0.0625, 1e-6), "loop_beta(6) = 1/16");
    }

    /* --- Midpoint subdivision quadruples triangles --- */
    {
        geomlib_trimesh in;
        if (geomlib_create_plane(&in, 2.0f, 2.0f, 2) == GEOMLIB_MESH_SUCCESS) {
            geomlib_trimesh out;
            int rc = geomlib_subdivide_midpoint(&in, &out);
            std::printf("subdivide_midpoint rc=%d T %zu->%zu\n", rc, in.triangle_count, out.triangle_count);
            check(rc == GEOMLIB_MESH_SUCCESS, "subdivide_midpoint succeeds");
            check(out.triangle_count == in.triangle_count * 4,
                  "midpoint subdivision makes 4x triangles");
            geomlib_trimesh_free(&out);
            geomlib_trimesh_free(&in);
        }
    }

    /* --- Spatial sort returns a permutation --- */
    {
        geomlib_vec2 pts[6] = {{0,0},{5,5},{1,1},{4,4},{2,2},{3,3}};
        uint32_t order[6] = {0};
        int rc = geomlib_spatial_sort2(pts, 6, order);
        check(rc == 0, "spatial_sort2 succeeds");
        bool perm[6] = {false,false,false,false,false,false};
        bool is_perm = true;
        for (int i = 0; i < 6; ++i) {
            if (order[i] >= 6 || perm[order[i]]) is_perm = false;
            else perm[order[i]] = true;
        }
        check(is_perm, "spatial_sort2 order is a permutation");
    }

    /* --- Segment-triangle distance --- */
    {
        geomlib_vec3 v0 = {0,0,0}, v1 = {1,0,0}, v2 = {0,1,0};
        geomlib_vec3 a = {0.2f, 0.2f, -1}, b = {0.2f, 0.2f, 1};
        geomlib_segment_triangle_distance_result r;
        int rc = geomlib_segment_triangle_distance(a, b, v0, v1, v2, &r);
        std::printf("segment-triangle rc=%d dist=%.3f\n", rc, r.distance);
        check(rc != 0 && near(r.distance, 0.0, 1e-3), "segment through the triangle has zero distance (returns nonzero)");
        check(geomlib_vec3_length(geomlib_vec3_sub(r.point_a, r.point_b)) < 1e-3f, "closest points coincide on intersection");
    }

    /* --- compare_meshes: identical meshes are identical --- */
    {
        geomlib_trimesh a, b;
        if (geomlib_create_sphere(&a, 1.0f, 12, 8) == GEOMLIB_MESH_SUCCESS &&
            geomlib_create_sphere(&b, 1.0f, 12, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_mesh_difference d = geomlib_compare_meshes(&a, &b);
            std::printf("compare identical: hausdorff=%.3e tri_diff=%zu\n",
                        d.hausdorff_distance, d.triangle_count_diff);
            check(d.triangle_count_diff == 0, "identical meshes have no triangle diff");
            check(d.hausdorff_distance < 1e-3f, "identical meshes have ~0 hausdorff distance");
            /* no free function: the struct owns nothing */
            geomlib_trimesh_free(&a);
            geomlib_trimesh_free(&b);
        }
    }

    /* --- Bounding sphere of a unit sphere around the origin --- */
    {
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_bounding_sphere bs;
            int rc = geomlib_bounding_sphere_mesh(&s, &bs);
            std::printf("bounding sphere rc=%d center=(%.3f,%.3f,%.3f) r=%.4f\n",
                        rc, bs.center.x, bs.center.y, bs.center.z, bs.radius);
            check(rc == GEOMLIB_MESH_SUCCESS, "bounding_sphere_mesh succeeds");
            check(near(bs.radius, 1.0, 0.05), "bounding sphere radius ~ 1");
            check(geomlib_vec3_length(bs.center) < 0.05f, "bounding sphere centered near origin");
            geomlib_trimesh_free(&s);
        }

        /* Exact, asymmetric point set: the sphere around two points
         * (0,0,0) and (10,0,0) has center (5,0,0) and radius 5. This pins the
         * center midpoint and the radius (symmetric meshes hide both). */
        geomlib_vec3 two[2] = {{0,0,0},{10,0,0}};
        geomlib_bounding_sphere tb;
        if (geomlib_bounding_sphere_points(two, 2, &tb) == GEOMLIB_MESH_SUCCESS) {
            std::printf("two-point bounding sphere center=(%.3f,%.3f,%.3f) r=%.3f\n",
                        tb.center.x, tb.center.y, tb.center.z, tb.radius);
            check(near(tb.center.x, 5.0, 1e-3) && near(tb.center.y, 0.0, 1e-3),
                  "two-point bounding sphere center is the midpoint");
            check(near(tb.radius, 5.0, 1e-3), "two-point bounding sphere radius is half the span");
        }
    }

    if (failures != 0) {
        std::printf("%d extras test(s) failed\n", failures);
        return 1;
    }
    std::printf("All extras tests passed\n");
    return 0;
}
