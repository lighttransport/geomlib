/*
 * Deprecated remeshing wrappers (geomlib_remesh / _uniform / _adaptive).
 *
 * These used to run a broken incremental remesher that could hang and destroy
 * topology. They now delegate to geomlib_refine_edges()/geomlib_coarsen_edges()
 * and must terminate, stay watertight, and leave no orphan vertices.
 */
#include <geomlib/geomlib_remeshing.h>
#include <geomlib/geomlib_bvh.h>
#include <geomlib/geomlib_healing.h>
#include <geomlib/geomlib_mesh.h>

#include "test_groups.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static int failures = 0;
TEST_GROUPS("coarsen", "refine", "adaptive", "small_target", "options");
static void check(bool ok, const char *name)
{
    g_checks_run++;
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static bool watertight(const geomlib_trimesh &m)
{
    geomlib_mesh_issues issues;
    if (geomlib_analyze_mesh_topology(&m, &issues) != GEOMLIB_MESH_SUCCESS) return false;
    return issues.is_watertight && issues.boundary_edges == 0;
}

static size_t orphan_vertices(const geomlib_trimesh &m)
{
    std::vector<char> used(m.vertex_count, 0);
    for (size_t i = 0; i < m.triangle_count * 3; ++i) used[m.indices[i]] = 1;
    size_t unused = 0;
    for (size_t i = 0; i < m.vertex_count; ++i) if (!used[i]) unused++;
    return unused;
}

static void run_case(float target, int iterations, const char *tag)
{
    geomlib_trimesh m;
    if (geomlib_create_sphere(&m, 1.0f, 16, 8) != GEOMLIB_MESH_SUCCESS) {
        check(false, "sphere created");
        return;
    }
    size_t t0 = m.triangle_count;

    int rc = geomlib_remesh_uniform(&m, target, iterations);
    std::printf("remesh_uniform %s t=%.2f rc=%d tris %zu->%zu\n",
                tag, target, rc, t0, m.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "remesh_uniform returns success");
    check(watertight(m), "uniform remesh keeps the mesh watertight");
    check(orphan_vertices(m) == 0, "uniform remesh leaves no orphan vertices");
    geomlib_trimesh_free(&m);
}

static void weld(geomlib_trimesh *m)
{
    geomlib_remove_duplicate_vertices(m, 1e-6f);
    geomlib_remove_degenerate_triangles(m, 1e-12f);
}

static double volume(const geomlib_trimesh &m)
{
    double sum = 0;
    for (size_t t = 0; t < m.triangle_count; ++t)
        sum += geomlib_vec3_dot(m.vertices[m.indices[t * 3]],
                                geomlib_vec3_cross(m.vertices[m.indices[t * 3 + 1]],
                                                   m.vertices[m.indices[t * 3 + 2]])) / 6.0;
    return std::fabs(sum);
}

static double worst_distance(const geomlib_trimesh &m, const geomlib_bvh &surface)
{
    double worst = 0;
    for (size_t i = 0; i < m.vertex_count; ++i) {
        geomlib_vec3 closest;
        float d = 0;
        geomlib_bvh_closest_point(&surface, m.vertices[i], &closest, &d, NULL);
        worst = std::fmax(worst, d);
    }
    return worst;
}

static void run_options()
{
    /* The thresholds bound the edge lengths. */
    size_t count[3];
    for (int k = 0; k < 3; ++k) {
        geomlib_trimesh m;
        geomlib_create_plane(&m, 1.0f, 1.0f, 20);
        geomlib_remeshing_params p = geomlib_remeshing_params_default(GEOMLIB_REMESH_UNIFORM, 0.05f);
        p.collapse_threshold = k == 2 ? 1.9f : 0.01f;
        p.split_threshold = k == 0 ? 1.0f : 2.0f;
        check(geomlib_remesh(&m, &p) == GEOMLIB_MESH_SUCCESS, "remesh with thresholds");
        geomlib_remeshing_stats s;
        geomlib_compute_remeshing_stats(&m, &s);
        if (k < 2) check(s.max_edge_length <= 0.05f * p.split_threshold * 1.0001f,
                         "split_threshold bounds the longest edge");
        count[k] = m.triangle_count;
        geomlib_trimesh_free(&m);
    }
    check(count[0] > count[1] && count[2] < count[1], "the thresholds change the density");
    {
        geomlib_trimesh m;
        geomlib_create_plane(&m, 1.0f, 1.0f, 4);
        geomlib_remeshing_params p = geomlib_remeshing_params_default(GEOMLIB_REMESH_UNIFORM, 0.1f);
        p.collapse_threshold = p.split_threshold;
        check(geomlib_remesh(&m, &p) == GEOMLIB_MESH_ERROR_INVALID, "crossed thresholds are refused");
        geomlib_trimesh_free(&m);
    }

    /* Collapsing leaves the surface; projection returns to it. */
    geomlib_trimesh ball;
    geomlib_create_sphere(&ball, 1.0f, 48, 24);
    weld(&ball);
    geomlib_bvh surface;
    geomlib_bvh_build(&surface, &ball, GEOMLIB_BVH_QUALITY_MEDIUM);
    double distance[2], angle[2];
    for (int k = 0; k < 2; ++k) {
        geomlib_trimesh m;
        geomlib_create_sphere(&m, 1.0f, 48, 24);
        weld(&m);
        geomlib_remeshing_params p = geomlib_remeshing_params_default(GEOMLIB_REMESH_UNIFORM, 0.15f);
        p.project_to_surface = k == 1;
        p.smoothing_iterations = k ? 5 : 0;
        check(geomlib_remesh(&m, &p) == GEOMLIB_MESH_SUCCESS && watertight(m), "projected remesh is watertight");
        distance[k] = worst_distance(m, surface);
        geomlib_remeshing_stats s;
        geomlib_compute_remeshing_stats(&m, &s);
        angle[k] = s.min_angle;
        geomlib_trimesh_free(&m);
    }
    std::printf("sphere: distance %.5f -> %.7f, min angle %.1f -> %.1f\n",
                distance[0], distance[1], angle[0], angle[1]);
    check(distance[0] > 1e-3 && distance[1] < 1e-5, "project_to_surface puts vertices on the surface");
    check(angle[1] > angle[0] + 2.0, "smoothing improves the worst angle");
    geomlib_bvh_free(&surface);
    geomlib_trimesh_free(&ball);

    /* Smoothing keeps the edges of a box, unless told not to look for them. */
    geomlib_trimesh box;
    geomlib_create_box(&box, 1.0f, 0.6f, 0.35f);
    geomlib_bvh box_surface;
    geomlib_bvh_build(&box_surface, &box, GEOMLIB_BVH_QUALITY_MEDIUM);
    for (int k = 0; k < 2; ++k) {
        geomlib_trimesh m;
        geomlib_create_box(&m, 1.0f, 0.6f, 0.35f);
        weld(&m);
        geomlib_remeshing_params p = geomlib_remeshing_params_default(GEOMLIB_REMESH_UNIFORM, 0.2f);
        p.collapse_threshold = 0.01f;
        p.smoothing_iterations = 5;
        if (k) p.feature_angle = 0.0f;
        check(geomlib_remesh(&m, &p) == GEOMLIB_MESH_SUCCESS && watertight(m), "smoothed box is watertight");
        double v = volume(m), off = worst_distance(m, box_surface);
        std::printf("box with feature_angle %.0f: volume %.5f, distance %.5f\n", p.feature_angle, v, off);
        check(k ? off > 1e-3 : off < 1e-6 && std::fabs(v - 0.21) < 1e-5, "smoothing respects feature_angle");
        geomlib_trimesh_free(&m);
    }
    /* Collapsing keeps them too, corners included. */
    for (int k = 0; k < 2; ++k) {
        geomlib_trimesh m;
        geomlib_create_box(&m, 1.0f, 0.6f, 0.35f);
        weld(&m);
        geomlib_remeshing_params p = geomlib_remeshing_params_default(GEOMLIB_REMESH_UNIFORM, 0.12f);
        if (k) p.feature_angle = 0.0f;
        check(geomlib_remesh(&m, &p) == GEOMLIB_MESH_SUCCESS && watertight(m), "remeshed box is watertight");
        double corner = 0.0, v = volume(m);
        for (size_t i = 0; i < box.vertex_count; ++i) {
            double nearest = 1e9;
            for (size_t j = 0; j < m.vertex_count; ++j)
                nearest = std::fmin(nearest, geomlib_vec3_length(
                    geomlib_vec3_sub(m.vertices[j], box.vertices[i])));
            corner = std::fmax(corner, nearest);
        }
        std::printf("collapsed box with feature_angle %.0f: %zu triangles, volume %.5f, corners %.5f\n",
                    p.feature_angle, m.triangle_count, v, corner);
        check(k ? corner > 1e-2 : corner < 1e-6 && std::fabs(v - 0.21) < 1e-5,
              "collapsing respects feature_angle");
        geomlib_trimesh_free(&m);
    }
    geomlib_bvh_free(&box_surface);
    geomlib_trimesh_free(&box);
}

int main(int argc, char **argv)
{
    test_groups_init(argc, argv);
    /* Coarse target shrinks, fine target grows; both must stay watertight. */
    if (test_group("coarsen")) run_case(0.50f, 10, "coarsen");
    if (test_group("refine")) run_case(0.25f, 10, "refine");

    /* Adaptive wrapper (no hangs, still watertight). */
    if (test_group("adaptive")) {
        geomlib_trimesh m;
        if (geomlib_create_sphere(&m, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            int rc = geomlib_remesh_adaptive(&m, 0.20f, 0.30f, 10);
            check(rc == GEOMLIB_MESH_SUCCESS, "remesh_adaptive returns success");
            check(watertight(m), "adaptive remesh keeps the mesh watertight");
            geomlib_trimesh_free(&m);
        }
    }

    /* A very small target previously hung forever. It must return. */
    if (test_group("small_target")) {
        geomlib_trimesh m;
        if (geomlib_create_sphere(&m, 1.0f, 8, 6) == GEOMLIB_MESH_SUCCESS) {
            int rc = geomlib_remesh_uniform(&m, 0.05f, 5);
            check(rc == GEOMLIB_MESH_SUCCESS, "small-target remesh returns (no hang)");
            check(watertight(m), "small-target remesh keeps the mesh watertight");
            geomlib_trimesh_free(&m);
        }
    }

    if (test_group("options")) run_options();

    test_groups_report();
    if (failures != 0) {
        std::printf("%d remeshing test(s) failed\n", failures);
        return 1;
    }
    std::printf("All remeshing tests passed\n");
    return 0;
}
