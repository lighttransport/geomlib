/*
 * Deprecated remeshing wrappers (geomlib_remesh / _uniform / _adaptive).
 *
 * These used to run a broken incremental remesher that could hang and destroy
 * topology. They now delegate to geomlib_refine_edges()/geomlib_coarsen_edges()
 * and must terminate, stay watertight, and leave no orphan vertices.
 */
#include <geomlib/geomlib_remeshing.h>
#include <geomlib/geomlib_healing.h>
#include <geomlib/geomlib_mesh.h>

#include "test_groups.h"
#include <cstdio>
#include <cstdlib>
#include <vector>

static int failures = 0;
TEST_GROUPS("coarsen", "refine", "adaptive", "small_target");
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

    test_groups_report();
    if (failures != 0) {
        std::printf("%d remeshing test(s) failed\n", failures);
        return 1;
    }
    std::printf("All remeshing tests passed\n");
    return 0;
}
