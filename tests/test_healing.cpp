/*
 * Mesh healing: topology analysis, duplicate-vertex merging, degenerate-triangle
 * removal, orientation repair and the combined repair pipeline.
 *
 * These public functions had no unit tests. The checks pin the documented
 * behaviour and the invariants that matter in practice: merged vertices are
 * actually gone from the vertex array (not just remapped), degenerate faces are
 * removed, and a repaired closed mesh reports no duplicates or degenerates.
 */
#include <geomlib/geomlib_healing.h>
#include <geomlib/geomlib_mesh.h>

#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static void add_tri(geomlib_trimesh *m, uint32_t a, uint32_t b, uint32_t c)
{
    geomlib_trimesh_add_triangle(m, a, b, c);
}

int main(void)
{
    /* --- analyze_mesh_topology on a clean closed sphere --- */
    {
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_mesh_issues is;
            check(geomlib_analyze_mesh_topology(&s, &is) == GEOMLIB_MESH_SUCCESS,
                  "analyze rc");
            check(is.is_watertight && is.boundary_edges == 0, "sphere watertight");
            check(is.is_manifold, "sphere manifold");
            check(is.is_oriented && is.inconsistent_faces == 0, "sphere oriented");
            check(is.duplicate_vertices == 0, "sphere has no duplicate vertices");
            check(is.degenerate_triangles == 0, "sphere has no degenerate triangles");
            geomlib_trimesh_free(&s);
        }
    }

    /* --- remove_duplicate_vertices: report count AND compact the array --- */
    {
        /* Quad as a triangle soup with all six corners duplicated. */
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 6, 2);
        geomlib_vec3 p[4] = {{0,0,0},{1,0,0},{1,1,0},{0,1,0}};
        geomlib_trimesh_add_vertex(&m, p[0], NULL, NULL);
        geomlib_trimesh_add_vertex(&m, p[1], NULL, NULL);
        geomlib_trimesh_add_vertex(&m, p[2], NULL, NULL);
        geomlib_trimesh_add_vertex(&m, p[0], NULL, NULL);
        geomlib_trimesh_add_vertex(&m, p[2], NULL, NULL);
        geomlib_trimesh_add_vertex(&m, p[3], NULL, NULL);
        add_tri(&m, 0, 1, 2);
        add_tri(&m, 3, 4, 5);

        int merged = geomlib_remove_duplicate_vertices(&m, 1e-6f);
        std::printf("remove_duplicate_vertices merged=%d V=%zu T=%zu\n",
                    merged, m.vertex_count, m.triangle_count);
        check(merged == 2, "reports 2 merged vertices");
        check(m.vertex_count == 4, "vertex array is compacted to 4");
        check(m.triangle_count == 2, "triangle count unchanged");
        bool indices_valid = true;
        for (size_t i = 0; i < m.triangle_count * 3; ++i)
            if (m.indices[i] >= m.vertex_count) indices_valid = false;
        check(indices_valid, "all indices reference surviving vertices");
        geomlib_mesh_issues is;
        geomlib_analyze_mesh_topology(&m, &is);
        check(is.duplicate_vertices == 0, "no duplicates remain after merge");
        /* A quad is an open disc: exactly four boundary edges. */
        check(is.boundary_edges == 4, "merged quad has a 4-edge boundary");
        geomlib_trimesh_free(&m);
    }

    /* --- remove_degenerate_triangles: removes the collinear triangle --- */
    {
        geomlib_trimesh d;
        geomlib_trimesh_init(&d, 4, 2);
        geomlib_vec3 dp[4] = {{0,0,0},{1,0,0},{0,1,0},{0.5f,0,0}};
        for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&d, dp[i], NULL, NULL);
        add_tri(&d, 0, 1, 2);   /* good */
        add_tri(&d, 0, 1, 3);   /* collinear, zero area */
        int removed = geomlib_remove_degenerate_triangles(&d, 1e-6f);
        std::printf("remove_degenerate_triangles removed=%d T=%zu\n", removed, d.triangle_count);
        check(removed == 1, "reports 1 removed triangle");
        check(d.triangle_count == 1, "only the good triangle remains");
        geomlib_trimesh_free(&d);
    }

    /* --- repair_mesh: the combined pipeline cleans duplicates + degenerates --- */
    {
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 8, 4);
        geomlib_vec3 p[8] = {
            {0,0,0},{1,0,0},{0,1,0},          /* good triangle */
            {0,0,0},{1,0,0},{0,1,0},          /* duplicated corners */
            {0.5f,0,0},                        /* collinear helper */
            {0,0,1}
        };
        for (int i = 0; i < 8; ++i) geomlib_trimesh_add_vertex(&m, p[i], NULL, NULL);
        add_tri(&m, 0, 1, 2);   /* good */
        add_tri(&m, 3, 4, 5);   /* duplicate of good */
        add_tri(&m, 0, 1, 6);   /* degenerate */
        add_tri(&m, 2, 1, 7);   /* valid */

        geomlib_mesh_issues before;
        geomlib_analyze_mesh_topology(&m, &before);
        int rc = geomlib_repair_mesh(&m, false);
        geomlib_mesh_issues after;
        geomlib_analyze_mesh_topology(&m, &after);
        std::printf("repair rc=%d V %zu degen %zu->%zu dup %zu->%zu\n",
                    rc, m.vertex_count, before.degenerate_triangles,
                    after.degenerate_triangles, before.duplicate_vertices,
                    after.duplicate_vertices);
        check(rc == GEOMLIB_MESH_SUCCESS, "repair_mesh succeeds");
        check(after.degenerate_triangles == 0, "repair removes degenerate triangles");
        check(after.duplicate_vertices == 0, "repair merges duplicate vertices");
        check(m.vertex_count < 8, "repair compacts the vertex array");
        geomlib_trimesh_free(&m);
    }

    /* --- fix_face_orientation on an inconsistently wound open fan --- */
    {
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 5, 3);
        geomlib_vec3 p[5] = {{0,0,0},{1,0,0},{0,1,0},{-1,0,0},{0,-1,0}};
        for (int i = 0; i < 5; ++i) geomlib_trimesh_add_vertex(&m, p[i], NULL, NULL);
        add_tri(&m, 0, 1, 2);
        add_tri(&m, 0, 2, 3);
        add_tri(&m, 0, 3, 4);
        /* Flip one triangle so the fan is inconsistent. */
        uint32_t t = m.indices[3]; m.indices[3] = m.indices[4]; m.indices[4] = t;

        /* The analyzer must actually detect the inconsistency before repair.
         * Without this negative check, an analyzer whose orientation test is
         * broken (always reports "oriented") would still pass every
         * post-repair assertion below. */
        {
            geomlib_mesh_issues broken;
            geomlib_analyze_mesh_topology(&m, &broken);
            check(!broken.is_oriented && broken.inconsistent_faces > 0,
                  "analyzer detects the inconsistently wound fan");
        }

        geomlib_orientation_params params = geomlib_orientation_params_default(
            GEOMLIB_ORIENT_PROPAGATION);
        int flipped = geomlib_fix_face_orientation(&m, &params, NULL);
        check(flipped == 1, "fix_face_orientation flips exactly the one bad face");
        geomlib_mesh_issues is;
        geomlib_analyze_mesh_topology(&m, &is);
        check(is.is_oriented && is.inconsistent_faces == 0,
              "fan is consistently oriented after repair");
        geomlib_trimesh_free(&m);
    }

    /* --- Empty mesh is a safe no-op --- */
    {
        geomlib_trimesh e;
        geomlib_trimesh_init(&e, 0, 0);
        check(geomlib_remove_duplicate_vertices(&e, 1e-6f) == 0,
              "duplicate merge on empty mesh is a no-op");
        check(geomlib_remove_degenerate_triangles(&e, 1e-6f) == 0,
              "degenerate removal on empty mesh is a no-op");
        geomlib_trimesh_free(&e);
    }

    if (failures != 0) {
        std::printf("%d healing test(s) failed\n", failures);
        return 1;
    }
    std::printf("All healing tests passed\n");
    return 0;
}
