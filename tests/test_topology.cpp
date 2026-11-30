/*
 * Topology: Euler characteristic, components, face adjacency, valence,
 * boundary test, and the duplicate-face / isolated-vertex cleanups.
 *
 * Ground truth: a closed sphere has chi = V - E + F = 2, genus 0, one
 * component; two disjoint triangles have two components; removal functions
 * return a success code and mutate the mesh in place.
 */
#include <geomlib/geomlib_topology.h>
#include <geomlib/geomlib_mesh.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

int main(void)
{
    /* --- Closed sphere: chi = 2, genus 0, one component, no boundaries --- */
    {
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_euler_characteristic e = geomlib_compute_euler_characteristic(&s);
            std::printf("sphere: V=%d E=%d F=%d chi=%d genus=%d comp=%d\n",
                        e.vertices, e.edges, e.faces, e.chi, e.genus, e.components);
            check(e.chi == 2, "sphere Euler characteristic = 2");
            check(e.genus == 0, "sphere genus = 0");
            check(e.boundaries == 0, "sphere has no boundary loops");
            check(e.components == 1, "sphere has one component");
            check(e.chi == e.vertices - e.edges + e.faces, "chi = V - E + F");

            geomlib_component_info ci = geomlib_find_connected_components(&s);
            check(ci.component_count == 1, "find_connected_components = 1");
            check(ci.component_face_counts[0] == s.triangle_count,
                  "the single component holds all faces");
            geomlib_component_info_free(&ci);

            geomlib_face_adjacency fa = geomlib_build_face_adjacency(&s);
            int bnd_entries = 0;
            for (size_t i = 0; i < s.triangle_count * 3; ++i)
                if (fa.neighbors[i] == UINT32_MAX) bnd_entries++;
            check(bnd_entries == 0, "closed sphere: every face has 3 neighbours");
            geomlib_face_adjacency_free(&fa);

            geomlib_valence_stats vs = geomlib_compute_valence_stats(&s);
            std::printf("sphere valence: min=%u max=%u avg=%.2f\n",
                        vs.min_valence, vs.max_valence, vs.avg_valence);
            check(vs.min_valence >= 3, "regular sphere valence >= 3");
            check(vs.max_valence >= vs.min_valence, "valence range ordered");
            geomlib_valence_stats_free(&vs);
            geomlib_trimesh_free(&s);
        }
    }

    /* --- Two disjoint triangles: two components, two boundary loops --- */
    {
        geomlib_trimesh d;
        geomlib_trimesh_init(&d, 6, 2);
        geomlib_vec3 v[6] = {{0,0,0},{1,0,0},{0,1,0},{10,0,0},{11,0,0},{10,1,0}};
        for (int i = 0; i < 6; ++i) geomlib_trimesh_add_vertex(&d, v[i], NULL, NULL);
        geomlib_trimesh_add_triangle(&d, 0, 1, 2);
        geomlib_trimesh_add_triangle(&d, 3, 4, 5);

        geomlib_euler_characteristic e = geomlib_compute_euler_characteristic(&d);
        std::printf("two triangles: chi=%d comp=%d boundaries=%d\n",
                    e.chi, e.components, e.boundaries);
        check(e.components == 2, "two disjoint triangles = 2 components");
        check(e.boundaries == 2, "two disjoint triangles = 2 boundary loops");

        geomlib_component_info ci = geomlib_find_connected_components(&d);
        check(ci.component_count == 2, "find_connected_components = 2");
        geomlib_component_info_free(&ci);

        geomlib_trimesh big;
        int rc = geomlib_extract_largest_component(&d, &big);
        check(rc == GEOMLIB_MESH_SUCCESS, "extract_largest_component succeeds");
        check(big.triangle_count == 1, "largest of two equal components is one triangle");
        check(big.vertex_count == 3, "largest component keeps its 3 vertices");
        geomlib_trimesh_free(&big);
        geomlib_trimesh_free(&d);
    }

    /* --- Boundary vertex test --- */
    {
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 4, 2);
        geomlib_vec3 v[4] = {{0,0,0},{1,0,0},{0,1,0},{1,1,0}};
        for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, v[i], NULL, NULL);
        geomlib_trimesh_add_triangle(&m, 0, 1, 2);
        geomlib_trimesh_add_triangle(&m, 1, 3, 2);
        check(geomlib_is_boundary_vertex(&m, 0), "corner vertex 0 is on the boundary");
        check(geomlib_is_boundary_vertex(&m, 3), "corner vertex 3 is on the boundary");
        geomlib_trimesh_free(&m);
    }

    /* --- Duplicate face and isolated vertex removal (return success, mutate) --- */
    {
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 4, 2);
        geomlib_vec3 v[4] = {{0,0,0},{1,0,0},{0,1,0},{9,9,9}}; /* v3 isolated */
        for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, v[i], NULL, NULL);
        geomlib_trimesh_add_triangle(&m, 0, 1, 2);
        geomlib_trimesh_add_triangle(&m, 0, 1, 2); /* exact duplicate */
        std::printf("before cleanup: V=%zu T=%zu\n", m.vertex_count, m.triangle_count);

        int rd = geomlib_remove_duplicate_faces(&m);
        check(rd == GEOMLIB_MESH_SUCCESS, "remove_duplicate_faces returns success");
        check(m.triangle_count == 1, "duplicate face removed");

        int ri = geomlib_remove_isolated_vertices(&m);
        check(ri == GEOMLIB_MESH_SUCCESS, "remove_isolated_vertices returns success");
        check(m.vertex_count == 3, "isolated vertex removed");
        bool indices_ok = true;
        for (size_t i = 0; i < m.triangle_count * 3; ++i)
            if (m.indices[i] >= m.vertex_count) indices_ok = false;
        check(indices_ok, "indices valid after cleanup");
        geomlib_trimesh_free(&m);
    }

    if (failures != 0) {
        std::printf("%d topology test(s) failed\n", failures);
        return 1;
    }
    std::printf("All topology tests passed\n");
    return 0;
}
