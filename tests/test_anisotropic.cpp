/*
 * Anisotropic remeshing tests: a sphere should gain vertices (refinement),
 * stay finite, and remain near the original surface.
 */
#include <geomlib/geomlib_anisotropic.h>
#include <geomlib/geomlib_healing.h>

#include <cmath>
#include <cstdio>
#include <map>
#include <utility>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

/* Edges without exactly one face on either side. */
static int open_edges(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t, uint32_t>, int> balance, uses;
    for (size_t i = 0; i < m.triangle_count * 3; ++i) {
        uint32_t a = m.indices[i], b = m.indices[i % 3 == 2 ? i - 2 : i + 1];
        std::pair<uint32_t, uint32_t> key(a < b ? a : b, a < b ? b : a);
        balance[key] += a < b ? 1 : -1;
        uses[key]++;
    }
    int open = 0;
    for (const auto &e : uses) if (e.second != 2 || balance[e.first] != 0) open++;
    return open;
}

int main(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    size_t v0 = sphere.vertex_count, t0 = sphere.triangle_count;

    geomlib_anisotropic_params params = geomlib_anisotropic_params_default(0.18f);
    params.iterations = 3;
    int rc = geomlib_remesh_anisotropic(&sphere, &params);
    std::printf("anisotropic rc=%d vertices %zu->%zu triangles %zu->%zu\n",
                rc, v0, sphere.vertex_count, t0, sphere.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "anisotropic remeshing succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        bool finite = true, on_surface = true;
        for (size_t i = 0; i < sphere.vertex_count; ++i) {
            geomlib_vec3 p = sphere.vertices[i];
            if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
                finite = false;
            float r = std::sqrt(p.x*p.x + p.y*p.y + p.z*p.z);
            if (std::fabs(r - 1.0f) > 0.1f) on_surface = false;
        }
        check(open_edges(sphere) == 0, "a closed mesh stays closed");
        check(finite, "all vertices are finite");
        check(on_surface, "vertices remain near the unit sphere");
        check(sphere.vertex_count >= v0, "refinement does not lose vertices");
        /* Exact counts pin the anisotropic metric length
         * sqrt(m00 x^2 + 2 m01 xy + m11 y^2): the sign of the cross term
         * changes the result by a couple of refinement passes. */
        check(sphere.vertex_count == 830, "exact refined vertex count");
        check(sphere.triangle_count == 1656, "exact refined triangle count");
    }
    geomlib_trimesh_free(&sphere);

    /* The 12 edges of a box are only split when they are not to be preserved. */
    for (int k = 0; k < 3; ++k) {
        geomlib_trimesh box;
        geomlib_create_box(&box, 1.0f, 0.6f, 0.35f);
        geomlib_remove_duplicate_vertices(&box, 1e-6f);
        geomlib_anisotropic_params p = geomlib_anisotropic_params_default(0.18f);
        if (k == 1) p.preserve_features = false;
        if (k == 2) p.feature_angle = 95.0f;
        check(geomlib_remesh_anisotropic(&box, &p) == GEOMLIB_MESH_SUCCESS, "box remeshing succeeds");
        int uses = 0;
        for (size_t i = 0; i < box.triangle_count * 3; ++i) {
            uint32_t a = box.indices[i], b = box.indices[i % 3 == 2 ? i - 2 : i + 1];
            geomlib_vec3 d = geomlib_vec3_sub(box.vertices[a], box.vertices[b]);
            int axes = (d.x != 0.0f) + (d.y != 0.0f) + (d.z != 0.0f);
            if (a < 8 && b < 8 && axes == 1) uses++;
        }
        std::printf("box %d: %zu triangles, %d uses of box edges\n", k, box.triangle_count, uses);
        check(box.triangle_count > 12, "the box is refined");
        check(open_edges(box) == 0, "a closed box stays closed");
        check(std::fabs(geomlib_trimesh_surface_area(&box) - 2.32f) < 1e-4f, "the box keeps its area");
        check(k == 0 ? uses == 24 : uses < 24, "sharp edges are split only if allowed");
        geomlib_trimesh_free(&box);
    }
    if (failures != 0) {
        std::printf("%d anisotropic test(s) failed\n", failures);
        return 1;
    }
    std::printf("All anisotropic tests passed\n");
    return 0;
}
