/*
 * Marching tetrahedra test: extract a unit sphere isosurface and check
 * volume and watertightness.
 */
#include <geomlib/geomlib_marching_tets.h>
#include <geomlib/geomlib_topology.h>

#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

int main(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 32, 16);
    geomlib_sdf sdf = geomlib_mesh_to_sdf_resolution(&sphere, 32);
    check(sdf.values != NULL, "SDF generated");
    if (sdf.values) {
        geomlib_trimesh out = {};
        int rc = geomlib_sdf_marching_tets(&sdf, &out);
        double vol = rc == GEOMLIB_MESH_SUCCESS ? geomlib_trimesh_volume(&out) : 0.0;
        geomlib_manifold_analysis a = {};
        if (rc == GEOMLIB_MESH_SUCCESS) a = geomlib_analyze_manifold(&out);
        std::printf("marching tets rc=%d triangles=%zu volume=%.4f closed=%d\n",
                    rc, out.triangle_count, vol, a.is_closed);
        check(rc == GEOMLIB_MESH_SUCCESS && out.triangle_count > 100,
              "marching tetrahedra produces a mesh");
        check(std::fabs(fabs(vol) - 4.18879) < 0.5, "sphere volume is approximately correct");
        check(a.is_closed, "extracted surface is watertight");
        /* The surface must lie where the SDF is, not mirrored outside it: its
         * centroid has to be near the sphere centre (origin). A sign error in
         * the grid-to-world mapping keeps the volume and closedness but throws
         * the mesh out of the volume domain. */
        double cx = 0, cy = 0, cz = 0;
        for (size_t i = 0; i < out.vertex_count; ++i) {
            cx += out.vertices[i].x; cy += out.vertices[i].y; cz += out.vertices[i].z;
        }
        cx /= (double)out.vertex_count; cy /= (double)out.vertex_count; cz /= (double)out.vertex_count;
        std::printf("extracted centroid=(%.3f,%.3f,%.3f)\n", cx, cy, cz);
        check(std::fabs(cx) < 0.3 && std::fabs(cy) < 0.3 && std::fabs(cz) < 0.3,
              "extracted surface centroid is at the sphere centre");
        geomlib_manifold_analysis_free(&a);
        geomlib_trimesh_free(&out);
    }
    geomlib_sdf_free(&sdf);
    geomlib_trimesh_free(&sphere);
    if (failures != 0) {
        std::printf("%d marching tetrahedra test(s) failed\n", failures);
        return 1;
    }
    std::printf("All marching tetrahedra tests passed\n");
    return 0;
}
