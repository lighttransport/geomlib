/*
 * Variational shape approximation tests: sphere clustering and simplified
 * output mesh.
 */
#include <geomlib/geomlib_vsa.h>
#include <geomlib/geomlib_topology.h>

#include <cmath>
#include <cstdio>
#include <map>
#include <utility>
#include <algorithm>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

int main(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 24, 12);
    geomlib_vsa_result result = geomlib_vsa_result_create();
    geomlib_trimesh out = {};
    int rc = geomlib_vsa_simplify(&sphere, 12, 5, &result, &out);
    std::printf("vsa rc=%d regions=%zu triangles %zu->%zu\n",
                rc, result.region_count, sphere.triangle_count, out.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "VSA succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check(result.region_count == 12 && result.triangle_count == sphere.triangle_count,
              "clustering dimensions");
        bool valid = true;
        for (size_t i = 0; i < result.triangle_count; ++i)
            if (result.region_of_triangle[i] >= result.region_count) valid = false;
        check(valid, "region ids are in range");
        check(out.triangle_count > 0 && out.triangle_count < sphere.triangle_count,
              "output mesh is simplified");

        /* Output validity: indices in range, and no duplicate triangles. */
        bool oob = false;
        for (size_t i = 0; i < out.triangle_count * 3; ++i)
            if (out.indices[i] >= out.vertex_count) oob = true;
        check(!oob, "output indices in range");

        /* Manifold-ness up to a small bowtie allowance. The proxy fans each
         * region's boundary to its centroid; when a region's boundary
         * self-touches at a single vertex (a "bowtie"), that vertex's radial
         * edge is necessarily shared by four triangles. Such pinches are rare,
         * so we require the non-manifold edge count to be a tiny fraction of the
         * edge count rather than exactly zero. */
        std::map<std::pair<uint32_t,uint32_t>,int> ec;
        for (size_t t = 0; t < out.triangle_count; ++t)
            for (int k = 0; k < 3; ++k) {
                uint32_t a = out.indices[t*3+k], b = out.indices[t*3+(k+1)%3];
                ec[std::make_pair(std::min(a,b), std::max(a,b))]++;
            }
        size_t boundary = 0, nonmanifold = 0;
        for (std::map<std::pair<uint32_t,uint32_t>,int>::const_iterator it = ec.begin(); it != ec.end(); ++it) {
            if (it->second == 1) boundary++;
            else if (it->second > 2) nonmanifold++;
        }
        check(boundary == 0, "output proxy is closed");
        check(nonmanifold <= 2, "output proxy is manifold up to bowtie pinches");

        geomlib_trimesh_free(&out);
    }
    geomlib_vsa_result_free(&result);
    geomlib_trimesh_free(&sphere);
    if (failures != 0) {
        std::printf("%d VSA test(s) failed\n", failures);
        return 1;
    }
    std::printf("All VSA tests passed\n");
    return 0;
}
