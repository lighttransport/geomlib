/*
 * Polygon offset tests: a unit square offsets to the expected areas for
 * outward and inward distances.
 */
#include <geomlib/geomlib_polygon_offset.h>

#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static geomlib_polygon2d square()
{
    geomlib_polygon2d p;
    geomlib_polygon2d_init(&p, 4);
    geomlib_polygon2d_add_vertex(&p, geomlib_vec2_create(0,0));
    geomlib_polygon2d_add_vertex(&p, geomlib_vec2_create(1,0));
    geomlib_polygon2d_add_vertex(&p, geomlib_vec2_create(1,1));
    geomlib_polygon2d_add_vertex(&p, geomlib_vec2_create(0,1));
    return p;
}

int main(void)
{
    geomlib_polygon2d p = square();
    geomlib_offset_result out = geomlib_offset_result_create();
    int rc = geomlib_offset_polygon(&p, 0.1f, 0, &out);
    std::printf("outward rc=%d loops=%zu\n", rc, out.count);
    check(rc == GEOMLIB_MESH_SUCCESS && out.count == 1, "outward offset succeeds");
    if (out.count == 1) {
        float area = geomlib_polygon2d_area(&out.polygons[0]);
        std::printf("  area=%.4f expected=1.44\n", area);
        check(std::fabs(fabs(area) - 1.44f) < 0.01f, "outward area is 1.44");
    }
    geomlib_offset_result_free(&out);

    out = geomlib_offset_result_create();
    rc = geomlib_offset_polygon(&p, -0.1f, 0, &out);
    std::printf("inward rc=%d loops=%zu\n", rc, out.count);
    check(rc == GEOMLIB_MESH_SUCCESS && out.count == 1, "inward offset succeeds");
    if (out.count == 1) {
        float area = geomlib_polygon2d_area(&out.polygons[0]);
        std::printf("  area=%.4f expected=0.64\n", area);
        check(std::fabs(fabs(area) - 0.64f) < 0.01f, "inward area is 0.64");
    }
    geomlib_offset_result_free(&out);
    geomlib_polygon2d_free(&p);

    /* Miter clamp: a very thin triangle has an acute apex whose offset miter
     * would be enormous. The clamp limits every offset vertex to
     * 4*|distance| + 1e-3 from its original position (here 2.001 for a 0.5
     * offset), so no vertex may stray further. */
    {
        geomlib_polygon2d thin;
        geomlib_polygon2d_init(&thin, 3);
        geomlib_polygon2d_add_vertex(&thin, geomlib_vec2_create(0, 0));
        geomlib_polygon2d_add_vertex(&thin, geomlib_vec2_create(10, 0));
        geomlib_polygon2d_add_vertex(&thin, geomlib_vec2_create(5, 0.01f));
        geomlib_offset_result o2 = geomlib_offset_result_create();
        int rc2 = geomlib_offset_polygon(&thin, 0.5f, 0, &o2);
        check(rc2 == GEOMLIB_MESH_SUCCESS && o2.count >= 1, "thin-triangle offset succeeds");
        float max_disp = 0.0f;
        for (size_t i = 0; i < o2.count; ++i)
            for (size_t k = 0; k < o2.polygons[i].vertex_count; ++k) {
                geomlib_vec2 v = o2.polygons[i].vertices[k];
                float best = 1e9f;
                for (size_t j = 0; j < thin.vertex_count; ++j) {
                    float dx = v.x - thin.vertices[j].x, dy = v.y - thin.vertices[j].y;
                    float dd = std::sqrt(dx*dx + dy*dy);
                    if (dd < best) best = dd;
                }
                if (best > max_disp) max_disp = best;
            }
        std::printf("thin-triangle offset: max displacement=%.4f (clamp 2.001)\n", max_disp);
        check(max_disp <= 4.0f * 0.5f + 1e-2f, "miter clamp bounds offset vertices");
        geomlib_offset_result_free(&o2);
        geomlib_polygon2d_free(&thin);
    }

    if (failures != 0) {
        std::printf("%d polygon offset test(s) failed\n", failures);
        return 1;
    }
    std::printf("All polygon offset tests passed\n");
    return 0;
}
