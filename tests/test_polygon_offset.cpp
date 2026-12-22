/*
 * Polygon offset tests: a unit square offsets to the expected areas for
 * outward and inward distances.
 */
#include <geomlib/geomlib_polygon_offset.h>

#include <cmath>
#include <cstdio>
#include <initializer_list>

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

    /* Round corners: the grown square is the square plus four strips plus the
     * polygon with that many sides in place of a full circle. */
    {
        geomlib_polygon2d sq = square();
        for (int segments : {4, 16, 64}) {
            geomlib_offset_result o = geomlib_offset_result_create();
            check(geomlib_offset_polygon(&sq, 0.5f, segments, &o) == GEOMLIB_MESH_SUCCESS &&
                  o.count == 1, "round offset succeeds");
            if (o.count == 1) {
                double disc = 0.5 * segments * std::sin(2.0 * 3.14159265358979 / segments) * 0.25;
                check(o.polygons[0].vertex_count == (size_t)segments + 4, "round offset vertex count");
                check(std::fabs(std::fabs(geomlib_polygon2d_area(&o.polygons[0])) - (3.0 + disc)) < 1e-4,
                      "round offset area");
                for (size_t k = 0; k < o.polygons[0].vertex_count; ++k) {
                    geomlib_vec2 v = o.polygons[0].vertices[k];
                    float x = std::fmax(std::fmax(-v.x, v.x - 1), 0.0f);
                    float y = std::fmax(std::fmax(-v.y, v.y - 1), 0.0f);
                    check(std::fabs(std::sqrt(x*x + y*y) - 0.5f) < 1e-5f, "round offset keeps the distance");
                }
            }
            geomlib_offset_result_free(&o);
        }
        /* Shrinking a convex shape opens no corner. */
        geomlib_offset_result o = geomlib_offset_result_create();
        geomlib_offset_polygon(&sq, -0.1f, 16, &o);
        check(o.count == 1 && o.polygons[0].vertex_count == 4 &&
              std::fabs(std::fabs(geomlib_polygon2d_area(&o.polygons[0])) - 0.64f) < 1e-4f,
              "shrinking keeps convex corners sharp");
        geomlib_offset_result_free(&o);
        geomlib_polygon2d_free(&sq);

        /* An L shape has one inner corner, which opens up when it shrinks. */
        geomlib_polygon2d ell;
        geomlib_polygon2d_init(&ell, 6);
        const float xy[6][2] = {{0,0},{2,0},{2,1},{1,1},{1,2},{0,2}};
        for (const auto &q : xy) geomlib_polygon2d_add_vertex(&ell, geomlib_vec2_create(q[0], q[1]));
        o = geomlib_offset_result_create();
        geomlib_offset_polygon(&ell, -0.2f, 32, &o);
        /* The sharp result has area 1.56; the arc keeps the corner's missing bit. */
        double kept = 0.04 - 0.25 * 0.5 * 32 * std::sin(2.0 * 3.14159265358979 / 32) * 0.04;
        check(o.count == 1 && o.polygons[0].vertex_count == 14 &&
              std::fabs(std::fabs(geomlib_polygon2d_area(&o.polygons[0])) - (1.56 + kept)) < 1e-4,
              "shrinking rounds inner corners");
        geomlib_offset_result_free(&o);
        geomlib_polygon2d_free(&ell);
    }

    if (failures != 0) {
        std::printf("%d polygon offset test(s) failed\n", failures);
        return 1;
    }
    std::printf("All polygon offset tests passed\n");
    return 0;
}
