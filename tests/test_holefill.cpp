/*
 * Hole filling: boundary-loop detection, hole geometry predicates, 2D ear
 * clipping and the fill pipeline.
 *
 * Uses a flat plate with a square hole (outer boundary ring + inner ring joined
 * by a quad strip). The plate has exactly two boundary loops: the inner square
 * hole (area 1, perimeter 4) and the outer square boundary (area 4, perimeter
 * 8), both planar. Only the low-level predicates and the fill-all path had no
 * unit tests.
 */
#include <geomlib/geomlib_holefill.h>
#include <geomlib/geomlib_mesh.h>

#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static bool near(float a, float b, float eps) { return std::fabs(a - b) <= eps; }

/* Flat plate in the z=0 plane with a square hole in the middle. */
static geomlib_trimesh make_plate(void)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 8, 8);
    geomlib_vec3 outer[4] = {{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0}};
    geomlib_vec3 inner[4] = {{-0.5f,-0.5f,0},{0.5f,-0.5f,0},{0.5f,0.5f,0},{-0.5f,0.5f,0}};
    for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, outer[i], NULL, NULL);
    for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, inner[i], NULL, NULL);
    for (int i = 0; i < 4; ++i) {
        uint32_t o0 = (uint32_t)i, o1 = (uint32_t)((i + 1) % 4);
        uint32_t i0 = (uint32_t)(4 + i), i1 = (uint32_t)(4 + (i + 1) % 4);
        geomlib_trimesh_add_triangle(&m, o0, o1, i0);
        geomlib_trimesh_add_triangle(&m, o1, i1, i0);
    }
    return m;
}

int main(void)
{
    /* --- detect_holes: two loops with the expected geometry --- */
    {
        geomlib_trimesh m = make_plate();
        geomlib_holes h = geomlib_detect_holes(&m);
        std::printf("plate holes=%zu\n", h.hole_count);
        check(h.hole_count == 2, "plate has two boundary loops");

        bool found_inner = false, found_outer = false;
        for (size_t i = 0; i < h.hole_count; ++i) {
            const geomlib_hole &hole = h.holes[i];
            check(hole.vertex_count == 4, "each loop is a 4-vertex square");
            if (near(hole.area_estimate, 1.0f, 0.05f) &&
                near(hole.perimeter, 4.0f, 0.05f)) found_inner = true;
            if (near(hole.area_estimate, 4.0f, 0.05f) &&
                near(hole.perimeter, 8.0f, 0.05f)) found_outer = true;
            check(hole.is_planar, "loop is planar");
            check(near(hole.planarity, 1.0f, 0.01f), "planarity is 1 for a flat loop");
            check(geomlib_is_hole_planar(&m, &hole, 1e-3f), "is_hole_planar true");
            check(near(geomlib_hole_area_estimate(&m, &hole), hole.area_estimate, 1e-3f),
                  "geomlib_hole_area_estimate matches the stored estimate");
            geomlib_vec3 c = geomlib_hole_centroid(&m, &hole);
            check(near(c.z, 0.0f, 1e-4f), "loop centroid lies in the plate plane");
        }
        check(found_inner, "inner square hole: area 1, perimeter 4");
        check(found_outer, "outer square boundary: area 4, perimeter 8");
        geomlib_holes_free(&h);
        geomlib_trimesh_free(&m);
    }

    /* --- fill_all_holes closes the inner hole --- */
    {
        geomlib_trimesh m = make_plate();
        geomlib_holes before = geomlib_detect_holes(&m);
        size_t n0 = before.hole_count;
        geomlib_fill_params fp = geomlib_fill_params_default(GEOMLIB_FILL_TANGENT_PLANE);
        int rc = geomlib_fill_all_holes(&m, &fp);
        geomlib_holes after = geomlib_detect_holes(&m);
        std::printf("fill_all_holes rc=%d holes %zu->%zu tris=%zu\n",
                    rc, n0, after.hole_count, m.triangle_count);
        check(rc == GEOMLIB_MESH_SUCCESS, "fill_all_holes succeeds");
        check(after.hole_count == 0, "all holes are filled");
        check(m.triangle_count > 8, "filling added triangles");
        geomlib_holes_free(&before);
        geomlib_holes_free(&after);
        geomlib_trimesh_free(&m);
    }

    /* --- ear clipping a square yields two triangles --- */
    {
        geomlib_vec2 sq[4] = {{0,0},{1,0},{1,1},{0,1}};
        uint32_t tri[12];
        size_t n = 0;
        int rc = geomlib_ear_clipping(sq, 4, tri, &n);
        std::printf("ear_clipping rc=%d ntri=%zu\n", rc, n);
        check(rc == GEOMLIB_MESH_SUCCESS, "ear_clipping succeeds");
        check(n == 2, "square triangulates into two triangles");
        bool valid = true;
        for (size_t i = 0; i < n * 3; ++i) if (tri[i] > 3) valid = false;
        check(valid, "ear-clipping indices are in range");
    }

    /* --- fill_natural closes the inner hole --- */
    {
        geomlib_trimesh m2 = make_plate();
        geomlib_holes h2 = geomlib_detect_holes(&m2);
        geomlib_fill_params fp = geomlib_fill_params_default(GEOMLIB_FILL_NATURAL);
        size_t t0 = m2.triangle_count;
        int rc = geomlib_fill_natural(&m2, &h2.holes[0], &fp);
        std::printf("fill_natural rc=%d T %zu->%zu\n", rc, t0, m2.triangle_count);
        check(rc == GEOMLIB_MESH_SUCCESS, "fill_natural succeeds");
        check(m2.triangle_count > t0, "fill_natural adds triangles");
        geomlib_holes_free(&h2);
        geomlib_trimesh_free(&m2);
    }

    /* --- fair_filled_region runs on a simple patch --- */
    {
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 4, 2);
        geomlib_vec3 p[4] = {{0,0,0},{1,0,0},{1,1,0.1f},{0,1,0}};
        for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, p[i], NULL, NULL);
        geomlib_trimesh_add_triangle(&m, 0, 1, 2);
        geomlib_trimesh_add_triangle(&m, 0, 2, 3);
        uint32_t region[4] = {0, 1, 2, 3};
        int rc = geomlib_fair_filled_region(&m, region, 4, 3, 0.5f);
        check(rc == GEOMLIB_MESH_SUCCESS, "fair_filled_region succeeds");
        geomlib_trimesh_free(&m);
    }

    /* --- empty mesh: no holes, safe fill --- */
    {
        geomlib_trimesh e;
        geomlib_trimesh_init(&e, 0, 0);
        geomlib_holes h = geomlib_detect_holes(&e);
        check(h.hole_count == 0, "empty mesh has no holes");
        geomlib_holes_free(&h);
        geomlib_fill_params fp = geomlib_fill_params_default(GEOMLIB_FILL_ADVANCING_FRONT);
        check(geomlib_fill_all_holes(&e, &fp) == GEOMLIB_MESH_SUCCESS,
              "fill_all_holes on empty mesh succeeds");
        geomlib_trimesh_free(&e);
    }

    if (failures != 0) {
        std::printf("%d holefill test(s) failed\n", failures);
        return 1;
    }
    std::printf("All holefill tests passed\n");
    return 0;
}
