/* Navigation mesh tests: floor + obstacle + ramp/platform + unreachable platform. */
#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_navmesh.h>

#include <math.h>
#include <stdio.h>
#include <vector>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

static geomlib_vec3 V(float x, float y, float z) { return geomlib_vec3_create(x, y, z); }

/* Quad a,b,c,d given counter-clockwise as seen from its outward side. */
static void add_quad(geomlib_trimesh *m, geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c, geomlib_vec3 d)
{
    uint32_t base = (uint32_t)m->vertex_count;
    geomlib_trimesh_add_vertex(m, a, NULL, NULL);
    geomlib_trimesh_add_vertex(m, b, NULL, NULL);
    geomlib_trimesh_add_vertex(m, c, NULL, NULL);
    geomlib_trimesh_add_vertex(m, d, NULL, NULL);
    geomlib_trimesh_add_triangle(m, base, base + 1, base + 2);
    geomlib_trimesh_add_triangle(m, base, base + 2, base + 3);
}

static void add_box(geomlib_trimesh *m, float x0, float y0, float z0, float x1, float y1, float z1)
{
    add_quad(m, V(x0, y0, z1), V(x1, y0, z1), V(x1, y1, z1), V(x0, y1, z1)); /* top */
    add_quad(m, V(x0, y0, z0), V(x0, y1, z0), V(x1, y1, z0), V(x1, y0, z0)); /* bottom */
    add_quad(m, V(x0, y0, z0), V(x1, y0, z0), V(x1, y0, z1), V(x0, y0, z1)); /* -y */
    add_quad(m, V(x1, y1, z0), V(x0, y1, z0), V(x0, y1, z1), V(x1, y1, z1)); /* +y */
    add_quad(m, V(x0, y1, z0), V(x0, y0, z0), V(x0, y0, z1), V(x0, y1, z1)); /* -x */
    add_quad(m, V(x1, y0, z0), V(x1, y1, z0), V(x1, y1, z1), V(x1, y0, z1)); /* +x */
}

/* Does segment p-q (2D) intersect the open rectangle? */
static bool seg_hits_rect(geomlib_vec3 p, geomlib_vec3 q, float x0, float y0, float x1, float y1)
{
    for (int i = 0; i <= 200; ++i) {
        float t = i / 200.0f;
        float x = p.x + (q.x - p.x) * t, y = p.y + (q.y - p.y) * t;
        if (x > x0 && x < x1 && y > y0 && y < y1) return true;
    }
    return false;
}

int main()
{
    geomlib_trimesh env;
    geomlib_trimesh_init(&env, 64, 64);
    add_quad(&env, V(0, 0, 0), V(20, 0, 0), V(20, 20, 0), V(0, 20, 0)); /* floor */
    add_box(&env, 8, 4, 0, 12, 16, 1.2f);    /* obstacle: too tall to climb, interior too low to stand */
    add_box(&env, 1, 15, 0, 5, 19, 1);       /* platform with ramp */
    add_quad(&env, V(2, 10, 0), V(4, 10, 0), V(4, 15, 1), V(2, 15, 1)); /* ramp, ~11 deg */
    add_box(&env, 15, 15, 0, 19, 19, 1);     /* platform without ramp */

    geomlib_navmesh_params p = geomlib_navmesh_params_default();
    geomlib_navmesh nm;
    geomlib_navmesh_init(&nm);
    int rc = geomlib_navmesh_build(&env, &p, &nm);
    CHECK(rc == GEOMLIB_NAVMESH_SUCCESS);
    CHECK(nm.triangle_count > 0);
    CHECK(nm.portal_count > 0);
    printf("navmesh: %zu verts, %zu tris, %u regions, %zu portals, %zu spans\n",
           nm.vertex_count, nm.triangle_count, nm.region_count, nm.portal_count, nm.walkable_spans);

    /* every triangle CCW, portal CSR consistent */
    for (size_t t = 0; t < nm.triangle_count; ++t) {
        geomlib_vec3 a = nm.vertices[nm.triangles[t * 3]], b = nm.vertices[nm.triangles[t * 3 + 1]],
                     c = nm.vertices[nm.triangles[t * 3 + 2]];
        float ar = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
        CHECK(ar > 0);
    }
    CHECK(nm.portal_offsets[nm.triangle_count] == nm.portal_count);

    /* connectivity: floor and ramp platform in the same component */
    std::vector<uint32_t> lab(nm.triangle_count);
    size_t ncomp = geomlib_navmesh_components(&nm, lab.data());
    uint32_t pf = 0, pp = 0, pu = 0, pfar = 0;
    CHECK(geomlib_navmesh_find_poly(&nm, V(6, 10, 0), 1.5f, &pf, NULL) == GEOMLIB_NAVMESH_SUCCESS);
    CHECK(geomlib_navmesh_find_poly(&nm, V(16, 10, 0), 1.5f, &pfar, NULL) == GEOMLIB_NAVMESH_SUCCESS);
    CHECK(geomlib_navmesh_find_poly(&nm, V(3, 17, 1), 0.3f, &pp, NULL) == GEOMLIB_NAVMESH_SUCCESS);
    CHECK(geomlib_navmesh_find_poly(&nm, V(17, 17, 1), 0.3f, &pu, NULL) == GEOMLIB_NAVMESH_SUCCESS);
    printf("components: %zu\n", ncomp);
    CHECK(ncomp >= 3); /* floor+ramp+platform, unreachable platform, obstacle top */
    CHECK(lab[pf] == lab[pfar]);
    CHECK(lab[pf] == lab[pp]);
    CHECK(lab[pf] != lab[pu]);

    /* nothing walkable inside the obstacle footprint at floor level */
    CHECK(geomlib_navmesh_find_poly(&nm, V(10, 10, 0), 0.5f, NULL, NULL) == GEOMLIB_NAVMESH_NO_POLY);

    /* path around the obstacle */
    geomlib_vec3 path[256];
    size_t np = 0;
    float len = 0;
    rc = geomlib_navmesh_find_path(&nm, V(6, 10, 0), V(16, 10, 0), path, 256, &np, &len);
    CHECK(rc == GEOMLIB_NAVMESH_SUCCESS);
    printf("path around obstacle: %zu points, length %.3f\n", np, len);
    for (size_t i = 0; i < np; ++i) printf("  (%.2f, %.2f, %.2f)\n", path[i].x, path[i].y, path[i].z);
    /* taut detour around a 4x12 box with 0.4 clearance ~ 19.0 (straight line 10) */
    CHECK(len > 17.5f && len < 21.5f);
    CHECK(np >= 4);
    for (size_t i = 0; i + 1 < np; ++i) CHECK(!seg_hits_rect(path[i], path[i + 1], 8.05f, 4.05f, 11.95f, 15.95f));
    if (np >= 2) {
        CHECK(fabsf(path[0].x - 6) < 1e-3f && fabsf(path[np - 1].x - 16) < 1e-3f);
    }

    /* up the ramp onto the platform */
    rc = geomlib_navmesh_find_path(&nm, V(6, 10, 0), V(3, 17, 1), path, 256, &np, &len);
    CHECK(rc == GEOMLIB_NAVMESH_SUCCESS);
    printf("path to platform: %zu points, length %.3f, end z %.3f\n", np, len, np ? path[np - 1].z : -1.0f);
    CHECK(np >= 2 && fabsf(path[np - 1].z - 1.0f) < 0.25f);
    CHECK(len > 7.6f && len < 12.0f); /* straight 3D distance ~7.7 */

    /* unreachable: platform without a ramp, and the top of the obstacle */
    rc = geomlib_navmesh_find_path(&nm, V(6, 10, 0), V(17, 17, 1), path, 256, &np, &len);
    CHECK(rc == GEOMLIB_NAVMESH_NO_PATH);
    rc = geomlib_navmesh_find_path(&nm, V(6, 10, 0), V(10, 10, 1.2f), path, 256, &np, &len);
    CHECK(rc == GEOMLIB_NAVMESH_NO_PATH);
    /* off the navmesh entirely */
    rc = geomlib_navmesh_find_path(&nm, V(6, 10, 0), V(50, 50, 0), path, 256, &np, &len);
    CHECK(rc == GEOMLIB_NAVMESH_NO_POLY);

    /* raycast: blocked by the obstacle, free along open floor */
    float th = 0;
    CHECK(geomlib_navmesh_raycast(&nm, V(6, 10, 0), V(16, 10, 0), &th) == 1);
    CHECK(th > 0.1f && th < 0.25f); /* hits near x = 7.6 */
    CHECK(geomlib_navmesh_raycast(&nm, V(6, 2, 0), V(18, 2, 0), &th) == 0);
    CHECK(th == 1.0f);

    geomlib_navmesh_free(&nm);
    geomlib_trimesh_free(&env);
    if (g_fail) { fprintf(stderr, "%d failure(s)\n", g_fail); return 1; }
    printf("All navmesh tests passed\n");
    return 0;
}
