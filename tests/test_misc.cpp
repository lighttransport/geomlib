/*
 * Misc coverage: signed-distance fields, tetrahedron geometry, polygon
 * containers, and mesh optimization utilities.
 *
 * SDF distances are checked against a unit sphere (distance = |p| - 1); tetra
 * volume against 1/6 for the standard corner simplex; dihedral/circumsphere
 * against a regular tetrahedron; and the optimization utilities against
 * documented behavior.
 */
#include <geomlib/geomlib_sdf.h>
#include <geomlib/geomlib_tetramesh.h>
#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_optimize.h>
#include <geomlib/geomlib_bvh.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}
static bool near(float a, float b, float e) { return std::fabs(a - b) <= e; }

int main(void)
{
    /* --- Tetrahedron geometry --- */
    {
        geomlib_vec3 a = {0,0,0}, b = {1,0,0}, c = {0,1,0}, d = {0,0,1};
        check(near(geomlib_tetrahedron_volume(a,b,c,d), 1.0f/6.0f, 1e-5f),
              "unit corner tetra volume = 1/6");
        geomlib_vec3 r0 = {1,1,1}, r1 = {1,-1,-1}, r2 = {-1,1,-1}, r3 = {-1,-1,1};
        check(near(geomlib_tetrahedron_dihedral_angle(r0,r1,r2,r3,0), 70.5288f, 0.05f),
              "regular tetra dihedral = 70.5288");
        geomlib_vec3 cc; float cr;
        geomlib_tetrahedron_circumsphere(r0,r1,r2,r3,&cc,&cr);
        check(near(cr, 1.7320508f, 1e-3f) && geomlib_vec3_length(cc) < 1e-4f,
              "regular tetra circumsphere: origin, radius sqrt3");
    }

    /* --- Polygon containers --- */
    {
        geomlib_polygon2d poly;
        geomlib_polygon2d_init(&poly, 4);
        geomlib_vec2 pts[4] = {{0,0},{0,1},{1,1},{1,0}};
        for (int i = 0; i < 4; ++i) geomlib_polygon2d_add_vertex(&poly, pts[i]);
        check(geomlib_polygon2d_is_clockwise(&poly),
              "polygon wound (0,0)(0,1)(1,1)(1,0) is clockwise");
        geomlib_polygon2d_clear(&poly);
        check(poly.vertex_count == 0, "polygon2d_clear empties the container");
        geomlib_polygon2d_free(&poly);

        geomlib_polygon3d p3;
        geomlib_polygon3d_init(&p3, 4);
        geomlib_vec3 q[4] = {{0,0,0},{2,0,0},{2,2,0},{0,2,0}};
        for (int i = 0; i < 4; ++i) geomlib_polygon3d_add_vertex(&p3, q[i]);
        geomlib_vec3 cen = geomlib_polygon3d_centroid(&p3);
        check(near(cen.x, 1.0f, 1e-4f) && near(cen.y, 1.0f, 1e-4f) && near(cen.z, 0.0f, 1e-4f),
              "polygon3d centroid = (1,1,0)");
        geomlib_polygon3d_clear(&p3);
        check(p3.vertex_count == 0, "polygon3d_clear empties the container");
        geomlib_polygon3d_free(&p3);

        geomlib_polymesh pm;
        geomlib_polymesh_init(&pm, 4, 4);
        geomlib_polymesh_clear(&pm);
        geomlib_polymesh_free(&pm);
    }

    /* --- Optimization utilities --- */
    {
        geomlib_vec3 h1 = {1,2,3}, h3 = {1,2,4};
        check(geomlib_hash_position(h1, 1.0f) == geomlib_hash_position(h1, 1.0f),
              "hash_position is deterministic");
        /* Pin the exact FNV-1a value: determinism alone lets a wrong hash
         * (e.g. the multiplier replaced by a divisor) through. */
        check(geomlib_hash_position(geomlib_vec3{1.0f, 2.0f, 3.0f}, 1.0f) == 1456420779u,
              "hash_position matches the reference FNV-1a value");
        check(geomlib_vertices_equal(h1, h1, 1e-5f), "vertices_equal identical");
        check(!geomlib_vertices_equal(h1, h3, 1e-5f), "vertices_equal differs by 1");

        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_cache_stats before = geomlib_analyze_vertex_cache(&s, 32);
            check(before.atvr >= 1.0f, "cache reuse ratio >= 1");
            uint32_t *ni = (uint32_t *)std::malloc(s.triangle_count * 3 * sizeof(uint32_t));
            int rc = geomlib_optimize_indices(&s, ni, GEOMLIB_VCACHE_FORSYTH, 32);
            check(rc == 0, "optimize_indices succeeds");
            std::free(ni);
            geomlib_trimesh_free(&s);
        }
    }

    /* --- SDF: distances, queries, dilate/erode --- */
    {
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_bvh bvh;
            geomlib_bvh_build(&bvh, &s, GEOMLIB_BVH_QUALITY_MEDIUM);
            float du = geomlib_compute_unsigned_distance(&s, &bvh, geomlib_vec3{0,0,0});
            check(near(du, 0.96f, 0.1f), "unsigned distance origin -> sphere ~ 1");
            float ds_in = geomlib_compute_signed_distance(&s, &bvh, geomlib_vec3{0,0,0});
            check(ds_in < 0.0f, "inside point has negative signed distance");
            float ds_out = geomlib_compute_signed_distance(&s, &bvh, geomlib_vec3{3,0,0});
            check(near(ds_out, 2.0f, 0.1f), "outside distance (3,0,0) ~ 2");

            /* Build an SDF and query it. */
            geomlib_sdf_params p;
            std::memset(&p, 0, sizeof(p));
            p.voxel_size = 0.1f;
            p.narrow_band = false;
            p.compute_sign = true;
            p.use_bvh = true;
            p.padding = 2.0f;
            geomlib_sdf sdf = geomlib_mesh_to_sdf(&s, &p);
            check(geomlib_sdf_is_inside(&sdf, geomlib_vec3{0,0,0}), "origin is inside");
            check(!geomlib_sdf_is_inside(&sdf, geomlib_vec3{3,0,0}), "far point is outside");
            geomlib_vec3 n = geomlib_sdf_query_normal(&sdf, geomlib_vec3{1.1f,0,0});
            check(n.x > 0.5f, "surface normal at (1.1,0,0) points outward");
            int32_t vx, vy, vz;
            check(geomlib_sdf_world_to_voxel(&sdf, geomlib_vec3{0,0,0}, &vx, &vy, &vz) &&
                  vx >= 0 && vx < (int32_t)sdf.resolution[0],
                  "world_to_voxel maps the origin into range");
            geomlib_sdf_free(&sdf);

            /* Dilate: a point just outside becomes inside. */
            geomlib_sdf sdfa = geomlib_mesh_to_sdf(&s, &p);
            bool before = geomlib_sdf_is_inside(&sdfa, geomlib_vec3{1.15f,0,0});
            int rcd = geomlib_sdf_dilate(&sdfa, 0.3f);
            bool after = geomlib_sdf_is_inside(&sdfa, geomlib_vec3{1.15f,0,0});
            check(rcd == 0 && !before && after, "dilate expands the solid");
            geomlib_sdf_free(&sdfa);

            /* Erode: the center becomes outside for a large erosion. */
            geomlib_sdf sdfe = geomlib_mesh_to_sdf(&s, &p);
            int rce = geomlib_sdf_erode(&sdfe, 2.0f);
            check(rce == 0 && !geomlib_sdf_is_inside(&sdfe, geomlib_vec3{0,0,0}),
                  "erode shrinks the solid");
            geomlib_sdf_free(&sdfe);

            check(geomlib_compute_optimal_voxel_size(&s, 32) > 0.0f,
                  "optimal voxel size is positive");
            geomlib_bvh_free(&bvh);
            geomlib_trimesh_free(&s);
        }
    }

    if (failures != 0) {
        std::printf("%d misc test(s) failed\n", failures);
        return 1;
    }
    std::printf("All misc tests passed\n");
    return 0;
}
