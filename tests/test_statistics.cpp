/*
 * Mesh statistics and quality metrics against analytically known values.
 *
 * The per-type statistics functions (area/angle/edge/aspect) and the scalar
 * helpers had no unit tests. Everything here is checked against a single right
 * isoceles triangle whose area (0.5), angles (90/45/45) and edge lengths
 * (1, 1, sqrt2) are exact, so an off-by-scale or wrong-formula regression is
 * caught immediately.
 */
#include <geomlib/geomlib_statistics.h>

#include <cmath>
#include <cstdio>

static const float SQRT2 = 1.41421356237f;

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static bool near(float a, float b, float eps) { return std::fabs(a - b) <= eps; }

int main(void)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 3, 1);
    geomlib_vec3 v[3] = {{0,0,0},{1,0,0},{0,1,0}};
    for (int i = 0; i < 3; ++i) geomlib_trimesh_add_vertex(&m, v[i], NULL, NULL);
    geomlib_trimesh_add_triangle(&m, 0, 1, 2);

    /* --- area statistics --- */
    {
        geomlib_area_stats a = geomlib_compute_area_stats(&m, 8);
        std::printf("area total=%.4f min=%.4f max=%.4f\n", a.total_area, a.min_area, a.max_area);
        check(near(a.total_area, 0.5f, 1e-5f), "total area = 0.5");
        check(near(a.min_area, 0.5f, 1e-5f) && near(a.max_area, 0.5f, 1e-5f),
              "min = max = 0.5 for one triangle");
        check(near(a.avg_area, 0.5f, 1e-5f), "average area = 0.5");
        geomlib_area_stats_free(&a);
    }

    /* --- angle statistics: 45, 45, 90 --- */
    {
        geomlib_angle_stats a = geomlib_compute_angle_stats(&m, 8);
        std::printf("angle min=%.2f max=%.2f avg=%.2f\n", a.min_angle_deg, a.max_angle_deg, a.avg_angle_deg);
        check(near(a.min_angle_deg, 45.0f, 0.1f), "min angle = 45");
        check(near(a.max_angle_deg, 90.0f, 0.1f), "max angle = 90");
        check(near(a.avg_angle_deg, 60.0f, 0.1f), "average angle = 60");
        check(a.degenerate_count == 0, "no degenerate angles");
        geomlib_angle_stats_free(&a);
    }

    /* --- edge statistics: 1, 1, sqrt2 --- */
    {
        geomlib_edge_stats e = geomlib_compute_edge_stats(&m, 8);
        float expect = (1.0f + 1.0f + SQRT2) / 3.0f;
        std::printf("edge avg=%.4f median=%.4f\n", e.avg_length, e.median_length);
        check(near(e.avg_length, expect, 1e-4f), "average edge length");
        check(near(e.median_length, 1.0f, 1e-4f), "median edge length = 1");
        geomlib_edge_stats_free(&e);
    }

    /* --- aspect-ratio statistics: longest/shortest = sqrt2 --- */
    {
        geomlib_aspect_ratio_stats a = geomlib_compute_aspect_ratio_stats(&m, 8);
        std::printf("aspect min=%.4f max=%.4f good=%u\n", a.min_ratio, a.max_ratio, a.good_count);
        check(near(a.min_ratio, SQRT2, 1e-3f), "aspect ratio = sqrt2");
        check(a.good_count + a.acceptable_count + a.poor_count == 1,
              "quality buckets cover the single triangle");
        check(a.good_count == 1, "one good triangle (ratio < 2)");
        geomlib_aspect_ratio_stats_free(&a);
    }

    /* --- scalar helpers --- */
    {
        check(near(geomlib_triangle_aspect_ratio(v[0], v[1], v[2]), SQRT2, 1e-3f),
              "triangle_aspect_ratio = sqrt2");
        check(!geomlib_is_degenerate_triangle(v[0], v[1], v[2], 1e-6f),
              "right triangle is not degenerate");
        geomlib_vec3 collinear = {0.5f, 0.0f, 0.0f};
        check(geomlib_is_degenerate_triangle(v[0], v[1], collinear, 1e-6f),
              "collinear triangle is degenerate");
        /* Pin the area formula (0.5 * |cross|): a triangle of area 0.4 must
         * cross a threshold of 0.5 but not 0.39. Scaling the area (e.g. *2 or
         * /2) breaks one of these. */
        geomlib_vec3 da = {0,0,0}, db = {1,0,0}, dc = {0,0.8f,0}; /* area 0.4 */
        check(geomlib_is_degenerate_triangle(da, db, dc, 0.5f),
              "area 0.4 triangle is degenerate below threshold 0.5");
        check(!geomlib_is_degenerate_triangle(da, db, dc, 0.39f),
              "area 0.4 triangle is not degenerate above threshold 0.39");
        /* compute_angle gives the angle at the middle argument (v1). */
        check(near(geomlib_compute_angle(v[0], v[1], v[2]), 45.0f, 0.1f),
              "compute_angle at v1 = 45");
        check(near(geomlib_compute_angle(v[1], v[0], v[2]), 90.0f, 0.1f),
              "compute_angle at the right-angle corner = 90");
    }

    /* --- validate_mesh levels on a clean vs broken mesh --- */
    {
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 8, 6) == GEOMLIB_MESH_SUCCESS) {
            geomlib_validation_result ok = geomlib_validate_mesh(&s, GEOMLIB_VALIDATE_STANDARD);
            check(ok.is_valid, "clean sphere validates at Standard");
            geomlib_validation_result_free(&ok);
            geomlib_trimesh_free(&s);
        }
        /* Out-of-range index is caught at Basic. */
        geomlib_trimesh bad;
        geomlib_trimesh_init(&bad, 3, 1);
        for (int i = 0; i < 3; ++i) geomlib_trimesh_add_vertex(&bad, v[i], NULL, NULL);
        geomlib_trimesh_add_triangle(&bad, 0, 1, 2);
        bad.indices[2] = UINT32_MAX;
        geomlib_validation_result r = geomlib_validate_mesh(&bad, GEOMLIB_VALIDATE_BASIC);
        check(!r.is_valid, "out-of-range index is invalid");
        geomlib_validation_result_free(&r);
        geomlib_trimesh_free(&bad);
    }

    /* --- empty mesh: finite zeros --- */
    {
        geomlib_trimesh e;
        geomlib_trimesh_init(&e, 0, 0);
        geomlib_mesh_stats s = geomlib_compute_mesh_stats(&e, 4);
        check(s.edges.median_length == 0 && s.angles.avg_angle_deg == 0,
              "empty mesh statistics are zero");
        geomlib_mesh_stats_free(&s);
        geomlib_trimesh_free(&e);
    }

    geomlib_trimesh_free(&m);

    if (failures != 0) {
        std::printf("%d statistics test(s) failed\n", failures);
        return 1;
    }
    std::printf("All statistics tests passed\n");
    return 0;
}
