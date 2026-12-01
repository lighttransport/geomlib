/*
 * Mesh quality metrics (geomlib_quality.h).
 *
 * The whole module was untested. Everything here is checked against shapes with
 * analytically known metrics: an equilateral triangle (area sqrt3/4, angles 60,
 * aspect 1, circum/inradius 2, shape measure 1) and a right isoceles triangle
 * (aspect sqrt2, angles 45/45/90). Mesh-level statistics are checked on a
 * regular tetrahedron (all valences 3) and a sphere.
 */
#include <geomlib/geomlib_quality.h>
#include <geomlib/geomlib_mesh.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}
static bool near(float a, float b, float eps) { return std::fabs(a - b) <= eps; }

int main(void)
{
    geomlib_quality_thresholds th = geomlib_quality_thresholds_default();
    check(near(th.min_angle_threshold, 5.0f, 1e-4f), "default min angle 5");
    check(near(th.max_angle_threshold, 170.0f, 1e-4f), "default max angle 170");
    check(near(th.aspect_ratio_threshold, 10.0f, 1e-4f), "default aspect 10");
    check(near(th.sliver_threshold, 100.0f, 1e-4f), "default sliver 100");

    /* --- Equilateral triangle --- */
    {
        geomlib_vec3 a = {0, 0, 0}, b = {1, 0, 0}, c = {0.5f, 0.8660254f, 0};
        geomlib_triangle_quality q = geomlib_compute_triangle_quality(a, b, c, &th);
        std::printf("equilateral: aspect=%.4f ang=[%.2f,%.2f] area=%.4f rR=%.4f shape=%.4f\n",
                    q.aspect_ratio, q.min_angle, q.max_angle, q.area, q.radius_ratio, q.shape_measure);
        check(near(q.aspect_ratio, 1.0f, 1e-3f), "equilateral aspect = 1");
        check(near(q.min_angle, 60.0f, 0.1f) && near(q.max_angle, 60.0f, 0.1f),
              "equilateral angles = 60");
        check(near(q.area, 0.4330127f, 1e-3f), "equilateral area = sqrt3/4");
        check(near(q.radius_ratio, 2.0f, 1e-2f), "equilateral circum/inradius = 2");
        check(near(q.shape_measure, 1.0f, 1e-3f), "equilateral shape measure = 1");
        check(!q.is_degenerate && !q.is_sliver, "equilateral is neither degenerate nor sliver");
    }

    /* --- Right isoceles triangle --- */
    {
        geomlib_vec3 a = {0, 0, 0}, b = {1, 0, 0}, c = {0, 1, 0};
        geomlib_triangle_quality q = geomlib_compute_triangle_quality(a, b, c, &th);
        std::printf("right: aspect=%.4f ang=[%.2f,%.2f] shape=%.4f\n",
                    q.aspect_ratio, q.min_angle, q.max_angle, q.shape_measure);
        check(near(q.aspect_ratio, 1.41421356f, 1e-3f), "right aspect = sqrt2");
        check(near(q.min_angle, 45.0f, 0.1f), "right min angle = 45");
        check(near(q.max_angle, 90.0f, 0.1f), "right max angle = 90");
        check(q.shape_measure > 0.0f && q.shape_measure < 1.0f,
              "right shape measure strictly inside (0,1)");
    }

    /* --- Scalene triangle: unequal adjacent edges at every vertex ---
     * The isoceles/equilateral cases above have len0 == len2 at the measured
     * vertex, so a broken law-of-cosines denominator (len0*len2 vs len0/len2)
     * is invisible. (0,0),(5,0),(1,2) has angles 90, 63.43 and 26.57 degrees. */
    {
        geomlib_vec3 a = {0, 0, 0}, b = {5, 0, 0}, c = {1, 2, 0};
        geomlib_triangle_quality q = geomlib_compute_triangle_quality(a, b, c, &th);
        std::printf("scalene: ang=[%.3f,%.3f]\n", q.min_angle, q.max_angle);
        check(near(q.min_angle, 26.56505f, 0.01f), "scalene min angle = 26.565");
        check(near(q.max_angle, 90.0f, 0.01f), "scalene max angle = 90");
    }

    /* --- Degenerate and sliver classification --- */
    {
        geomlib_vec3 o = {0, 0, 0}, x = {1, 0, 0}, far = {2, 0, 0};
        geomlib_triangle_quality d = geomlib_compute_triangle_quality(o, x, far, &th);
        check(d.is_degenerate, "collinear triangle flagged degenerate");
        check(d.shape_measure == 0.0f, "degenerate shape measure = 0");

        geomlib_vec3 s2 = {100, 0, 0}, s3 = {0, 0.001f, 0};
        geomlib_triangle_quality s = geomlib_compute_triangle_quality(o, s2, s3, &th);
        check(s.is_sliver, "very thin triangle flagged sliver");
        check(s.aspect_ratio > th.sliver_threshold, "sliver aspect exceeds threshold");
    }

    /* --- Mesh statistics on a regular tetrahedron --- */
    geomlib_trimesh tetra;
    geomlib_trimesh_init(&tetra, 4, 4);
    {
        geomlib_vec3 v[4] = {{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
        for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&tetra, v[i], NULL, NULL);
        geomlib_trimesh_add_triangle(&tetra, 0, 2, 1);
        geomlib_trimesh_add_triangle(&tetra, 0, 1, 3);
        geomlib_trimesh_add_triangle(&tetra, 0, 3, 2);
        geomlib_trimesh_add_triangle(&tetra, 1, 2, 3);
        geomlib_mesh_quality_stats st;
        int rc = geomlib_compute_mesh_quality(&tetra, &th, &st);
        std::printf("tetra: valence=[%d,%d] irregular=%u score=%.3f\n",
                    st.min_valence, st.max_valence, st.irregular_vertices, st.quality_score);
        check(rc == GEOMLIB_MESH_SUCCESS, "tetra mesh quality succeeds");
        check(st.min_valence == 3 && st.max_valence == 3, "tetra valence = 3 everywhere");
        check(st.irregular_vertices == 4, "all 4 tetra vertices irregular (valence != 6)");
        check(st.non_manifold_edges == 0 && st.boundary_edges == 0, "tetra closed manifold");
        check(st.quality_score >= 0.0f && st.quality_score <= 1.0f, "tetra score in [0,1]");
    }

    /* --- Per-triangle array is filled (returns a status code, not a count) --- */
    {
        geomlib_triangle_quality *arr = NULL;
        int rc = geomlib_compute_per_triangle_quality(&tetra, &th, &arr);
        check(rc == GEOMLIB_MESH_SUCCESS, "per-triangle returns success");
        check(arr != NULL && arr[0].area > 0.0f, "per-triangle array is populated");
        check(near(arr[0].aspect_ratio, 1.0f, 1e-2f), "tetra face is equilateral");
        std::free(arr);
    }

    /* --- Bad-triangle identification --- */
    {
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 5, 2);
        geomlib_vec3 p[5] = {{0,0,0},{1,0,0},{0,1,0},{10,0,0},{0,0.001f,0}};
        for (int i = 0; i < 5; ++i) geomlib_trimesh_add_vertex(&m, p[i], NULL, NULL);
        geomlib_trimesh_add_triangle(&m, 0, 1, 2);   /* good */
        geomlib_trimesh_add_triangle(&m, 0, 3, 4);   /* sliver */
        uint32_t *bad = NULL;
        size_t nb = 0;
        int rc = geomlib_identify_bad_triangles(&m, &th, &bad, &nb);
        std::printf("bad triangles: rc=%d count=%zu\n", rc, nb);
        check(rc == GEOMLIB_MESH_SUCCESS, "identify_bad_triangles succeeds");
        check(nb >= 1, "the sliver is identified as bad");
        bool contains_sliver = false;
        for (size_t i = 0; i < nb; ++i) if (bad[i] == 1) contains_sliver = true;
        check(contains_sliver, "bad list contains the sliver's index");
        std::free(bad);
        geomlib_trimesh_free(&m);
    }

    /* --- Histogram covers every triangle --- */
    {
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_quality_histogram h;
            int rc = geomlib_compute_quality_histogram(&s, 10, &h);
            check(rc == GEOMLIB_MESH_SUCCESS && h.bin_count == 10, "histogram has 10 bins");
            float sum = 0.0f;
            for (int i = 0; i < h.bin_count; ++i) sum += h.aspect_ratio_bins[i];
            check(near(sum, (float)s.triangle_count, 0.5f),
                  "aspect histogram counts every triangle");
            geomlib_quality_histogram_free(&h);

            geomlib_mesh_quality_stats st;
            geomlib_compute_mesh_quality(&s, &th, &st);
            check(st.degenerate_count == 0 && st.boundary_edges == 0 &&
                  st.non_manifold_edges == 0, "clean sphere has no issues");
            check(geomlib_check_mesh_quality(&s, &th), "clean sphere passes quality check");
            geomlib_trimesh_free(&s);
        }
    }

    geomlib_trimesh_free(&tetra);

    if (failures != 0) {
        std::printf("%d quality test(s) failed\n", failures);
        return 1;
    }
    std::printf("All quality tests passed\n");
    return 0;
}
