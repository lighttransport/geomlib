/*
 * Point-set processing tests: bilateral denoising reduces noise on a plane
 * while outlier removal drops far-away points.
 */
#include <geomlib/geomlib_pointset.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

int main(void)
{
    geomlib_pointcloud cloud;
    geomlib_pointcloud_init(&cloud, 200);
    for (int y = 0; y < 10; ++y)
        for (int x = 0; x < 10; ++x) {
            geomlib_vec3 p = {
                (float)x*0.1f, (float)y*0.1f,
                (((x*7+y*13)%5)-2)*0.01f
            };
            geomlib_vec3 n = {0,0,1};
            geomlib_pointcloud_add_point(&cloud, p, &n, 1.0f);
        }
    double before = 0.0;
    for (size_t i = 0; i < cloud.point_count; ++i)
        before += std::fabs(cloud.points[i].z);
    before /= cloud.point_count;

    geomlib_bilateral_params params = geomlib_bilateral_params_default();
    params.iterations = 2;
    params.neighbors = 12;
    int rc = geomlib_pointcloud_bilateral_smooth(&cloud, &params);
    std::printf("bilateral rc=%d mean|z| %.5f -> %.5f\n",
                rc, before, 0.0);
    check(rc == GEOMLIB_MESH_SUCCESS, "bilateral smoothing succeeds");
    double after = 0.0;
    for (size_t i = 0; i < cloud.point_count; ++i)
        after += std::fabs(cloud.points[i].z);
    after /= cloud.point_count;
    std::printf("bilateral mean|z| %.5f -> %.5f\n", before, after);
    check(after < before, "bilateral smoothing reduces noise");
    check(after < 0.01, "denoised points lie near the plane");

    geomlib_vec3 outlier = {5, 5, 5};
    geomlib_vec3 n = {0,0,1};
    geomlib_pointcloud_add_point(&cloud, outlier, &n, 1.0f);
    size_t removed = geomlib_pointcloud_remove_outliers(&cloud, 0.05f, 8);
    std::printf("outliers removed=%zu\n", removed);
    check(removed >= 1, "outlier removal drops points");
    bool outlier_gone = true;
    for (size_t i = 0; i < cloud.point_count; ++i)
        if (cloud.points[i].x > 2.0f || cloud.points[i].y > 2.0f) outlier_gone = false;
    check(outlier_gone, "the distant outlier was removed");

    geomlib_pointcloud_free(&cloud);
    /* On a larger cloud, one round must equal the plain all-pairs filter. */
    {
        const int count = 3000, k = 10;
        const float sigma_d = 0.05f, sigma_n = 0.5f;
        geomlib_pointcloud_init(&cloud, count);
        for (int i = 0; i < count; ++i) {
            /* Many equal distances, and some points twice. */
            int c = i % 2900;
            geomlib_vec3 p = {(float)(c % 60) * 0.05f, (float)(c / 60) * 0.05f,
                              (float)(c % 7) * 0.002f};
            geomlib_vec3 up = {0, 0, 1};
            geomlib_pointcloud_add_point(&cloud, p, &up, 1.0f);
        }
        std::vector<geomlib_vec3> source(cloud.points, cloud.points + count);
        geomlib_bilateral_params p = {sigma_d, sigma_n, k, 1};
        check(geomlib_pointcloud_bilateral_smooth(&cloud, &p) == GEOMLIB_MESH_SUCCESS,
              "large cloud is smoothed");
        int wrong = 0;
        for (int i = 0; i < count; i += 13) {
            std::vector<std::pair<double, int>> order;
            for (int j = 0; j < count; ++j) {
                geomlib_vec3 d = geomlib_vec3_sub(source[i], source[j]);
                if (j != i) order.push_back({geomlib_vec3_dot(d, d), j});
            }
            std::sort(order.begin(), order.end());
            double x = 0, y = 0, z = 0, sum = 0;
            for (int j = 0; j < k; ++j) {
                double w = std::exp(-order[j].first / (2.0 * sigma_d * sigma_d));
                x += w * source[order[j].second].x;
                y += w * source[order[j].second].y;
                z += w * source[order[j].second].z;
                sum += w;
            }
            wrong += std::fabs(cloud.points[i].x - x / sum) > 1e-6 ||
                     std::fabs(cloud.points[i].y - y / sum) > 1e-6 ||
                     std::fabs(cloud.points[i].z - z / sum) > 1e-6;
        }
        check(wrong == 0, "smoothing uses the exact nearest neighbours");

        /* Overflowing weights must not produce NaN positions. */
        for (int i = 0; i < count; ++i) cloud.normals[i].z = 10.0f;
        p.normal_sigma = 1e-3f;
        check(geomlib_pointcloud_bilateral_smooth(&cloud, &p) == GEOMLIB_MESH_SUCCESS,
              "extreme weights are accepted");
        bool finite = true;
        for (int i = 0; i < count; ++i)
            finite = finite && std::isfinite(cloud.points[i].x + cloud.points[i].y +
                                             cloud.points[i].z);
        check(finite, "extreme weights keep points finite");

        cloud.points[17].y = NAN;
        check(geomlib_pointcloud_bilateral_smooth(&cloud, &p) == GEOMLIB_MESH_ERROR_INVALID,
              "smoothing rejects non-finite points");
        check(geomlib_pointcloud_remove_outliers(&cloud, 1.0f / count * 1.5f, 8) == 1 &&
                  std::isfinite(cloud.points[17].y), "a non-finite point is the first outlier");
        geomlib_pointcloud_free(&cloud);
    }

    /* A clump of five outliers: each has four close neighbours, so only a
     * larger k can tell them from the surface. */
    for (int k : {4, 8}) {
        geomlib_pointcloud_init(&cloud, 105);
        for (int i = 0; i < 100; ++i)
            geomlib_pointcloud_add_point(&cloud, {(float)(i % 10), (float)(i / 10), 0}, NULL, 1);
        for (int i = 0; i < 5; ++i)
            geomlib_pointcloud_add_point(&cloud, {50.0f + 0.1f * (float)i, 50, 50}, NULL, 1);
        size_t gone = geomlib_pointcloud_remove_outliers(&cloud, 0.048f, k);
        int left = 0;
        for (size_t i = 0; i < cloud.point_count; ++i) left += cloud.points[i].x > 20.0f;
        check(gone == 5 && left == (k == 4 ? 5 : 0), "outlier removal uses k neighbours");
        geomlib_pointcloud_free(&cloud);
    }

    if (failures != 0) {
        std::printf("%d point-set test(s) failed\n", failures);
        return 1;
    }
    std::printf("All point-set tests passed\n");
    return 0;
}
