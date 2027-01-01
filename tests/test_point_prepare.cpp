#include "scan_fixtures.h"

#include <cstdio>
#include <cstring>
#include <limits>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } } while (0)

static double outward(const geomlib_pointcloud &c, const scan::shape &s)
{
    size_t good = 0, near = 0;
    for (size_t i = 0; i < c.point_count; ++i) {
        if (std::fabs(s.distance(c.points[i])) > 0.05f) continue;
        near++;
        good += geomlib_vec3_dot(c.normals[i], scan::normal_at(s, c.points[i])) > 0;
    }
    return near ? (double)good / near : 0;
}

int main()
{
    geomlib_pointcloud in, out, other;
    geomlib_prepare_stats st;
    geomlib_prepare_params p = geomlib_prepare_params_default();
    p.num_threads = 4;
    for (const scan::shape &s : scan::shapes())
        for (const std::string &how : scan::captures()) {
            scan::cloud c = scan::capture(s, how, 12000);
            std::vector<uint32_t> kept(c.points.size());
            c.pointcloud(&in, false);
            CHECK(geomlib_prepare_points(&in, &p, &out, kept.data(), &st) == 0, "prepare");
            size_t bad_left = 0, good_left = 0, bad = 0;
            for (size_t i = 0; i < in.point_count; ++i) bad += std::fabs(s.distance(in.points[i])) > 0.08f;
            for (size_t i = 0; i < out.point_count; ++i) {
                CHECK(!std::memcmp(&in.points[kept[i]], &out.points[i], sizeof(geomlib_vec3)), "kept tells the origin");
                (std::fabs(s.distance(out.points[i])) > 0.08f ? bad_left : good_left)++;
            }
            double right = outward(out, s);
            std::printf("%-6s %-9s kept %zu of %zu good, %zu of %zu bad, outward %.4f, disagree %.4f, spacing %.4f\n",
                        s.name, how.c_str(), good_left, in.point_count - bad, bad_left, bad, right, st.disagreement,
                        st.spacing);
            CHECK(good_left >= 0.99 * (in.point_count - bad), "good points stay");
            CHECK(bad_left <= 0.02 * bad, "outliers go");
            CHECK(right >= 0.99, "normals point outward");
            geomlib_prepare_params one = p;
            one.num_threads = 1;
            CHECK(geomlib_prepare_points(&in, &one, &other, NULL, NULL) == 0 && other.point_count == out.point_count &&
                  !std::memcmp(other.normals, out.normals, out.point_count * sizeof(geomlib_vec3)),
                  "threads do not matter");
            geomlib_pointcloud_free(&in); geomlib_pointcloud_free(&out); geomlib_pointcloud_free(&other);
        }

    /* Signs must not hang on the luck of one sample. */
    {
        std::vector<scan::shape> shapes = scan::shapes();
        shapes.push_back({"pocket", [](geomlib_vec3 q) {
            float a = scan::box_distance(q, broken::v3(0.8f, 0.8f, 0.5f));
            float b = scan::box_distance(broken::v3(q.x, q.y, q.z - 0.3f), broken::v3(0.45f, 0.45f, 0.5f));
            return std::max(a, -b);
        }, 1.0f, 1, 2});
        for (const scan::shape &s : shapes)
            for (uint32_t seed = 1; seed <= 5; ++seed)
                for (int turned = 0; turned < 2; ++turned) {
                    geomlib_prepare_params q = p;
                    if (turned) q.normals = GEOMLIB_POINT_NORMALS_ORIENT;
                    scan::capture(s, turned ? "even" : "uneven", 4000, seed).pointcloud(&in, turned);
                    for (size_t i = 0; turned && i < in.point_count; ++i)
                        if ((i * 2654435761u >> 16) & 1) in.normals[i] = geomlib_vec3_mul(in.normals[i], -1.0f);
                    CHECK(geomlib_prepare_points(&in, &q, &out, NULL, &st) == 0, "prepare a seed");
                    double right = outward(out, s);
                    if (right < 0.98) std::printf("%s, seed %u: outward %.4f\n", s.name, seed, right);
                    CHECK(right >= 0.98, "outward for every seed");
                    geomlib_pointcloud_free(&in); geomlib_pointcloud_free(&out);
                }
        for (int count : {3000, 8000}) {
            for (uint32_t seed : {3u, 4u}) {
                const auto &pocket = shapes.back();
                auto g = scan::capture_splats(pocket, count, seed);
                geomlib_prepare_params q = p;
                q.normals = GEOMLIB_POINT_NORMALS_ORIENT;
                geomlib_splat_params sp = geomlib_splat_params_default();
                sp.num_threads = 4;
                CHECK(!geomlib_splats_to_points(g.position.data(), g.scale.data(), g.rotation.data(),
                                               g.opacity.data(), g.count(), &sp, &in, NULL), "pocket splats");
                CHECK(!geomlib_prepare_points(&in, &q, &out, NULL, &st), "prepare pocket");
                CHECK(outward(out, pocket) >= 0.98, "splat axes stay on their side of a pocket rim");
                geomlib_pointcloud_free(&in);
                geomlib_pointcloud_free(&out);
            }
        }
        /* Hills and pits have no outside, but one side. */
        geomlib_pointcloud_init(&in, 5000);
        for (int i = 0; i < 5000; ++i) {
            float x = 2 * std::fmod(0.7548777f * i, 1.0f) - 1, y = 2 * std::fmod(0.5698403f * i, 1.0f) - 1;
            geomlib_pointcloud_add_point(&in, broken::v3(x, y, 0.15f * std::sin(6 * x) * std::sin(6 * y)), NULL, 1.0f);
        }
        CHECK(geomlib_prepare_points(&in, &p, &out, NULL, &st) == 0, "prepare terrain");
        size_t up = 0;
        for (size_t i = 0; i < out.point_count; ++i) up += out.normals[i].z > 0;
        CHECK(up && up == out.point_count, "terrain faces up by default");
        geomlib_prepare_params oriented = p;
        geomlib_vec3 sensor = {0, 0, 0};
        oriented.viewpoint = &sensor;
        for (int side : {-1, 1}) {
            sensor.z = 5.0f * side;
            CHECK(!geomlib_prepare_points(&in, &oriented, &other, NULL, &st), "scanner position");
            for (size_t i = 0; i < other.point_count; ++i)
                CHECK(other.normals[i].z * side > 0, "whole terrain faces scanner");
            geomlib_pointcloud_free(&other);
        }
        sensor.z = std::numeric_limits<float>::infinity();
        CHECK(geomlib_prepare_points(&in, &oriented, &other, NULL, &st) == GEOMLIB_MESH_ERROR_INVALID,
              "nonfinite scanner position");

        /* Per-point scanner origins: one for the whole cloud matches a single viewpoint. */
        sensor.z = 5.0f;
        std::vector<geomlib_vec3> origins(in.point_count, sensor);
        geomlib_prepare_params per = p;
        per.point_viewpoints = origins.data();
        geomlib_pointcloud single;
        CHECK(!geomlib_prepare_points(&in, &oriented, &single, NULL, &st), "single viewpoint");
        CHECK(!geomlib_prepare_points(&in, &per, &other, NULL, &st), "per-point viewpoint");
        CHECK(other.point_count == single.point_count &&
              !std::memcmp(other.normals, single.normals, other.point_count * sizeof(geomlib_vec3)),
              "uniform per-point origins match a single viewpoint");
        geomlib_pointcloud_free(&single);
        geomlib_pointcloud_free(&other);
        oriented.point_viewpoints = origins.data();
        CHECK(geomlib_prepare_points(&in, &oriented, &other, NULL, &st) == GEOMLIB_MESH_ERROR_INVALID,
              "single and per-point viewpoints together are refused");
        oriented.point_viewpoints = NULL;
        origins[0].z = std::numeric_limits<float>::infinity();
        CHECK(geomlib_prepare_points(&in, &per, &other, NULL, &st) == GEOMLIB_MESH_ERROR_INVALID,
              "nonfinite per-point viewpoint");
        geomlib_pointcloud_free(&in); geomlib_pointcloud_free(&out);
    }
    /* Rotated, disconnected open patches face their own scanner positions. */
    {
        geomlib_pointcloud patches;
        geomlib_pointcloud_init(&patches, 10000);
        std::vector<geomlib_vec3> origins;
        std::vector<uint8_t> which;
        const float angle = 2.0f, c = std::cos(angle), s = std::sin(angle);
        for (int patch = 0; patch < 2; ++patch) {
            float side = patch ? -1.0f : 1.0f;
            for (int i = 0; i < 5000; ++i) {
                float x = 2 * std::fmod(0.7548777f * i, 1.0f) - 1;
                float local_y = 2 * std::fmod(0.5698403f * i, 1.0f) - 1;
                float y = local_y + 4.0f * patch;
                float z = 0.15f * std::sin(6 * x) * std::sin(6 * local_y);
                geomlib_pointcloud_add_point(&patches, broken::v3(x, c * y - s * z, s * y + c * z), NULL, 1.0f);
                float oy = c * y - s * side * 5.0f, oz = s * y + c * side * 5.0f;
                origins.push_back(broken::v3(0, oy, oz));
                which.push_back((uint8_t)patch);
            }
        }
        geomlib_prepare_params q = p;
        q.point_viewpoints = origins.data();
        geomlib_pointcloud ready;
        std::vector<uint32_t> kept(patches.point_count);
        CHECK(!geomlib_prepare_points(&patches, &q, &ready, kept.data(), &st), "per-point rotated patches");
        geomlib_vec3 want[2] = {broken::v3(0, -s, c), broken::v3(0, s, -c)};
        size_t seen[2] = {0, 0};
        for (size_t i = 0; i < ready.point_count; ++i) {
            int patch = which[kept[i]];
            seen[patch]++;
            CHECK(geomlib_vec3_dot(ready.normals[i], want[patch]) > 0.5f, "each patch faces its scanner");
        }
        CHECK(seen[0] > 0 && seen[1] > 0, "both patches stay");
        geomlib_pointcloud_free(&ready);
        geomlib_pointcloud_free(&patches);
    }
    /* Noisy disconnected patches take their signs at the coarse level. */
    {
        geomlib_pointcloud patches;
        geomlib_pointcloud_init(&patches, 10000);
        std::vector<geomlib_vec3> origins;
        std::vector<uint8_t> which;
        scan::source rnd(7);
        for (int patch = 0; patch < 2; ++patch) {
            float side = patch ? -1.0f : 1.0f;
            for (int i = 0; i < 5000; ++i) {
                float x = 2 * std::fmod(0.7548777f * i, 1.0f) - 1;
                float y = 2 * std::fmod(0.5698403f * i, 1.0f) - 1 + 4.0f * patch;
                float z = 0.15f * std::sin(6 * x) * std::sin(6 * y) + 0.04f * rnd.normal();
                geomlib_pointcloud_add_point(&patches, broken::v3(x, y, z), NULL, 1.0f);
                origins.push_back(broken::v3(0, y, side * 5.0f));
                which.push_back((uint8_t)patch);
            }
        }
        geomlib_prepare_params q = p;
        q.point_viewpoints = origins.data();
        geomlib_pointcloud ready;
        std::vector<uint32_t> kept(patches.point_count);
        CHECK(!geomlib_prepare_points(&patches, &q, &ready, kept.data(), &st), "noisy multi-view patches");
        size_t seen[2] = {0, 0};
        for (size_t i = 0; i < ready.point_count; ++i) {
            int patch = which[kept[i]];
            seen[patch]++;
            float side = patch ? -1.0f : 1.0f;
            CHECK(ready.normals[i].z * side > 0.2f, "noisy patch faces its scanner");
        }
        CHECK(seen[0] > 0 && seen[1] > 0, "both noisy patches stay");
        geomlib_pointcloud_free(&ready);
        geomlib_pointcloud_free(&patches);
    }
    /* A vertical sheet with signed normals. AUTO preserves the supplied side. */
    for (int order : {-1, 1}) {
        geomlib_pointcloud_init(&in, 400);
        std::vector<geomlib_vec3> pull(400, broken::v3(10, 0, 0));
        geomlib_vec3 left = {-1, 0, 0};
        for (int i = 0; i < 400; ++i) {
            int k = order > 0 ? i : 399 - i;
            geomlib_pointcloud_add_point(&in, broken::v3(2, k / 20, k % 20), &left, 1.0f);
        }
        for (auto mode : {GEOMLIB_POINT_NORMALS_AUTO, GEOMLIB_POINT_NORMALS_ORIENT, GEOMLIB_POINT_NORMALS_ESTIMATE}) {
            geomlib_prepare_params q = p;
            q.normals = mode;
            if (mode == GEOMLIB_POINT_NORMALS_AUTO) q.point_viewpoints = pull.data();
            CHECK(!geomlib_prepare_points(&in, &q, &out, NULL, &st) && out.point_count, "vertical sheet");
            for (size_t i = 0; i < out.point_count; ++i)
                CHECK(out.normals[i].x * (mode == GEOMLIB_POINT_NORMALS_AUTO ? -1 : 1) > 0.99f, "sheet side");
            geomlib_pointcloud_free(&out);
        }
        geomlib_pointcloud_free(&in);
    }

    /* So dense that the noise is larger than the spacing */
    {
        scan::shape s = scan::shapes()[1];
        scan::capture(s, "noise", 200000).pointcloud(&in, false);
        CHECK(geomlib_prepare_points(&in, &p, &out, NULL, &st) == 0, "prepare a dense scan");
        double right = outward(out, s);
        std::printf("dense noise: outward %.4f, disagree %.4f, spacing %.4f, noise %.4f\n", right, st.disagreement,
                    st.spacing, st.noise);
        CHECK(right >= 0.99 && out.point_count > 0.98 * in.point_count, "normals see through the noise");
        geomlib_pointcloud_free(&in); geomlib_pointcloud_free(&out);
    }

    for (const scan::shape &s : scan::shapes()) {
        scan::splats g = scan::capture_splats(s, 8000);
        geomlib_splat_params sp = geomlib_splat_params_default();
        uint32_t *source = NULL;
        sp.num_threads = 4;
        CHECK(geomlib_splats_to_points(g.position.data(), g.scale.data(), g.rotation.data(), g.opacity.data(),
                                       g.count(), &sp, &in, &source) == 0, "splats");
        geomlib_prepare_params q = p;
        std::vector<uint32_t> kept(in.point_count);
        q.normals = GEOMLIB_POINT_NORMALS_ORIENT;
        CHECK(geomlib_prepare_points(&in, &q, &out, kept.data(), &st) == 0, "prepare splats");
        size_t bad = 0;
        std::vector<char> seen(g.count());
        for (size_t i = 0; i < out.point_count; ++i) {
            seen[source[kept[i]]] = 1;
            bad += std::fabs(s.distance(out.points[i])) > 0.08f;
        }
        size_t real = (size_t)std::count(seen.begin(), seen.begin() + (long)g.real, 1);
        double right = outward(out, s);
        std::printf("%-6s splats    %zu points, from %zu of %zu, %zu off, outward %.4f, disagree %.4f\n", s.name,
                    out.point_count, real, g.real, bad, right, st.disagreement);
        CHECK(real >= 0.98 * g.real, "good splats stay");
        CHECK(bad <= 0.002 * out.point_count, "floaters go");
        CHECK(right >= 0.99, "splat normals point outward");
        free(source);
        geomlib_pointcloud_free(&in); geomlib_pointcloud_free(&out);
    }

    /* Given normals stay; repeated and bad points go */
    scan::cloud c = scan::capture(scan::shapes()[0], "even", 500);
    const float nan = std::numeric_limits<float>::quiet_NaN();
    c.points.push_back(c.points[7]); c.normals.push_back(c.normals[7]);
    c.points.push_back(scan::v3(nan, 0, 0)); c.normals.push_back(c.normals[0]);
    c.pointcloud(&in, true);
    CHECK(geomlib_prepare_points(&in, NULL, &out, NULL, &st) == 0 && st.repeated == 2, "repeated points");
    CHECK(geomlib_vec3_dot(out.normals[5], c.normals[5]) > 0.9999f && st.disagreement == 0, "normals stay");
    geomlib_pointcloud_free(&out);
    in.point_count = 3;
    CHECK(geomlib_prepare_points(&in, NULL, &out, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "too few points");
    in.point_count = 10;
    CHECK(geomlib_prepare_points(&in, NULL, &out, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "fewer than neighbors");
    in.point_count = 502;
    p.neighbors = 100;
    CHECK(geomlib_prepare_points(&in, &p, &out, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "too many neighbors");
    geomlib_pointcloud_free(&in);
    std::vector<float> zero(40, 0.0f);
    CHECK(geomlib_splats_to_points(zero.data(), zero.data(), zero.data(), NULL, 10, NULL, &in, NULL) ==
          GEOMLIB_MESH_ERROR_INVALID, "splats without size are refused");
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
