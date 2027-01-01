#include "asset_fixtures.h"
#include "test_groups.h"

#include <array>
#include <chrono>
#include <cstdio>
#include <numeric>
#include <set>
#include <string>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } } while (0)
TEST_GROUPS("shapes", "limits");

static size_t charts(const geomlib_trimesh &m)
{
    std::vector<uint32_t> up(m.vertex_count);
    std::iota(up.begin(), up.end(), 0u);
    auto root = [&](uint32_t v) { while (up[v] != v) v = up[v] = up[up[v]]; return v; };
    for (size_t c = 0; c < 3 * m.triangle_count; ++c) up[root(m.indices[c])] = root(m.indices[c % 3 == 2 ? c - 2 : c + 1]);
    std::set<uint32_t> roots;
    for (size_t c = 0; c < 3 * m.triangle_count; ++c) roots.insert(root(m.indices[c]));
    return roots.size();
}

/* Edges without a partner, by position */
static size_t rim(const geomlib_trimesh &m)
{
    using key = std::array<float, 3>;
    std::map<std::pair<key, key>, int> n;
    for (size_t c = 0; c < 3 * m.triangle_count; ++c) {
        geomlib_vec3 a = m.vertices[m.indices[c]], b = m.vertices[m.indices[c % 3 == 2 ? c - 2 : c + 1]];
        key p{a.x, a.y, a.z}, q{b.x, b.y, b.z};
        p < q ? n[{p, q}]++ : n[{q, p}]--;
    }
    size_t open = 0;
    for (auto &e : n) open += e.second != 0;
    return open;
}

static void color(geomlib_vec3 p, float *c)
{
    c[0] = 0.5f + 0.5f * std::sin(5 * p.x + p.y);
    c[1] = 0.5f + 0.5f * std::sin(6 * p.y + 2 * p.z);
    c[2] = 0.5f + 0.5f * std::sin(4 * p.z + 3 * p.x);
}

/* Mean color error of points on m, looked up in the texture, against those of the input */
static double color_error(const geomlib_trimesh &m, const geomlib_trimesh &input, const geomlib_bvh &bvh,
                          const geomlib_bake_result &texture)
{
    double sum = 0, area = 0;
    (void)input;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        double a = geomlib_trimesh_triangle_area(&m, (uint32_t)t);
        for (int i = 0; i < 6; ++i) {
            float w0 = (i % 3 == 0 ? 0.6f : 0.2f), w1 = (i % 3 == 1 ? 0.6f : 0.2f);
            if (i >= 3) { w0 = 0.7f - w0; w1 = 0.7f - w1; }
            float w[3] = {w0, w1, 1 - w0 - w1}, u = 0, v = 0, want[3];
            geomlib_vec3 p = {0, 0, 0}, near;
            float d;
            for (int k = 0; k < 3; ++k) {
                uint32_t q = m.indices[3 * t + k];
                p = geomlib_vec3_add(p, geomlib_vec3_mul(m.vertices[q], w[k]));
                u += w[k] * m.texcoords[q].x;
                v += w[k] * m.texcoords[q].y;
            }
            geomlib_bvh_closest_point(&bvh, p, &near, &d, NULL);
            color(near, want);
            int x = std::min(std::max((int)(u * texture.width), 0), (int)texture.width - 1);
            int y = std::min(std::max((int)(v * texture.height), 0), (int)texture.height - 1);
            const float *c = &texture.attribute[3 * ((size_t)y * texture.width + x)];
            for (int k = 0; k < 3; ++k) sum += a / 18 * std::fabs(c[k] - want[k]);
        }
        area += a;
    }
    return sum / area;
}

/* Simplify without UVs, then look them up at the closest points of the input. */
static bool plain(const geomlib_trimesh &input, const geomlib_bvh &bvh, size_t faces, geomlib_trimesh *out)
{
    if (geomlib_soup_to_mesh(input.vertices, input.vertex_count, input.indices, 3 * input.triangle_count, 0, out)) return false;
    geomlib_decimation_params p = geomlib_decimation_params_default(0);
    p.target_triangle_count = faces;
    if (geomlib_decimate_qem(out, &p, NULL)) return false;
    std::free(out->texcoords);
    out->texcoords = (geomlib_vec2 *)std::calloc(out->vertex_capacity + 1, sizeof(geomlib_vec2));
    for (size_t v = 0; v < out->vertex_count; ++v) {
        geomlib_vec3 near;
        float d;
        uint32_t t = 0;
        geomlib_bvh_closest_point(&bvh, out->vertices[v], &near, &d, &t);
        geomlib_vec3 a, b, c;
        geomlib_trimesh_get_triangle_vertices(&input, t, &a, &b, &c);
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a));
        float s = geomlib_vec3_dot(n, n);
        float w1 = geomlib_vec3_dot(n, geomlib_vec3_cross(geomlib_vec3_sub(near, a), geomlib_vec3_sub(c, a))) / s;
        float w2 = geomlib_vec3_dot(n, geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(near, a))) / s;
        geomlib_vec2 q[3];
        for (int k = 0; k < 3; ++k) q[k] = input.texcoords[input.indices[3 * t + k]];
        out->texcoords[v].x = q[0].x * (1 - w1 - w2) + q[1].x * w1 + q[2].x * w2;
        out->texcoords[v].y = q[0].y * (1 - w1 - w2) + q[1].y * w1 + q[2].y * w2;
    }
    return true;
}

static int test_shapes()
{
    struct shape { const char *name; std::function<bool(geomlib_trimesh *)> make; };
    const shape shapes[] = {
        {"blob", [](geomlib_trimesh *m) { return asset::blob(56, 0.03f, m); }},
        {"genus2", [](geomlib_trimesh *m) { return asset::genus2(64, m); }},
        {"shell", [](geomlib_trimesh *m) { return asset::shell(56, m); }},
        {"box", [](geomlib_trimesh *m) { return asset::bevel_box(m); }},
        {"patch", [](geomlib_trimesh *m) { return asset::scan_patch(70, m); }},
    };
    const int size = 1024;
    for (const shape &s : shapes) {
        geomlib_trimesh m;
        geomlib_atlas atlas = geomlib_atlas_create(0);
        CHECK(s.make(&m), "shape");
        geomlib_atlas_params ap = geomlib_atlas_params_quality();
        ap.texture_size = size;
        ap.padding_pixels = 8;
        CHECK(geomlib_generate_atlas(&m, &ap, &atlas) == 0, "atlas");
        geomlib_atlas none;
        std::memset(&none, 0, sizeof(none));
        const size_t n = m.triangle_count, parts = charts(m), open = rim(m);
        asset::uv_report before = asset::check_uvs(m, none, size, 0);
        const size_t want[3] = {n / 2, n / 4, n / 10};
        geomlib_lod lods[3], again[3];
        geomlib_lod_params p = geomlib_lod_params_default();
        p.texture_size = size;
        auto t0 = std::chrono::steady_clock::now();
        CHECK(geomlib_make_lods(&m, want, 3, &p, lods) == 0, "levels");
        double time = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        CHECK(geomlib_make_lods(&m, want, 3, &p, again) == 0, "levels again");

        geomlib_bvh bvh;
        geomlib_bake_params bp = geomlib_bake_params_default();
        geomlib_bake_result texture;
        std::vector<float> colors(3 * m.vertex_count);
        for (size_t v = 0; v < m.vertex_count; ++v) color(m.vertices[v], &colors[3 * v]);
        bp.width = bp.height = size;
        bp.maps = GEOMLIB_BAKE_ATTRIBUTE;
        bp.attribute_channels = 3;
        bp.vertex_attributes = colors.data();
        bp.padding = 4;
        CHECK(!geomlib_bake(&m, &m, &bp, &texture) && !geomlib_bvh_build(&bvh, &m, GEOMLIB_BVH_QUALITY_MEDIUM), "texture");
        std::printf("%-7s %6zu faces %zu charts %.2f s, color error %.4f\n", s.name, n, parts, time,
                    color_error(m, m, bvh, texture));
        for (int i = 0; i < 3; ++i) {
            const geomlib_trimesh &l = lods[i].mesh;
            asset::uv_report r = asset::check_uvs(l, none, size, 0);
            geomlib_trimesh q;
            CHECK(plain(m, bvh, l.triangle_count, &q), "plain");
            double mine = color_error(l, m, bvh, texture), other = color_error(q, m, bvh, texture);
            std::printf("  %6zu of %6zu wanted: shift %.2f error %.4f overlap %zu flipped %zu charts %zu color %.4f plain %.4f\n",
                        l.triangle_count, want[i], lods[i].uv_error, lods[i].error, r.overlap, r.flipped, charts(l), mine, other);
            CHECK(r.overlap <= before.overlap && r.flipped <= before.flipped, "no folds or overlaps");
            CHECK(charts(l) == parts && !rim(l) == !open, "same charts and rims");
            CHECK(lods[i].uv_error <= p.max_uv_error, "shift within the limit");
            CHECK(std::string(s.name) == "box" || l.triangle_count <= want[i] + 1, "count reached");
            CHECK(mine < other || mine < 0.005, "colors closer than without UVs");
            for (size_t v = 0; v < l.vertex_count; ++v) {
                uint32_t o = lods[i].source[v];
                CHECK(o < m.vertex_count && !std::memcmp(&l.vertices[v], &m.vertices[o], sizeof(geomlib_vec3)) &&
                      !std::memcmp(&l.texcoords[v], &m.texcoords[o], sizeof(geomlib_vec2)) &&
                      !std::memcmp(&l.normals[v], &m.normals[o], sizeof(geomlib_vec3)), "vertices of the input");
            }
            CHECK(again[i].mesh.triangle_count == l.triangle_count &&
                  !std::memcmp(again[i].mesh.indices, l.indices, 12 * l.triangle_count), "same again");
            geomlib_trimesh_free(&q);
        }
        geomlib_lods_free(lods, 3);
        geomlib_lods_free(again, 3);
        geomlib_bake_free(&texture);
        geomlib_bvh_free(&bvh);
        geomlib_atlas_free(&atlas);
        geomlib_trimesh_free(&m);
    }
    return 0;
}

static int test_limits()
{
    geomlib_trimesh m;
    float shift = 0;
    /* A flat square with its UVs, 20 by 20: only its corners are needed. */
    geomlib_trimesh_init(&m, 441, 800);
    for (int j = 0; j <= 20; ++j)
        for (int i = 0; i <= 20; ++i) {
            geomlib_vec3 p = {i / 20.f, j / 20.f, 0}, n = {0, 0, 1};
            geomlib_vec2 t = {i / 20.f, j / 20.f};
            geomlib_trimesh_add_vertex(&m, p, &n, &t);
        }
    for (uint32_t j = 0; j < 20; ++j)
        for (uint32_t i = 0; i < 20; ++i) {
            uint32_t a = j * 21 + i;
            geomlib_trimesh_add_triangle(&m, a, a + 1, a + 22);
            geomlib_trimesh_add_triangle(&m, a, a + 22, a + 21);
        }
    geomlib_lod_params p = geomlib_lod_params_default();
    p.max_uv_error = 0.01f;
    p.max_error = 1e-5f;
    CHECK(geomlib_decimate_textured(&m, 0, &p, &shift) == 0, "square");
    std::printf("square: %zu faces, shift %g\n", m.triangle_count, shift);
    CHECK(m.triangle_count == 2 && shift <= 0.01f, "two faces are left");
    size_t counts[2] = {1, 2};
    geomlib_lod lods[2];
    CHECK(geomlib_make_lods(&m, counts, 2, NULL, lods) == GEOMLIB_MESH_ERROR_INVALID, "counts must descend");
    p.texture_size = 0;
    CHECK(geomlib_make_lods(&m, counts, 1, &p, lods) == GEOMLIB_MESH_ERROR_INVALID, "no texture");
    std::free(m.texcoords);
    m.texcoords = NULL;
    CHECK(geomlib_make_lods(&m, counts, 1, NULL, lods) == GEOMLIB_MESH_ERROR_INVALID, "no UVs");
    geomlib_trimesh_free(&m);

    /* Tighter limits keep more faces. */
    CHECK(asset::blob(40, 0.02f, &m), "blob");
    geomlib_atlas atlas = geomlib_atlas_create(0);
    geomlib_atlas_params ap = geomlib_atlas_params_quality();
    CHECK(geomlib_generate_atlas(&m, &ap, &atlas) == 0, "atlas");
    size_t zero = 0, last = 0;
    for (float limit : {16.f, 4.f, 1.f}) {
        p = geomlib_lod_params_default();
        p.max_uv_error = limit;
        CHECK(geomlib_make_lods(&m, &zero, 1, &p, lods) == 0, "as far as it goes");
        std::printf("blob at %g texels: %zu of %zu faces, error %.4f\n", limit, lods->mesh.triangle_count, m.triangle_count, lods->error);
        CHECK(lods->mesh.triangle_count > last && lods->uv_error <= limit, "limit");
        last = lods->mesh.triangle_count;
        geomlib_lods_free(lods, 1);
    }
    p.max_uv_error = 0;
    p.max_error = 0.01f;
    CHECK(geomlib_make_lods(&m, &zero, 1, &p, lods) == 0 && lods->error <= 0.01f, "limit on the surface");
    geomlib_lods_free(lods, 1);
    geomlib_atlas_free(&atlas);
    geomlib_trimesh_free(&m);
    return 0;
}

int main(int argc, char **argv)
{
    test_groups_init(argc, argv);
    if (test_group("shapes") && test_shapes()) return 1;
    if (test_group("limits") && test_limits()) return 1;
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
