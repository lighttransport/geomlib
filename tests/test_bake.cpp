#include "asset_fixtures.h"

#include <cstdio>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } \
                         std::printf("PASS: %s\n", m); } while (0)

/* Grid over [0,1]^2 with UVs; mirror turns the right half of the texture over. */
static geomlib_trimesh sheet(int n, float z, bool mirror)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 16, 16);
    geomlib_vec3 up = geomlib_vec3_create(0, 0, 1);
    for (int half = 0; half < 2; ++half)
        for (int j = 0; j <= n; ++j)
            for (int i = 0; i <= n; ++i) {
                float x = 0.5f * (half + (float)i / n), y = (float)j / n;
                geomlib_vec2 uv = {mirror && half ? 0.05f + 0.4f * (1 - (float)i / n) + 0.5f : 0.05f + 0.5f * half + 0.4f * i / n,
                                   0.05f + 0.9f * y};
                geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(x, y, z), &up, &uv);
            }
    for (uint32_t half = 0; half < 2; ++half)
        for (uint32_t j = 0; j < (uint32_t)n; ++j)
            for (uint32_t i = 0; i < (uint32_t)n; ++i) {
                uint32_t w = (uint32_t)n + 1, a = half * w * w + j * w + i, b = a + 1, c = a + w, d = c + 1;
                geomlib_trimesh_add_triangle(&m, a, b, d);
                geomlib_trimesh_add_triangle(&m, a, d, c);
            }
    return m;
}

/* Decode the map as a shader does and compare with the wanted normals: mean angle. */
static double decode_error(const geomlib_trimesh &m, const geomlib_bake_result &r,
                           const std::function<geomlib_vec3(geomlib_vec3)> &wanted, double *worst)
{
    geomlib_tangent_options o = geomlib_tangent_options_default();
    geomlib_tangent_field f = {};
    if (geomlib_mikktspace_compute(&m, &o, &f)) return 1e9;
    double sum = 0; size_t count = 0; *worst = 0;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        const uint32_t *v = &m.indices[3 * t];
        const float w[3] = {0.3f, 0.36f, 0.34f};
        geomlib_vec3 p{0, 0, 0}, n{0, 0, 0}, T{0, 0, 0};
        float u = 0, q = 0, sign = 0;
        for (int k = 0; k < 3; ++k) {
            p = geomlib_vec3_add(p, geomlib_vec3_mul(m.vertices[v[k]], w[k]));
            n = geomlib_vec3_add(n, geomlib_vec3_mul(m.normals[v[k]], w[k]));
            geomlib_vec4 g = f.tangents[3 * t + k];
            T = geomlib_vec3_add(T, geomlib_vec3_mul(geomlib_vec3_create(g.x, g.y, g.z), w[k]));
            sign += g.w * w[k];
            u += m.texcoords[v[k]].x * w[k]; q += m.texcoords[v[k]].y * w[k];
        }
        int i = std::min((int)(u * r.width), (int)r.width - 1), j = std::min((int)(q * r.height), (int)r.height - 1);
        const float *x = &r.normal[3 * ((size_t)j * r.width + i)];
        geomlib_vec3 b = geomlib_vec3_mul(geomlib_vec3_cross(n, T), sign < 0 ? -1.f : 1.f);
        geomlib_vec3 d = geomlib_vec3_add(geomlib_vec3_add(geomlib_vec3_mul(T, x[0]), geomlib_vec3_mul(b, x[1])), geomlib_vec3_mul(n, x[2]));
        geomlib_vec3 want = wanted(p);
        double c = geomlib_vec3_dot(d, want) / (geomlib_vec3_length(d) * geomlib_vec3_length(want));
        double e = std::acos(std::min(1.0, std::max(-1.0, c))) * 57.29577951;
        sum += e; count++; *worst = std::max(*worst, e);
    }
    geomlib_tangent_field_free(&f);
    return sum / count;
}

static void ramp(void *, uint32_t, const float w[3], float *out) { out[0] = w[0] + w[1] + w[2]; }

int main()
{
    geomlib_bake_result r;
    {
        geomlib_trimesh m = sheet(4, 0, false);
        geomlib_bake_params p = geomlib_bake_params_default();
        p.width = 128; p.height = 96;
        p.maps = GEOMLIB_BAKE_NORMAL | GEOMLIB_BAKE_AO | GEOMLIB_BAKE_POSITION;
        CHECK(geomlib_bake(&m, &m, &p, &r) == 0, "a plane onto itself");
        bool flat = true, open = true, placed = true;
        size_t covered = 0;
        for (size_t j = 0; j < 96; ++j)
            for (size_t i = 0; i < 128; ++i) {
                size_t t = j * 128 + i;
                if (r.coverage[t] != GEOMLIB_BAKE_COVERED) continue;
                covered++;
                flat = flat && r.normal[3 * t + 2] > 0.99999f;
                open = open && r.ao[t] == 1.0f;
                placed = placed && std::fabs(r.position[3 * t + 1] - ((j + 0.5) / 96 - 0.05) / 0.9) < 0.008;
            }
        CHECK(flat && open && placed, "plane: normals point up, nothing is hidden, positions match");
        CHECK(covered >= 2 * 51 * 86 && covered <= 2 * 53 * 88 && r.misses == 0, "plane: coverage has the size of the charts");
        geomlib_bake_free(&r);

        /* Padding: the charts are 0.45 to 0.55 of 128 texels apart, or about 12.8 */
        p.maps = GEOMLIB_BAKE_AO; p.padding = 2;
        CHECK(geomlib_bake(&m, &m, &p, &r) == 0, "padding");
        size_t padded = 0;
        for (size_t i = 0; i < 128; ++i) padded += r.coverage[48 * 128 + i] == GEOMLIB_BAKE_PADDED;
        CHECK(padded == 8, "padding has the asked width");
        geomlib_bake_free(&r);
        geomlib_trimesh_free(&m);
    }
    for (int mirror = 0; mirror < 2; ++mirror) {
        /* A bumpy source over a flat target */
        geomlib_trimesh low = sheet(2, 0, mirror != 0), high = sheet(80, 0, false);
        auto normal = [](geomlib_vec3 p) {
            return geomlib_vec3_normalize(geomlib_vec3_create(-0.01f * 20 * std::cos(20 * p.x), -0.01f * 15 * std::cos(15 * p.y), 1)); };
        for (size_t i = 0; i < high.vertex_count; ++i) {
            geomlib_vec3 &q = high.vertices[i];
            high.normals[i] = normal(q);
            q.z = 0.01f * (std::sin(20 * q.x) + std::sin(15 * q.y));
        }
        geomlib_bake_params p = geomlib_bake_params_default();
        p.width = p.height = 256; p.cage_distance = 0.05f;
        CHECK(geomlib_bake(&low, &high, &p, &r) == 0 && r.misses == 0, "bumps onto a plane");
        double worst, mean = decode_error(low, r, normal, &worst);
        std::printf("  mean %.3f worst %.3f degrees\n", mean, worst);
        CHECK(worst < 1.0, mirror ? "bumps survive mirrored UVs" : "bumps survive");
        geomlib_bake_free(&r);
        geomlib_trimesh_free(&low); geomlib_trimesh_free(&high);
    }
    {
        /* Fine onto coarse sphere through a real atlas */
        geomlib_trimesh low, high, welded;
        geomlib_create_sphere(&low, 1, 24, 12);
        geomlib_create_sphere(&high, 1, 160, 80);
        CHECK(geomlib_soup_to_mesh(low.vertices, low.vertex_count, low.indices, 3 * low.triangle_count, 1e-5f, &welded) == 0, "weld");
        geomlib_trimesh_compute_normals(&welded);
        for (size_t i = 0; i < high.vertex_count; ++i) high.normals[i] = geomlib_vec3_normalize(high.vertices[i]);
        geomlib_atlas_params ap = geomlib_atlas_params_quality();
        geomlib_atlas atlas = geomlib_atlas_create(0);
        ap.texture_size = 256;
        CHECK(geomlib_generate_atlas(&welded, &ap, &atlas) == 0, "sphere atlas");
        std::vector<float> color(high.vertex_count);
        for (size_t i = 0; i < color.size(); ++i) color[i] = high.vertices[i].x;
        geomlib_bake_params p = geomlib_bake_params_default();
        p.width = p.height = 256; p.cage_distance = 0.1f; p.ao_samples = 8;
        p.maps = GEOMLIB_BAKE_NORMAL | GEOMLIB_BAKE_OBJECT_NORMAL | GEOMLIB_BAKE_ATTRIBUTE | GEOMLIB_BAKE_POSITION | GEOMLIB_BAKE_AO;
        p.attribute_channels = 1; p.vertex_attributes = color.data(); p.num_threads = 4;
        CHECK(geomlib_bake(&welded, &high, &p, &r) == 0 && r.misses == 0, "sphere bake: no misses");
        /* The built-in ray test can slip between two triangles; the closest point steps in. */
        CHECK(r.closest * 10000 < r.hits, "sphere bake: rays hit, with rare exceptions");
        double worst, mean = decode_error(welded, r, [](geomlib_vec3 q) { return q; }, &worst);
        std::printf("  mean %.3f worst %.3f degrees\n", mean, worst);
        CHECK(mean < 1.5 && worst < 4, "sphere normals come back");
        bool same = true, whole = true;
        for (size_t i = 0; i < 256 * 256; ++i)
            if (r.coverage[i] == GEOMLIB_BAKE_COVERED) same = same && std::fabs(r.attribute[i] - r.position[3 * i]) < 0.01f;
        CHECK(same, "attributes belong to their points");
        /* Both sides of every seam read the same color */
        double step = 0;
        for (size_t a = 0; a < welded.vertex_count; ++a) {
            int i = std::min(255, (int)(welded.texcoords[a].x * 256)), j = std::min(255, (int)(welded.texcoords[a].y * 256));
            whole = whole && r.coverage[j * 256 + i] != GEOMLIB_BAKE_EMPTY;
            step = std::max(step, std::fabs((double)r.attribute[j * 256 + i] - welded.vertices[a].x));
        }
        std::printf("  color error at vertices %.4f\n", step);
        CHECK(step < 0.03, "colors agree across seams");
        asset::uv_report u = asset::check_uvs(welded, atlas, 256, 0);
        size_t covered = 0;
        for (size_t i = 0; i < 256 * 256; ++i) covered += r.coverage[i] == GEOMLIB_BAKE_COVERED;
        CHECK(whole && covered >= (size_t)(u.coverage * 256 * 256), "charts have no holes");
        geomlib_bake_result one;
        p.num_threads = 1;
        CHECK(geomlib_bake(&welded, &high, &p, &one) == 0 &&
              !std::memcmp(one.normal, r.normal, 3 * 65536 * sizeof(float)) &&
              !std::memcmp(one.ao, r.ao, 65536 * sizeof(float)) &&
              !std::memcmp(one.attribute, r.attribute, 65536 * sizeof(float)), "threads do not change the result");
        geomlib_bake_free(&one); geomlib_bake_free(&r); geomlib_atlas_free(&atlas);
        geomlib_trimesh_free(&low); geomlib_trimesh_free(&high); geomlib_trimesh_free(&welded);
    }
    {
        /* Two sides of a thin wall: the lower one must not be seen from above */
        geomlib_trimesh top = sheet(2, 0, false), wall = sheet(2, 0.02f, false);
        geomlib_trimesh both;
        geomlib_trimesh_init(&both, 16, 16);
        std::vector<float> color;
        for (int side = 0; side < 2; ++side) {
            geomlib_vec3 n = geomlib_vec3_create(0, 0, side ? -1.f : 1.f);
            uint32_t base = (uint32_t)both.vertex_count;
            for (size_t i = 0; i < wall.vertex_count; ++i) {
                geomlib_vec3 q = wall.vertices[i];
                if (side) q.z = 0.002f;     /* closer to the target, but turned away */
                geomlib_trimesh_add_vertex(&both, q, &n, NULL);
                color.push_back((float)side);
            }
            for (size_t t = 0; t < wall.triangle_count; ++t) {
                const uint32_t *v = &wall.indices[3 * t];
                if (side) geomlib_trimesh_add_triangle(&both, base + v[0], base + v[2], base + v[1]);
                else geomlib_trimesh_add_triangle(&both, base + v[0], base + v[1], base + v[2]);
            }
        }
        geomlib_bake_params p = geomlib_bake_params_default();
        p.width = p.height = 64; p.cage_distance = 0.05f;
        p.maps = GEOMLIB_BAKE_ATTRIBUTE; p.attribute_channels = 1; p.vertex_attributes = color.data();
        CHECK(geomlib_bake(&top, &both, &p, &r) == 0, "wall");
        bool right = r.misses == 0;
        for (int i = 0; i < 64 * 64; ++i) right = right && r.attribute[i] == 0.0f;
        CHECK(right, "the far side of a wall is passed");
        geomlib_bake_free(&r);
        p.cage_distance = 0.01f;
        CHECK(geomlib_bake(&top, &both, &p, &r) == 0 && r.hits == 0 && r.misses > 0, "surfaces beyond the cage are misses");
        geomlib_bake_free(&r);

        p.sample = ramp; p.vertex_attributes = NULL;
        CHECK(geomlib_bake(&top, &both, &p, &r) == 0, "sample function");
        for (int i = 0; i < 64 * 64; ++i) right = right && (r.coverage[i] != GEOMLIB_BAKE_COVERED || std::fabs(r.attribute[i] - 1) < 1e-4f);
        CHECK(right, "sample function gets barycentric coordinates");
        geomlib_bake_free(&r);
        p.sample = NULL;
        CHECK(geomlib_bake(&top, &both, &p, &r) == GEOMLIB_MESH_ERROR_INVALID, "attributes need data");
        p.maps = GEOMLIB_BAKE_NORMAL;
        CHECK(geomlib_bake(&both, &both, &p, &r) == GEOMLIB_MESH_ERROR_INVALID, "the target needs UVs");
        geomlib_trimesh_free(&top); geomlib_trimesh_free(&wall); geomlib_trimesh_free(&both);
    }
    {
        /* The whole way: noisy mesh, quads, atlas, bake */
        geomlib_trimesh high, coarse, low;
        CHECK(asset::blob(64, 0.02f, &high), "noisy mesh");
        geomlib_quadremesh_params qp = geomlib_quadremesh_params_default();
        geomlib_quadmesh quads;
        qp.target_edge_length = 0.12f;
        qp.output_mode = GEOMLIB_QUAD_OUTPUT_MIXED;
        qp.project_to_surface = 1;
        CHECK(geomlib_remesh_to_quads(&high, &qp, &quads) == 0, "quad remesh");
        CHECK(geomlib_quadmesh_to_trimesh(&quads, &coarse) == 0, "triangulate");
        CHECK(geomlib_soup_to_mesh(coarse.vertices, coarse.vertex_count, coarse.indices, 3 * coarse.triangle_count, 0, &low) == 0, "weld");
        geomlib_trimesh_compute_normals(&low);
        std::printf("  %zu -> %zu triangles\n", high.triangle_count, low.triangle_count);
        geomlib_atlas_params ap = geomlib_atlas_params_quality();
        geomlib_atlas atlas = geomlib_atlas_create(0);
        ap.texture_size = 512;
        CHECK(geomlib_generate_atlas(&low, &ap, &atlas) == 0, "atlas");
        geomlib_bake_params p = geomlib_bake_params_default();
        p.width = p.height = 512; p.cage_distance = 0.1f;
        p.maps = GEOMLIB_BAKE_NORMAL | GEOMLIB_BAKE_OBJECT_NORMAL | GEOMLIB_BAKE_POSITION;
        CHECK(geomlib_bake(&low, &high, &p, &r) == 0, "bake");
        size_t all = r.hits + r.closest + r.misses;
        /* Distance and normals against the source at the baked points */
        geomlib_accel *accel = geomlib_accel_create(&high, GEOMLIB_ACCEL_AUTO);
        double plain = 0, baked = 0; size_t n = 0;
        geomlib_tangent_options o = geomlib_tangent_options_default();
        geomlib_tangent_field f = {};
        CHECK(geomlib_mikktspace_compute(&low, &o, &f) == 0, "frames");
        for (size_t t = 0; t < low.triangle_count; ++t) {
            const uint32_t *v = &low.indices[3 * t];
            geomlib_vec3 N{0, 0, 0}, T{0, 0, 0}; float u = 0, q = 0, sign = 0;
            for (int k = 0; k < 3; ++k) {
                N = geomlib_vec3_add(N, geomlib_vec3_mul(low.normals[v[k]], 1 / 3.f));
                geomlib_vec4 g = f.tangents[3 * t + k];
                T = geomlib_vec3_add(T, geomlib_vec3_mul(geomlib_vec3_create(g.x, g.y, g.z), 1 / 3.f)); sign += g.w;
                u += low.texcoords[v[k]].x / 3; q += low.texcoords[v[k]].y / 3;
            }
            size_t i = 512 * (size_t)(q * 512) + (size_t)(u * 512);
            const float *x = &r.normal[3 * i], *w = &r.object_normal[3 * i];
            geomlib_vec3 want = geomlib_vec3_create(w[0], w[1], w[2]);
            geomlib_vec3 b = geomlib_vec3_mul(geomlib_vec3_cross(N, T), sign < 0 ? -1.f : 1.f);
            geomlib_vec3 d = geomlib_vec3_normalize(geomlib_vec3_add(geomlib_vec3_add(geomlib_vec3_mul(T, x[0]), geomlib_vec3_mul(b, x[1])), geomlib_vec3_mul(N, x[2])));
            auto angle = [&](geomlib_vec3 a) { return std::acos(std::min(1.f, std::max(-1.f, geomlib_vec3_dot(a, want)))) * 57.29578; };
            plain += angle(geomlib_vec3_normalize(N)); baked += angle(d); n++;
        }
        std::printf("  %zu charts, %.2f%% misses, normals off by %.2f without and %.2f degrees with the map\n",
                    atlas.chart_count, 100.0 * r.misses / all, plain / n, baked / n);
        CHECK(r.misses * 50 < all, "nearly every sample finds the source");
        CHECK(baked < 0.2 * plain, "the map brings the detail back");
        geomlib_tangent_field_free(&f); geomlib_accel_free(accel); geomlib_bake_free(&r); geomlib_atlas_free(&atlas);
        geomlib_quadmesh_free(&quads); geomlib_trimesh_free(&high); geomlib_trimesh_free(&coarse); geomlib_trimesh_free(&low);
    }
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
