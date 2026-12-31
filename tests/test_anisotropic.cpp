#include "geomlib/geomlib.h"
/*
 * Anisotropic remeshing tests: edges reach the wanted metric length, topology,
 * sharp edges and boundaries are kept, and vertices stay on the input surface.
 */
#include <geomlib/geomlib_anisotropic.h>
#include <geomlib/geomlib_bvh.h>
#include <geomlib/geomlib_healing.h>
#include <geomlib/geomlib_random.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <limits>
#include <map>
#include <set>
#include <utility>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

/* Edges without exactly one face on either side. */
static int open_edges(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t, uint32_t>, int> balance, uses;
    for (size_t i = 0; i < m.triangle_count * 3; ++i) {
        uint32_t a = m.indices[i], b = m.indices[i % 3 == 2 ? i - 2 : i + 1];
        std::pair<uint32_t, uint32_t> key(a < b ? a : b, a < b ? b : a);
        balance[key] += a < b ? 1 : -1;
        uses[key]++;
    }
    int open = 0;
    for (const auto &e : uses) if (e.second != 2 || balance[e.first] != 0) open++;
    return open;
}

/* V - E + F over the used vertices. */
static long euler(const geomlib_trimesh &m)
{
    std::set<uint32_t> vertices;
    std::set<std::pair<uint32_t, uint32_t>> edges;
    for (size_t i = 0; i < m.triangle_count * 3; ++i) {
        uint32_t a = m.indices[i], b = m.indices[i % 3 == 2 ? i - 2 : i + 1];
        vertices.insert(a);
        edges.insert({a < b ? a : b, a < b ? b : a});
    }
    return (long)vertices.size() - (long)edges.size() + (long)m.triangle_count;
}

static geomlib_trimesh copy_of(const geomlib_trimesh &m)
{
    geomlib_trimesh c;
    geomlib_trimesh_init(&c, m.vertex_count, m.triangle_count);
    for (size_t i = 0; i < m.vertex_count; ++i)
        geomlib_trimesh_add_vertex(&c, m.vertices[i], nullptr, nullptr);
    for (size_t i = 0; i < m.triangle_count; ++i)
        geomlib_trimesh_add_triangle(&c, m.indices[3*i], m.indices[3*i+1], m.indices[3*i+2]);
    return c;
}

/* Greatest distance of a vertex of m from the surface s. */
static float vertex_distance(const geomlib_trimesh &m, const geomlib_trimesh &s)
{
    geomlib_bvh bvh;
    float worst = 0.0f;
    geomlib_bvh_build(&bvh, &s, GEOMLIB_BVH_QUALITY_MEDIUM);
    for (size_t i = 0; i < m.vertex_count; ++i) {
        geomlib_vec3 q;
        float d;
        geomlib_bvh_closest_point(&bvh, m.vertices[i], &q, &d, nullptr);
        worst = std::fmax(worst, d);
    }
    geomlib_bvh_free(&bvh);
    return worst;
}

/* Grid of nu x nv cells, closed in u (and v) if asked for. */
template <class F>
static geomlib_trimesh grid(int nu, int nv, bool close_u, bool close_v, F f)
{
    geomlib_trimesh m;
    int cu = close_u ? nu : nu + 1, cv = close_v ? nv : nv + 1;
    geomlib_trimesh_init(&m, (size_t)(cu * cv), (size_t)(2 * nu * nv));
    for (int j = 0; j < cv; ++j)
        for (int i = 0; i < cu; ++i)
            geomlib_trimesh_add_vertex(&m, f((float)i / nu, (float)j / nv), nullptr, nullptr);
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            uint32_t a = (uint32_t)(j * cu + i), b = (uint32_t)(j * cu + (i + 1) % cu);
            uint32_t c = (uint32_t)((j + 1) % cv * cu + (i + 1) % cu), d = (uint32_t)((j + 1) % cv * cu + i);
            geomlib_trimesh_add_triangle(&m, a, b, c);
            geomlib_trimesh_add_triangle(&m, a, c, d);
        }
    return m;
}

static const float TAU = 6.2831853f;

static geomlib_trimesh torus(int nu, int nv, float r)
{
    return grid(nu, nv, true, true, [r](float u, float v) {
        float R = 1.0f + r * std::cos(TAU * v);
        return geomlib_vec3_create(R * std::cos(TAU * u), R * std::sin(TAU * u), r * std::sin(TAU * v));
    });
}

static geomlib_trimesh tube(int nu, int nv, float r, float h)
{
    return grid(nu, nv, true, false, [r, h](float u, float v) {
        return geomlib_vec3_create(r * std::cos(TAU * u), r * std::sin(TAU * u), h * v);
    });
}

static geomlib_trimesh square(int n)
{
    return grid(n, n, false, false, [](float u, float v) { return geomlib_vec3_create(u, v, 0); });
}

static geomlib_trimesh welded_box(float x, float y, float z)
{
    geomlib_trimesh m;
    geomlib_create_box(&m, x, y, z);
    geomlib_remove_duplicate_vertices(&m, 1e-6f);
    return m;
}

/* Wanted length at p along the unit vector d, on a torus with tube radius r, or
 * on the unit sphere if r is 0. */
static double wanted(geomlib_vec3 p, geomlib_vec3 d, float r, double target)
{
    double sphere = target / (1.0 + 2.0 * target);
    if (r == 0.0f) return sphere;
    double q = std::sqrt((double)p.x * p.x + (double)p.y * p.y);
    double along = (-p.y * d.x + p.x * d.y) / q;
    double k1 = 1.0 / r, k2 = std::fabs((q - 1.0) / r) / q;
    double s1 = (1.0 + 2.0 * target * k1) / target, s2 = (1.0 + 2.0 * target * k2) / target;
    return 1.0 / std::sqrt(s1 * s1 * (1.0 - along * along) + s2 * s2 * along * along);
}

/* Remesh, then compare the edges with the lengths wanted on the exact shape. */
static void check_lengths(const char *name, geomlib_trimesh m, float r, float target)
{
    geomlib_trimesh input = copy_of(m);
    geomlib_anisotropic_params p = geomlib_anisotropic_params_default(target);
    long chi = euler(m);
    check(geomlib_remesh_anisotropic(&m, &p) == GEOMLIB_MESH_SUCCESS, "smooth shape is remeshed");
    size_t in = 0, total = m.triangle_count * 3;
    double longest = 0.0;
    for (size_t i = 0; i < total; ++i) {
        geomlib_vec3 a = m.vertices[m.indices[i]], b = m.vertices[m.indices[i % 3 == 2 ? i - 2 : i + 1]];
        geomlib_vec3 d = geomlib_vec3_sub(b, a), u = geomlib_vec3_normalize(d);
        double l = geomlib_vec3_length(d) * 0.5 * (1.0 / wanted(a, u, r, target) + 1.0 / wanted(b, u, r, target));
        if (l >= 0.8 && l <= 1.33) in++;
        longest = std::fmax(longest, l);
    }
    float off = vertex_distance(m, input);
    std::printf("%s: triangles %zu->%zu, %.1f%% of edges in 0.8-1.33, longest %.2f, off surface %.1e\n",
                name, input.triangle_count, m.triangle_count, 100.0 * in / total, longest, off);
    check(in >= 0.9 * total, "most edges have the wanted length");
    check(longest < 1.6, "no edge is much too long");
    check(open_edges(m) == 0 && euler(m) == chi, "topology is kept");
    check(off < 2e-6f, "vertices are on the input surface");
    geomlib_trimesh_free(&input);
    geomlib_trimesh_free(&m);
}

static void turn(geomlib_trimesh &m, float angle)
{
    const geomlib_vec3 axis = geomlib_vec3_normalize(geomlib_vec3_create(1, 2, 3));
    for (size_t i = 0; i < m.vertex_count; ++i) {
        geomlib_vec3 p = m.vertices[i], r = geomlib_vec3_mul(p, std::cos(angle));
        r = geomlib_vec3_add(r, geomlib_vec3_mul(geomlib_vec3_cross(axis, p), std::sin(angle)));
        m.vertices[i] = geomlib_vec3_add(r, geomlib_vec3_mul(axis, geomlib_vec3_dot(axis, p) * (1 - std::cos(angle))));
    }
}

static void test_smooth_shapes(void)
{
    for (float target : {0.3f, 0.1f}) {   /* 0.1 is 1/20 of the size */
        geomlib_trimesh sphere;
        geomlib_create_sphere(&sphere, 1.0f, 16, 8);
        check_lengths("coarse sphere", sphere, 0.0f, target);
    }
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 64, 32);
    check_lengths("dense sphere", sphere, 0.0f, 0.4f);
    check_lengths("torus", torus(48, 24, 0.35f), 0.35f, 0.15f);
}

/* k = 0: preserved. k = 1: features off. k = 2: 90 degrees is not sharp. k = 3:
 * preserved and thin. */
static void test_boxes(void)
{
    for (int k = 0; k < 4; ++k) {
        const float z = k == 3 ? 0.01f : 0.35f, half[3] = {0.5f, 0.3f, 0.5f * z};
        const float area = 2.0f * (0.6f + z + 0.6f * z);
        geomlib_trimesh box = welded_box(1.0f, 0.6f, z), input = copy_of(box);
        geomlib_anisotropic_params p = geomlib_anisotropic_params_default(0.18f);
        if (k == 1) p.preserve_features = false;
        if (k == 2) p.feature_angle = 95.0f;
        check(geomlib_remesh_anisotropic(&box, &p) == GEOMLIB_MESH_SUCCESS, "box remeshing succeeds");
        /* How much of the 12 edges is covered by output edges. */
        double covered = 0.0, longest = 0.0;
        for (size_t i = 0; i < box.triangle_count * 3; ++i) {
            geomlib_vec3 a = box.vertices[box.indices[i]], b = box.vertices[box.indices[i % 3 == 2 ? i - 2 : i + 1]];
            const float ca[3] = {a.x, a.y, a.z}, cb[3] = {b.x, b.y, b.z};
            int sides = 0;
            for (int c = 0; c < 3; ++c)
                sides += std::fabs(ca[c]) == half[c] && ca[c] == cb[c];
            double l = geomlib_vec3_length(geomlib_vec3_sub(a, b));
            if (sides >= 2) covered += 0.5 * l;
            longest = std::fmax(longest, l);
        }
        int corners = 0;
        for (size_t i = 0; i < box.vertex_count; ++i)
            corners += std::fabs(box.vertices[i].x) == half[0] && std::fabs(box.vertices[i].y) == half[1] &&
                       std::fabs(box.vertices[i].z) == half[2];
        float got = geomlib_trimesh_surface_area(&box);
        std::printf("box %d: %zu triangles, area %.5f of %.5f, %d corners, %.4f of %.4f edge length, longest %.3f\n",
                    k, box.triangle_count, got, area, corners, covered, 4.0 * (1.6 + z), longest);
        check(box.triangle_count > 12, "the box is refined");
        check(open_edges(box) == 0 && euler(box) == 2, "a closed box stays closed");
        check(vertex_distance(box, input) < 1e-6f, "box vertices are on the box");
        if (k == 0 || k == 3) {
            check(std::fabs(got - area) < 1e-4f * area, "the box keeps its area");
            check(corners == 8, "box corners stay");
            check(std::fabs(covered - 4.0 * (1.6 + z)) < 1e-4, "box edges stay straight and whole");
            check(longest < 1.5 * 0.18, "sharp edges are split along their length");
        } else {
            check(covered < 0.99 * 4.0 * (1.6 + z), "box edges are cut if not preserved");
            check(got <= area * 1.0001f, "cutting box edges adds no area");
        }
        geomlib_trimesh_free(&input);
        geomlib_trimesh_free(&box);
    }
}

/* The result hardly depends on the orientation. */
static void test_turned(void)
{
    for (int k = 0; k < 3; ++k) {
        size_t first = 0;
        for (float angle : {0.0f, 0.7f, 1.5707963f, 2.5f}) {
            const float target = k == 0 ? 0.08f : k == 1 ? 0.1f : 0.25f;
            geomlib_trimesh m = k == 0 ? square(6) : k == 1 ? tube(24, 8, 0.5f, 2.0f) : tube(24, 12, 0.25f, 3.0f);
            turn(m, angle);
            geomlib_anisotropic_params p = geomlib_anisotropic_params_default(target);
            check(geomlib_remesh_anisotropic(&m, &p) == GEOMLIB_MESH_SUCCESS, "turned mesh is remeshed");
            turn(m, -angle);
            /* Mean length of the edges within 30 degrees of the axis, and of
             * those within 30 degrees of a ring around it. */
            double sum[2] = {0, 0}, longest = 0;
            int count[2] = {0, 0};
            for (size_t i = 0; i < m.triangle_count * 3; ++i) {
                geomlib_vec3 d = geomlib_vec3_sub(m.vertices[m.indices[i]],
                                                  m.vertices[m.indices[i % 3 == 2 ? i - 2 : i + 1]]);
                float l = geomlib_vec3_length(d), h = std::fabs(d.z);
                longest = std::fmax(longest, l);
                if (h > 0.866f * l) { sum[0] += l; count[0]++; }
                if (h < 0.5f * l) { sum[1] += l; count[1]++; }
            }
            if (angle == 0.0f) first = m.triangle_count;
            double ratio = k ? (sum[0] / count[0]) / (sum[1] / count[1]) : 0.0;
            std::printf("shape %d turned %.2f: %zu triangles, longest %.4f, along/around %.2f\n",
                        k, angle, m.triangle_count, longest, ratio);
            check(std::fabs((double)m.triangle_count - (double)first) < 0.05 * first,
                  "the result does not depend on the orientation");
            if (k == 0) check(longest <= 1.4 * target, "flat parts reach the wanted length");
            /* Wanted ratios: 1.4 and 3. */
            else check(ratio > (k == 1 ? 1.25 : 2.0), "edges are shorter along the curvature");
            geomlib_trimesh_free(&m);
        }
    }
}

static void test_random_shapes(void)
{
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 7, 1);
    auto rnd = [&](float a, float b) { return geomlib_pcg32_range_float(&rng, a, b); };
    int bad = 0;
    for (int n = 0; n < 45; ++n) {
        geomlib_trimesh m;
        int nu = 8 + (int)rnd(0, 16), nv = 5 + (int)rnd(0, 8);
        if (n % 3 == 0) geomlib_create_sphere(&m, 1.0f, (uint32_t)nu, (uint32_t)nv);
        else m = n % 3 == 1 ? torus(nu, nv, 0.4f) : tube(nu, nv, 0.4f, 1.5f);
        float w[12];
        for (float &x : w) x = rnd(-1, 1);
        for (size_t i = 0; i < m.vertex_count; ++i) {
            geomlib_vec3 &q = m.vertices[i];
            float s = 0.3f * std::sin(2 * (w[0]*q.x + w[1]*q.y + w[2]*q.z) + w[3]);
            float t = 0.3f * std::sin(2 * (w[4]*q.x + w[5]*q.y + w[6]*q.z) + w[7]);
            q = geomlib_vec3_add(q, geomlib_vec3_create(s*w[8], s*w[9] + t*w[10], t*w[11]));
        }
        geomlib_trimesh input = copy_of(m);
        geomlib_anisotropic_params p = geomlib_anisotropic_params_default(rnd(0.12f, 0.6f));
        bool closed = open_edges(m) == 0;
        long chi = euler(m);
        if (geomlib_remesh_anisotropic(&m, &p) != GEOMLIB_MESH_SUCCESS || euler(m) != chi ||
            (open_edges(m) == 0) != closed || vertex_distance(m, input) > 5e-6f) bad++;
        geomlib_trimesh_free(&input);
        geomlib_trimesh_free(&m);
    }
    check(bad == 0, "random shapes keep topology and surface");
}

static void test_texcoords_and_boundary(void)
{
    geomlib_trimesh m = square(5);
    geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(9, 9, 9), nullptr, nullptr);
    m.texcoords = (geomlib_vec2 *)std::malloc(m.vertex_capacity * sizeof(geomlib_vec2));
    for (size_t i = 0; i < m.vertex_count; ++i)
        m.texcoords[i] = geomlib_vec2_create(2 * m.vertices[i].x, 1 - m.vertices[i].y);
    geomlib_anisotropic_params p = geomlib_anisotropic_params_default(0.07f);
    check(geomlib_remesh_anisotropic(&m, &p) == GEOMLIB_MESH_SUCCESS, "textured square is remeshed");
    check(m.texcoords != nullptr && m.normals != nullptr, "normals and texture coordinates exist");
    float worst = 0.0f;
    for (size_t i = 0; m.texcoords && i < m.vertex_count; ++i)
        worst = std::fmax(worst, std::fabs(m.texcoords[i].x - 2 * m.vertices[i].x) +
                                 std::fabs(m.texcoords[i].y - 1 + m.vertices[i].y));
    check(worst < 1e-5f, "texture coordinates follow the surface");
    check(std::fabs(geomlib_trimesh_surface_area(&m) - 1.0f) < 1e-5f, "the square keeps its outline");
    check(geomlib_trimesh_compute_aabb(&m).max.x == 1.0f, "isolated vertices are removed");
    geomlib_trimesh_free(&m);
}

static void test_refused(void)
{
    const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
    geomlib_trimesh m = welded_box(1, 1, 1);
    for (float target : {0.0f, -1.0f, nan, inf, 1e-6f}) {
        geomlib_anisotropic_params p = geomlib_anisotropic_params_default(target);
        int rc = geomlib_remesh_anisotropic(&m, &p);
        check(rc == (target == 1e-6f ? GEOMLIB_MESH_ERROR_MEMORY : GEOMLIB_MESH_ERROR_INVALID),
              "a bad or hopeless target is refused");
        check(m.vertex_count == 8 && m.triangle_count == 12, "a refused mesh is unchanged");
    }
    geomlib_anisotropic_params p = geomlib_anisotropic_params_default(0.3f);
    p.curvature_scale = nan;
    check(geomlib_remesh_anisotropic(&m, &p) == GEOMLIB_MESH_ERROR_INVALID, "a bad scale is refused");
    p.curvature_scale = 2.0f;
    m.vertices[3].y = nan;
    check(geomlib_remesh_anisotropic(&m, &p) == GEOMLIB_MESH_ERROR_INVALID, "a non-finite vertex is refused");
    geomlib_trimesh_free(&m);
}

static void edge_lengths(const geomlib_trimesh &m, float *shortest, float *longest, float *smallest_angle)
{
    geomlib_remeshing_stats s;
    geomlib_compute_remeshing_stats(&m, &s);
    *shortest = s.min_edge_length;
    *longest = s.max_edge_length;
    *smallest_angle = s.min_angle;
}

static void test_isotropic(void)
{
    /* A torus with radii 1 and 0.25: curvature 4 around the tube, down to 0 along it */
    for (float error : {0.01f, 0.002f}) {
        geomlib_trimesh m[2], input;
        float shortest[2], longest[2], angle[2], worst = 0.0f, mean = 0.0f, back = 0.0f;
        for (int k = 0; k < 3; ++k) {
            geomlib_trimesh *t = k < 2 ? &m[k] : &input;
            const uint32_t a = 160, b = 48;
            geomlib_trimesh_init(t, a * b, 2 * a * b);
            for (uint32_t i = 0; i < a; ++i)
                for (uint32_t j = 0; j < b; ++j) {
                    float u = 6.2831853f * i / a, v = 6.2831853f * j / b, r = 1 + 0.25f * std::cos(v);
                    geomlib_trimesh_add_vertex(t, geomlib_vec3_create(r * std::cos(u), r * std::sin(u),
                                                                      0.25f * std::sin(v)), NULL, NULL);
                }
            for (uint32_t i = 0; i < a; ++i)
                for (uint32_t j = 0; j < b; ++j) {
                    uint32_t i1 = (i + 1) % a, j1 = (j + 1) % b;
                    geomlib_trimesh_add_triangle(t, i * b + j, i1 * b + j, i1 * b + j1);
                    geomlib_trimesh_add_triangle(t, i * b + j, i1 * b + j1, i * b + j1);
                }
        }
        for (int k = 0; k < 2; ++k) {
            geomlib_anisotropic_params p = geomlib_anisotropic_params_default(1.0f);
            p.curvature_scale = 0.0f;
            p.max_error = error;
            p.isotropic = k == 1;
            check(geomlib_remesh_anisotropic(&m[k], &p) == GEOMLIB_MESH_SUCCESS, "remesh by error");
            edge_lengths(m[k], &shortest[k], &longest[k], &angle[k]);
        }
        check(geomlib_mesh_deviation(&m[1], &input, 4, &worst, &mean) == GEOMLIB_MESH_SUCCESS &&
              geomlib_mesh_deviation(&input, &m[1], 4, &back, NULL) == GEOMLIB_MESH_SUCCESS, "deviation");
        std::printf("isotropic, error %.4f: worst %.4f back %.4f mean %.5f, %zu faces (%zu anisotropic), "
                    "edges %.3f to %.3f, smallest angle %.1f (%.1f)\n", error, worst, back, mean,
                    m[1].triangle_count, m[0].triangle_count, shortest[1], longest[1], angle[1], angle[0]);
        check(std::fmax(worst, back) < error && mean < 0.5f * error, "the error is kept");
        check(worst > 0.2f * error, "the mesh is not finer than needed");
        check(angle[1] > 20.0f && angle[1] > angle[0], "isotropic triangles are even");
        geomlib_euler_characteristic e = geomlib_compute_euler_characteristic(&m[1]);
        check(e.chi == 0 && e.boundaries == 0, "the torus stays a torus");
        for (geomlib_trimesh *t : {&m[0], &m[1], &input}) geomlib_trimesh_free(t);
    }
    geomlib_trimesh ball, input;
    geomlib_create_sphere(&input, 1.0f, 64, 32);
    geomlib_soup_to_mesh(input.vertices, input.vertex_count, input.indices, 3 * input.triangle_count, 1e-5f, &ball);
    geomlib_anisotropic_params p = geomlib_anisotropic_params_default(0.5f);
    float shortest, longest, angle;
    p.isotropic = true;
    p.max_error = 1e-6f;
    p.min_length = 0.2f;
    check(geomlib_remesh_anisotropic(&ball, &p) == GEOMLIB_MESH_SUCCESS, "remesh with a least length");
    edge_lengths(ball, &shortest, &longest, &angle);
    std::printf("least length 0.2: edges %.3f to %.3f\n", shortest, longest);
    check(shortest > 0.12f && longest < 0.3f, "the least length wins over the error");
    p.min_length = 0.6f;
    check(geomlib_remesh_anisotropic(&ball, &p) == GEOMLIB_MESH_ERROR_INVALID, "a least length above the target is refused");
    p.min_length = 0.0f;
    p.max_error = -1.0f;
    check(geomlib_remesh_anisotropic(&ball, &p) == GEOMLIB_MESH_ERROR_INVALID, "a negative error is refused");
    geomlib_trimesh_free(&ball);
    geomlib_trimesh_free(&input);
}

int main(void)
{
    test_isotropic();
    test_smooth_shapes();
    test_boxes();
    test_turned();
    test_random_shapes();
    test_texcoords_and_boundary();
    test_refused();
    if (failures != 0) {
        std::printf("%d anisotropic test(s) failed\n", failures);
        return 1;
    }
    std::printf("All anisotropic tests passed\n");
    return 0;
}
