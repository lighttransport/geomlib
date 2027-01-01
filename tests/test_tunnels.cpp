#include "broken_fixtures.h"
#include "geomlib/geomlib_clean_mesh.h"
#include "geomlib/geomlib_tunnels.h"

#include <cstdio>
#include <cstring>
#include <set>
#include <tuple>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } } while (0)

static float ring(geomlib_vec3 p, geomlib_vec3 center, geomlib_vec3 axis, float radius, float tube)
{
    geomlib_vec3 d = geomlib_vec3_sub(p, center);
    float along = geomlib_vec3_dot(d, axis);
    float out = geomlib_vec3_length(geomlib_vec3_sub(d, geomlib_vec3_mul(axis, along)));
    return std::hypot(out - radius, along) - tube;
}

static std::vector<geomlib_vec3> spots(int n)
{
    std::vector<geomlib_vec3> out;
    for (int i = 0; i < n; ++i) {
        float z = 1 - (2 * i + 1) / (float)n, r = std::sqrt(1 - z * z), a = 2.3999632f * i;
        out.push_back(broken::v3(r * std::cos(a), r * std::sin(a), z));
    }
    return out;
}

static geomlib_trimesh copy(const geomlib_trimesh &m)
{
    broken::soup s;
    geomlib_trimesh out;
    geomlib_trimesh_init(&out, m.vertex_count, m.triangle_count);
    std::memcpy(out.vertices, m.vertices, m.vertex_count * sizeof(geomlib_vec3));
    std::memcpy(out.indices, m.indices, 3 * m.triangle_count * sizeof(uint32_t));
    out.vertex_count = m.vertex_count;
    out.triangle_count = m.triangle_count;
    return out;
}

static bool same(const geomlib_trimesh &a, const geomlib_trimesh &b)
{
    return a.vertex_count == b.vertex_count && a.triangle_count == b.triangle_count &&
           !std::memcmp(a.vertices, b.vertices, a.vertex_count * sizeof(geomlib_vec3)) &&
           !std::memcmp(a.indices, b.indices, 3 * a.triangle_count * sizeof(uint32_t));
}

int main()
{
    geomlib_trimesh m, one;
    geomlib_tunnel_stats st;
    geomlib_tunnel_params p = {0.35f, 4, false, NULL, 0};
    std::vector<geomlib_vec3> at = spots(50);

    /* Rings that stand on a ball: thin tubes, and wide ones with a narrow hole */
    asset::isosurface(110, [&](geomlib_vec3 q) {
        float d = geomlib_vec3_length(q) - 0.8f;
        for (size_t i = 0; i < at.size(); ++i) {
            geomlib_vec3 up = std::fabs(at[i].z) < 0.9f ? broken::v3(0, 0, 1) : broken::v3(1, 0, 0);
            geomlib_vec3 axis = geomlib_vec3_normalize(geomlib_vec3_cross(at[i], up));
            bool thin = i % 2;
            d = std::fmin(d, ring(q, geomlib_vec3_mul(at[i], 0.84f), axis, thin ? 0.1f : 0.08f, thin ? 0.027f : 0.042f));
        }
        return d;
    }, &m);
    broken::report r = broken::check(m);
    std::printf("rings: %zu faces, Euler %d, %d parts\n", m.triangle_count, r.chi, r.parts);
    CHECK(r.clean() && r.parts == 1 && r.chi == -98, "50 rings to start with");
    std::set<std::tuple<float, float, float>> had;
    for (size_t v = 0; v < m.vertex_count; ++v) had.insert({m.vertices[v].x, m.vertices[v].y, m.vertices[v].z});
    one = copy(m);
    CHECK(geomlib_remove_tunnels(&m, &p, &st) == 0, "remove");
    r = broken::check(m);
    std::printf("  %zu of %zu removed, %zu blocked, longest %.3f, %d rounds -> Euler %d\n", st.removed, st.before,
                st.blocked, st.longest, st.rounds, r.chi);
    CHECK(st.before == 50 && st.removed == 50 && r.clean() && r.parts == 1 && r.chi == 2, "a ball again");
    CHECK(st.longest <= p.max_length, "no longer loop was cut");
    for (size_t v = 0; v < m.vertex_count; ++v) {
        bool near = false;
        for (geomlib_vec3 q : at)
            near = near || geomlib_vec3_length(geomlib_vec3_sub(m.vertices[v], geomlib_vec3_mul(q, 0.84f))) < 0.2f;
        CHECK(near || had.count({m.vertices[v].x, m.vertices[v].y, m.vertices[v].z}), "the rest stays as it was");
    }
    p.num_threads = 1;
    CHECK(geomlib_remove_tunnels(&one, &p, NULL) == 0 && same(one, m), "threads do not matter");
    geomlib_trimesh_free(&one);
    geomlib_trimesh_free(&m);

    /* The tube of this torus is 1.57 around, its hole 2.5 or more. */
    asset::isosurface(48, [](geomlib_vec3 q) { return ring(q, broken::v3(0, 0, 0), broken::v3(0, 0, 1), 0.65f, 0.25f); }, &m);
    one = copy(m);
    p.num_threads = 4;
    p.max_length = 1.4f;
    CHECK(geomlib_remove_tunnels(&m, &p, &st) == 0 && st.before == 1 && !st.removed && same(one, m),
          "a large hole stays, and the mesh with it");
    p.max_length = 2.0f;
    p.preserve_regular = true;
    CHECK(!geomlib_remove_tunnels(&m, &p, &st) && !st.removed && same(one, m), "regular tube stays");
    geomlib_trimesh narrow = copy(one);
    for (size_t i = 0; i < narrow.vertex_count; ++i) narrow.vertices[i].z *= 0.25f;
    CHECK(!geomlib_remove_tunnels(&narrow, &p, &st) && st.removed == 1 && broken::check(narrow).clean(),
          "flattened tube still cut at the same length limit");
    geomlib_trimesh_free(&narrow);
    p.preserve_regular = false;
    {
        broken::soup pair;
        pair.add(one, 1, broken::v3(-2, 0, 0));
        pair.add(one, 1, broken::v3(2, 0, 0));
        geomlib_trimesh two;
        CHECK(pair.mesh(&two), "pair of handles");
        geomlib_tunnel_params selective = p;
        selective.protected_region_count = 1;
        CHECK(geomlib_remove_tunnels(&two, &selective, &st) == GEOMLIB_MESH_ERROR_INVALID, "missing boxes");
        geomlib_aabb box = {broken::v3(-3, -1, -1), broken::v3(-1, 1, 1)};
        selective.protected_regions = &box;
        CHECK(!geomlib_remove_tunnels(&two, &selective, &st) && st.before == 2 && st.removed == 1,
              "protect only one of two identical handles");
        CHECK(!std::memcmp(pair.p.data(), two.vertices, one.vertex_count * sizeof(geomlib_vec3)),
              "protected vertices stay put");
        geomlib_trimesh_free(&two);

        broken::soup close;
        close.add(one, 1, broken::v3(-0.9f, 0, 0));
        close.add(one, 1, broken::v3(0.9f, 0, 0));
        CHECK(close.mesh(&two), "adjacent handles");
        geomlib_aabb left_box = {broken::v3(-2, -1, -1), broken::v3(0, 1, 1)};
        selective.protected_regions = &left_box;
        CHECK(!geomlib_remove_tunnels(&two, &selective, &st) && st.before == 2 && st.removed == 1,
              "box around one adjacent handle leaves the other removable");
        geomlib_trimesh_free(&two);

        geomlib_aabb bad = {broken::v3(NAN, 0, 0), broken::v3(1, 1, 1)};
        selective.protected_regions = &bad;
        geomlib_trimesh bad_mesh = copy(one);
        CHECK(geomlib_remove_tunnels(&bad_mesh, &selective, &st) == GEOMLIB_MESH_ERROR_INVALID,
              "non-finite box is refused");
        geomlib_trimesh_free(&bad_mesh);
    }
    {
        /* A box in an empty corner of the loop's bounding box does not protect it. */
        geomlib_trimesh tilted = copy(one);
        float c = std::cos(0.7853981634f), s = std::sin(0.7853981634f);
        for (size_t i = 0; i < tilted.vertex_count; ++i) {
            geomlib_vec3 &v = tilted.vertices[i];
            float x = v.x, z = v.z;
            v.x = c * x + s * z;
            v.z = -s * x + c * z;
        }
        geomlib_aabb bounds = geomlib_aabb_empty();
        for (size_t i = 0; i < tilted.vertex_count; ++i) bounds = geomlib_aabb_expand(bounds, tilted.vertices[i]);
        geomlib_aabb corner = {broken::v3(bounds.max.x - 0.08f, bounds.max.y - 0.08f, bounds.max.z - 0.08f),
                               broken::v3(bounds.max.x - 0.01f, bounds.max.y - 0.01f, bounds.max.z - 0.01f)};
        geomlib_tunnel_params selective = p;
        selective.protected_regions = &corner;
        selective.protected_region_count = 1;
        CHECK(!geomlib_remove_tunnels(&tilted, &selective, &st) && st.before == 1 && st.removed == 1,
              "empty corner of the loop bounds does not protect");
        geomlib_trimesh_free(&tilted);

        /* A flattened slot is not regular, but a box around it still protects it. */
        geomlib_trimesh slot = copy(one);
        for (size_t i = 0; i < slot.vertex_count; ++i) {
            slot.vertices[i].x *= 1.5f;
            slot.vertices[i].z *= 0.25f;
        }
        geomlib_tunnel_params guarded = p;
        geomlib_aabb slot_box = {broken::v3(-1.2f, -0.5f, -0.2f), broken::v3(1.2f, 0.5f, 0.2f)};
        guarded.preserve_regular = true;
        guarded.protected_regions = &slot_box;
        guarded.protected_region_count = 1;
        CHECK(!geomlib_remove_tunnels(&slot, &guarded, &st) && st.before == 1 && st.removed == 0,
              "box protects an irregular slot");
        guarded.protected_region_count = 0;
        CHECK(!geomlib_remove_tunnels(&slot, &guarded, &st) && st.removed == 1,
              "the irregular slot is cut without the box");
        geomlib_trimesh_free(&slot);
    }
    {
        /* Remeshing after tunnel removal keeps the protected handle. */
        geomlib_clean_params cp = geomlib_clean_params_default();
        geomlib_clean_stats cs;
        geomlib_aabb box = {broken::v3(-1.1f, -1.1f, -1.1f), broken::v3(1.1f, 1.1f, 1.1f)};
        cp.max_tunnel = 2.0f;
        cp.target_length = 0.25f;
        cp.max_error = 0.02f;
        cp.protected_tunnel_regions = &box;
        cp.protected_tunnel_region_count = 1;
        geomlib_trimesh kept = copy(one);
        CHECK(geomlib_make_clean_mesh(&kept, &cp, &cs) == 0 && cs.tunnels.removed == 0 && cs.remeshed,
              "protected handle survives remeshing");
        r = broken::check(kept);
        CHECK(r.clean() && r.chi == 0 && r.parts == 1, "protected handle topology stays");
        geomlib_trimesh_free(&kept);

        cp.protected_tunnel_region_count = 0;
        geomlib_trimesh gone = copy(one);
        CHECK(geomlib_make_clean_mesh(&gone, &cp, &cs) == 0 && cs.tunnels.removed == 1 && cs.remeshed,
              "unprotected handle is cut before remeshing");
        r = broken::check(gone);
        CHECK(r.clean() && r.chi == 2 && r.parts == 1, "unprotected handle is gone");
        geomlib_trimesh_free(&gone);
    }
    CHECK(geomlib_remove_tunnels(&m, &p, &st) == 0 && st.removed == 1, "the tube is cut");
    r = broken::check(m);
    CHECK(r.clean() && r.parts == 1 && r.chi == 2, "a bent sausage");
    geomlib_trimesh_free(&m);

    /* With an open rim: cut a window into the torus first. Loops around it must not count. */
    size_t w = 0;
    for (size_t t = 0; t < one.triangle_count; ++t) {
        geomlib_vec3 a = {0, 0, 0};
        for (int k = 0; k < 3; ++k)
            a = geomlib_vec3_add(a, geomlib_vec3_mul(one.vertices[one.indices[3 * t + k]], 1.0f / 3));
        if (a.x > 0.75f && std::hypot(a.y, a.z) < 0.15f) continue;
        std::memmove(&one.indices[3 * w++], &one.indices[3 * t], 3 * sizeof(uint32_t));
    }
    one.triangle_count = w;
    geomlib_remove_isolated_vertices(&one);
    r = broken::check(one);
    std::printf("window: %zu open, Euler %d, %d parts, %zu pinched\n", r.open, r.chi, r.parts, r.pinched);
    CHECK(r.open && r.chi == -1 && !r.pinched, "a torus with a window");
    size_t rim = r.open;
    CHECK(geomlib_remove_tunnels(&one, &p, &st) == 0 && st.before == 1 && st.removed == 1, "cut beside the window");
    r = broken::check(one);
    CHECK(r.open == rim && r.chi == 1 && r.crowded + r.turned + r.pinched + r.crossing == 0, "the window stays");

    /* Through the one-call function, which can also keep the window */
    geomlib_clean_params cp = geomlib_clean_params_default();
    geomlib_clean_stats cs;
    cp.keep_open = true;
    cp.target_length = 0.2f;
    CHECK(geomlib_make_clean_mesh(&one, &cp, &cs) == 0, "clean an open mesh");
    r = broken::check(one);
    CHECK(!cs.used_volume && cs.remeshed && r.open && r.parts == 1 && r.chi == 1 &&
          r.crowded + r.turned + r.pinched + r.crossing == 0, "open scans stay open");
    geomlib_trimesh_free(&one);
    asset::isosurface(48, [](geomlib_vec3 q) { return ring(q, broken::v3(0, 0, 0), broken::v3(0, 0, 1), 0.65f, 0.25f); }, &m);
    cp = geomlib_clean_params_default();
    cp.max_tunnel = 2.0f;
    CHECK(geomlib_make_clean_mesh(&m, &cp, &cs) == 0 && cs.tunnels.removed == 1 && geomlib_surface_is_clean(&cs.after),
          "tunnels go in the one-call function");

    /* Walls of a narrow slit cross when remeshed with an error of almost its width. */
    geomlib_trimesh slit;
    asset::isosurface(80, [](geomlib_vec3 q) {
        float cut = std::fabs(q.z - 0.05f * std::sin(7 * q.x) * std::cos(6 * q.y)) - 0.012f;
        return std::fmax(geomlib_vec3_length(q) - 0.8f, -std::fmax(cut, 0.25f - std::hypot(q.x, q.y)));
    }, &slit);
    cp = geomlib_clean_params_default();
    cp.target_length = 0.1f;
    cp.max_error = 0.01f;
    CHECK(geomlib_make_clean_mesh(&slit, &cp, &cs) == 0 && !cs.used_volume && cs.remeshed && cs.untangled &&
          geomlib_surface_is_clean(&cs.after) && slit.triangle_count < 10000, "crossings are smoothed away");
    geomlib_trimesh_free(&slit);

    /* Refused */
    size_t faces = m.triangle_count;
    p.max_length = 0;
    CHECK(geomlib_remove_tunnels(&m, &p, NULL) == GEOMLIB_MESH_ERROR_INVALID, "no length");
    p.max_length = 1;
    CHECK(geomlib_remove_tunnels(NULL, &p, NULL) == GEOMLIB_MESH_ERROR_INVALID, "no mesh");
    std::swap(m.indices[0], m.indices[1]);
    CHECK(geomlib_remove_tunnels(&m, &p, NULL) == GEOMLIB_MESH_ERROR_INVALID && m.triangle_count == faces,
          "faces that disagree");
    geomlib_trimesh_free(&m);
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
