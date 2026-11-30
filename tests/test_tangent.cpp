/*
 * Tangent-space tests: SWTA per-vertex frames and Mikkelsen-compatible
 * per-corner tangents on analytic fixtures (flat, mirrored, rotated),
 * a UV-mapped sphere, degenerate faces, mirror seams and order independence.
 */
#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_tangent.h>
#include <geomlib/generated/tangent_acos_table.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <limits>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) {
        std::printf("FAIL %s\n", name);
        failures++;
    }
}

static float dot3(geomlib_vec3 a, geomlib_vec3 b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

static bool near(float a, float b, float eps = 1e-4f)
{
    return std::fabs(a - b) <= eps;
}

static bool finite3(geomlib_vec3 v)
{
    return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
}

static bool valid_frame(geomlib_vec3 t, geomlib_vec3 n, float w)
{
    return finite3(t) && near(std::sqrt(dot3(t, t)), 1.0f) &&
           std::fabs(dot3(t, n)) < 1e-4f && near(std::fabs(w), 1.0f);
}

/* Build a planar quad spanned by U, V from origin O with UV = (u, v). */
static geomlib_trimesh make_quad(geomlib_vec3 origin, geomlib_vec3 U,
                                 geomlib_vec3 V, bool mirror_u)
{
    geomlib_trimesh mesh;
    geomlib_trimesh_init(&mesh, 4, 2);
    geomlib_vec3 n = geomlib_vec3_normalize(geomlib_vec3_cross(U, V));
    const float us[4] = {0.0f, 1.0f, 1.0f, 0.0f};
    const float vs[4] = {0.0f, 0.0f, 1.0f, 1.0f};
    for (int i = 0; i < 4; ++i) {
        geomlib_vec3 p = geomlib_vec3_add(origin, geomlib_vec3_add(
            geomlib_vec3_mul(U, us[i]), geomlib_vec3_mul(V, vs[i])));
        geomlib_vec2 uv = {mirror_u ? -us[i] : us[i], vs[i]};
        geomlib_trimesh_add_vertex(&mesh, p, &n, &uv);
    }
    geomlib_trimesh_add_triangle(&mesh, 0, 1, 2);
    geomlib_trimesh_add_triangle(&mesh, 0, 2, 3);
    return mesh;
}

static void test_flat_quad()
{
    geomlib_vec3 O = {0, 0, 0};
    geomlib_vec3 U = {1, 0, 0};
    geomlib_vec3 V = {0, 1, 0};
    geomlib_trimesh mesh = make_quad(O, U, V, false);

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.compute_bitangent = true;
    geomlib_tangent_field f = geomlib_tangent_field_create(0, false);
    int rc = geomlib_tangent_compute_streaming(&mesh, &opts, &f);
    check(rc == GEOMLIB_MESH_SUCCESS, "flat: streaming succeeds");
    check(f.count == mesh.vertex_count && !f.per_corner, "flat: per-vertex field");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < f.count; ++i) {
            geomlib_vec4 t = f.tangents[i];
            geomlib_vec3 t3 = geomlib_vec3_create(t.x, t.y, t.z);
            check(near(t3.x, 1.0f) && near(t3.y, 0.0f) && near(t3.z, 0.0f),
                  "flat: tangent is +u");
            check(near(t.w, 1.0f), "flat: positive handedness");
            check(valid_frame(t3, mesh.normals[i], t.w), "flat: unit/orthogonal");
            check(f.bitangents != nullptr &&
                  near(f.bitangents[i].x, 0.0f) &&
                  near(f.bitangents[i].y, 1.0f) &&
                  near(f.bitangents[i].z, 0.0f),
                  "flat: bitangent is +v");
            check(f.flags != nullptr && f.flags[i] == 0, "flat: no flags");
        }
    }
    geomlib_tangent_field_free(&f);

    geomlib_tangent_field m = geomlib_tangent_field_create(0, true);
    rc = geomlib_mikktspace_compute(&mesh, nullptr, &m);
    check(rc == GEOMLIB_MESH_SUCCESS, "flat: mikktspace succeeds");
    check(m.count == mesh.triangle_count * 3 && m.per_corner,
          "flat: mikktspace per-corner count");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < m.count; ++i) {
            geomlib_vec4 t = m.tangents[i];
            check(near(t.x, 1.0f) && near(t.y, 0.0f) && near(t.z, 0.0f) &&
                  near(t.w, 1.0f), "flat: mikktspace corner frame");
        }
    }
    geomlib_tangent_field_free(&m);

    /* Streaming per-corner broadcast without bitangents (aliasing guard). */
    geomlib_tangent_options co = geomlib_tangent_options_default();
    co.per_corner = true;
    geomlib_tangent_field cf = geomlib_tangent_field_create(0, true);
    rc = geomlib_tangent_compute_streaming(&mesh, &co, &cf);
    check(rc == GEOMLIB_MESH_SUCCESS && cf.count == mesh.triangle_count * 3 &&
          cf.per_corner, "flat: streaming per-corner count");
    check(cf.flags != nullptr, "flat: per-corner mode reports flags");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < cf.count; ++i) {
            geomlib_vec4 t = cf.tangents[i];
            check(near(t.x, 1.0f) && near(t.y, 0.0f) && near(t.z, 0.0f) &&
                  near(t.w, 1.0f), "flat: streaming per-corner frame");
            check(cf.flags != nullptr && cf.flags[i] == 0, "flat: per-corner no flags");
        }
    }
    geomlib_tangent_field_free(&cf);
    geomlib_trimesh_free(&mesh);
}

static void test_per_corner_flags()
{
    /* Per-corner SWTA must set SEAM on the corners of a mirrored shared vertex,
     * matching what per-vertex mode reports. */
    geomlib_trimesh mesh;
    geomlib_trimesh_init(&mesh, 5, 2);
    geomlib_vec3 n = {0, 0, 1};
    geomlib_vec2 uv0 = {0, 0}, uv1 = {1, 0}, uv2 = {0, 1};
    geomlib_vec2 uv3 = {2, 0}, uv4 = {1, -1};
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 0, 0), &n, &uv0);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1, 0, 0), &n, &uv1);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 1, 0), &n, &uv2);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(2, 0, 0), &n, &uv3);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1, 1, 0), &n, &uv4);
    geomlib_trimesh_add_triangle(&mesh, 0, 1, 2);
    geomlib_trimesh_add_triangle(&mesh, 1, 3, 4);

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.per_corner = true;
    geomlib_tangent_field f = geomlib_tangent_field_create(0, true);
    int rc = geomlib_tangent_compute_streaming(&mesh, &opts, &f);
    check(rc == GEOMLIB_MESH_SUCCESS && f.count == 6, "pc-flags: six corners");
    if (rc == GEOMLIB_MESH_SUCCESS && f.flags != nullptr) {
        /* Corner 1 (tri 0, vertex 1) and corner 3 (tri 1, vertex 1) share the
         * seamed vertex. */
        check((f.flags[1] & GEOMLIB_TANGENT_FLAG_SEAM) != 0,
              "pc-flags: corner of triangle 0 flagged SEAM");
        check((f.flags[3] & GEOMLIB_TANGENT_FLAG_SEAM) != 0,
              "pc-flags: corner of triangle 1 flagged SEAM");
        check((f.flags[0] & GEOMLIB_TANGENT_FLAG_SEAM) == 0,
              "pc-flags: non-seam corner not flagged");
    }
    geomlib_tangent_field_free(&f);
    geomlib_trimesh_free(&mesh);
}

static void test_mirrored_quad()
{
    geomlib_vec3 O = {0, 0, 0};
    geomlib_vec3 U = {1, 0, 0};
    geomlib_vec3 V = {0, 1, 0};
    geomlib_trimesh mesh = make_quad(O, U, V, true);

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.compute_bitangent = true;
    geomlib_tangent_field f = geomlib_tangent_field_create(0, false);
    int rc = geomlib_tangent_compute_streaming(&mesh, &opts, &f);
    check(rc == GEOMLIB_MESH_SUCCESS, "mirror: streaming succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < f.count; ++i) {
            geomlib_vec4 t = f.tangents[i];
            geomlib_vec3 t3 = geomlib_vec3_create(t.x, t.y, t.z);
            check(near(t.w, -1.0f), "mirror: negative handedness");
            check(valid_frame(t3, mesh.normals[i], t.w), "mirror: unit/orthogonal");
            check(f.bitangents != nullptr &&
                  near(f.bitangents[i].y, 1.0f), "mirror: bitangent stays +v");
            check(f.flags != nullptr && f.flags[i] == 0,
                  "mirror: uniform orientation is not a seam");
        }
    }
    geomlib_tangent_field_free(&f);

    geomlib_tangent_field m = geomlib_tangent_field_create(0, true);
    rc = geomlib_mikktspace_compute(&mesh, nullptr, &m);
    check(rc == GEOMLIB_MESH_SUCCESS, "mirror: mikktspace succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < m.count; ++i)
            check(near(m.tangents[i].w, -1.0f), "mirror: mikktspace sign");
    }
    geomlib_tangent_field_free(&m);
    geomlib_trimesh_free(&mesh);
}

static void test_rotated_quad()
{
    const float theta = 0.78539816339f; /* 45 degrees about z */
    float c = std::cos(theta), s = std::sin(theta);
    geomlib_vec3 O = {1.0f, 2.0f, 3.0f};
    geomlib_vec3 U = {c, s, 0.0f};
    geomlib_vec3 V = {-s, c, 0.0f};
    geomlib_trimesh mesh = make_quad(O, U, V, false);

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.compute_bitangent = true;
    geomlib_tangent_field f = geomlib_tangent_field_create(0, false);
    int rc = geomlib_tangent_compute_streaming(&mesh, &opts, &f);
    check(rc == GEOMLIB_MESH_SUCCESS, "rotate: streaming succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < f.count; ++i) {
            geomlib_vec4 t = f.tangents[i];
            geomlib_vec3 t3 = geomlib_vec3_create(t.x, t.y, t.z);
            check(near(dot3(t3, U), 1.0f), "rotate: tangent follows +u");
            check(near(dot3(t3, V), 0.0f), "rotate: tangent perpendicular to +v");
            check(near(t.w, 1.0f), "rotate: positive handedness");
            check(valid_frame(t3, mesh.normals[i], t.w), "rotate: unit/orthogonal");
            check(f.bitangents != nullptr && near(dot3(f.bitangents[i], V), 1.0f),
                  "rotate: bitangent follows +v");
        }
    }
    geomlib_tangent_field_free(&f);
    geomlib_trimesh_free(&mesh);
}

static void test_sphere()
{
    geomlib_trimesh mesh;
    if (geomlib_create_sphere(&mesh, 1.0f, 16, 8) != GEOMLIB_MESH_SUCCESS) {
        check(false, "sphere: created");
        return;
    }
    /* Generate spherical UVs (seam duplicated by the sphere grid). */
    geomlib_vec2 *uv = (geomlib_vec2 *)std::calloc(mesh.vertex_count,
                                                    sizeof(geomlib_vec2));
    for (size_t i = 0; i < mesh.vertex_count; ++i) {
        geomlib_vec3 p = mesh.vertices[i];
        float theta = std::atan2(p.z, p.x);
        float phi = std::acos(std::fmax(-1.0f, std::fmin(1.0f, p.y)));
        uv[i].x = theta / (2.0f * 3.14159265358979f) + 0.5f;
        uv[i].y = phi / 3.14159265358979f;
    }
    std::free(mesh.texcoords);
    mesh.texcoords = uv;

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.compute_bitangent = true;
    geomlib_tangent_field f = geomlib_tangent_field_create(0, false);
    int rc = geomlib_tangent_compute_streaming(&mesh, &opts, &f);
    check(rc == GEOMLIB_MESH_SUCCESS, "sphere: streaming succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        bool all_ok = true;
        for (size_t i = 0; i < f.count; ++i) {
            geomlib_vec4 t = f.tangents[i];
            geomlib_vec3 t3 = geomlib_vec3_create(t.x, t.y, t.z);
            if (!valid_frame(t3, mesh.normals[i], t.w)) all_ok = false;
            if (f.bitangents && !finite3(f.bitangents[i])) all_ok = false;
        }
        check(all_ok, "sphere: all streaming frames finite/unit/orthogonal");
    }
    geomlib_tangent_field_free(&f);

    geomlib_tangent_field m = geomlib_tangent_field_create(0, true);
    rc = geomlib_mikktspace_compute(&mesh, nullptr, &m);
    check(rc == GEOMLIB_MESH_SUCCESS, "sphere: mikktspace succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        bool all_ok = true;
        for (size_t i = 0; i < m.count; ++i) {
            geomlib_vec4 t = m.tangents[i];
            geomlib_vec3 t3 = geomlib_vec3_create(t.x, t.y, t.z);
            size_t vertex = mesh.indices[i];
            if (!valid_frame(t3, mesh.normals[vertex], t.w)) all_ok = false;
        }
        check(all_ok, "sphere: all mikktspace frames finite/unit/orthogonal");
    }
    geomlib_tangent_field_free(&m);
    geomlib_trimesh_free(&mesh);
}

static void test_degenerate()
{
    geomlib_trimesh mesh;
    geomlib_trimesh_init(&mesh, 3, 1);
    geomlib_vec3 n = {0, 0, 1};
    geomlib_vec2 uv = {0, 0};
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 0, 0), &n, &uv);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1, 0, 0), &n, &uv);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 1, 0), &n, &uv);
    geomlib_trimesh_add_triangle(&mesh, 0, 1, 2);

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.compute_bitangent = true;
    geomlib_tangent_field f = geomlib_tangent_field_create(0, false);
    int rc = geomlib_tangent_compute_streaming(&mesh, &opts, &f);
    check(rc == GEOMLIB_MESH_SUCCESS, "degenerate: streaming succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < f.count; ++i) {
            geomlib_vec4 t = f.tangents[i];
            geomlib_vec3 t3 = geomlib_vec3_create(t.x, t.y, t.z);
            check(valid_frame(t3, mesh.normals[i], t.w),
                  "degenerate: fallback frame is valid");
            check(f.flags != nullptr &&
                  (f.flags[i] & GEOMLIB_TANGENT_FLAG_DEGENERATE) &&
                  (f.flags[i] & GEOMLIB_TANGENT_FLAG_ZERO_UV),
                  "degenerate: flags reported");
        }
    }
    geomlib_tangent_field_free(&f);

    geomlib_tangent_field m = geomlib_tangent_field_create(0, true);
    rc = geomlib_mikktspace_compute(&mesh, nullptr, &m);
    check(rc == GEOMLIB_MESH_SUCCESS, "degenerate: mikktspace succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < m.count; ++i) {
            geomlib_vec4 t = m.tangents[i];
            geomlib_vec3 t3 = geomlib_vec3_create(t.x, t.y, t.z);
            check(finite3(t3) && near(std::sqrt(dot3(t3, t3)), 1.0f),
                  "degenerate: mikktspace fallback finite/unit");
        }
    }
    geomlib_tangent_field_free(&m);
    geomlib_trimesh_free(&mesh);
}

static void test_mirror_seam()
{
    /* Two triangles sharing vertex 1 with opposite UV winding. */
    geomlib_trimesh mesh;
    geomlib_trimesh_init(&mesh, 5, 2);
    geomlib_vec3 n = {0, 0, 1};
    geomlib_vec2 uv0 = {0, 0}, uv1 = {1, 0}, uv2 = {0, 1};
    geomlib_vec2 uv3 = {2, 0}, uv4 = {1, -1};
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 0, 0), &n, &uv0);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1, 0, 0), &n, &uv1);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 1, 0), &n, &uv2);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(2, 0, 0), &n, &uv3);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1, 1, 0), &n, &uv4);
    geomlib_trimesh_add_triangle(&mesh, 0, 1, 2); /* det > 0 */
    geomlib_trimesh_add_triangle(&mesh, 1, 3, 4); /* det < 0 */

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    geomlib_tangent_field f = geomlib_tangent_field_create(0, false);
    int rc = geomlib_tangent_compute_streaming(&mesh, &opts, &f);
    check(rc == GEOMLIB_MESH_SUCCESS, "seam: streaming succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check(f.flags != nullptr && (f.flags[1] & GEOMLIB_TANGENT_FLAG_SEAM),
              "seam: shared vertex flagged");
    }
    geomlib_tangent_field_free(&f);

    geomlib_tangent_field m = geomlib_tangent_field_create(0, true);
    rc = geomlib_mikktspace_compute(&mesh, nullptr, &m);
    check(rc == GEOMLIB_MESH_SUCCESS, "seam: mikktspace succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        /* Triangle 0 corners: +1; triangle 1 corners: -1. */
        check(near(m.tangents[0].w, 1.0f) && near(m.tangents[1].w, 1.0f) &&
              near(m.tangents[2].w, 1.0f), "seam: first triangle handedness +1");
        check(near(m.tangents[3].w, -1.0f) && near(m.tangents[4].w, -1.0f) &&
              near(m.tangents[5].w, -1.0f), "seam: mirrored triangle handedness -1");
        /* Per-corner mode now reports flags; the corners of the shared vertex 1
         * (corner 1 of triangle 0, corner 0 of triangle 1) carry SEAM. */
        check(m.flags != nullptr, "seam: mikktspace per-corner flags present");
        if (m.flags != nullptr) {
            check((m.flags[1] & GEOMLIB_TANGENT_FLAG_SEAM) != 0,
                  "seam: mikktspace corner (t0,k1) flagged SEAM");
            check((m.flags[3] & GEOMLIB_TANGENT_FLAG_SEAM) != 0,
                  "seam: mikktspace corner (t1,k0) flagged SEAM");
            check((m.flags[0] & GEOMLIB_TANGENT_FLAG_SEAM) == 0,
                  "seam: mikktspace non-seam corner not flagged");
        }
    }
    geomlib_tangent_field_free(&m);
    geomlib_trimesh_free(&mesh);
}

static void test_seam_split()
{
    /* Same mirrored fixture as test_mirror_seam: vertex 1 is shared by a
     * positive-orientation and a negative-orientation triangle. */
    geomlib_trimesh mesh;
    geomlib_trimesh_init(&mesh, 5, 2);
    geomlib_vec3 n = {0, 0, 1};
    geomlib_vec2 uv0 = {0, 0}, uv1 = {1, 0}, uv2 = {0, 1};
    geomlib_vec2 uv3 = {2, 0}, uv4 = {1, -1};
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 0, 0), &n, &uv0);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1, 0, 0), &n, &uv1);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 1, 0), &n, &uv2);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(2, 0, 0), &n, &uv3);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1, 1, 0), &n, &uv4);
    geomlib_trimesh_add_triangle(&mesh, 0, 1, 2);
    geomlib_trimesh_add_triangle(&mesh, 1, 3, 4);

    geomlib_trimesh split;
    std::memset(&split, 0, sizeof(split));
    int splits = geomlib_tangent_split_seams(&mesh, &split);
    check(splits == 1, "split: one seam vertex duplicated");
    check(split.triangle_count == mesh.triangle_count, "split: triangle count preserved");
    check(split.vertex_count == mesh.vertex_count + 1, "split: one extra vertex");
    check(split.texcoords != nullptr && split.normals != nullptr,
          "split: attributes preserved");

    if (splits >= 0 && split.triangle_count == mesh.triangle_count) {
        /* Triangle 0 uses old vertex 1 at corner 1; triangle 1 uses old vertex
         * 1 at corner 0. After splitting they must reference distinct copies
         * that sit at the same position. */
        uint32_t a = split.indices[0 * 3 + 1];
        uint32_t b = split.indices[1 * 3 + 0];
        check(a != b, "split: shared vertex is no longer shared");
        check(split.vertices[a].x == split.vertices[b].x &&
              split.vertices[a].y == split.vertices[b].y &&
              split.vertices[a].z == split.vertices[b].z,
              "split: duplicated vertex keeps its position");

        /* The split mesh must now have no seam flags at all. */
        geomlib_tangent_options opts = geomlib_tangent_options_default();
        geomlib_tangent_field f = geomlib_tangent_field_create(0, false);
        int rc = geomlib_tangent_compute_streaming(&split, &opts, &f);
        check(rc == GEOMLIB_MESH_SUCCESS, "split: tangents computed on split mesh");
        if (rc == GEOMLIB_MESH_SUCCESS) {
            bool any_seam = false;
            for (size_t v = 0; v < split.vertex_count; ++v) {
                if (f.flags && (f.flags[v] & GEOMLIB_TANGENT_FLAG_SEAM)) any_seam = true;
            }
            check(!any_seam, "split: no seam flags remain after splitting");
        }
        geomlib_tangent_field_free(&f);

        /* split_seams duplicates vertices with bit-identical position/normal/UV,
         * which is exactly how SWTA needs them. MikkTSpace welds by that same
         * attribute tuple, so it welds the copies back together and still sees
         * the seam -- its per-corner SEAM flag persists, and that is correct
         * (the welded geometric vertex really does sit on a UV seam). Pin that
         * so nobody "fixes" it into an inconsistency. */
        geomlib_tangent_field mk = geomlib_tangent_field_create(0, true);
        int rcm = geomlib_mikktspace_compute(&split, nullptr, &mk);
        check(rcm == GEOMLIB_MESH_SUCCESS, "split: mikktspace runs on split mesh");
        if (rcm == GEOMLIB_MESH_SUCCESS && mk.flags != nullptr) {
            /* The corner at triangle 0 corner 1 (old shared vertex) is still a
             * seam for MikkTSpace, because welding reconstitutes the vertex. */
            check((mk.flags[1] & GEOMLIB_TANGENT_FLAG_SEAM) != 0,
                  "split: mikktspace still flags the welded seam");
        }
        geomlib_tangent_field_free(&mk);
    }
    geomlib_trimesh_free(&split);
    geomlib_trimesh_free(&mesh);
}

static void test_field_reuse_bitangent()
{
    /* Reusing a field across runs must not leak the previous run's bitangents
     * when the caller turns compute_bitangent off. The contract says bitangents
     * is NULL when not requested. */
    geomlib_vec3 nz = {0, 0, 1};
    geomlib_vec3 nx = {1, 0, 0};
    geomlib_vec2 uv[4] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};

    geomlib_trimesh a;
    geomlib_trimesh_init(&a, 4, 2);
    geomlib_vec3 pa[4] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&a, pa[i], &nz, &uv[i]);
    geomlib_trimesh_add_triangle(&a, 0, 1, 2);
    geomlib_trimesh_add_triangle(&a, 0, 2, 3);

    geomlib_trimesh b;
    geomlib_trimesh_init(&b, 4, 2);
    geomlib_vec3 pb[4] = {{0, 0, 0}, {0, 1, 0}, {0, 1, 1}, {0, 0, 1}};
    for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&b, pb[i], &nx, &uv[i]);
    geomlib_trimesh_add_triangle(&b, 0, 1, 2);
    geomlib_trimesh_add_triangle(&b, 0, 2, 3);

    geomlib_tangent_field f = geomlib_tangent_field_create(0, false);
    geomlib_tangent_options o = geomlib_tangent_options_default();
    o.compute_bitangent = true;
    check(geomlib_tangent_compute_streaming(&a, &o, &f) == GEOMLIB_MESH_SUCCESS,
          "reuse: first run with bitangents succeeds");
    check(f.bitangents != nullptr, "reuse: bitangents allocated on request");

    geomlib_tangent_options o2 = geomlib_tangent_options_default();
    o2.compute_bitangent = false;
    check(geomlib_tangent_compute_streaming(&b, &o2, &f) == GEOMLIB_MESH_SUCCESS,
          "reuse: second run without bitangents succeeds");
    check(f.bitangents == nullptr,
          "reuse: bitangents cleared when no longer requested");
    check(f.count == b.vertex_count, "reuse: count follows the new mesh");
    check(f.flags != nullptr, "reuse: SWTA reports per-vertex flags");

    /* Reuse the same field for MikkTSpace. It now reports per-corner flags too,
     * so the field must be resized to a fresh per-corner flag array (not left
     * holding the previous SWTA per-vertex array). */
    if (geomlib_mikktspace_compute(&b, nullptr, &f) == GEOMLIB_MESH_SUCCESS) {
        check(f.flags != nullptr, "reuse: MikkTSpace reports per-corner flags");
        check(f.count == b.triangle_count * 3 && f.per_corner,
              "reuse: field resized to per-corner");
    } else {
        check(false, "reuse: MikkTSpace on reused field succeeds");
    }

    geomlib_tangent_field_free(&f);
    geomlib_trimesh_free(&a);
    geomlib_trimesh_free(&b);
}

static void test_mikktspace_per_vertex()
{
    /* MikkTSpace collapsed to per-vertex must give one unit, orthogonal frame
     * per source vertex, and agree with its own per-corner result on a
     * single-chart mesh. */
    geomlib_vec3 O = {0, 0, 0};
    geomlib_vec3 U = {1, 0, 0};
    geomlib_vec3 V = {0, 1, 0};
    geomlib_trimesh mesh = make_quad(O, U, V, false);

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.per_vertex = true;
    geomlib_tangent_field f = geomlib_tangent_field_create(0, true);
    int rc = geomlib_mikktspace_compute(&mesh, &opts, &f);
    check(rc == GEOMLIB_MESH_SUCCESS, "mkt-pv: succeeds");
    check(f.count == mesh.vertex_count && !f.per_corner,
          "mkt-pv: one frame per vertex");
    check(f.flags != nullptr, "mkt-pv: flags present in per-vertex mode");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < f.count; ++i) {
            geomlib_vec4 t = f.tangents[i];
            geomlib_vec3 t3 = geomlib_vec3_create(t.x, t.y, t.z);
            check(near(t3.x, 1.0f) && near(t3.y, 0.0f) && near(t3.z, 0.0f),
                  "mkt-pv: tangent is +u");
            check(near(t.w, 1.0f), "mkt-pv: handedness +1");
            check(valid_frame(t3, mesh.normals[i], t.w), "mkt-pv: unit/orthogonal");
            check(f.flags[i] == 0, "mkt-pv: no flags on a flat quad");
        }
    }
    geomlib_tangent_field_free(&f);
    geomlib_trimesh_free(&mesh);
}

static void test_mikktspace_per_vertex_seam()
{
    /* On the mirrored fixture the shared vertex must be flagged SEAM in
     * per-vertex mode, just like SWTA reports it. */
    geomlib_trimesh mesh;
    geomlib_trimesh_init(&mesh, 5, 2);
    geomlib_vec3 n = {0, 0, 1};
    geomlib_vec2 uv0 = {0, 0}, uv1 = {1, 0}, uv2 = {0, 1};
    geomlib_vec2 uv3 = {2, 0}, uv4 = {1, -1};
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 0, 0), &n, &uv0);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1, 0, 0), &n, &uv1);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0, 1, 0), &n, &uv2);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(2, 0, 0), &n, &uv3);
    geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1, 1, 0), &n, &uv4);
    geomlib_trimesh_add_triangle(&mesh, 0, 1, 2);
    geomlib_trimesh_add_triangle(&mesh, 1, 3, 4);

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.per_vertex = true;
    geomlib_tangent_field f = geomlib_tangent_field_create(0, true);
    int rc = geomlib_mikktspace_compute(&mesh, &opts, &f);
    check(rc == GEOMLIB_MESH_SUCCESS && f.flags != nullptr,
          "mkt-pv-seam: succeeds with flags");
    if (rc == GEOMLIB_MESH_SUCCESS && f.flags != nullptr) {
        check((f.flags[1] & GEOMLIB_TANGENT_FLAG_SEAM) != 0,
              "mkt-pv-seam: shared vertex flagged SEAM");
        check((f.flags[0] & GEOMLIB_TANGENT_FLAG_SEAM) == 0,
              "mkt-pv-seam: non-seam vertex not flagged");
    }
    geomlib_tangent_field_free(&f);
    geomlib_trimesh_free(&mesh);
}

static void test_order_independence()
{
    /* A well-conditioned UV-mapped heightfield: single chart, no poles. */
    const int N = 8;
    geomlib_trimesh mesh;
    geomlib_trimesh_init(&mesh, (size_t)(N + 1) * (N + 1), (size_t)(2 * N * N));
    for (int j = 0; j <= N; ++j) {
        for (int i = 0; i <= N; ++i) {
            float u = (float)i / (float)N;
            float v = (float)j / (float)N;
            geomlib_vec3 p = {u, v, 0.2f * std::sin(3.0f * u) * std::cos(3.0f * v)};
            geomlib_vec2 t = {u, v};
            geomlib_trimesh_add_vertex(&mesh, p, nullptr, &t);
        }
    }
    auto vid = [&](int i, int j) { return (uint32_t)(j * (N + 1) + i); };
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            geomlib_trimesh_add_triangle(&mesh, vid(i, j), vid(i + 1, j), vid(i + 1, j + 1));
            geomlib_trimesh_add_triangle(&mesh, vid(i, j), vid(i + 1, j + 1), vid(i, j + 1));
        }
    }
    geomlib_trimesh_compute_normals(&mesh);

    size_t T = mesh.triangle_count;
    std::vector<uint32_t> reordered(T * 3);
    for (size_t t = 0; t < T; ++t) {
        size_t src = T - 1 - t;
        reordered[t * 3 + 0] = mesh.indices[src * 3 + 1];
        reordered[t * 3 + 1] = mesh.indices[src * 3 + 2];
        reordered[t * 3 + 2] = mesh.indices[src * 3 + 0];
    }
    geomlib_trimesh alt = mesh;
    alt.indices = reordered.data();
    alt.triangle_count = T;
    alt.triangle_capacity = T;

    geomlib_tangent_field a = geomlib_tangent_field_create(0, true);
    geomlib_tangent_field b = geomlib_tangent_field_create(0, true);
    int rca = geomlib_mikktspace_compute(&mesh, nullptr, &a);
    int rcb = geomlib_mikktspace_compute(&alt, nullptr, &b);
    check(rca == GEOMLIB_MESH_SUCCESS && rcb == GEOMLIB_MESH_SUCCESS,
          "order: both computations succeed");
    bool consistent = true;
    if (rca == GEOMLIB_MESH_SUCCESS && rcb == GEOMLIB_MESH_SUCCESS) {
        for (size_t t = 0; t < T; ++t) {
            size_t dst = T - 1 - t;
            for (size_t k = 0; k < 3; ++k) {
                /* original corner k lives at new corner (k+2)%3 */
                geomlib_vec4 ta = a.tangents[t * 3 + k];
                geomlib_vec4 tb = b.tangents[dst * 3 + ((k + 2) % 3)];
                if (!(near(ta.x, tb.x, 1e-5f) && near(ta.y, tb.y, 1e-5f) &&
                      near(ta.z, tb.z, 1e-5f) && near(ta.w, tb.w, 1e-5f))) {
                    consistent = false;
                }
            }
        }
    }
    check(consistent, "order: mikktspace is order independent");
    geomlib_tangent_field_free(&a);
    geomlib_tangent_field_free(&b);
    geomlib_trimesh_free(&mesh);
}

static void test_mikktspace_per_vertex_order()
{
    /* A seam vertex touched by both UV orientations must collapse to the same
     * per-vertex frame regardless of face order. Regression for a bug where the
     * collapse took the first-seen orientation group, so the handedness of the
     * shared vertex flipped when the two charts were added in the other order. */
    geomlib_vec3 n = {0, 0, 1};
    geomlib_vec2 uv0 = {0, 0}, uv1 = {1, 0}, uv2 = {0, 1};
    geomlib_vec2 uv3 = {2, 0}, uv4 = {1, -1};
    auto build = [&](int order) {
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 5, 2);
        geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(0, 0, 0), &n, &uv0);
        geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(1, 0, 0), &n, &uv1);
        geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(0, 1, 0), &n, &uv2);
        geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(2, 0, 0), &n, &uv3);
        geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(1, 1, 0), &n, &uv4);
        if (order == 0) {
            geomlib_trimesh_add_triangle(&m, 0, 1, 2);
            geomlib_trimesh_add_triangle(&m, 1, 3, 4);
        } else {
            geomlib_trimesh_add_triangle(&m, 1, 3, 4);
            geomlib_trimesh_add_triangle(&m, 0, 1, 2);
        }
        return m;
    };

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.per_vertex = true;
    geomlib_trimesh m0 = build(0);
    geomlib_trimesh m1 = build(1);
    geomlib_tangent_field f0 = geomlib_tangent_field_create(0, true);
    geomlib_tangent_field f1 = geomlib_tangent_field_create(0, true);
    int rc0 = geomlib_mikktspace_compute(&m0, &opts, &f0);
    int rc1 = geomlib_mikktspace_compute(&m1, &opts, &f1);
    check(rc0 == GEOMLIB_MESH_SUCCESS && rc1 == GEOMLIB_MESH_SUCCESS,
          "mkt-pv-order: both succeed");
    if (rc0 == GEOMLIB_MESH_SUCCESS && rc1 == GEOMLIB_MESH_SUCCESS) {
        /* Vertex 1 is the shared seam vertex. */
        check((f0.flags[1] & GEOMLIB_TANGENT_FLAG_SEAM) != 0,
              "mkt-pv-order: shared vertex flagged SEAM");
        check(near(f0.tangents[1].x, f1.tangents[1].x, 1e-5f) &&
              near(f0.tangents[1].y, f1.tangents[1].y, 1e-5f) &&
              near(f0.tangents[1].z, f1.tangents[1].z, 1e-5f) &&
              near(f0.tangents[1].w, f1.tangents[1].w, 1e-5f),
              "mkt-pv-order: per-vertex seam frame is order independent");
    }
    geomlib_tangent_field_free(&f0);
    geomlib_tangent_field_free(&f1);
    geomlib_trimesh_free(&m0);
    geomlib_trimesh_free(&m1);
}

static void test_mikktspace_per_vertex_degenerate_neighbour()
{
    /* A vertex touched by a degenerate (zero-UV-area) face and a valid
     * negative-orientation face must NOT be flagged SEAM: the degenerate face
     * has no orientation and so must not contribute a positive one. This
     * matches SWTA's per-vertex flag contract. Regression for a bug where
     * face_sign == 0 fell into the positive-orientation branch. */
    geomlib_vec3 n = {0, 0, 1};
    geomlib_vec2 uv_deg = {2, 2};
    geomlib_vec2 uv1 = {1, 0}, uv0 = {0, 0}, uv2 = {0, 1};
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 5, 2);
    /* v1 is shared; v0/v2 form a valid negative-orientation face with v1;
     * v3/v4 form a degenerate face (identical UVs) with v1. */
    geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(1, 0, 0), &n, &uv1);
    geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(0, 0, 0), &n, &uv0);
    geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(0, 1, 0), &n, &uv2);
    geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(2, 0, 0), &n, &uv_deg);
    geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(2, 1, 0), &n, &uv_deg);
    geomlib_trimesh_add_triangle(&m, 1, 2, 0); /* negative UV orientation */
    geomlib_trimesh_add_triangle(&m, 1, 3, 4); /* degenerate UV area */

    geomlib_tangent_options opts = geomlib_tangent_options_default();
    opts.per_vertex = true;
    geomlib_tangent_field mk = geomlib_tangent_field_create(0, true);
    int rcm = geomlib_mikktspace_compute(&m, &opts, &mk);
    check(rcm == GEOMLIB_MESH_SUCCESS, "mkt-pv-deg: succeeds");
    if (rcm == GEOMLIB_MESH_SUCCESS) {
        check((mk.flags[1] & GEOMLIB_TANGENT_FLAG_SEAM) == 0,
              "mkt-pv-deg: degenerate neighbour does not create SEAM");
        /* The frame must still be valid. */
        geomlib_vec4 t = mk.tangents[1];
        geomlib_vec3 t3 = geomlib_vec3_create(t.x, t.y, t.z);
        check(valid_frame(t3, n, t.w), "mkt-pv-deg: frame valid");
    }
    geomlib_tangent_field_free(&mk);

    geomlib_tangent_field sw = geomlib_tangent_field_create(0, false);
    int rcs = geomlib_tangent_compute_streaming(&m, nullptr, &sw);
    check(rcs == GEOMLIB_MESH_SUCCESS, "mkt-pv-deg: swta succeeds");
    if (rcs == GEOMLIB_MESH_SUCCESS) {
        check((sw.flags[1] & GEOMLIB_TANGENT_FLAG_SEAM) == 0,
              "mkt-pv-deg: swta agrees (no SEAM)");
    }
    geomlib_tangent_field_free(&sw);
    geomlib_trimesh_free(&m);
}


static void test_missing_normals()
{
    /* When mesh->normals is NULL, both algorithms compute temporary area-
     * weighted normals iff compute_missing_normals is set; otherwise they must
     * reject the mesh. The temp-normal result must match the explicit-normal
     * result for the same geometry. */
    geomlib_vec3 O = {0, 0, 0};
    geomlib_vec3 U = {1, 0, 0};
    geomlib_vec3 V = {0, 1, 0};

    /* Reference mesh: normals supplied. */
    geomlib_trimesh with_n = make_quad(O, U, V, false);

    /* Same geometry, normals omitted. make_quad writes normals, so copy the
     * positions and UVs into a normal-free mesh. */
    geomlib_trimesh no_n;
    geomlib_trimesh_init(&no_n, with_n.vertex_count, with_n.triangle_count);
    for (size_t i = 0; i < with_n.vertex_count; ++i) {
        geomlib_trimesh_add_vertex(&no_n, with_n.vertices[i], nullptr,
                                   &with_n.texcoords[i]);
    }
    for (size_t t = 0; t < with_n.triangle_count; ++t) {
        geomlib_trimesh_add_triangle(&no_n, with_n.indices[t * 3 + 0],
                                     with_n.indices[t * 3 + 1],
                                     with_n.indices[t * 3 + 2]);
    }
    check(no_n.normals == nullptr, "missing-n: fixture has no normals");

    /* (1) Both algorithms succeed with compute_missing_normals and match the
     * explicit-normal result. */
    {
        geomlib_tangent_options opts = geomlib_tangent_options_default();
        opts.compute_missing_normals = true;
        geomlib_tangent_field ref = geomlib_tangent_field_create(0, false);
        geomlib_tangent_field got = geomlib_tangent_field_create(0, false);
        int rr = geomlib_tangent_compute_streaming(&with_n, &opts, &ref);
        int gr = geomlib_tangent_compute_streaming(&no_n, &opts, &got);
        check(rr == GEOMLIB_MESH_SUCCESS && gr == GEOMLIB_MESH_SUCCESS,
              "missing-n: streaming succeeds with temp normals");
        if (rr == GEOMLIB_MESH_SUCCESS && gr == GEOMLIB_MESH_SUCCESS) {
            bool same = true;
            for (size_t i = 0; i < ref.count; ++i) {
                if (!(near(ref.tangents[i].x, got.tangents[i].x) &&
                      near(ref.tangents[i].y, got.tangents[i].y) &&
                      near(ref.tangents[i].z, got.tangents[i].z) &&
                      near(ref.tangents[i].w, got.tangents[i].w))) {
                    same = false;
                }
            }
            check(same, "missing-n: streaming temp normals match explicit");
        }
        geomlib_tangent_field_free(&ref);
        geomlib_tangent_field_free(&got);
    }
    {
        geomlib_tangent_options opts = geomlib_tangent_options_default();
        opts.compute_missing_normals = true;
        geomlib_tangent_field ref = geomlib_tangent_field_create(0, true);
        geomlib_tangent_field got = geomlib_tangent_field_create(0, true);
        int rr = geomlib_mikktspace_compute(&with_n, &opts, &ref);
        int gr = geomlib_mikktspace_compute(&no_n, &opts, &got);
        check(rr == GEOMLIB_MESH_SUCCESS && gr == GEOMLIB_MESH_SUCCESS,
              "missing-n: mikktspace succeeds with temp normals");
        if (rr == GEOMLIB_MESH_SUCCESS && gr == GEOMLIB_MESH_SUCCESS) {
            bool same = true;
            for (size_t i = 0; i < ref.count; ++i) {
                if (!(near(ref.tangents[i].x, got.tangents[i].x) &&
                      near(ref.tangents[i].y, got.tangents[i].y) &&
                      near(ref.tangents[i].z, got.tangents[i].z) &&
                      near(ref.tangents[i].w, got.tangents[i].w))) {
                    same = false;
                }
            }
            check(same, "missing-n: mikktspace temp normals match explicit");
        }
        geomlib_tangent_field_free(&ref);
        geomlib_tangent_field_free(&got);
    }

    /* (2) With compute_missing_normals disabled, a normal-free mesh is
     * rejected by both algorithms. */
    {
        geomlib_tangent_options opts = geomlib_tangent_options_default();
        opts.compute_missing_normals = false;
        geomlib_tangent_field f = geomlib_tangent_field_create(0, false);
        int rc = geomlib_tangent_compute_streaming(&no_n, &opts, &f);
        check(rc == GEOMLIB_MESH_ERROR_INVALID,
              "missing-n: streaming rejects normals-less mesh");
        geomlib_tangent_field_free(&f);
        geomlib_tangent_field m = geomlib_tangent_field_create(0, true);
        rc = geomlib_mikktspace_compute(&no_n, &opts, &m);
        check(rc == GEOMLIB_MESH_ERROR_INVALID,
              "missing-n: mikktspace rejects normals-less mesh");
        geomlib_tangent_field_free(&m);
    }

    geomlib_trimesh_free(&no_n);
    geomlib_trimesh_free(&with_n);
}

static void test_fast_acos()
{
    const int N = 200000;
    const float pi_f = 3.14159265358979f;
    float max_err = 0.0f;
    float argmax = 0.0f;
    bool finite = true;
    bool monotone = true;
    float prev = geomlib_tangent_acos(-1.0f);
    for (int k = 0; k <= N; ++k) {
        float x = -1.0f + 2.0f * (float)k / (float)N;
        float a = geomlib_tangent_acos(x);
        float b = std::acos(x);
        float e;
        if (!std::isfinite(a)) finite = false;
        e = std::fabs(a - b);
        if (e > max_err) { max_err = e; argmax = x; }
        if (k > 0 && a > prev + 1e-6f) monotone = false;
        prev = a;
    }
    std::printf("fast acos: max error %.3e at x=%.5f\n", (double)max_err,
                (double)argmax);
    check(finite, "acos: finite over [-1,1]");
    check(max_err <= 1e-6f, "acos: error within 1e-6");
    check(monotone, "acos: non-increasing");
    check(geomlib_tangent_acos(1.0f) == 0.0f, "acos: acos(1) is zero");
    check(std::fabs(geomlib_tangent_acos(0.0f) - pi_f * 0.5f) < 1e-6f,
          "acos: acos(0) is pi/2");
    check(geomlib_tangent_acos(2.0f) == geomlib_tangent_acos(1.0f),
          "acos: high clamp");
    check(geomlib_tangent_acos(-2.0f) == geomlib_tangent_acos(-1.0f),
          "acos: low clamp");
    {
        const float inf_f = std::numeric_limits<float>::infinity();
        const float nan_f = std::numeric_limits<float>::quiet_NaN();
        check(geomlib_tangent_acos(inf_f) == geomlib_tangent_acos(1.0f),
              "acos: +inf clamps like 1");
        check(geomlib_tangent_acos(-inf_f) == geomlib_tangent_acos(-1.0f),
              "acos: -inf clamps like -1");
        check(std::isnan(geomlib_tangent_acos(nan_f)), "acos: NaN in, NaN out");
    }
}

/* Refinement check: the C implementation must reproduce the Lean-generated
 * reference table (bit patterns) exactly. */
static void test_acos_refinement()
{
    int mismatches = 0;
    float max_abs = 0.0f;
    for (int i = 0; i < GEOMLIB_TANGENT_ACOS_TABLE_COUNT; ++i) {
        uint32_t xb = geomlib_tangent_acos_x[i];
        uint32_t yb = geomlib_tangent_acos_y[i];
        float x;
        float y;
        uint32_t got;
        std::memcpy(&x, &xb, sizeof(x));
        y = geomlib_tangent_acos(x);
        std::memcpy(&got, &y, sizeof(got));
        if (got != yb) {
            float expected;
            float d;
            mismatches++;
            std::memcpy(&expected, &yb, sizeof(expected));
            d = std::fabs(y - expected);
            if (d > max_abs) max_abs = d;
        }
    }
    std::printf("acos refinement: %d/%d mismatches, max abs %.3e\n", mismatches,
                GEOMLIB_TANGENT_ACOS_TABLE_COUNT, (double)max_abs);
    check(mismatches == 0, "acos: C matches the Lean reference table bit-for-bit");
}

int main(void)
{
    test_fast_acos();
    test_acos_refinement();
    test_flat_quad();
    test_mirrored_quad();
    test_rotated_quad();
    test_sphere();
    test_degenerate();
    test_mirror_seam();
    test_seam_split();
    test_field_reuse_bitangent();
    test_per_corner_flags();
    test_mikktspace_per_vertex();
    test_mikktspace_per_vertex_seam();
    test_mikktspace_per_vertex_order();
    test_mikktspace_per_vertex_degenerate_neighbour();
    test_missing_normals();
    test_order_independence();

    if (failures != 0) {
        std::printf("%d tangent test(s) failed\n", failures);
        return 1;
    }
    std::printf("All tangent tests passed\n");
    return 0;
}
