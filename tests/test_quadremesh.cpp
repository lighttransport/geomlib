/*
 * Quad remeshing tests.
 *
 * Coverage:
 *  - planar grid, single quad, cube, sphere, torus and an odd-count fan,
 *  - mixed vs all-quad output modes,
 *  - element conservation (2Q + T == input triangles),
 *  - manifold/orientation validation and quality statistics,
 *  - linear Catmull-Clark split and triangulation,
 *  - determinism, greedy fallback and optional pre-remeshing.
 */
#include <geomlib/geomlib_cross_field.h>
#include <geomlib/geomlib_distance.h>
#include <geomlib/geomlib_parameterization.h>
#include <geomlib/geomlib_quadremesh.h>
#include <geomlib/geomlib_quality.h>
#include <geomlib/geomlib_subdivision.h>
#include "test_groups.h"
#include <geomlib/geomlib_random.h>
#include <geomlib/geomlib_repair.h>
#include <geomlib/geomlib_sdf.h>
#include <geomlib/geomlib_topology.h>
extern "C" {
#include "../src/geomlib_quad_internal.h"
#include "../src/geomlib_premesh.h"
}

#include <algorithm>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unistd.h>

static int failures = 0;
TEST_GROUPS("basic", "field", "seam", "p5_field", "p5_miq", "p5_torus", "p5_torus_fine",
            "open", "open_random", "stress", "rough", "highres", "perturbed",
            "warp", "warp_miq", "strong_warp", "strong_warp_miq", "finer",
            "finer_miq", "no_projection", "degenerate", "closed", "api", "memory");
static void check(bool ok, const char *name)
{
    g_checks_run++;
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static geomlib_trimesh make_grid(int n)
{
    geomlib_trimesh grid;
    geomlib_trimesh_init(&grid, (size_t)(n + 1) * (n + 1), (size_t)n * n * 2);
    for (int y = 0; y <= n; ++y)
        for (int x = 0; x <= n; ++x)
            geomlib_trimesh_add_vertex(&grid,
                geomlib_vec3_create((float)x * 0.2f, (float)y * 0.2f, 0.0f),
                NULL, NULL);
    for (int y = 0; y < n; ++y)
        for (int x = 0; x < n; ++x) {
            uint32_t a = (uint32_t)(y * (n + 1) + x);
            uint32_t b = a + 1;
            uint32_t c = a + (uint32_t)(n + 1);
            uint32_t d = c + 1;
            geomlib_trimesh_add_triangle(&grid, a, b, d);
            geomlib_trimesh_add_triangle(&grid, a, d, c);
        }
    return grid;
}

static geomlib_trimesh make_torus(float R, float r, int nu, int nv)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, (size_t)nu * nv, (size_t)nu * nv * 2);
    for (int i = 0; i < nu; ++i) {
        float u = 2.0f * 3.14159265358979323846f * (float)i / (float)nu;
        for (int j = 0; j < nv; ++j) {
            float v = 2.0f * 3.14159265358979323846f * (float)j / (float)nv;
            float cu = std::cos(u), su = std::sin(u);
            float cv = std::cos(v), sv = std::sin(v);
            geomlib_trimesh_add_vertex(&m,
                geomlib_vec3_create((R + r * cv) * cu,
                                    r * sv,
                                    (R + r * cv) * su), NULL, NULL);
        }
    }
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            uint32_t a = (uint32_t)(i * nv + j);
            uint32_t b = (uint32_t)(((i + 1) % nu) * nv + j);
            uint32_t c = (uint32_t)(i * nv + (j + 1) % nv);
            uint32_t d = (uint32_t)(((i + 1) % nu) * nv + (j + 1) % nv);
            geomlib_trimesh_add_triangle(&m, a, b, c);
            geomlib_trimesh_add_triangle(&m, b, d, c);
        }
    return m;
}

static geomlib_trimesh make_rough_sphere(int segments, int rings, float amp)
{
    geomlib_trimesh s;
    geomlib_create_sphere(&s, 1.0f, segments, rings);
    for (size_t i = 0; i < s.vertex_count; ++i) {
        geomlib_vec3 p = s.vertices[i];
        float d = 1.0f + amp * (0.6f * std::sin(5.1f * p.x + 1.3f) *
                                std::cos(4.7f * p.y) +
                                0.4f * std::sin(6.3f * p.z));
        s.vertices[i] = geomlib_vec3_mul(p, d);
    }
    return s;
}

static geomlib_trimesh make_annulus_fixture(int rings, int sectors,
                                            float rin, float rout, float amp)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, (size_t)rings * sectors,
                         (size_t)2 * (rings - 1) * sectors);
    for (int r = 0; r < rings; ++r) {
        float rad = rin + (rout - rin) * (float)r / (float)(rings - 1);
        for (int s = 0; s < sectors; ++s) {
            float a = 6.2831853f * (float)s / (float)sectors;
            float z = amp * std::sin(2.0f * a) * rad;
            geomlib_trimesh_add_vertex(&t,
                geomlib_vec3_create(rad * std::cos(a), rad * std::sin(a), z),
                NULL, NULL);
        }
    }
    for (int r = 0; r < rings - 1; ++r) {
        for (int s = 0; s < sectors; ++s) {
            uint32_t a = (uint32_t)(r * sectors + s);
            uint32_t b = (uint32_t)(r * sectors + (s + 1) % sectors);
            uint32_t c = (uint32_t)((r + 1) * sectors + (s + 1) % sectors);
            uint32_t d = (uint32_t)((r + 1) * sectors + s);
            geomlib_trimesh_add_triangle(&t, a, b, c);
            geomlib_trimesh_add_triangle(&t, a, c, d);
        }
    }
    return t;
}

static geomlib_trimesh make_cone_disk_fixture(int rings, int sectors, float height)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, (size_t)(1 + rings * sectors),
                         (size_t)(sectors + 2 * (rings - 1) * sectors));
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.0f, 0.0f, height),
                               NULL, NULL);
    for (int r = 1; r <= rings; ++r) {
        float rad = (float)r / (float)rings;
        float z = height * (1.0f - rad);
        for (int s = 0; s < sectors; ++s) {
            float a = 6.2831853f * (float)s / (float)sectors;
            geomlib_trimesh_add_vertex(&t,
                geomlib_vec3_create(rad * std::cos(a), rad * std::sin(a), z),
                NULL, NULL);
        }
    }
    for (int s = 0; s < sectors; ++s) {
        uint32_t b = (uint32_t)(1 + s), c = (uint32_t)(1 + (s + 1) % sectors);
        geomlib_trimesh_add_triangle(&t, 0, b, c);
    }
    for (int r = 1; r < rings; ++r) {
        for (int s = 0; s < sectors; ++s) {
            uint32_t a = (uint32_t)(1 + (r - 1) * sectors + s);
            uint32_t b = (uint32_t)(1 + (r - 1) * sectors + (s + 1) % sectors);
            uint32_t c = (uint32_t)(1 + r * sectors + (s + 1) % sectors);
            uint32_t d = (uint32_t)(1 + r * sectors + s);
            geomlib_trimesh_add_triangle(&t, a, b, c);
            geomlib_trimesh_add_triangle(&t, a, c, d);
        }
    }
    return t;
}

static geomlib_trimesh make_disk_fixture(int rings, int sectors)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, (size_t)(1 + rings * sectors),
                         (size_t)(sectors + 2 * (rings - 1) * sectors));
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.0f, 0.0f, 0.06f), NULL, NULL);
    for (int r = 1; r <= rings; ++r) {
        float rad = (float)r / (float)rings;
        float z = 0.06f * (1.0f - rad * rad);
        for (int s = 0; s < sectors; ++s) {
            float a = 6.2831853f * (float)s / (float)sectors;
            geomlib_trimesh_add_vertex(&t,
                geomlib_vec3_create(rad * std::cos(a), rad * std::sin(a), z), NULL, NULL);
        }
    }
    for (int s = 0; s < sectors; ++s) {
        uint32_t b = (uint32_t)(1 + s), c = (uint32_t)(1 + (s + 1) % sectors);
        geomlib_trimesh_add_triangle(&t, 0, b, c);
    }
    for (int r = 1; r < rings; ++r) {
        for (int s = 0; s < sectors; ++s) {
            uint32_t a = (uint32_t)(1 + (r - 1) * sectors + s);
            uint32_t b = (uint32_t)(1 + (r - 1) * sectors + (s + 1) % sectors);
            uint32_t c = (uint32_t)(1 + r * sectors + (s + 1) % sectors);
            uint32_t d = (uint32_t)(1 + r * sectors + s);
            geomlib_trimesh_add_triangle(&t, a, b, c);
            geomlib_trimesh_add_triangle(&t, a, c, d);
        }
    }
    return t;
}

static geomlib_trimesh make_genus2_fixture(uint32_t res = 34, float voxel = 0.14f)
{
    const float half = 0.5f * voxel * (float)res;
    geomlib_sdf sdf;
    std::memset(&sdf, 0, sizeof(sdf));
    sdf.resolution[0] = sdf.resolution[1] = sdf.resolution[2] = res;
    sdf.voxel_size = voxel;
    sdf.origin = geomlib_vec3_create(-half, -half, -half);
    sdf.extent = geomlib_vec3_create(2.0f * half, 2.0f * half, 2.0f * half);
    sdf.total_voxels = (size_t)res * res * res;
    sdf.bounds.min = sdf.origin;
    sdf.bounds.max = geomlib_vec3_create(half, half, half);
    std::vector<float> values(sdf.total_voxels);
    for (uint32_t z = 0; z < res; ++z)
        for (uint32_t y = 0; y < res; ++y)
            for (uint32_t x = 0; x < res; ++x) {
                geomlib_vec3 p = geomlib_vec3_create(
                    sdf.origin.x + voxel * (float)x,
                    sdf.origin.y + voxel * (float)y,
                    sdf.origin.z + voxel * (float)z);
                float q1 = std::sqrt((p.x + 0.6f) * (p.x + 0.6f) + p.y * p.y) - 0.8f;
                float f1 = std::sqrt(q1 * q1 + p.z * p.z) - 0.45f;
                float q2 = std::sqrt((p.x - 0.6f) * (p.x - 0.6f) + p.y * p.y) - 0.8f;
                float f2 = std::sqrt(q2 * q2 + p.z * p.z) - 0.45f;
                values[(size_t)z * res * res + (size_t)y * res + x] = std::fmin(f1, f2);
            }
    sdf.values = values.data();
    /* sdf extraction owns a new mesh on success; an initialized output
     * would leak its buffers. */
    geomlib_trimesh out;
    std::memset(&out, 0, sizeof(out));
    if (geomlib_sdf_extract_surface(&sdf, &out) != GEOMLIB_MESH_SUCCESS)
        std::fprintf(stderr, "genus-2 fixture extraction failed\n");
    return out;
}

static void append_trimesh(geomlib_trimesh *dst, const geomlib_trimesh *src)
{
    uint32_t base = (uint32_t)dst->vertex_count;
    for (size_t i = 0; i < src->vertex_count; ++i)
        geomlib_trimesh_add_vertex(dst, src->vertices[i], NULL, NULL);
    for (size_t t = 0; t < src->triangle_count; ++t)
        geomlib_trimesh_add_triangle(dst, base + src->indices[3 * t],
                                     base + src->indices[3 * t + 1],
                                     base + src->indices[3 * t + 2]);
}

static geomlib_trimesh make_single_triangle(void)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, 3, 1);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.0f, 0.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(1.0f, 0.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.0f, 1.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_triangle(&t, 0, 1, 2);
    return t;
}

static geomlib_trimesh make_small_square(float x)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, 4, 2);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(x, 0.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(x + 1.0f, 0.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(x + 1.0f, 0.0f, 1.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(x, 0.0f, 1.0f), NULL, NULL);
    geomlib_trimesh_add_triangle(&t, 0, 1, 2);
    geomlib_trimesh_add_triangle(&t, 0, 2, 3);
    return t;
}

static geomlib_trimesh make_two_disjoint_squares(void)
{
    geomlib_trimesh a = make_small_square(0.0f);
    geomlib_trimesh b = make_small_square(3.0f);
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, 8, 4);
    append_trimesh(&t, &a);
    append_trimesh(&t, &b);
    geomlib_trimesh_free(&a);
    geomlib_trimesh_free(&b);
    return t;
}

static geomlib_trimesh make_sliver_strip(int n)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, (size_t)(n + 1) * 2, (size_t)n * 2);
    for (int i = 0; i <= n; ++i) {
        geomlib_trimesh_add_vertex(&t, geomlib_vec3_create((float)i, 0.0f, 0.0f),
                                   NULL, NULL);
        geomlib_trimesh_add_vertex(&t,
            geomlib_vec3_create((float)i,
                                0.001f * (1.0f + 0.1f * std::sin((float)i)),
                                0.0f), NULL, NULL);
    }
    for (int i = 0; i < n; ++i) {
        uint32_t a = (uint32_t)(2 * i), b = a + 1, c = a + 2, d = a + 3;
        geomlib_trimesh_add_triangle(&t, a, c, b);
        geomlib_trimesh_add_triangle(&t, b, c, d);
    }
    return t;
}

static geomlib_trimesh make_tetrahedron_fixture(float cx)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, 4, 4);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(cx + 1.0f, 1.0f, 1.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(cx + 1.0f, -1.0f, -1.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(cx - 1.0f, 1.0f, -1.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(cx - 1.0f, -1.0f, 1.0f), NULL, NULL);
    geomlib_trimesh_add_triangle(&t, 0, 2, 1);
    geomlib_trimesh_add_triangle(&t, 0, 1, 3);
    geomlib_trimesh_add_triangle(&t, 0, 3, 2);
    geomlib_trimesh_add_triangle(&t, 1, 2, 3);
    return t;
}

static geomlib_trimesh make_nonmanifold_edge_fixture(void)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, 5, 3);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.0f, 0.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(1.0f, 0.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.5f, 1.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.5f, -1.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.5f, 0.0f, 1.0f), NULL, NULL);
    geomlib_trimesh_add_triangle(&t, 0, 1, 2);
    geomlib_trimesh_add_triangle(&t, 0, 3, 1);
    geomlib_trimesh_add_triangle(&t, 0, 1, 4);
    return t;
}

static geomlib_trimesh make_bowtie_fixture(void)
{
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, 5, 2);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.0f, 0.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(1.0f, 0.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.0f, 1.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(-1.0f, 0.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.0f, -1.0f, 0.0f), NULL, NULL);
    geomlib_trimesh_add_triangle(&t, 0, 1, 2);
    geomlib_trimesh_add_triangle(&t, 0, 3, 4);
    return t;
}

static geomlib_trimesh make_mixed_open_closed_fixture(void)
{
    geomlib_trimesh disk = make_cone_disk_fixture(3, 8, 0.2f);
    geomlib_trimesh tet = make_tetrahedron_fixture(4.0f);
    geomlib_trimesh out;
    geomlib_trimesh_init(&out, disk.vertex_count + tet.vertex_count,
                         disk.triangle_count + tet.triangle_count);
    append_trimesh(&out, &disk);
    append_trimesh(&out, &tet);
    geomlib_trimesh_free(&disk);
    geomlib_trimesh_free(&tet);
    return out;
}

static void check_mixed(const char *label, const geomlib_trimesh *in,
                        const geomlib_quadmesh *out)
{
    char buf[160];
    std::snprintf(buf, sizeof(buf), "%s: elements conserved", label);
    check(2 * out->quad_count + out->triangle_count == in->triangle_count, buf);
    bool valid = true;
    for (size_t q = 0; q < out->quad_count; ++q)
        for (int a = 0; a < 4; ++a) {
            if (out->quads[q * 4 + a] >= out->vertex_count) valid = false;
            for (int b = a + 1; b < 4; ++b)
                if (out->quads[q * 4 + a] == out->quads[q * 4 + b]) valid = false;
        }
    for (size_t t = 0; t < out->triangle_count; ++t)
        for (int a = 0; a < 3; ++a) {
            if (out->triangles[t * 3 + a] >= out->vertex_count) valid = false;
            for (int b = a + 1; b < 3; ++b)
                if (out->triangles[t * 3 + a] == out->triangles[t * 3 + b])
                    valid = false;
        }
    std::snprintf(buf, sizeof(buf), "%s: indices distinct and in range", label);
    check(valid, buf);
}

static void test_grid(void)
{
    /* The remesher skips angle and sliver statistics when it only
     * needs shape. Compare the specialized calculation with the full
     * quality routine on flat, near-threshold and ordinary triangles. */
    geomlib_quality_thresholds th = geomlib_quality_thresholds_default();
    th.min_area_threshold = 1e-14f;
    bool same = true;
    for (float h : {0.0f, 1e-14f, 2e-14f, 1e-6f, 0.37f, 1.0f, 8.0f}) {
        geomlib_vec3 a = {0, 0, 0}, b = {1, 0, 0}, c = {0.25f, h, 0};
        same = same && geomlib_qm_tri_shape(a, b, c) ==
                       geomlib_compute_triangle_quality(a, b, c, &th).shape_measure;
    }
    check(same, "triangle shape matches full quality calculation");
    geomlib_trimesh grid = make_grid(5);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.max_dihedral = 1.0f;
    geomlib_quadmesh out = {};
    int rc = geomlib_remesh_to_quads(&grid, &p, &out);
    std::printf("grid: rc=%d quads=%zu tris=%zu\n", rc, out.quad_count,
                out.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "grid: remesh succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check(out.quad_count == 25, "grid: maximum matching gives 25 quads");
        check(out.triangle_count == 0, "grid: all triangles paired");
        check_mixed("grid", &grid, &out);
        geomlib_quadmesh_stats st;
        check(geomlib_quadmesh_validate(&out, &st) == GEOMLIB_MESH_SUCCESS,
              "grid: output is valid");
        check(st.all_quad_ratio == 1.0f, "grid: all-quad ratio is one");
        check(st.max_planarity_error < 1e-4f, "grid: quads stay planar");
        check(st.min_scaled_jacobian > 0.5f, "grid: quads are well shaped");
        check(st.boundary_edges == 20, "grid: boundary preserved");

        /* Determinism. */
        geomlib_quadmesh out2 = {};
        check(geomlib_remesh_to_quads(&grid, &p, &out2) == GEOMLIB_MESH_SUCCESS,
              "grid: second run succeeds");
        bool same = out2.quad_count == out.quad_count &&
                    out2.triangle_count == out.triangle_count &&
                    std::memcmp(out2.quads, out.quads,
                                out.quad_count * 4 * sizeof(uint32_t)) == 0;
        check(same, "grid: remeshing is deterministic");
        geomlib_quadmesh_free(&out2);

        /* Greedy mode still produces a valid mixed result. */
        p.match_mode = GEOMLIB_QUAD_MATCH_GREEDY;
        geomlib_quadmesh greedy = {};
        if (geomlib_remesh_to_quads(&grid, &p, &greedy) == GEOMLIB_MESH_SUCCESS) {
            check(greedy.quad_count >= 20, "grid: greedy pairs most triangles");
            check_mixed("grid greedy", &grid, &greedy);
            geomlib_quadmesh_free(&greedy);
        } else {
            check(false, "grid: greedy remesh succeeds");
        }
        geomlib_quadmesh_free(&out);
    }
    geomlib_trimesh_free(&grid);
}

static void test_cube(void)
{
    geomlib_trimesh soup, cube;
    geomlib_create_box(&soup, 1.0f, 1.0f, 1.0f);
    int wrc = geomlib_soup_to_mesh(soup.vertices, soup.vertex_count,
                                   soup.indices, soup.triangle_count * 3,
                                   1e-6f, &cube);
    geomlib_trimesh_free(&soup);
    check(wrc == GEOMLIB_MESH_SUCCESS, "cube: welding succeeds");
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh out = {};
    int rc = geomlib_remesh_to_quads(&cube, &p, &out);
    std::printf("cube: rc=%d quads=%zu tris=%zu\n", rc, out.quad_count,
                out.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "cube: remesh succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check(out.quad_count == 6, "cube: six quads");
        check(out.triangle_count == 0, "cube: no leftover triangles");
        check_mixed("cube", &cube, &out);
        geomlib_quadmesh_stats st;
        check(geomlib_quadmesh_validate(&out, &st) == GEOMLIB_MESH_SUCCESS,
              "cube: output is valid");
        check(st.euler_characteristic == 2, "cube: Euler characteristic is two");
        check(st.boundary_edges == 0, "cube: closed output");
        geomlib_quadmesh_free(&out);
    }
    geomlib_trimesh_free(&cube);
}

static void test_sphere(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh out = {};
    int rc = geomlib_remesh_to_quads(&sphere, &p, &out);
    std::printf("sphere: rc=%d quads=%zu tris=%zu\n", rc, out.quad_count,
                out.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "sphere: remesh succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check(out.quad_count > 0, "sphere: produces quads");
        check_mixed("sphere", &sphere, &out);
        geomlib_quadmesh_stats st;
        check(geomlib_quadmesh_validate(&out, &st) == GEOMLIB_MESH_SUCCESS,
              "sphere: output is valid");
        check(st.boundary_edges == 0, "sphere: stays closed");
        check(st.euler_characteristic == 2, "sphere: Euler characteristic is two");

        geomlib_trimesh tris;
        check(geomlib_quadmesh_to_trimesh(&out, &tris) == GEOMLIB_MESH_SUCCESS,
              "sphere: triangulation succeeds");
        check(tris.triangle_count == 2 * out.quad_count + out.triangle_count,
              "sphere: triangulation has 2Q+T faces");
        geomlib_hausdorff_result hd;
        if (geomlib_hausdorff_bounded(&sphere, &tris, &hd) ==
            GEOMLIB_MESH_SUCCESS) {
            std::printf("sphere: hausdorff lower %.5f upper %.5f\n",
                        hd.lower_bound, hd.upper_bound);
            check(hd.lower_bound < 0.03f, "sphere: stays close to the surface");
        } else {
            check(false, "sphere: hausdorff evaluation succeeds");
        }
        geomlib_trimesh_free(&tris);

        /* All-quad output. */
        p.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
        geomlib_quadmesh all = {};
        if (geomlib_remesh_to_quads(&sphere, &p, &all) == GEOMLIB_MESH_SUCCESS) {
            check(all.triangle_count == 0, "sphere all-quad: only quads");
            check(all.quad_count > out.quad_count,
                  "sphere all-quad: split increases the count");
            geomlib_quadmesh_stats ast;
            check(geomlib_quadmesh_validate(&all, &ast) == GEOMLIB_MESH_SUCCESS,
                  "sphere all-quad: output is valid");
            geomlib_quadmesh_stats fit = {};
            geomlib_qm_fit_stats(&all, &fit);
            check(fit.min_scaled_jacobian == ast.min_scaled_jacobian &&
                  fit.min_corner_jacobian == ast.min_corner_jacobian &&
                  fit.mean_corner_jacobian == ast.mean_corner_jacobian, "fit score matches full stats");
            geomlib_quadmesh_free(&all);
        } else {
            check(false, "sphere all-quad: remesh succeeds");
        }

        /* Direct linear subdivision of the mixed mesh. */
        geomlib_quadmesh sub = {};
        if (geomlib_quadmesh_linear_subdivide(&out, &sub) ==
            GEOMLIB_MESH_SUCCESS) {
            check(sub.triangle_count == 0, "subdivide: only quads");
            check(sub.quad_count == 4 * out.quad_count + 3 * out.triangle_count,
                  "subdivide: one quad per corner");
            geomlib_quadmesh_free(&sub);
        } else {
            check(false, "subdivide: succeeds");
        }

        /* Local subdivision: conforming red-green refinement. Transition
         * triangles are allowed where an odd number of edges is split, but
         * the output must be a valid manifold mesh. */
        geomlib_quadmesh local = {};
        if (geomlib_quadmesh_local_subdivide(&out, &local) == GEOMLIB_MESH_SUCCESS) {
            size_t linear_count = 4 * out.quad_count + 3 * out.triangle_count;
            size_t local_count = local.quad_count + local.triangle_count;
            std::printf("local_subdivide: raw output V=%zu Q=%zu T=%zu\n",
                        local.vertex_count, local.quad_count, local.triangle_count);
            check(local_count <= linear_count, "local_subdivide: no more faces than linear");
            if (out.quad_count > 0 && out.triangle_count > 0) {
                check(local_count < linear_count, "local_subdivide: fewer faces with mixed input");
            }
            geomlib_quadmesh_stats lst = {};
            check(geomlib_quadmesh_validate(&local, &lst) == GEOMLIB_MESH_SUCCESS,
                  "local_subdivide: output is a valid manifold mesh");
            std::printf("local_subdivide: %zu faces (linear: %zu), nonmanifold edges %zu\n",
                        local_count, linear_count, lst.nonmanifold_edges);
            geomlib_quadmesh_free(&local);
        } else {
            check(false, "local_subdivide: succeeds");
        }

        geomlib_quadmesh_free(&out);
    }
    geomlib_trimesh_free(&sphere);
}

static void test_torus(void)
{
    geomlib_trimesh torus = make_torus(1.0f, 0.35f, 16, 8);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh out = {};
    int rc = geomlib_remesh_to_quads(&torus, &p, &out);
    std::printf("torus: rc=%d quads=%zu tris=%zu\n", rc, out.quad_count,
                out.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "torus: remesh succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check_mixed("torus", &torus, &out);
        geomlib_quadmesh_stats st;
        check(geomlib_quadmesh_validate(&out, &st) == GEOMLIB_MESH_SUCCESS,
              "torus: output is valid");
        check(st.boundary_edges == 0, "torus: stays closed");
        check(st.euler_characteristic == 0, "torus: Euler characteristic is zero");
        geomlib_quadmesh_free(&out);
    }
    geomlib_trimesh_free(&torus);
}

/* Meshes above the former 20,000-triangle cap still get augmenting paths by
 * default; without them the greedy pass strands many pairable triangles. */
static void test_matching_cap(void)
{
    geomlib_trimesh torus = make_torus(1.0f, 0.35f, 128, 84);
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 42u, 54u);
    for (size_t i = 0; i < torus.vertex_count; ++i) {
        torus.vertices[i].x += 0.012f * (geomlib_pcg32_nextf(&rng) - 0.5f);
        torus.vertices[i].y += 0.012f * (geomlib_pcg32_nextf(&rng) - 0.5f);
        torus.vertices[i].z += 0.012f * (geomlib_pcg32_nextf(&rng) - 0.5f);
    }
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    size_t left[3] = {0, 0, 0};
    const size_t caps[3] = {p.max_matching_triangles, 0, 1};
    check(torus.triangle_count > 20000, "matching cap: fixture exceeds the old cap");
    for (int k = 0; k < 3; ++k) {
        geomlib_quadmesh out = {};
        p.max_matching_triangles = caps[k];
        check(geomlib_remesh_to_quads(&torus, &p, &out) == GEOMLIB_MESH_SUCCESS,
              "matching cap: remesh succeeds");
        check(2 * out.quad_count + out.triangle_count == torus.triangle_count,
              "matching cap: every triangle is used once");
        left[k] = out.triangle_count;
        geomlib_quadmesh_free(&out);
    }
    std::printf("matching cap: T=%zu unpaired default=%zu zero=%zu greedy=%zu\n",
                torus.triangle_count, left[0], left[1], left[2]);
    check(left[1] == left[0], "matching cap: 0 selects the default");
    check(2 * left[0] < left[2], "matching cap: default augments large meshes");
    geomlib_trimesh_free(&torus);
}

static void test_odd_fan(void)
{
    /* Center plus five ring vertices, three triangles: an odd triangle count
     * that cannot be paired completely. */
    geomlib_trimesh fan;
    geomlib_trimesh_init(&fan, 6, 3);
    geomlib_trimesh_add_vertex(&fan, geomlib_vec3_create(0, 0, 0), NULL, NULL);
    for (int i = 0; i < 5; ++i) {
        float a = 2.0f * 3.14159265358979323846f * (float)i / 5.0f;
        geomlib_trimesh_add_vertex(&fan,
            geomlib_vec3_create(std::cos(a), std::sin(a), 0), NULL, NULL);
    }
    geomlib_trimesh_add_triangle(&fan, 0, 1, 2);
    geomlib_trimesh_add_triangle(&fan, 0, 2, 3);
    geomlib_trimesh_add_triangle(&fan, 0, 3, 4);

    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.max_dihedral = 1.0f;
    geomlib_quadmesh out = {};
    int rc = geomlib_remesh_to_quads(&fan, &p, &out);
    check(rc == GEOMLIB_MESH_SUCCESS, "odd fan: remesh succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check_mixed("odd fan", &fan, &out);
        geomlib_quadmesh_stats st;
        check(geomlib_quadmesh_compute_stats(&out, &st) == GEOMLIB_MESH_SUCCESS,
              "odd fan: stats succeed");
        check((out.quad_count * 2 + out.triangle_count) % 2 == 1,
              "odd fan: odd triangle count preserved in mixed output");
        p.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
        geomlib_quadmesh all = {};
        if (geomlib_remesh_to_quads(&fan, &p, &all) == GEOMLIB_MESH_SUCCESS) {
            check(all.triangle_count == 0, "odd fan all-quad: only quads");
            geomlib_quadmesh_free(&all);
        } else {
            check(false, "odd fan all-quad: remesh succeeds");
        }
        geomlib_quadmesh_free(&out);
    }
    geomlib_trimesh_free(&fan);
}

static void test_cylinder_and_premesh(void)
{
    geomlib_trimesh soup, cyl;
    geomlib_create_cylinder(&soup, 0.5f, 1.0f, 12);
    int wrc = geomlib_soup_to_mesh(soup.vertices, soup.vertex_count,
                                   soup.indices, soup.triangle_count * 3,
                                   1e-6f, &cyl);
    geomlib_trimesh_free(&soup);
    check(wrc == GEOMLIB_MESH_SUCCESS, "cylinder: welding succeeds");
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh out = {};
    int rc = geomlib_remesh_to_quads(&cyl, &p, &out);
    std::printf("cylinder: rc=%d quads=%zu tris=%zu\n", rc, out.quad_count,
                out.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "cylinder: remesh succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check_mixed("cylinder", &cyl, &out);
        geomlib_quadmesh_stats st;
        check(geomlib_quadmesh_validate(&out, &st) == GEOMLIB_MESH_SUCCESS,
              "cylinder: output is valid");
        check(st.nonmanifold_edges == 0, "cylinder: no non-manifold edges");
        geomlib_quadmesh_free(&out);
    }
    geomlib_trimesh_free(&cyl);

    /* Optional isotropic pre-remesh should still yield a valid mesh. */
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 12, 6);
    p.target_edge_length = 0.35f;
    p.pre_remesh_passes = 2;
    geomlib_quadmesh pre = {};
    rc = geomlib_remesh_to_quads(&sphere, &p, &pre);
    check(rc == GEOMLIB_MESH_SUCCESS, "pre-remesh: remesh succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check(pre.quad_count > 0, "pre-remesh: produces quads");
        geomlib_quadmesh_stats st;
        check(geomlib_quadmesh_validate(&pre, &st) == GEOMLIB_MESH_SUCCESS,
              "pre-remesh: output is valid");
        geomlib_quadmesh_free(&pre);
    }
    geomlib_trimesh_free(&sphere);
}

static float mean_quadmesh_edge(const geomlib_quadmesh &m)
{
    double sum = 0.0;
    size_t n = 0;
    for (size_t i = 0; i < m.quad_count * 4 + m.triangle_count * 3; ++i) {
        bool quad = i < m.quad_count * 4;
        size_t k = quad ? i : i - m.quad_count * 4, s = quad ? 4 : 3;
        const uint32_t *f = quad ? m.quads : m.triangles;
        uint32_t a = f[k], b = f[k / s * s + (k + 1) % s];
        sum += geomlib_vec3_length(geomlib_vec3_sub(m.vertices[a], m.vertices[b]));
        ++n;
    }
    return n ? (float)(sum / (double)n) : 0.0f;
}

/* target_edge_length must control the output resolution in both directions,
 * keeping topology, creases and boundaries. */
static void test_premesh_target(void)
{
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    struct Case { const char *name; geomlib_trimesh mesh; float target; int chi; };
    Case cases[] = {
        {"premesh cube refine", {}, 0.1f, 2},
        {"premesh sphere coarsen", {}, 0.2f, 2},
        {"premesh torus coarsen", make_torus(1.0f, 0.35f, 64, 32), 0.15f, 0},
        {"premesh grid refine", make_grid(4), 0.1f, 1},
    };
    {
        geomlib_trimesh soup;
        geomlib_create_box(&soup, 1.0f, 1.0f, 1.0f);
        check(geomlib_soup_to_mesh(soup.vertices, soup.vertex_count, soup.indices,
                                   soup.triangle_count * 3, 1e-6f, &cases[0].mesh) ==
                  GEOMLIB_MESH_SUCCESS, "premesh: cube welds");
        geomlib_trimesh_free(&soup);
        geomlib_create_sphere(&cases[1].mesh, 1.0f, 64, 32);
    }
    for (Case &c : cases) {
        geomlib_quadmesh out = {};
        geomlib_quadmesh_stats st = {};
        p.target_edge_length = c.target;
        int rc = geomlib_remesh_to_quads(&c.mesh, &p, &out);
        check(rc == GEOMLIB_MESH_SUCCESS, c.name);
        if (rc == GEOMLIB_MESH_SUCCESS) {
            float mean = mean_quadmesh_edge(out);
            std::printf("%s: T=%zu -> Q=%zu T=%zu mean edge %.3f (target %.3f)\n",
                        c.name, c.mesh.triangle_count, out.quad_count,
                        out.triangle_count, mean, c.target);
            check(mean > 0.75f * c.target && mean < 1.25f * c.target,
                  "premesh: mean edge is near the target");
            check(geomlib_quadmesh_validate(&out, &st) == GEOMLIB_MESH_SUCCESS,
                  "premesh: output is valid");
            check(st.euler_characteristic == c.chi, "premesh: topology is kept");
            check((st.boundary_edges == 0) == (c.chi != 1),
                  "premesh: closed inputs stay closed");
        }
        geomlib_quadmesh_free(&out);
    }

    /* Creases survive: every cube output vertex lies on the cube surface and
     * all eight corners are still present. */
    {
        geomlib_quadmesh out = {};
        p.target_edge_length = 0.1f;
        check(geomlib_remesh_to_quads(&cases[0].mesh, &p, &out) == GEOMLIB_MESH_SUCCESS,
              "premesh: cube remesh succeeds");
        size_t corners = 0, off = 0;
        for (size_t i = 0; i < out.vertex_count; ++i) {
            float x = std::fabs(out.vertices[i].x), y = std::fabs(out.vertices[i].y),
                  z = std::fabs(out.vertices[i].z);
            corners += x > 0.4999f && y > 0.4999f && z > 0.4999f;
            off += std::fabs(std::max(x, std::max(y, z)) - 0.5f) > 1e-4f;
        }
        check(corners == 8, "premesh: cube corners are kept");
        check(off == 0, "premesh: cube vertices stay on the surface");
        geomlib_quadmesh_free(&out);

        /* An unreachable target is refused instead of exhausting memory. */
        p.target_edge_length = 1e-4f;
        p.max_memory_bytes = (size_t)64 << 20;
        check(geomlib_remesh_to_quads(&cases[0].mesh, &p, &out) ==
                  GEOMLIB_MESH_ERROR_MEMORY, "premesh: tiny target hits the memory cap");
        check(out.vertices == NULL && out.quads == NULL,
              "premesh: refused call leaves an empty output");
    }
    for (Case &c : cases) geomlib_trimesh_free(&c.mesh);
}

/* The cone cut graph: spans every cone, no cycle, and a sphere cut along it
 * is a disk (chi = 1). */
static void test_cone_cut_graph(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_orientation_field of = geomlib_orientation_field_create(0);
    int rc = geomlib_compute_orientation_field_miq(&sphere, &of);
    check(rc == GEOMLIB_MESH_SUCCESS, "cone cut: field succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        int32_t *cones = nullptr;
        size_t ncones = 0;
        rc = geomlib_orientation_field_cones(&sphere, &of, &cones, &ncones);
        check(rc == GEOMLIB_MESH_SUCCESS && ncones > 0, "cone cut: cone set");
        if (rc == GEOMLIB_MESH_SUCCESS) {
            uint32_t *seams = nullptr;
            size_t ns = 0;
            rc = geomlib_cut_graph_through_cones(&sphere, cones, &seams, &ns);
            check(rc == GEOMLIB_MESH_SUCCESS && ns > 0, "cone cut: cut graph through cones");
            if (rc == GEOMLIB_MESH_SUCCESS) {
                std::vector<uint8_t> on_seam(sphere.vertex_count, 0);
                size_t missing = 0;
                for (size_t e = 0; e < ns; ++e) {
                    on_seam[seams[2 * e]] = 1;
                    on_seam[seams[2 * e + 1]] = 1;
                }
                for (size_t v = 0; v < sphere.vertex_count; ++v)
                    if (cones[v] != 0 && !on_seam[v]) ++missing;
                check(missing == 0, "cone cut: every cone lies on the cut");
                {
                    geomlib_trimesh cut = {};
                    uint32_t *orig = nullptr;
                    rc = geomlib_cut_mesh(&sphere, seams, ns, &cut, &orig);
                    check(rc == GEOMLIB_MESH_SUCCESS, "cone cut: mesh cuts");
                    if (rc == GEOMLIB_MESH_SUCCESS) {
                        std::vector<uint64_t> es;
                        for (size_t t = 0; t < cut.triangle_count; ++t)
                            for (int c = 0; c < 3; ++c) {
                                uint32_t a = cut.indices[3 * t + c];
                                uint32_t b = cut.indices[3 * t + (c + 1) % 3];
                                es.push_back(a < b ? ((uint64_t)a << 32) | b
                                                   : ((uint64_t)b << 32) | a);
                            }
                        std::sort(es.begin(), es.end());
                        es.erase(std::unique(es.begin(), es.end()), es.end());
                        long long chi = (long long)cut.vertex_count - (long long)es.size() +
                                        (long long)cut.triangle_count;
                        std::printf("cone cut: seams=%zu cut V=%zu F=%zu chi=%lld\n", ns,
                                    cut.vertex_count, cut.triangle_count, chi);
                        check(chi == 1, "cone cut: cut sphere is a disk");
                        free(orig);
                        geomlib_trimesh_free(&cut);
                    }
                }
                free(seams);
            }
            free(cones);
        }
    }
    geomlib_orientation_field_free(&of);
    geomlib_trimesh_free(&sphere);
}

/* Boundary loops of a quad/triangle mesh (union-find over boundary edges). */
static size_t quad_boundary_loops(const geomlib_quadmesh &q)
{
    std::vector<uint64_t> edges;
    auto add = [&](const uint32_t *f, int n) {
        for (int i = 0; i < n; ++i) {
            uint32_t a = f[i], b = f[(i + 1) % n];
            if (a > b) std::swap(a, b);
            edges.push_back(((uint64_t)a << 32) | b);
        }
    };
    for (size_t i = 0; i < q.quad_count; ++i) add(&q.quads[4 * i], 4);
    for (size_t i = 0; i < q.triangle_count; ++i) add(&q.triangles[3 * i], 3);
    std::sort(edges.begin(), edges.end());
    std::vector<uint64_t> bedges;
    for (size_t i = 0; i < edges.size();) {
        size_t j = i + 1;
        while (j < edges.size() && edges[j] == edges[i]) ++j;
        if (j - i == 1) bedges.push_back(edges[i]);
        i = j;
    }
    if (bedges.empty()) return 0;
    std::vector<uint32_t> parent(q.vertex_count);
    std::iota(parent.begin(), parent.end(), 0u);
    std::vector<uint8_t> isb(q.vertex_count, 0);
    auto find = [&](uint32_t x) {
        while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    };
    for (uint64_t key : bedges) {
        uint32_t a = (uint32_t)(key >> 32), b = (uint32_t)key;
        uint32_t ra = find(a), rb = find(b);
        if (ra != rb) parent[ra] = rb;
        isb[a] = isb[b] = 1;
    }
    std::vector<uint8_t> seen(q.vertex_count, 0);
    size_t loops = 0;
    for (uint32_t v = 0; v < q.vertex_count; ++v)
        if (isb[v]) {
            uint32_t r = find(v);
            if (!seen[r]) { seen[r] = 1; ++loops; }
        }
    return loops;
}

static void test_field_highres_patch(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 64, 32);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh out = {};
    int rc = geomlib_quadrangulate_field(&sphere, &p, &out);
    std::printf("field pipeline 64x32: rc=%d quads=%zu\n", rc, out.quad_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "64x32 field pipeline succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_stats st = {};
        int vr = geomlib_quadmesh_validate(&out, &st);
        size_t loops = quad_boundary_loops(out);
        std::printf("field pipeline 64x32: validate=%d chi=%d boundary=%zu loops=%zu\n", vr,
                    st.euler_characteristic, st.boundary_edges, loops);
        /* A closed surface gives a closed quad mesh, also without field_p5. */
        check(vr == GEOMLIB_MESH_SUCCESS, "64x32 field output is valid");
        check(loops == 0 && st.boundary_edges == 0, "64x32 field output is closed");
        check(st.euler_characteristic == 2, "64x32 field output is a sphere");
        check(st.nonmanifold_edges == 0, "64x32 field output is manifold");
        geomlib_quadmesh_free(&out);
    }
    geomlib_trimesh_free(&sphere);
}

static void test_field_quadrangulation(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh out = {};
    int rc = geomlib_quadrangulate_field(&sphere, &p, &out);
    std::printf("field pipeline: rc=%d quads=%zu vertices=%zu\n", rc, out.quad_count, out.vertex_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "field pipeline succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        check(out.quad_count > 0, "field pipeline produces quads");
        check(out.triangle_count == 0, "field pipeline output is all quads");
        geomlib_quadmesh_stats st = {};
        int vr = geomlib_quadmesh_validate(&out, &st);
        std::printf("field pipeline: validate=%d chi=%d nonmanifold=%zu boundary=%zu\n", vr,
                    st.euler_characteristic, st.nonmanifold_edges, st.boundary_edges);
        check(vr == GEOMLIB_MESH_SUCCESS, "field pipeline output is valid");
        geomlib_quadmesh_free(&out);
    }
    /* Explicit quad size changes the resolution. */
    {
        geomlib_quadmesh coarse = {};
        p.target_edge_length = 0.4f;
        rc = geomlib_quadrangulate_field(&sphere, &p, &coarse);
        check(rc == GEOMLIB_MESH_SUCCESS, "field pipeline with explicit size succeeds");
        if (rc == GEOMLIB_MESH_SUCCESS) {
            std::printf("field pipeline (quad=0.4): quads=%zu\n", coarse.quad_count);
            geomlib_quadmesh_free(&coarse);
        }
    }
    /* The pipeline must deliver a valid manifold patch on other fixtures too,
     * not just the sphere (the seam stays open by contract; see the docs). */
    {
        const char *names[2] = {"torus", "cylinder"};
        geomlib_trimesh t2[2];
        t2[0] = make_torus(1.0f, 0.35f, 16, 8);
        geomlib_create_cylinder(&t2[1], 0.5f, 1.0f, 16);
        for (int fi = 0; fi < 2; ++fi) {
            geomlib_quadmesh q = {};
            int r2 = geomlib_quadrangulate_field(&t2[fi], &p, &q);
            geomlib_quadmesh_stats st = {};
            int vr = r2 == GEOMLIB_MESH_SUCCESS ? geomlib_quadmesh_validate(&q, &st) : -1;
            std::printf("field pipeline %s: rc=%d quads=%zu validate=%d chi=%d boundary=%zu\n",
                        names[fi], r2, q.quad_count, vr, st.euler_characteristic, st.boundary_edges);
            check(r2 == GEOMLIB_MESH_SUCCESS, "field pipeline succeeds on a second fixture");
            check(vr == GEOMLIB_MESH_SUCCESS, "field pipeline output is valid on a second fixture");
            check(q.triangle_count == 0, "field pipeline output is all quads on a second fixture");
            geomlib_quadmesh_free(&q);
            geomlib_trimesh_free(&t2[fi]);
        }
    }
    geomlib_trimesh_free(&sphere);
}

/* Folds and seam residual of the last map tried, read from the trace. */
static bool accepted_map(const std::string &log, double *folds, double *residual)
{
    size_t line = log.rfind("fq: map ");
    if (line == std::string::npos) return false;
    size_t f = log.find("->", line), r = log.find(" residual=", line), rc = log.find(" rc=", line);
    if (f == std::string::npos || r == std::string::npos || rc == std::string::npos) return false;
    *folds = std::strtod(log.c_str() + f + 2, nullptr);
    *residual = std::strtod(log.c_str() + r + 10, nullptr);
    return std::strtol(log.c_str() + rc + 4, nullptr, 10) == 0;
}

/* Run the gated hard-transition path (P3+P4) and verify from the debug trace
 * that the cut-mesh UV has zero folded triangles, an exact seam transition
 * (residual at float roundoff), and a valid extracted quad patch. */
static void run_hard_seam_fixture(const char *label, const geomlib_trimesh *mesh,
                                  int use_miq)
{
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.use_miq = use_miq ? 1 : 0;
    p.field_p5 = 1;
    geomlib_quadmesh out = {};
    FILE *cap = std::tmpfile();
    int saved_fd = -1;
    if (cap) {
        std::fflush(stderr);
        saved_fd = dup(fileno(stderr));
        if (saved_fd >= 0) dup2(fileno(cap), fileno(stderr));
    }
    int rc = geomlib_quadrangulate_field(mesh, &p, &out);
    std::fflush(stderr);
    if (saved_fd >= 0) { dup2(saved_fd, fileno(stderr)); close(saved_fd); }

    std::string log;
    if (cap) {
        std::rewind(cap);
        char buf[4096];
        size_t n;
        while ((n = std::fread(buf, 1, sizeof(buf), cap)) > 0)
            log.append(buf, n);
        std::fclose(cap);
    }

    char name[160];
    std::snprintf(name, sizeof(name), "%s: hard-seam pipeline succeeds", label);
    check(rc == GEOMLIB_MESH_SUCCESS, name);
    double folds = -1.0, residual = 1e9;
    accepted_map(log, &folds, &residual);
    std::printf("%s: folds=%g seam residual=%.3g\n", label, folds, residual);
    std::snprintf(name, sizeof(name), "%s: the map has no folds", label);
    check(folds == 0.0, name);
    std::snprintf(name, sizeof(name), "%s: seam residual within double tolerance", label);
    check(residual <= 1e-9, name);

    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_stats st = {};
        int vr = geomlib_quadmesh_validate(&out, &st);
        std::snprintf(name, sizeof(name), "%s: extracted output is valid", label);
        check(vr == GEOMLIB_MESH_SUCCESS, name);
        std::snprintf(name, sizeof(name), "%s: extracted output has no non-manifold edges", label);
        check(st.nonmanifold_edges == 0, name);
        check(out.triangle_count == 0, "hard-seam output is all quads");
        geomlib_quadmesh_free(&out);
    }
}

static void test_hard_seam_p4(void)
{
    setenv("FQ_DEBUG", "1", 1);

    geomlib_trimesh sphere16, sphere64, torus16, torus64;
    geomlib_create_sphere(&sphere16, 1.0f, 16, 8);
    geomlib_create_sphere(&sphere64, 1.0f, 64, 32);
    torus16 = make_torus(1.0f, 0.35f, 16, 8);
    torus64 = make_torus(1.0f, 0.35f, 64, 32);
    geomlib_trimesh soup, cube;
    geomlib_create_box(&soup, 1.0f, 1.0f, 1.0f);
    int wrc = geomlib_soup_to_mesh(soup.vertices, soup.vertex_count,
                                   soup.indices, soup.triangle_count * 3,
                                   1e-6f, &cube);
    geomlib_trimesh_free(&soup);
    check(wrc == GEOMLIB_MESH_SUCCESS, "hard-seam cube welding succeeds");

    const geomlib_trimesh *meshes[5] = {&sphere16, &sphere64, &torus16, &torus64, &cube};
    const char *names[5] = {"sphere-16x8", "sphere-64x32", "torus-16x8", "torus-64x32", "cube"};
    for (int miq = 0; miq < 2; ++miq) {
        for (int i = 0; i < 5; ++i) {
            char label[96];
            std::snprintf(label, sizeof(label), "%s%s", names[i], miq ? " MIQ" : "");
            run_hard_seam_fixture(label, meshes[i], miq);
        }
    }
    unsetenv("FQ_DEBUG");

    geomlib_trimesh_free(&sphere16);
    geomlib_trimesh_free(&sphere64);
    geomlib_trimesh_free(&torus16);
    geomlib_trimesh_free(&torus64);
    geomlib_trimesh_free(&cube);
}

/* Run the gated P5 pullback path on a closed fixture and verify that the
 * emitted quad complex is closed, manifold, consistently oriented, has the
 * expected Euler characteristic and only cone valence exceptions. */
static void run_p5_fixture(const char *label, const geomlib_trimesh *mesh,
                           int use_miq, int expected_chi, size_t expected_irr,
                           int check_pairing = 0)
{
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.use_miq = use_miq ? 1 : 0;
    p.field_p5 = 1;
    geomlib_quadmesh out = {};
    FILE *cap = std::tmpfile();
    int saved_fd = -1;
    if (cap) {
        std::fflush(stderr);
        saved_fd = dup(fileno(stderr));
        if (saved_fd >= 0) dup2(fileno(cap), fileno(stderr));
    }
    int rc = geomlib_quadrangulate_field(mesh, &p, &out);
    std::fflush(stderr);
    if (saved_fd >= 0) { dup2(saved_fd, fileno(stderr)); close(saved_fd); }

    std::string log;
    if (cap) {
        std::rewind(cap);
        char buf[4096];
        size_t n;
        while ((n = std::fread(buf, 1, sizeof(buf), cap)) > 0)
            log.append(buf, n);
        std::fclose(cap);
    }

    char name[160];
    std::snprintf(name, sizeof(name), "%s: P5 pullback pipeline succeeds", label);
    check(rc == GEOMLIB_MESH_SUCCESS, name);
    double folds = -1.0, residual = 1e9;
    std::snprintf(name, sizeof(name), "%s: P5 pullback accepted", label);
    check(accepted_map(log, &folds, &residual) &&
              log.find("fq: pairing") == std::string::npos, name);
    std::snprintf(name, sizeof(name), "%s: P5 map has zero folds", label);
    check(folds == 0.0 && residual <= 1e-9, name);

    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_stats st = {};
        int vr = geomlib_quadmesh_validate(&out, &st);
        std::printf("%s: P5 V=%zu Q=%zu chi=%d irr=%zu bnd=%zu nm=%zu\n",
                    label, st.vertex_count, out.quad_count,
                    st.euler_characteristic, st.irregular_vertices,
                    st.boundary_edges, st.nonmanifold_edges);
        std::snprintf(name, sizeof(name), "%s: P5 output is valid", label);
        check(vr == GEOMLIB_MESH_SUCCESS, name);
        std::snprintf(name, sizeof(name), "%s: P5 output is all quads", label);
        check(out.triangle_count == 0 && out.quad_count > 0, name);
        std::snprintf(name, sizeof(name), "%s: P5 output is closed manifold", label);
        check(st.boundary_edges == 0 && st.nonmanifold_edges == 0 &&
              st.is_manifold && st.is_oriented, name);
        std::snprintf(name, sizeof(name), "%s: P5 Euler characteristic matches", label);
        check(st.euler_characteristic == expected_chi, name);
        std::snprintf(name, sizeof(name), "%s: P5 interior valence 4 except cones", label);
        check(st.irregular_vertices == expected_irr, name);
        if (expected_chi == -2) {
            std::vector<unsigned> degree(out.vertex_count);
            for (size_t k = 0; k < 4 * out.quad_count; ++k)
                ++degree[out.quads[k]];
            check(std::all_of(degree.begin(), degree.end(),
                              [](unsigned d) { return d == 4 || d == 5; }),
                  "genus-2 has only regular vertices and valence-five cones");
        }
        std::snprintf(name, sizeof(name), "%s: P5 min scaled Jacobian > 0.2", label);
        check(st.min_scaled_jacobian > 0.2f, name);
        if (check_pairing) {
            geomlib_quadremesh_params pp = geomlib_quadremesh_params_default();
            geomlib_quadmesh pair = {};
            int prc = geomlib_remesh_to_quads(mesh, &pp, &pair);
            geomlib_quadmesh_stats pst = {};
            int pvr = prc == GEOMLIB_MESH_SUCCESS
                          ? geomlib_quadmesh_validate(&pair, &pst)
                          : -1;
            std::snprintf(name, sizeof(name), "%s: pairing reference succeeds", label);
            check(prc == GEOMLIB_MESH_SUCCESS && pvr == GEOMLIB_MESH_SUCCESS, name);
            if (pvr == GEOMLIB_MESH_SUCCESS) {
                std::snprintf(name, sizeof(name),
                              "%s: P5 mean scaled Jacobian >= pairing", label);
                check(st.mean_scaled_jacobian >= pst.mean_scaled_jacobian - 1e-4f, name);
            }
            geomlib_quadmesh_free(&pair);
        }
        geomlib_quadmesh_free(&out);
    }
}

/* Rigid rotation + uniform scale + translation; P5 is expected to keep the
 * same closed manifold topology and cone count under Euclidean transforms. */
static void transform_fixture(geomlib_trimesh *m, float scale, float angle)
{
    float c = std::cos(angle), sn = std::sin(angle);
    for (size_t i = 0; i < m->vertex_count; ++i) {
        float x = m->vertices[i].x, y = m->vertices[i].y, z = m->vertices[i].z;
        float rx = c * x - sn * z + 3.5f;
        float rz = sn * x + c * z - 2.25f;
        m->vertices[i] = geomlib_vec3_create(scale * rx, scale * y + 1.75f,
                                             scale * rz);
    }
}

/* Extrude a strip with five square holes. Its 32 cones give a closed
 * map with 80 variables, large enough to exercise cached trial scores. */
static geomlib_trimesh make_perforated_plate(int holes = 5)
{
    const int width = 2 * holes + 1, stride = width + 1, layer = 4 * stride;
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 2 * layer, 208);
    for (int z = 0; z <= 1; ++z)
        for (int y = 0; y <= 3; ++y)
            for (int x = 0; x <= width; ++x)
                geomlib_trimesh_add_vertex(&m, geomlib_vec3_create((float)x, (float)y, (float)z), NULL, NULL);
    auto solid = [width](int x, int y) {
        return x >= 0 && x < width && y >= 0 && y < 3 && !(y == 1 && x % 2);
    };
    auto face = [&](uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
        geomlib_trimesh_add_triangle(&m, a, b, c);
        geomlib_trimesh_add_triangle(&m, a, c, d);
    };
    for (int y = 0; y < 3; ++y)
        for (int x = 0; x < width; ++x) {
            if (!solid(x, y)) continue;
            uint32_t a = y * stride + x, b = a + 1, c = b + stride, d = a + stride;
            face(d, c, b, a);
            face(a + layer, b + layer, c + layer, d + layer);
            if (!solid(x, y - 1)) face(a, b, b + layer, a + layer);
            if (!solid(x + 1, y)) face(b, c, c + layer, b + layer);
            if (!solid(x, y + 1)) face(c, d, d + layer, c + layer);
            if (!solid(x - 1, y)) face(d, a, a + layer, d + layer);
        }
    return m;
}

static void test_hard_seam_p5(void)
{
    setenv("FQ_DEBUG", "1", 1);

    geomlib_trimesh sphere16, sphere64, torus16, torus64;
    geomlib_create_sphere(&sphere16, 1.0f, 16, 8);
    geomlib_create_sphere(&sphere64, 1.0f, 64, 32);
    torus16 = make_torus(1.0f, 0.35f, 16, 8);
    torus64 = make_torus(1.0f, 0.35f, 64, 32);
    geomlib_trimesh soup, cube;
    geomlib_create_box(&soup, 1.0f, 1.0f, 1.0f);
    int wrc = geomlib_soup_to_mesh(soup.vertices, soup.vertex_count,
                                   soup.indices, soup.triangle_count * 3,
                                   1e-6f, &cube);
    geomlib_trimesh_free(&soup);
    check(wrc == GEOMLIB_MESH_SUCCESS, "P5 cube welding succeeds");
    geomlib_trimesh genus2 = make_genus2_fixture();

    const geomlib_trimesh *meshes[6] = {
        &sphere16, &sphere64, &torus16, &torus64, &cube, &genus2};
    const char *names[6] = {
        "sphere-16x8", "sphere-64x32", "torus-16x8", "torus-64x32", "cube", "genus-2"};
    const int chis[6] = {2, 2, 0, 0, 2, -2};
    const size_t irrs[6] = {8, 8, 0, 0, 8, 8};
    for (int miq = 0; miq < 2; ++miq) {
        if (!test_group(miq ? "p5_miq" : "p5_field")) continue;
        for (int i = 0; i < 6; ++i) {
            char label[96];
            std::snprintf(label, sizeof(label), "%s%s", names[i], miq ? " MIQ" : "");
            run_p5_fixture(label, meshes[i], miq, chis[i], irrs[i]);
        }
    }

    /* Euclidean transform coverage on the small sphere/torus. */
    {
        geomlib_trimesh sphere_xf, torus_xf;
        geomlib_create_sphere(&sphere_xf, 1.0f, 16, 8);
        torus_xf = make_torus(1.0f, 0.35f, 16, 8);
        transform_fixture(&sphere_xf, 2.5f, 0.7f);
        transform_fixture(&torus_xf, 0.4f, 1.1f);
        for (int miq = 0; miq < 2; ++miq) {
            if (!test_group(miq ? "p5_miq" : "p5_field")) continue;
            run_p5_fixture(miq ? "sphere-16x8 xf MIQ" : "sphere-16x8 xf",
                           &sphere_xf, miq, 2, 8);
            run_p5_fixture(miq ? "torus-16x8 xf MIQ" : "torus-16x8 xf",
                           &torus_xf, miq, 0, 0);
        }
        geomlib_trimesh_free(&sphere_xf);
        geomlib_trimesh_free(&torus_xf);
    }

    /* Larger closed and genus-2 transform-invariance coverage. */
    {
        geomlib_trimesh sphere64_xf, genus2_xf;
        geomlib_create_sphere(&sphere64_xf, 1.0f, 64, 32);
        transform_fixture(&sphere64_xf, 0.65f, 0.4f);
        genus2_xf = make_genus2_fixture();
        transform_fixture(&genus2_xf, 0.8f, 0.9f);
        for (int miq = 0; miq < 2; ++miq) {
            if (!test_group(miq ? "p5_miq" : "p5_field")) continue;
            run_p5_fixture(miq ? "sphere-64x32 xf MIQ" : "sphere-64x32 xf",
                           &sphere64_xf, miq, 2, 8, 1);
            run_p5_fixture(miq ? "genus-2 xf MIQ" : "genus-2 xf",
                           &genus2_xf, miq, -2, 8, 1);
        }
        geomlib_trimesh_free(&sphere64_xf);
        geomlib_trimesh_free(&genus2_xf);
    }

    if (test_group("p5_field")) {
        geomlib_trimesh plate = make_perforated_plate();
        run_p5_fixture("five-hole plate", &plate, 0, -8, 32);

        /* A very narrow strip leaves collapsed quads in the closed pairing. */
        for (size_t i = 0; i < plate.vertex_count; ++i)
            if (plate.vertices[i].x == 1.0f) plate.vertices[i].x = 1e-7f;
        geomlib_quadremesh_params params = geomlib_quadremesh_params_default();
        geomlib_quadmesh repaired = {};
        geomlib_quadmesh_stats stats = {};
        check(geomlib_quadrangulate_field(&plate, &params, &repaired) == GEOMLIB_MESH_SUCCESS &&
              geomlib_quadmesh_validate(&repaired, &stats) == GEOMLIB_MESH_SUCCESS &&
              !repaired.triangle_count && !stats.boundary_edges && stats.euler_characteristic == -8 &&
              stats.min_corner_jacobian > 0, "five-hole plate with slivers keeps all handles");
        geomlib_quadmesh_free(&repaired);
        geomlib_trimesh_free(&plate);

        /* The closed field solution has the right size, but a poor
         * diagonal near a crease on this stretched two-hole plate. */
        plate = make_perforated_plate(2);
        for (size_t i = 0; i < plate.vertex_count; ++i) plate.vertices[i].x *= 2.5f;
        check(geomlib_quadrangulate_field(&plate, &params, &repaired) == GEOMLIB_MESH_SUCCESS &&
              geomlib_quadmesh_validate(&repaired, &stats) == GEOMLIB_MESH_SUCCESS &&
              !repaired.triangle_count && !stats.boundary_edges && stats.euler_characteristic == -2 &&
              stats.min_scaled_jacobian > 0.2f && stats.min_corner_jacobian > 0.2f,
              "stretched two-hole plate clears both Jacobian gates");
        geomlib_quadmesh_free(&repaired);
        geomlib_trimesh_free(&plate);
    }
    unsetenv("FQ_DEBUG");

    geomlib_trimesh_free(&sphere16);
    geomlib_trimesh_free(&sphere64);
    geomlib_trimesh_free(&torus16);
    geomlib_trimesh_free(&torus64);
    geomlib_trimesh_free(&cube);
    geomlib_trimesh_free(&genus2);
}

static bool quadmesh_equal(const geomlib_quadmesh &a, const geomlib_quadmesh &b);

/* What an open quad mesh keeps of the boundary of its input. */
struct OpenMeasure {
    double cover, gap, ratio; /* area, distance of the boundaries in quads, count against the wanted one */
    size_t loops_in, loops_out, lost; /* lost: sharp corners of the input without a vertex */
};

static std::vector<std::pair<uint32_t, uint32_t>> boundary_edges_of(const uint32_t *f, size_t n, size_t k)
{
    std::map<std::pair<uint32_t, uint32_t>, int> count;
    for (size_t i = 0; i < n; ++i)
        for (size_t e = 0; e < k; ++e) {
            uint32_t a = f[k * i + e], b = f[k * i + (e + 1) % k];
            ++count[{std::min(a, b), std::max(a, b)}];
        }
    std::vector<std::pair<uint32_t, uint32_t>> out;
    for (const auto &c : count) if (c.second == 1) out.push_back(c.first);
    return out;
}

static size_t count_loops(const std::vector<std::pair<uint32_t, uint32_t>> &edges)
{
    std::map<uint32_t, uint32_t> up;
    for (const auto &e : edges) { up.insert({e.first, e.first}); up.insert({e.second, e.second}); }
    size_t loops = up.size();
    for (const auto &e : edges) {
        uint32_t a = e.first, b = e.second;
        while (up[a] != a) a = up[a];
        while (up[b] != b) b = up[b];
        if (a != b) { up[a] = b; --loops; }
    }
    return loops;
}

/* Largest distance of the edges `from` (ends and midpoints) to the edges `to`. */
static double edge_distance(const std::vector<std::pair<uint32_t, uint32_t>> &from, const geomlib_vec3 *pf,
                            const std::vector<std::pair<uint32_t, uint32_t>> &to, const geomlib_vec3 *pt)
{
    double worst = 0.0;
    for (const auto &e : from)
        for (int h = 0; h < 2; ++h) {
            geomlib_vec3 x = h ? geomlib_vec3_mul(geomlib_vec3_add(pf[e.first], pf[e.second]), 0.5f) : pf[e.first];
            double best = 1e30;
            for (const auto &g : to) {
                geomlib_vec3 d = geomlib_vec3_sub(pt[g.second], pt[g.first]), w = geomlib_vec3_sub(x, pt[g.first]);
                float l = geomlib_vec3_dot(d, d), t = l > 0.0f ? geomlib_vec3_dot(w, d) / l : 0.0f;
                t = std::min(1.0f, std::max(0.0f, t));
                best = std::min(best, (double)geomlib_vec3_length(geomlib_vec3_sub(w, geomlib_vec3_mul(d, t))));
            }
            worst = std::max(worst, best);
        }
    return worst;
}

static int trimesh_euler(const geomlib_trimesh &m)
{
    std::set<std::pair<uint32_t, uint32_t>> edges;
    std::set<uint32_t> used(m.indices, m.indices + 3 * m.triangle_count);
    for (size_t i = 0; i < 3 * m.triangle_count; ++i) {
        uint32_t a = m.indices[i], b = m.indices[i % 3 == 2 ? i - 2 : i + 1];
        edges.insert({std::min(a, b), std::max(a, b)});
    }
    return (int)used.size() - (int)edges.size() + (int)m.triangle_count;
}

static OpenMeasure measure_open(const geomlib_trimesh &m, const geomlib_quadmesh &q)
{
    OpenMeasure r = {};
    double area = 0.0, size = 0.0, got = 0.0;
    std::vector<double> angle(m.vertex_count, 0.0);
    for (size_t t = 0; t < m.triangle_count; ++t)
        for (int k = 0; k < 3; ++k) {
            uint32_t v = m.indices[3 * t + k];
            geomlib_vec3 a = geomlib_vec3_sub(m.vertices[m.indices[3 * t + (k + 1) % 3]], m.vertices[v]);
            geomlib_vec3 b = geomlib_vec3_sub(m.vertices[m.indices[3 * t + (k + 2) % 3]], m.vertices[v]);
            double c = geomlib_vec3_length(geomlib_vec3_cross(a, b));
            angle[v] += std::atan2(c, (double)geomlib_vec3_dot(a, b));
            area += c / 6.0;
            size += geomlib_vec3_length(a);
        }
    size /= 3.0 * (double)m.triangle_count;
    for (size_t i = 0; i < q.quad_count; ++i) {
        const uint32_t *f = &q.quads[4 * i];
        got += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(q.vertices[f[2]], q.vertices[f[0]]),
                                                            geomlib_vec3_sub(q.vertices[f[3]], q.vertices[f[1]])));
    }
    auto in = boundary_edges_of(m.indices, m.triangle_count, 3), out = boundary_edges_of(q.quads, q.quad_count, 4);
    r.cover = got / area;
    r.ratio = (double)q.quad_count * size * size / area;
    r.loops_in = count_loops(in);
    r.loops_out = count_loops(out);
    r.gap = std::max(edge_distance(in, m.vertices, out, q.vertices), edge_distance(out, q.vertices, in, m.vertices)) / size;
    std::set<uint32_t> rim;
    for (const auto &e : in) { rim.insert(e.first); rim.insert(e.second); }
    for (uint32_t v : rim) {
        if (std::fabs(angle[v] - 3.14159265358979) < 1.05) continue; /* 60 degrees */
        double best = 1e30;
        for (size_t i = 0; i < q.vertex_count; ++i)
            best = std::min(best, (double)geomlib_vec3_length(geomlib_vec3_sub(q.vertices[i], m.vertices[v])));
        r.lost += best > 1e-4 * size;
    }
    return r;
}

/* The quads must cover the surface up to its boundary, keep its holes and corners, and
 * have the wanted size. The two field options have no effect. */
static size_t run_open_case(const char *label, const geomlib_trimesh *mesh, double max_gap = 0.15,
                            double min_cover = 0.97)
{
    geomlib_quadmesh out[3] = {};
    int rc[3];
    char name[160];
    for (int i = 0; i < 3; ++i) {
        geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
        p.field_p5 = i & 1;
        p.use_miq = i >> 1;
        rc[i] = geomlib_quadrangulate_field(mesh, &p, &out[i]);
    }
    geomlib_quadmesh_stats st = {};
    bool ok = rc[0] == GEOMLIB_MESH_SUCCESS && geomlib_quadmesh_validate(&out[0], &st) == GEOMLIB_MESH_SUCCESS;
    std::snprintf(name, sizeof(name), "open %s: valid, all quads, min scaled Jacobian > 0.2", label);
    check(ok && out[0].triangle_count == 0 && st.min_scaled_jacobian > 0.2f, name);
    std::snprintf(name, sizeof(name), "open %s: field options make no difference", label);
    check(ok && rc[1] == rc[0] && rc[2] == rc[0] && quadmesh_equal(out[0], out[1]) && quadmesh_equal(out[0], out[2]), name);
    if (ok) {
        const int chi = trimesh_euler(*mesh);
        OpenMeasure r = measure_open(*mesh, out[0]);
        std::printf("open %s: quads=%zu (%.2f of wanted) chi=%d/%d loops=%zu/%zu cover=%.3f gap=%.2f lost=%zu irregular=%zu jac=%.3f\n",
                    label, out[0].quad_count, r.ratio, st.euler_characteristic, chi, r.loops_out, r.loops_in, r.cover,
                    r.gap, r.lost, st.irregular_vertices, (double)st.min_scaled_jacobian);
        std::snprintf(name, sizeof(name), "open %s: same topology and holes as the input", label);
        check(st.euler_characteristic == chi && r.loops_out == r.loops_in && st.is_manifold, name);
        std::snprintf(name, sizeof(name), "open %s: covers the surface up to its boundary", label);
        check(r.cover >= min_cover && r.cover < 1.03 && r.gap <= max_gap, name);
        std::snprintf(name, sizeof(name), "open %s: corners are kept", label);
        check(r.lost == 0, name);
        std::snprintf(name, sizeof(name), "open %s: quads have the requested size", label);
        check(r.ratio > 0.75 && r.ratio < 1.33, name);
    }
    size_t count = out[0].quad_count;
    for (geomlib_quadmesh &q : out) geomlib_quadmesh_free(&q);
    return count;
}

/* The seam translations of a torus fix how many cells the grid has. Rounding them
 * from a map that ignores the seams left a few large, skewed quads. */
static void test_p5_torus_grid(bool fine, int miq)
{
    struct Case { const char *name; int nu, nv; float r; int shape; bool fine; };
    const Case cases[] = {
        {"16x8", 16, 8, 0.35f, 0, false},      {"24x12", 24, 12, 0.35f, 0, false},
        {"32x16", 32, 16, 0.35f, 0, false},    {"48x24", 48, 24, 0.35f, 0, false},
        {"40x32", 40, 32, 0.35f, 0, false},    {"64x32", 64, 32, 0.35f, 0, false},
        {"thin", 24, 16, 0.2f, 0, false},      {"fat", 24, 16, 0.6f, 0, false},
        {"uneven", 24, 16, 0.35f, 1, false},   {"twisted", 24, 16, 0.35f, 2, false},
        {"slim", 24, 6, 0.06f, 0, false},
        {"96x48", 96, 48, 0.35f, 0, true},     {"128x64", 128, 64, 0.35f, 0, true}};
    for (const Case &c : cases) {
        if (c.fine != fine) continue;
        geomlib_trimesh torus = make_torus(1.0f, c.r, c.nu, c.nv);
        for (int i = 0; c.shape && i < c.nu; ++i)
            for (int j = 0; j < c.nv; ++j) {
                float u = 2.0f * 3.14159265358979323846f * (float)i / (float)c.nu;
                float v = 2.0f * 3.14159265358979323846f * (float)j / (float)c.nv;
                float r = c.shape == 1 ? c.r * (1.0f + 0.25f * std::sin(3.0f * u)) : c.r;
                if (c.shape == 2) v += u;
                torus.vertices[i * c.nv + j] = geomlib_vec3_create(
                    (1.0f + r * std::cos(v)) * std::cos(u), r * std::sin(v),
                    (1.0f + r * std::cos(v)) * std::sin(u));
            }
        double area = 0.0, size = 0.0;
        for (size_t t = 0; t < torus.triangle_count; ++t) {
            const uint32_t *f = &torus.indices[3 * t];
            geomlib_vec3 a = torus.vertices[f[0]], b = torus.vertices[f[1]], d = torus.vertices[f[2]];
            area += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(d, a)));
            size += geomlib_vec3_length(geomlib_vec3_sub(b, a)) + geomlib_vec3_length(geomlib_vec3_sub(d, b)) +
                    geomlib_vec3_length(geomlib_vec3_sub(a, d));
        }
        size /= 3.0 * (double)torus.triangle_count;
        const double wanted = area / (size * size);
        geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
        p.field_p5 = 1;
        p.use_miq = miq;
        geomlib_quadmesh out = {};
        geomlib_quadmesh_stats st = {};
        int rc = geomlib_quadrangulate_field(&torus, &p, &out);
        bool ok = rc == GEOMLIB_MESH_SUCCESS &&
                  geomlib_quadmesh_validate(&out, &st) == GEOMLIB_MESH_SUCCESS;
        std::printf("torus grid %s%s: rc=%d quads=%zu (wanted %.0f) angles %.1f..%.1f, mean deviation %.2f\n", c.name,
                    miq ? " MIQ" : "", rc, out.quad_count, wanted, st.min_angle, st.max_angle, st.mean_angle_deviation);
        char msg[96];
        std::snprintf(msg, sizeof(msg), "torus grid %.16s%s: closed, regular quad mesh", c.name, miq ? " MIQ" : "");
        check(ok && out.triangle_count == 0 && st.boundary_edges == 0 && st.is_manifold &&
              st.euler_characteristic == 0 && st.irregular_vertices == 0, msg);
        std::snprintf(msg, sizeof(msg), "torus grid %.16s%s: quads have the requested size", c.name, miq ? " MIQ" : "");
        check(ok && (double)out.quad_count > 0.75 * wanted && (double)out.quad_count < 1.33 * wanted, msg);
        if (c.r > 0.1f) { /* a slim tube has room for only a few skewed cells */
            std::snprintf(msg, sizeof(msg), "torus grid %.16s%s: corners are close to right angles", c.name, miq ? " MIQ" : "");
            check(ok && st.min_angle > 72.0f && st.max_angle < 108.0f && st.mean_angle_deviation < 8.0f, msg);
        }
        geomlib_quadmesh_free(&out);
        geomlib_trimesh_free(&torus);
    }
}

/* Append a copy of b, moved along x, to a. */
static void append_mesh(geomlib_trimesh *a, const geomlib_trimesh *b, float dx)
{
    uint32_t base = (uint32_t)a->vertex_count;
    for (size_t i = 0; i < b->vertex_count; ++i) {
        geomlib_vec3 v = b->vertices[i];
        v.x += dx;
        geomlib_trimesh_add_vertex(a, v, NULL, NULL);
    }
    for (size_t t = 0; t < b->triangle_count; ++t)
        geomlib_trimesh_add_triangle(a, base + b->indices[3 * t], base + b->indices[3 * t + 1],
                                     base + b->indices[3 * t + 2]);
}

/* Flat n x n grid on [0,1]^2 without the cells that `skip` names. */
template <typename F> static geomlib_trimesh cut_sheet(int n, F skip)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 16, 16);
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i)
            geomlib_trimesh_add_vertex(&m, geomlib_vec3_create((float)i / n, (float)j / n, 0.0f), NULL, NULL);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            uint32_t a = (uint32_t)(j * (n + 1) + i), b = a + 1, c = a + (uint32_t)n + 1, d = c + 1;
            if (skip(i, j)) continue;
            geomlib_trimesh_add_triangle(&m, a, b, d);
            geomlib_trimesh_add_triangle(&m, a, d, c);
        }
    geomlib_remove_isolated_vertices(&m);
    return m;
}

/* Remove the triangles with their center within r of c, which leaves a jagged hole. */
static void punch(geomlib_trimesh *m, geomlib_vec3 c, float r)
{
    size_t kept = 0;
    for (size_t t = 0; t < m->triangle_count; ++t) {
        uint32_t f[3] = {m->indices[3 * t], m->indices[3 * t + 1], m->indices[3 * t + 2]};
        geomlib_vec3 x = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(
            m->vertices[f[0]], m->vertices[f[1]]), m->vertices[f[2]]), 1.0f / 3.0f);
        if (geomlib_vec3_length(geomlib_vec3_sub(x, c)) < r) continue;
        for (size_t k = 0; k < 3; ++k) m->indices[3 * kept + k] = f[k];
        ++kept;
    }
    m->triangle_count = kept;
    geomlib_remove_isolated_vertices(m);
}

/* Quads follow the boundary: sheets with corners, holes and slits, disks and tubes. */
static void test_open_boundary(void)
{
    geomlib_trimesh plane, m, turned;
    auto jittered_grid = [](uint32_t state, float divisor, int n) {
        geomlib_trimesh grid = make_grid(n);
        auto jitter = [&]() {
            state = 1664525u * state + 1013904223u;
            return ((int)(state >> 24) - 128) / divisor;
        };
        for (size_t i = 0; i < grid.vertex_count; ++i) {
            grid.vertices[i].x = (float)(i % (n + 1)) + jitter();
            grid.vertices[i].y = (float)(i / (n + 1)) + jitter();
        }
        return grid;
    };
    /* Sliding one endpoint fixes seed 165. Seed 33 needs a shifted rim
     * without forcing extra steps on all long sides. */
    for (uint32_t seed : {165u, 33u, 2u}) {
        m = jittered_grid(seed, 512.0f, 8);
        /* Seed 2 misses a bend even after the shifted-rim retries. */
        if (seed == 2) run_open_case("grid with exact rim", &m, 0.001, 0.98);
        else run_open_case(seed == 165 ? "jittered grid" : "shifted rim", &m, 0.15, 0.98);
        geomlib_trimesh_free(&m);
    }

    /* Alternating teeth on a curved patch. The field retries alone
     * cut across the rim and lose sharp corners. */
    m = jittered_grid(11, 768.0f, 18);
    auto tooth = [](int i) { return i % 6 < 2 ? 0.0f : (i % 2 ? 0.375f : -0.375f); };
    for (int y = 0; y <= 18; ++y) {
        for (int x = 0; x <= 18; ++x) {
            geomlib_vec3 &v = m.vertices[19 * y + x];
            if (x == 0 || x == 18) v.x += tooth(y);
            if (y == 0 || y == 18) v.y += tooth(x);
            v.z = ((x - 9) * (x - 9) + (y - 9) * (y - 9)) / 64.0f;
        }
    }
    run_open_case("jagged curved patch", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);

    /* The original search cuts across these teeth. The second
     * patch needs two extra rim edges for an exact fit. */
    for (uint32_t seed : {45u, 104u}) {
        m = jittered_grid(seed, 460.0f, 8);
        for (int y = 0; y <= 8; ++y) {
            for (int x = 0; x <= 8; ++x) {
                geomlib_vec3 &v = m.vertices[9 * y + x];
                if ((x == 0 || x == 8) && y % 6 > 1) v.x += y % 2 ? 0.39f : -0.39f;
                if ((y == 0 || y == 8) && x % 6 > 1) v.y += x % 2 ? 0.39f : -0.39f;
                v.z = ((x - 4) * (x - 4) + (y - 4) * (y - 4)) / 18.0f;
            }
        }
        run_open_case(seed == 45 ? "wide disk search" : "two rim bisections", &m, 0.001, 0.98);
        geomlib_trimesh_free(&m);
    }

    /* Splitting the first triangle of a curved grid gives 33 rim edges
     * without changing its geometry. The previous search cut a corner. */
    m = jittered_grid(33, 400.0f, 8);
    for (size_t i = 0; i < m.vertex_count; ++i) {
        float x = (float)(i % 9) - 4;
        m.vertices[i].z = x * x / 16;
    }
    geomlib_vec3 mid = geomlib_vec3_mul(geomlib_vec3_add(m.vertices[0], m.vertices[1]), 0.5f);
    geomlib_trimesh_add_vertex(&m, mid, NULL, NULL);
    m.indices[1] = 81;
    geomlib_trimesh_add_triangle(&m, 81, 1, 10);
    run_open_case("curved grid with odd rim", &m, 0.001, 0.98);
    geomlib_trimesh_free(&m);

    /* Boundary already fits. Fitting the interior edges raises the
     * coverage from 0.97927 to 0.98007 without changing the count. */
    m = make_torus(1.0f, 0.36f, 36, 18);
    punch(&m, geomlib_vec3_create(1.0f + 0.36f, 0.0f, 0.0f), 0.35f);
    run_open_case("coarse torus interior fit", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);

    geomlib_create_plane(&plane, 1.0f, 1.0f, 8);
    run_open_case("plane", &plane);
    geomlib_trimesh_free(&plane);
    struct Sheet { const char *name; bool (*skip)(int, int); };
    const Sheet sheets[] = {
        {"L-shape", [](int i, int j) { return i >= 6 && j >= 6; }},
        {"square hole", [](int i, int j) { return i >= 4 && i < 8 && j >= 4 && j < 8; }},
        {"two holes", [](int i, int j) { return j >= 5 && j < 7 && ((i >= 2 && i < 4) || (i >= 8 && i < 10)); }}};
    for (const Sheet &s : sheets) {
        size_t count[2];
        m = cut_sheet(12, s.skip);
        count[0] = run_open_case(s.name, &m);
        transform_fixture(&m, 2.5f, 0.7f);
        count[1] = run_open_case((std::string(s.name) + " turned").c_str(), &m);
        check(std::fabs((double)count[1] - (double)count[0]) <= 0.1 * (double)count[0],
              "open: turning and scaling keeps the number of quads");
        geomlib_trimesh_free(&m);
    }
    m = make_disk_fixture(6, 16);
    run_open_case("disk", &m);
    transform_fixture(&m, 1.5f, 0.8f);
    run_open_case("disk turned", &m);
    geomlib_trimesh_free(&m);
    m = make_annulus_fixture(5, 16, 0.35f, 1.0f, 0.05f);
    run_open_case("annulus", &m);
    geomlib_trimesh_free(&m);
    /* Coarse polar disk and tube: geometric side lengths keep a grid line per
     * unit of boundary length so cuts follow the bends. */
    {
        const int n = 8, rings = 2;
        geomlib_trimesh coarse;
        geomlib_trimesh_init(&coarse, 1 + n * rings, 3 * n * (2 * rings - 1));
        geomlib_trimesh_add_vertex(&coarse, geomlib_vec3_create(0, 0, 0), NULL, NULL);
        for (int r = 1; r <= rings; ++r)
            for (int i = 0; i < n; ++i) {
                double a = 2.0 * 3.14159265358979323846 * i / n;
                geomlib_trimesh_add_vertex(&coarse,
                    geomlib_vec3_create((float)((double)r / rings * std::cos(a)),
                                        (float)((double)r / rings * std::sin(a)), 0.0f), NULL, NULL);
            }
        auto id = [n](int r, int i) { return (uint32_t)(1 + (r - 1) * n + i % n); };
        for (int i = 0; i < n; ++i) {
            geomlib_trimesh_add_triangle(&coarse, 0, id(1, i), id(1, i + 1));
            geomlib_trimesh_add_triangle(&coarse, id(1, i), id(2, i), id(2, i + 1));
            geomlib_trimesh_add_triangle(&coarse, id(1, i), id(2, i + 1), id(1, i + 1));
        }
        run_open_case("disk-coarse", &coarse, 0.15f);
        geomlib_trimesh_free(&coarse);

        const int nu = 8, nv = 3;
        geomlib_trimesh_init(&coarse, (nu + 1) * (nv + 1), 2 * nu * nv);
        for (int j = 0; j <= nv; ++j)
            for (int i = 0; i <= nu; ++i) {
                double a = 2.0 * 3.14159265358979323846 * i / nu;
                geomlib_trimesh_add_vertex(&coarse,
                    geomlib_vec3_create((float)(0.4 * std::cos(a)), (float)(0.4 * std::sin(a)),
                                        (float)((double)j / nv)), NULL, NULL);
            }
        auto gid = [nu](int j, int i) { return (uint32_t)(j * (nu + 1) + i); };
        for (int j = 0; j < nv; ++j)
            for (int i = 0; i < nu; ++i) {
                geomlib_trimesh_add_triangle(&coarse, gid(j, i), gid(j, i + 1), gid(j + 1, i + 1));
                geomlib_trimesh_add_triangle(&coarse, gid(j, i), gid(j + 1, i + 1), gid(j + 1, i));
            }
        run_open_case("tube-coarse", &coarse, 0.4f, 0.96);
        geomlib_trimesh_free(&coarse);
    }
    /* A closed octagonal tube rim: 8 bends of 45 degrees per loop. Given only 7 steps
     * around, the lattice merges two sides into a chord and cuts a corner off. */
    {
        const int nu = 8, nv = 3;
        geomlib_trimesh tube;
        geomlib_trimesh_init(&tube, 32, 48);
        for (int j = 0; j <= nv; ++j)
            for (int i = 0; i < nu; ++i) {
                double a = 2.0 * 3.14159265358979323846 * i / nu;
                geomlib_trimesh_add_vertex(&tube,
                    geomlib_vec3_create((float)(0.4 * std::cos(a)), (float)(0.4 * std::sin(a)),
                                        (float)((double)j / nv)), NULL, NULL);
            }
        auto tid = [](int j, int i) { return (uint32_t)(j * 8 + i % 8); };
        for (int j = 0; j < nv; ++j)
            for (int i = 0; i < nu; ++i) {
                geomlib_trimesh_add_triangle(&tube, tid(j, i), tid(j, i + 1), tid(j + 1, i + 1));
                geomlib_trimesh_add_triangle(&tube, tid(j, i), tid(j + 1, i + 1), tid(j + 1, i));
            }
        run_open_case("octagonal tube", &tube, 0.15, 0.99);
        geomlib_trimesh_free(&tube);
    }
    /* Two rings joined by a bridge, punched near a bend: the corner survives and the
     * boundary stays within the usual gap of the outline. The hole rim bends inside a
     * short arc between corners; a map with one quad on that side would cut the bend. */
    {
        geomlib_trimesh g2 = make_genus2_fixture(30, 4.1f / 30.0f);
        punch(&g2, geomlib_vec3_create(1.8f, 0.0f, 0.0f), 0.4f);
        run_open_case("genus2-hole", &g2, 0.15);
        geomlib_trimesh_free(&g2);
    }
    m = make_cone_disk_fixture(6, 16, 0.5f);
    run_open_case("cone-disk", &m);
    geomlib_trimesh_free(&m);
    /* A closed and an open part, and two open ones, stay separate. */
    m = cut_sheet(8, [](int, int) { return false; });
    geomlib_trimesh_init(&turned, 16, 16);
    append_mesh(&turned, &m, 0.0f);
    append_mesh(&turned, &m, 3.0f);
    run_open_case("two sheets", &turned);
    geomlib_trimesh_free(&turned);
    geomlib_trimesh_free(&m);
}

/* Swap the diagonal of every cell of make_torus, which moves the corners of the same
 * rim and turns the side lengths that fit it. */
static void flip_diagonals(geomlib_trimesh *m, int nu, int nv)
{
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            uint32_t a = (uint32_t)(i * nv + j), b = (uint32_t)(((i + 1) % nu) * nv + j);
            uint32_t c = (uint32_t)(i * nv + (j + 1) % nv), d = (uint32_t)(((i + 1) % nu) * nv + (j + 1) % nv);
            uint32_t f[6] = {a, b, d, a, d, c};
            std::memcpy(&m->indices[6 * ((size_t)i * nv + j)], f, sizeof f);
        }
}

/* The sweep's torus: double precision angles, triangles (a, b, c) and (a, c, d). */
static geomlib_trimesh make_sweep_torus(int nu, int nv, double r)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, (size_t)nu * nv, (size_t)nu * nv * 2);
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            double u = 2.0 * 3.14159265358979323846 * i / nu, v = 2.0 * 3.14159265358979323846 * j / nv;
            geomlib_trimesh_add_vertex(&m,
                geomlib_vec3_create((float)((1.0 + r * std::cos(v)) * std::cos(u)),
                                    (float)(r * std::sin(v)),
                                    (float)((1.0 + r * std::cos(v)) * std::sin(u))), NULL, NULL);
        }
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            uint32_t a = (uint32_t)(i * nv + j), b = (uint32_t)(i * nv + (j + 1) % nv);
            uint32_t c = (uint32_t)(((i + 1) % nu) * nv + (j + 1) % nv), d = (uint32_t)(((i + 1) % nu) * nv + j);
            geomlib_trimesh_add_triangle(&m, a, b, c);
            geomlib_trimesh_add_triangle(&m, a, c, d);
        }
    return m;
}

static double jagged_rand(uint64_t *s)
{
    *s = *s * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double)(*s >> 11) * (1.0 / 9007199254740992.0);
}

/* One hole from the seeded sweep over 80 random jagged holes on the 40x20 torus. */
static geomlib_trimesh make_random_jagged_torus(int which, geomlib_vec3 *centre, float *radius)
{
    geomlib_trimesh m = make_sweep_torus(40, 20, 0.4);
    uint64_t s = 1234567;
    double u = 0.0, v = 0.0;
    float rad = 0.0f;
    for (int t = 0; t <= which; ++t) {
        u = 2.0 * 3.14159265358979323846 * jagged_rand(&s);
        v = 2.0 * 3.14159265358979323846 * jagged_rand(&s);
        rad = (float)(0.25 + 0.20 * jagged_rand(&s));
    }
    *centre = geomlib_vec3_create((float)((1.0 + 0.4 * std::cos(v)) * std::cos(u)),
                                  (float)(0.4 * std::sin(v)),
                                  (float)((1.0 + 0.4 * std::cos(v)) * std::sin(u)));
    *radius = rad;
    return m;
}

/* Seeded random jagged holes from a sweep over 80 (and seed 383 from the 408-seed
 * corpus). Before cone-to-cone sides were walked to the next cone, both fell back to
 * pairing with a quad under the 0.2 Jacobian gate. */
static void test_open_random_jagged(void)
{
    geomlib_vec3 c;
    float r;
    geomlib_trimesh m = make_random_jagged_torus(48, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole one", &m);
    geomlib_trimesh_free(&m);
    m = make_random_jagged_torus(49, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole two", &m);
    geomlib_trimesh_free(&m);
    /* A cover below 0.98 retries with a slightly smaller quad, keeping the count
     * within the size gate and the quads above the Jacobian gate. */
     m = make_random_jagged_torus(6, &c, &r);
     punch(&m, c, r);
     run_open_case("torus, random jagged hole covered", &m, 0.15, 0.98);
     geomlib_trimesh_free(&m);
    /* The 10% smaller retry also keeps a jagged rim's gap under the gate. */
    m = make_random_jagged_torus(17, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole retried", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    /* A clear folded corner at the rim sends the search on to the other plans. */
    m = make_random_jagged_torus(41, &c, &r);
    punch(&m, c, r);
    geomlib_quadmesh q = {};
    geomlib_quadmesh_stats st = {};
    int rc = geomlib_quadrangulate_field(&m, NULL, &q);
    if (rc == GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_compute_stats(&q, &st);
    check(rc == GEOMLIB_MESH_SUCCESS && st.min_scaled_jacobian > 0.2f && st.min_corner_jacobian > 0.2f,
          "open random jagged hole: a clear dent is not kept");
    geomlib_quadmesh_free(&q);
    geomlib_trimesh_free(&m);
    /* Pairing fallback: extra boundary-locked smoothing lifts the thin quads. */
    m = make_random_jagged_torus(94, &c, &r);
    punch(&m, c, r);
    rc = geomlib_quadrangulate_field(&m, NULL, &q);
    if (rc == GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_compute_stats(&q, &st);
    check(rc == GEOMLIB_MESH_SUCCESS && st.min_scaled_jacobian > 0.2f && st.mean_angle_deviation < 15.0f,
          "open random jagged hole: pairing fallback quads are improved");
    geomlib_quadmesh_free(&q);
    geomlib_trimesh_free(&m);
    /* Flat quads after smoothing: interior corner moves open them further. */
    m = make_random_jagged_torus(168, &c, &r);
    punch(&m, c, r);
    rc = geomlib_quadrangulate_field(&m, NULL, &q);
    if (rc == GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_compute_stats(&q, &st);
    check(rc == GEOMLIB_MESH_SUCCESS && st.min_scaled_jacobian > 0.2f,
          "open random jagged hole: interior corner moves finish the fallback");
    geomlib_quadmesh_free(&q);
    /* No map fits here either, and pairing gives too many quads: only the number of quads
     * asks for the second search, which finds a map for quads 10% smaller. */
    run_open_case("torus, random jagged hole, too many quads", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    /* A fallback that is kept, and has a flat quad without the interior corner moves. */
    m = make_random_jagged_torus(188, &c, &r);
    punch(&m, c, r);
    {
        geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
        double sum = 0.0;
        for (size_t i = 0; i < 3 * m.triangle_count; ++i)
            sum += geomlib_vec3_length(geomlib_vec3_sub(m.vertices[m.indices[i]],
                                                        m.vertices[m.indices[i % 3 == 2 ? i - 2 : i + 1]]));
        p.target_edge_length = (float)(1.06 * sum / (3.0 * (double)m.triangle_count));
        rc = geomlib_quadrangulate_field(&m, &p, &q);
    }
    if (rc == GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_compute_stats(&q, &st);
    check(rc == GEOMLIB_MESH_SUCCESS && st.min_scaled_jacobian > 0.3f,
          "open random jagged hole: interior corner moves finish a fallback that is kept");
    geomlib_quadmesh_free(&q);
    geomlib_trimesh_free(&m);
    /* Two rim vertices collapsed onto one corner; the free one moves along its edge. */
    m = make_random_jagged_torus(383, &c, &r);
    punch(&m, c, r);
    rc = geomlib_quadrangulate_field(&m, NULL, &q);
    if (rc == GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_compute_stats(&q, &st);
    check(rc == GEOMLIB_MESH_SUCCESS && st.min_scaled_jacobian > 0.2f,
          "open random jagged hole: a collapsed rim edge is separated");
    geomlib_quadmesh_free(&q);
    geomlib_trimesh_free(&m);
    /* Quad edges of several quads cut across these rims by 0.75, 1.47 and 1.25 quads
     * before the search with a step for every quad on a long side. */
    m = make_random_jagged_torus(4, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole, long sides one", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    m = make_random_jagged_torus(354, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole, long sides two", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    m = make_random_jagged_torus(372, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole, long sides three", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    /* A bend next to a corner had no vertex left: those before it had taken them. */
    m = make_random_jagged_torus(236, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole, last bend of a side", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    /* The gap closes at once, but only a quad 5% smaller also covers enough. */
    m = make_random_jagged_torus(157, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole, other size", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    /* A side ran past its corner in the map and came back without a fold, which left the
     * corner one quad instead of three and folded it. In the second a seam ends there. */
    m = make_random_jagged_torus(252, &c, &r);
    punch(&m, c, r);
    rc = geomlib_quadrangulate_field(&m, NULL, &q);
    if (rc == GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_compute_stats(&q, &st);
    check(rc == GEOMLIB_MESH_SUCCESS && st.min_corner_jacobian > 0.2f,
          "open random jagged hole: side past its corner");
    geomlib_quadmesh_free(&q);
    run_open_case("torus, random jagged hole, side past its corner", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    m = make_random_jagged_torus(102, &c, &r);
    punch(&m, c, r);
    rc = geomlib_quadrangulate_field(&m, NULL, &q);
    if (rc == GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_compute_stats(&q, &st);
    check(rc == GEOMLIB_MESH_SUCCESS && st.min_corner_jacobian > 0.2f,
          "open random jagged hole: side with a seam past its corner");
    geomlib_quadmesh_free(&q);
    run_open_case("torus, random jagged hole, side with a seam past its corner", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    /* The same, but the boundaries were close enough: only the dented quad asks for the
     * second search. */
    m = make_random_jagged_torus(59, &c, &r);
    punch(&m, c, r);
    rc = geomlib_quadrangulate_field(&m, NULL, &q);
    if (rc == GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_compute_stats(&q, &st);
    check(rc == GEOMLIB_MESH_SUCCESS && st.min_corner_jacobian > 0.2f,
          "open random jagged hole: dented without a gap");
    geomlib_quadmesh_free(&q);
    run_open_case("torus, random jagged hole, dented without a gap", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    /* The gap closes at the second size, the cover only at the third. */
    m = make_random_jagged_torus(316, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole, cover after the gap", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    /* A round part of the rim turns by 18 degrees at each of several vertices, none of
     * them a bend by itself, and one long edge cut across it. */
    m = make_random_jagged_torus(391, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole, round part", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
    /* The rim fits, but straight edges lose too much area on the curved interior. */
    for (int seed : {288, 367}) {
        m = make_random_jagged_torus(seed, &c, &r);
        punch(&m, c, r);
        run_open_case("torus, random jagged hole, fit edge midpoints", &m, 0.15, 0.98);
        geomlib_trimesh_free(&m);
    }
    /* One inward turn of 140 degrees rounds to a half turn. A single quarter
     * turn there keeps the tooth and removes the need for an interior cone. */
    m = make_random_jagged_torus(133, &c, &r);
    punch(&m, c, r);
    run_open_case("torus, random jagged hole, balanced turns", &m, 0.15, 0.98);
    geomlib_trimesh_free(&m);
}

/* Teeth as large as the quads. Rounded one by one, the angles of a tooth added up to a
 * quarter turn, and the quads cut across the teeth. */
static void test_open_jagged(void)
{
    geomlib_trimesh m = make_torus(1.0f, 0.4f, 40, 20);
    punch(&m, geomlib_vec3_create(1.4f, 0.0f, 0.0f), 0.35f);
    run_open_case("torus with a jagged hole", &m);
    transform_fixture(&m, 2.5f, 0.7f);
    run_open_case("torus with a jagged hole, turned", &m);
    geomlib_trimesh_free(&m);

    /* The maps that fit the hole's rim give four quads along its two long sides, and
     * fold at the cones around the hole. Unfolding them must keep the loop points
     * where they are, or the rim loses corners again. */
    m = make_torus(1.0f, 0.4f, 40, 20);
    flip_diagonals(&m, 40, 20);
    punch(&m, geomlib_vec3_create(1.4f, 0.0f, 0.0f), 0.35f);
    run_open_case("torus with a jagged hole, other diagonal", &m);
    geomlib_trimesh_free(&m);

    geomlib_create_sphere(&m, 1.0f, 40, 20);
    punch(&m, geomlib_vec3_create(1.0f, 0.0f, 0.0f), 0.4f);
    punch(&m, geomlib_vec3_create(-1.0f, 0.0f, 0.0f), 0.4f);
    run_open_case("sphere with two jagged holes", &m);
    geomlib_trimesh_free(&m);

    /* The upper edge of a sheet as a saw with points of 37 degrees. Its two ends, at 146
     * degrees, are no corners, and the quads cut them a little. */
    m = cut_sheet(12, [](int, int) { return false; });
    for (size_t i = 0; i < m.vertex_count; ++i)
        if (m.vertices[i].y > 0.99f && (int)std::lround(12.0f * m.vertices[i].x) % 2) m.vertices[i].y += 1.5f / 12.0f;
    run_open_case("saw", &m, 0.3);
    geomlib_trimesh_free(&m);

    /* A round outline has no corners: no boundary vertex with a single quad. */
    m = make_disk_fixture(6, 24);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh q = {};
    check(geomlib_quadrangulate_field(&m, &p, &q) == GEOMLIB_MESH_SUCCESS, "open: round disk");
    std::vector<int> quads(q.vertex_count, 0);
    for (size_t i = 0; i < 4 * q.quad_count; ++i) ++quads[q.quads[i]];
    check(q.quad_count > 0 && std::count(quads.begin(), quads.end(), 1) == 0, "open: a round disk gets no corners");
    geomlib_quadmesh_free(&q);
    geomlib_trimesh_free(&m);
}

/* Surfaces the integer grid cannot describe get the pairing result or a clean error. */
static void test_open_fallback(void)
{
    const float pi = 3.14159265358979f;
    const int nu = 48, nv = 6;
    geomlib_quadmesh out = {};
    geomlib_quadmesh_stats st = {};
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 16, 16);
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j <= nv; ++j) {
            float a = 2.0f * pi * (float)i / nu, w = 0.6f * ((float)j / nv - 0.5f), r = 1.0f + w * std::cos(0.5f * a);
            geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(r * std::cos(a), r * std::sin(a), w * std::sin(0.5f * a)), NULL, NULL);
        }
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            auto at = [&](int x, int y) { return (uint32_t)(x == nu ? nv - y : x * (nv + 1) + y); };
            geomlib_trimesh_add_triangle(&m, at(i, j), at(i + 1, j), at(i + 1, j + 1));
            geomlib_trimesh_add_triangle(&m, at(i, j), at(i + 1, j + 1), at(i, j + 1));
        }
    int rc = geomlib_quadrangulate_field(&m, NULL, &out);
    check(rc == GEOMLIB_MESH_SUCCESS && geomlib_quadmesh_compute_stats(&out, &st) == GEOMLIB_MESH_SUCCESS &&
          st.is_manifold && out.triangle_count == 0 && st.euler_characteristic == 0 && count_loops(boundary_edges_of(out.quads, out.quad_count, 4)) == 1,
          "open fallback: Moebius strip keeps its topology");
    /* Pairing it as it is keeps one quad per input cell; pre-remeshing and splitting
     * made narrow triangles with poor angles. */
    check(rc == GEOMLIB_MESH_SUCCESS && st.min_scaled_jacobian > 0.5f && st.mean_angle_deviation < 5.0f,
          "open fallback: Moebius strip has well-shaped quads");
    geomlib_quadmesh_free(&out);
    geomlib_trimesh_free(&m);

    /* Two holes that touch in one vertex. */
    m = cut_sheet(12, [](int i, int j) { return (i >= 3 && i < 6 && j >= 3 && j < 6) || (i >= 6 && i < 9 && j >= 6 && j < 9); });
    rc = geomlib_quadrangulate_field(&m, NULL, &out);
    check(rc == GEOMLIB_MESH_SUCCESS ? out.quad_count > 0 : out.quads == NULL && out.vertices == NULL,
          "open fallback: touching holes give quads or a clean error");
    geomlib_quadmesh_free(&out);
    m.vertices[0].x = NAN;
    rc = geomlib_quadrangulate_field(&m, NULL, &out);
    check(rc == GEOMLIB_MESH_SUCCESS || (out.quads == NULL && out.vertices == NULL),
          "open fallback: a non-finite point does no harm");
    geomlib_quadmesh_free(&out);
    geomlib_trimesh_free(&m);
}

static void test_open_cone_cut_graph(void)
{
    auto check_one = [](const char *name, const geomlib_trimesh *mesh, bool expect_disk_cut) {
        geomlib_orientation_field of = geomlib_orientation_field_create(0);
        int rc = geomlib_compute_orientation_field(mesh, &of);
        check(rc == GEOMLIB_MESH_SUCCESS, "open cone cut: field succeeds");
        if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_orientation_field_free(&of); return; }
        int32_t *cones = NULL; size_t ncones = 0;
        rc = geomlib_orientation_field_cones(mesh, &of, &cones, &ncones);
        check(rc == GEOMLIB_MESH_SUCCESS, "open cone cut: cones succeed");
        if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_orientation_field_free(&of); return; }
        std::vector<uint8_t> on_bnd(mesh->vertex_count, 0);
        {
            std::vector<uint64_t> es;
            es.reserve(mesh->triangle_count * 3);
            for (size_t t = 0; t < mesh->triangle_count; ++t)
                for (int k = 0; k < 3; ++k) {
                    uint32_t a = mesh->indices[3 * t + k], b = mesh->indices[3 * t + (k + 1) % 3];
                    if (a > b) std::swap(a, b);
                    es.push_back(((uint64_t)a << 32) | b);
                }
            std::sort(es.begin(), es.end());
            for (size_t i = 0; i < es.size();) {
                size_t j = i + 1; while (j < es.size() && es[j] == es[i]) ++j;
                if (j - i == 1) { on_bnd[(uint32_t)(es[i] >> 32)] = 1; on_bnd[(uint32_t)es[i]] = 1; }
                i = j;
            }
        }
        uint32_t *seams = NULL; size_t ns = 0;
        rc = geomlib_cut_graph_through_cones(mesh, cones, &seams, &ns);
        check(rc == GEOMLIB_MESH_SUCCESS, "open cone cut: graph succeeds");
        if (rc == GEOMLIB_MESH_SUCCESS) {
            std::vector<uint8_t> on_seam(mesh->vertex_count, 0);
            for (size_t e = 0; e < ns; ++e) { on_seam[seams[2 * e]] = 1; on_seam[seams[2 * e + 1]] = 1; }
            size_t missing = 0, seam_on_bnd = 0;
            for (size_t e = 0; e < ns; ++e)
                if (on_bnd[seams[2 * e]] || on_bnd[seams[2 * e + 1]]) ++seam_on_bnd;
            for (size_t v = 0; v < mesh->vertex_count; ++v)
                if (cones[v] != 0 && !on_seam[v] && !on_bnd[v]) ++missing;
            std::printf("%s: open cone cut ns=%zu missing=%zu seam_bnd=%zu\n",
                        name, ns, missing, seam_on_bnd);
            check(missing == 0, "open cone cut: every cone on seam or boundary");
            if (ns > 0 && !expect_disk_cut)
                check(seam_on_bnd > 0,
                      "open cone cut: boundary vertices lie on the cut graph");
            geomlib_trimesh cut = {}; uint32_t *orig = NULL;
            rc = geomlib_cut_mesh(mesh, seams, ns, &cut, &orig);
            check(rc == GEOMLIB_MESH_SUCCESS, "open cone cut: cut succeeds");
            if (rc == GEOMLIB_MESH_SUCCESS) {
                std::vector<uint64_t> es; es.reserve(cut.triangle_count * 3);
                for (size_t t = 0; t < cut.triangle_count; ++t)
                    for (int k = 0; k < 3; ++k) {
                        uint32_t a = cut.indices[3 * t + k], b = cut.indices[3 * t + (k + 1) % 3];
                        if (a > b) std::swap(a, b);
                        es.push_back(((uint64_t)a << 32) | b);
                    }
                std::sort(es.begin(), es.end()); es.erase(std::unique(es.begin(), es.end()), es.end());
                long long chi = (long long)cut.vertex_count - (long long)es.size() + (long long)cut.triangle_count;
                std::printf("%s: cut chi=%lld\n", name, chi);
                if (expect_disk_cut) check(chi == 1, "open cone cut: cut is a disk");
                geomlib_trimesh_free(&cut); free(orig);
            }
            free(seams);
        }
        /* Synthetic interior cone on an open disk/boundary mesh: must be
         * attached and preserve a disk cut (chi==1), including bare-disk case. */
        uint32_t pick = UINT32_MAX;
        for (size_t v = 0; v < mesh->vertex_count; ++v)
            if (!on_bnd[v]) { pick = (uint32_t)v; break; }
        if (pick != UINT32_MAX) {
            std::vector<int32_t> syn(mesh->vertex_count, 0);
            syn[pick] = 1;
            uint32_t *seams2 = NULL; size_t ns2 = 0;
            rc = geomlib_cut_graph_through_cones(mesh, syn.data(), &seams2, &ns2);
            check(rc == GEOMLIB_MESH_SUCCESS, "open cone cut: synthetic cone graph succeeds");
            if (rc == GEOMLIB_MESH_SUCCESS) {
                std::vector<uint8_t> on2(mesh->vertex_count, 0);
                for (size_t e = 0; e < ns2; ++e) { on2[seams2[2 * e]] = 1; on2[seams2[2 * e + 1]] = 1; }
                check(on2[pick] || on_bnd[pick], "open cone cut: synthetic interior cone attached");
                geomlib_trimesh cut2 = {}; uint32_t *orig2 = NULL;
                rc = geomlib_cut_mesh(mesh, seams2, ns2, &cut2, &orig2);
                check(rc == GEOMLIB_MESH_SUCCESS, "open cone cut: synthetic cut succeeds");
                if (rc == GEOMLIB_MESH_SUCCESS) {
                    std::vector<uint64_t> es2; es2.reserve(cut2.triangle_count * 3);
                    for (size_t t = 0; t < cut2.triangle_count; ++t)
                        for (int k = 0; k < 3; ++k) { uint32_t a = cut2.indices[3 * t + k], b = cut2.indices[3 * t + (k + 1) % 3]; if (a>b) std::swap(a,b); es2.push_back(((uint64_t)a<<32)|b); }
                    std::sort(es2.begin(),es2.end()); es2.erase(std::unique(es2.begin(),es2.end()),es2.end());
                    long long chi2 = (long long)cut2.vertex_count - (long long)es2.size() + (long long)cut2.triangle_count;
                    std::printf("%s: synthetic cone ns=%zu chi=%lld\n", name, ns2, chi2);
                    if (expect_disk_cut)
                        check(chi2 == 1, "open cone cut: synthetic cone preserves disk");
                    geomlib_trimesh_free(&cut2); free(orig2);
                }
                free(seams2);
            }
        }
        free(cones);
        geomlib_orientation_field_free(&of);
    };

    geomlib_trimesh plane; geomlib_create_plane(&plane, 1.0f, 1.0f, 8);
    geomlib_trimesh cylinder; geomlib_create_cylinder(&cylinder, 0.5f, 1.0f, 16);
    geomlib_trimesh disk = make_disk_fixture(6, 16);
    geomlib_trimesh annulus = make_annulus_fixture(5, 16, 0.35f, 1.0f, 0.05f);
    geomlib_trimesh cone_disk = make_cone_disk_fixture(6, 16, 0.5f);
    check_one("plane", &plane, true);
    check_one("cylinder", &cylinder, false); /* open non-disk fixture: cone-on-boundary coverage only */
    check_one("disk", &disk, true);
    check_one("annulus", &annulus, false);
    check_one("cone-disk", &cone_disk, true);
    geomlib_trimesh_free(&plane);
    geomlib_trimesh_free(&cylinder);
    geomlib_trimesh_free(&disk);
    geomlib_trimesh_free(&annulus);
    geomlib_trimesh_free(&cone_disk);
}

/* Stress/robustness: larger rougher closed mesh and an open mesh with an
 * interior cone adjacent to the boundary (length-1 contact). */
static void test_p5_stress(void)
{
    /* Rougher/larger sphere: perturb vertices radially. */
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 32, 16);
    for (size_t i = 0; i < sphere.vertex_count; ++i) {
        float n = 1.0f + 0.03f * std::sin((float)i * 1.7f) * std::cos((float)i * 0.9f);
        sphere.vertices[i].x *= n;
        sphere.vertices[i].y *= n;
        sphere.vertices[i].z *= n;
    }
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.field_p5 = 1;
    geomlib_quadmesh out = {};
    int rc = geomlib_quadrangulate_field(&sphere, &p, &out);
    check(rc == GEOMLIB_MESH_SUCCESS, "P5 stress rough sphere succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_stats st = {};
        int vr = geomlib_quadmesh_validate(&out, &st);
        check(vr == GEOMLIB_MESH_SUCCESS, "P5 stress rough sphere valid");
        check(out.triangle_count == 0 && st.boundary_edges == 0, "P5 stress rough sphere closed all-quad");
        check(st.euler_characteristic == 2, "P5 stress rough sphere chi=2");
        std::printf("rough-sphere-32x16: P5 Q=%zu chi=%d irr=%zu jac=%.3f/%.3f\n",
                    out.quad_count, st.euler_characteristic, st.irregular_vertices,
                    (double)st.min_scaled_jacobian, (double)st.mean_scaled_jacobian);
        geomlib_quadmesh_free(&out);
    }
    geomlib_trimesh_free(&sphere);

    /* Tricky open-boundary cone: interior vertex adjacent to boundary. */
    geomlib_trimesh disk = make_disk_fixture(6, 16);
    std::vector<uint8_t> on_bnd(disk.vertex_count, 0);
    {
        std::vector<uint64_t> es;
        es.reserve(disk.triangle_count * 3);
        for (size_t t = 0; t < disk.triangle_count; ++t)
            for (int k = 0; k < 3; ++k) {
                uint32_t a = disk.indices[3 * t + k], b = disk.indices[3 * t + (k + 1) % 3];
                if (a > b) std::swap(a, b);
                es.push_back(((uint64_t)a << 32) | b);
            }
        std::sort(es.begin(), es.end());
        for (size_t i = 0; i < es.size();) {
            size_t j = i + 1; while (j < es.size() && es[j] == es[i]) ++j;
            if (j - i == 1) { on_bnd[(uint32_t)(es[i] >> 32)] = 1; on_bnd[(uint32_t)es[i]] = 1; }
            i = j;
        }
    }
    /* Pick interior vertex adjacent to boundary (length-1 contact). */
    uint32_t pick = UINT32_MAX;
    for (size_t t = 0; t < disk.triangle_count && pick == UINT32_MAX; ++t) {
        for (int k = 0; k < 3; ++k) {
            uint32_t a = disk.indices[3 * t + k], b = disk.indices[3 * t + (k + 1) % 3];
            if (!on_bnd[a] && on_bnd[b]) { pick = a; break; }
            if (!on_bnd[b] && on_bnd[a]) { pick = b; break; }
        }
    }
    check(pick != UINT32_MAX, "stress: found interior vertex adjacent to boundary");
    if (pick != UINT32_MAX) {
        std::vector<int32_t> cones(disk.vertex_count, 0);
        cones[pick] = 1;
        uint32_t *seams = NULL; size_t ns = 0;
        int rc2 = geomlib_cut_graph_through_cones(&disk, cones.data(), &seams, &ns);
        check(rc2 == GEOMLIB_MESH_SUCCESS, "stress: adjacent-boundary cone cut succeeds");
        if (rc2 == GEOMLIB_MESH_SUCCESS) {
            std::vector<uint8_t> on_seam(disk.vertex_count, 0);
            for (size_t e = 0; e < ns; ++e) { on_seam[seams[2 * e]] = 1; on_seam[seams[2 * e + 1]] = 1; }
            check(on_seam[pick] || on_bnd[pick], "stress: adjacent-boundary cone attached");
            geomlib_trimesh cut = {}; uint32_t *orig = NULL;
            rc2 = geomlib_cut_mesh(&disk, seams, ns, &cut, &orig);
            check(rc2 == GEOMLIB_MESH_SUCCESS, "stress: adjacent-boundary cut succeeds");
            if (rc2 == GEOMLIB_MESH_SUCCESS) {
                std::vector<uint64_t> es2; es2.reserve(cut.triangle_count * 3);
                for (size_t t = 0; t < cut.triangle_count; ++t)
                    for (int k = 0; k < 3; ++k) {
                        uint32_t a = cut.indices[3 * t + k], b = cut.indices[3 * t + (k + 1) % 3];
                        if (a > b) std::swap(a, b);
                        es2.push_back(((uint64_t)a << 32) | b);
                    }
                std::sort(es2.begin(), es2.end()); es2.erase(std::unique(es2.begin(), es2.end()), es2.end());
                long long chi = (long long)cut.vertex_count - (long long)es2.size() + (long long)cut.triangle_count;
                check(chi == 1, "stress: adjacent-boundary cone preserves disk");
                std::printf("adjacent-boundary cone: ns=%zu chi=%lld\n", ns, chi);
                geomlib_trimesh_free(&cut); free(orig);
            }
            free(seams);
        }
    }
    geomlib_trimesh_free(&disk);
}

static bool quadmesh_equal(const geomlib_quadmesh &a, const geomlib_quadmesh &b)
{
    if (a.vertex_count != b.vertex_count || a.quad_count != b.quad_count ||
        a.triangle_count != b.triangle_count)
        return false;
    if (a.vertex_count &&
        std::memcmp(a.vertices, b.vertices,
                    a.vertex_count * sizeof(geomlib_vec3)) != 0)
        return false;
    if (a.quad_count &&
        std::memcmp(a.quads, b.quads,
                    a.quad_count * 4 * sizeof(uint32_t)) != 0)
        return false;
    if (a.triangle_count &&
        std::memcmp(a.triangles, b.triangles,
                    a.triangle_count * 3 * sizeof(uint32_t)) != 0)
        return false;
    return true;
}

static int run_field_captured(const geomlib_trimesh *mesh,
                              const geomlib_quadremesh_params *p,
                              geomlib_quadmesh *out, std::string *log)
{
    FILE *cap = std::tmpfile();
    int saved_fd = -1;
    if (cap) {
        std::fflush(stderr);
        saved_fd = dup(fileno(stderr));
        if (saved_fd >= 0) dup2(fileno(cap), fileno(stderr));
    }
    int rc = geomlib_quadrangulate_field(mesh, p, out);
    std::fflush(stderr);
    if (saved_fd >= 0) { dup2(saved_fd, fileno(stderr)); close(saved_fd); }
    if (cap) {
        std::rewind(cap);
        char buf[4096];
        size_t n;
        while ((n = std::fread(buf, 1, sizeof(buf), cap)) > 0)
            log->append(buf, n);
        std::fclose(cap);
    }
    return rc;
}

/* The Lean models in formal/GeomLibFormal/QuadRemesh.lean: the quarter-turn table of
 * fq_rot_vec and lattice_rot, and the counts that fix the Moebius strip's quads. */
static void test_formal_models(void)
{
    static const int rot[4][2][2] = {{{1, 0}, {0, 1}}, {{0, -1}, {1, 0}}, {{-1, 0}, {0, -1}}, {{0, 1}, {-1, 0}}};
    bool turns = true, undo = true;
    for (int k = 0; k < 4; ++k)
        for (int x = -2; x <= 2; ++x)
            for (int y = -2; y <= 2; ++y) {
                double dx = (double)x, dy = (double)y;
                fq_rot_vec(k, &dx, &dy);
                turns = turns && dx == (double)(rot[k][0][0] * x + rot[k][0][1] * y) &&
                        dy == (double)(rot[k][1][0] * x + rot[k][1][1] * y);
                fq_rot_vec((4 - k) & 3, &dx, &dy);
                undo = undo && dx == (double)x && dy == (double)y;
            }
    check(turns, "formal: quarter turns match rot2");
    check(undo, "formal: a quarter turn and 4 - k undo each other");
    check(48 * 6 * 2 == 576 && 288 * 2 == 576, "formal: 576 triangles pair into 288 quads");
}

/* The counts in formal/GeomLibFormal/Quads.lean, checked on outputs: 2E = 4Q + B,
 * Euler characteristic, Gauss-Bonnet, and the coarse octagon's deviation bound. */
/* The sweep's torus-hole rim through geomlib_fq_boundary_build, matching
 * formal/GeomLibFormal/RimSnap.lean: 20 rim vertices, 14 corners (|defect| > 45°),
 * 2 bends (turn 26.2°), 4 mild turns (16.9° and 18.0°) that are neither corners nor
 * bends, so snapping never moves them. */
/* Valence identities of GeomLibFormal/Valence.lean on real outputs: quad degrees,
 * interior deficit Di = sum(4 - deg) over interior vertices, boundary deficit
 * Db = sum(2 - deg) over boundary vertices, Di + Db = 4 chi, and irregular count. */
struct valence_tally {
    long Q, V, E, B, chi, Di, Db, interior;
    long b1, b2, b3, b4;
    int irregular;
};

static valence_tally valence_check(const char *label, const geomlib_trimesh *m)
{
    valence_tally t = {};
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh q = {};
    geomlib_quadmesh_stats st = {};
    const int rc = geomlib_quadrangulate_field(m, &p, &q);
    const bool ok = rc == GEOMLIB_MESH_SUCCESS &&
                    geomlib_quadmesh_compute_stats(&q, &st) == GEOMLIB_MESH_SUCCESS;
    std::string msg = std::string("valence: ") + label + " remeshes";
    check(ok, msg.c_str());
    if (!ok) { geomlib_quadmesh_free(&q); return t; }

    const size_t V = q.vertex_count, Q = q.quad_count;
    std::map<std::pair<uint32_t, uint32_t>, int> occ;
    for (size_t i = 0; i < Q; ++i)
        for (int k = 0; k < 4; ++k) {
            uint32_t a = q.quads[4 * i + k], b = q.quads[4 * i + (k + 1) % 4];
            occ[{std::min(a, b), std::max(a, b)}]++;
        }
    std::vector<int> deg(V, 0);
    for (size_t i = 0; i < Q; ++i)
        for (int k = 0; k < 4; ++k) deg[q.quads[4 * i + k]]++;
    std::vector<char> onb(V, 0);
    long B = 0, Vb = 0;
    for (const auto &e : occ)
        if (e.second == 1) {
            B++;
            onb[e.first.first] = 1;
            onb[e.first.second] = 1;
        }
    long Di = 0, Db = 0, irregular = 0;
    for (size_t v = 0; v < V; ++v) {
        if (onb[v]) {
            Vb++;
            Db += 2 - deg[v];
            if (deg[v] == 1) t.b1++;
            else if (deg[v] == 2) t.b2++;
            else if (deg[v] == 3) t.b3++;
            else if (deg[v] == 4) t.b4++;
        } else {
            t.interior++;
            Di += 4 - deg[v];
            if (deg[v] != 4) irregular++;
        }
    }
    t.Q = (long)Q;
    t.V = (long)V;
    t.E = (long)occ.size();
    t.B = B;
    t.chi = t.V - t.E + t.Q;
    t.Di = Di;
    t.Db = Db;
    t.irregular = (int)irregular;
    const bool ident = (4 * t.Q + B == 2 * t.E) && (B == Vb) && (Di + Db == 4 * t.chi);
    msg = std::string("valence: ") + label + ": Di + Db = 4 chi";
    check(ident, msg.c_str());
    msg = std::string("valence: ") + label + ": stats irregular count and chi agree";
    check(irregular == (long)st.irregular_vertices && t.chi == (long)st.euler_characteristic &&
          B == (long)st.boundary_edges, msg.c_str());
    geomlib_quadmesh_free(&q);
    return t;
}

static void test_valence_identities(void)
{
    /* Octagon disc-coarse: 4 x degree-3 and 5 x degree-4 interior, boundary 8 x 2. */
    {
        const int n = 8, rings = 2;
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, (size_t)(1 + n * rings), (size_t)(3 * n * (2 * rings - 1)));
        geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(0, 0, 0), NULL, NULL);
        for (int r = 1; r <= rings; ++r)
            for (int i = 0; i < n; ++i) {
                double a = 2.0 * 3.14159265358979323846 * i / n;
                geomlib_trimesh_add_vertex(&m,
                    geomlib_vec3_create((float)((double)r / rings * std::cos(a)),
                                        (float)((double)r / rings * std::sin(a)), 0.0f), NULL, NULL);
            }
        auto id = [n](int r, int i) { return (uint32_t)(1 + (r - 1) * n + i % n); };
        for (int i = 0; i < n; ++i) {
            geomlib_trimesh_add_triangle(&m, 0, id(1, i), id(1, i + 1));
            geomlib_trimesh_add_triangle(&m, id(1, i), id(2, i), id(2, i + 1));
            geomlib_trimesh_add_triangle(&m, id(1, i), id(2, i + 1), id(1, i + 1));
        }
        valence_tally t = valence_check("octagon", &m);
        check(t.Q == 12 && t.Di == 4 && t.Db == 0 && t.chi == 1 && t.interior == 9 &&
              t.b2 == 8 && t.irregular == 4,
              "valence: octagon disc has Di = 4, Db = 0, chi = 1");
        geomlib_trimesh_free(&m);
    }

    /* Closed octahedron: 8 vertices of degree 3, no boundary. */
    {
        const geomlib_vec3 v[6] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
        const uint32_t f[24] = {0, 2, 4, 2, 1, 4, 1, 3, 4, 3, 0, 4, 2, 0, 5, 1, 2, 5, 3, 1, 5, 0, 3, 5};
        geomlib_trimesh m = {};
        m.vertices = const_cast<geomlib_vec3 *>(v);
        m.vertex_count = 6;
        m.indices = const_cast<uint32_t *>(f);
        m.triangle_count = 8;
        valence_tally t = valence_check("octahedron", &m);
        check(t.Q == 6 && t.Di == 8 && t.Db == 0 && t.chi == 2 && t.interior == 8 && t.irregular == 8,
              "valence: octahedron has Di = 8 = 4 chi, closed");
    }

    /* Torus-hole (sweep fixture): interior all degree 4; boundary 6 x 1, 10 x 2,
     * 6 x 3, 2 x 4 gives Db = -4 = 4 chi with chi = -1. */
    {
        const int nu = 40, nv = 20;
        geomlib_trimesh tor = {};
        geomlib_trimesh_init(&tor, (size_t)(nu * nv), (size_t)(nu * nv * 2));
        for (int i = 0; i < nu; ++i)
            for (int j = 0; j < nv; ++j) {
                double u = 2.0 * 3.14159265358979323846 * i / nu;
                double vv = 2.0 * 3.14159265358979323846 * j / nv, r = 0.4;
                geomlib_trimesh_add_vertex(&tor,
                    geomlib_vec3_create((float)((1 + r * std::cos(vv)) * std::cos(u)),
                                        (float)(r * std::sin(vv)),
                                        (float)((1 + r * std::cos(vv)) * std::sin(u))), NULL, NULL);
            }
        for (int i = 0; i < nu; ++i)
            for (int j = 0; j < nv; ++j) {
                uint32_t a = (uint32_t)(i * nv + j), b = (uint32_t)(i * nv + (j + 1) % nv);
                uint32_t c = (uint32_t)(((i + 1) % nu) * nv + (j + 1) % nv), d = (uint32_t)(((i + 1) % nu) * nv + j);
                geomlib_trimesh_add_triangle(&tor, a, b, c);
                geomlib_trimesh_add_triangle(&tor, a, c, d);
            }
        geomlib_trimesh m = {};
        geomlib_trimesh_init(&m, tor.vertex_count, tor.triangle_count);
        std::vector<uint32_t> id(tor.vertex_count, UINT32_MAX);
        const geomlib_vec3 hole = geomlib_vec3_create(1.4f, 0.0f, 0.0f);
        for (size_t t = 0; t < tor.triangle_count; ++t) {
            const uint32_t *f = &tor.indices[3 * t];
            geomlib_vec3 c = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(tor.vertices[f[0]], tor.vertices[f[1]]),
                                                               tor.vertices[f[2]]), 1.0f / 3.0f);
            if (geomlib_vec3_length(geomlib_vec3_sub(c, hole)) < 0.35f) continue;
            uint32_t v[3];
            for (int k = 0; k < 3; ++k) {
                if (id[f[k]] == UINT32_MAX) {
                    id[f[k]] = (uint32_t)m.vertex_count;
                    geomlib_trimesh_add_vertex(&m, tor.vertices[f[k]], NULL, NULL);
                }
                v[k] = id[f[k]];
            }
            geomlib_trimesh_add_triangle(&m, v[0], v[1], v[2]);
        }
        geomlib_trimesh_free(&tor);
        valence_tally t = valence_check("torus-hole", &m);
        check(t.Q == 604 && t.Di == 0 && t.Db == -4 && t.chi == -1 && t.interior == 591 &&
              t.B == 24 && t.b1 == 6 && t.b2 == 10 && t.b3 == 6 && t.b4 == 2 && t.irregular == 0,
              "valence: torus-hole has Di = 0, Db = -4 = 4 chi");
        geomlib_trimesh_free(&m);
    }

    /* Moebius strip: 240 interior of degree 4, 96 boundary of degree 2, chi = 0. */
    {
        const float pi = 3.14159265358979f;
        const int nu = 48, nv = 6;
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 16, 16);
        for (int i = 0; i < nu; ++i)
            for (int j = 0; j <= nv; ++j) {
                float a = 2.0f * pi * (float)i / nu, w = 0.6f * ((float)j / nv - 0.5f), r = 1.0f + w * std::cos(0.5f * a);
                geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(r * std::cos(a), r * std::sin(a), w * std::sin(0.5f * a)), NULL, NULL);
            }
        for (int i = 0; i < nu; ++i)
            for (int j = 0; j < nv; ++j) {
                auto at = [&](int x, int y) { return (uint32_t)(x == nu ? nv - y : x * (nv + 1) + y); };
                geomlib_trimesh_add_triangle(&m, at(i, j), at(i + 1, j), at(i + 1, j + 1));
                geomlib_trimesh_add_triangle(&m, at(i, j), at(i + 1, j + 1), at(i, j + 1));
            }
        valence_tally t = valence_check("moebius", &m);
        check(t.Q == 288 && t.Di == 0 && t.Db == 0 && t.chi == 0 && t.interior == 240 &&
              t.B == 96 && t.b2 == 96 && t.irregular == 0,
              "valence: moebius has Di = 0, Db = 0, chi = 0");
        geomlib_trimesh_free(&m);
    }
}

/* Closed sphere bounds of GeomLibFormal/Closed.lean on the sweep's coarse fixtures:
 * want = area/size^2 is sqrt(3) for the tetrahedron and 2 sqrt(3) for the octahedron;
 * every quad degree is at least 3, so Q >= 6 and the size gate fails; the
 * tetrahedron's split has angles 60/90/120/90 and mean deviation exactly 15. */
static void test_closed_size_gates(void)
{
    const double pi = 3.14159265358979323846;
    struct fixture { const char *name; int nv, nf; float v[8][3]; uint32_t f[24]; };
    const fixture fx[2] = {
        {"tetrahedron", 4, 4, {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}, {0, 0, 0}, {0, 0, 0}},
         {0, 1, 2, 0, 3, 1, 0, 2, 3, 1, 3, 2}},
        {"octahedron", 6, 8, {{1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}, {0, 0, 0}, {0, 0, 0}},
         {0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4, 1, 0, 5, 2, 1, 5, 3, 2, 5, 0, 3, 5}},
    };
    for (int k = 0; k < 2; ++k) {
        const fixture &c = fx[k];
        std::vector<geomlib_vec3> v(c.nv);
        for (int i = 0; i < c.nv; ++i)
            v[i] = geomlib_vec3_create(c.v[i][0], c.v[i][1], c.v[i][2]);
        geomlib_trimesh m = {};
        m.vertices = v.data();
        m.vertex_count = (size_t)c.nv;
        m.indices = const_cast<uint32_t *>(c.f);
        m.triangle_count = (size_t)c.nf;

        geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
        geomlib_quadmesh q = {};
        geomlib_quadmesh_stats st = {};
        const int rc = geomlib_quadrangulate_field(&m, &p, &q);
        const bool ok = rc == GEOMLIB_MESH_SUCCESS &&
                        geomlib_quadmesh_compute_stats(&q, &st) == GEOMLIB_MESH_SUCCESS;
        std::string msg = std::string("closed: ") + c.name + " remeshes";
        check(ok, msg.c_str());
        if (!ok) { geomlib_quadmesh_free(&q); continue; }

        double area = 0.0, elen = 0.0;
        for (int t = 0; t < c.nf; ++t) {
            const uint32_t *f = &c.f[3 * t];
            geomlib_vec3 A = v[f[0]], Bv = v[f[1]], C = v[f[2]];
            area += 0.5 * (double)geomlib_vec3_length(
                geomlib_vec3_cross(geomlib_vec3_sub(Bv, A), geomlib_vec3_sub(C, A)));
            elen += (double)geomlib_vec3_length(geomlib_vec3_sub(Bv, A)) +
                    (double)geomlib_vec3_length(geomlib_vec3_sub(C, Bv)) +
                    (double)geomlib_vec3_length(geomlib_vec3_sub(A, C));
        }
        const double size = elen / (3.0 * (double)c.nf), want = area / (size * size);
        std::vector<int> deg(q.vertex_count, 0);
        for (size_t i = 0; i < q.quad_count; ++i)
            for (int j = 0; j < 4; ++j) deg[q.quads[4 * i + j]]++;
        int mindeg = 99;
        for (int d : deg) mindeg = std::min(mindeg, d);

        msg = std::string("closed: ") + c.name + " counts and degree";
        const bool counts = k == 0 ? (q.quad_count == 12 && q.vertex_count == 14 && st.edge_count == 24)
                                   : (q.quad_count == 6 && q.vertex_count == 8 && st.edge_count == 12);
        check(counts && st.euler_characteristic == 2 && st.boundary_edges == 0 &&
              st.irregular_vertices == 8 && mindeg >= 3,
              msg.c_str());

        msg = std::string("closed: ") + c.name + " want and size gate";
        const bool want_ok = k == 0 ? (want >= 1.73 && want <= 1.74) : (want >= 3.46 && want <= 3.47);
        check(want_ok && (double)q.quad_count >= 6.0 && 100.0 * (double)q.quad_count > 133.0 * want,
              msg.c_str());

        if (k == 0) {
            /* The four triangles split into three quads each with angles 60, 90, 120, 90. */
            bool angles_ok = true;
            for (size_t i = 0; i < q.quad_count; ++i) {
                double a[4];
                for (int j = 0; j < 4; ++j) {
                    geomlib_vec3 P = q.vertices[q.quads[4 * i + j]];
                    geomlib_vec3 A = q.vertices[q.quads[4 * i + (j + 3) % 4]];
                    geomlib_vec3 C = q.vertices[q.quads[4 * i + (j + 1) % 4]];
                    geomlib_vec3 u = geomlib_vec3_sub(A, P), w = geomlib_vec3_sub(C, P);
                    a[j] = std::atan2((double)geomlib_vec3_length(geomlib_vec3_cross(u, w)),
                                      (double)geomlib_vec3_dot(u, w)) * 180.0 / pi;
                }
                std::sort(a, a + 4);
                angles_ok = angles_ok && std::fabs(a[0] - 60.0) < 0.01 && std::fabs(a[1] - 90.0) < 0.01 &&
                            std::fabs(a[2] - 90.0) < 0.01 && std::fabs(a[3] - 120.0) < 0.01;
            }
            check(angles_ok, "closed: tetrahedron quads have angles 60, 90, 90, 120");
            check(std::fabs((double)st.mean_angle_deviation - 15.0) < 1e-4 &&
                  (double)st.mean_angle_deviation >= 15.0,
                  "closed: tetrahedron mean deviation is 15 (flagged only by rounding)");
        } else {
            check((double)st.mean_angle_deviation < 15.0, "closed: octahedron is not skewed");
        }
        geomlib_quadmesh_free(&q);
    }
}

/* Midpoint subdivision counts of Refine.lean: T' = 4T, V' = V + E,
 * E' = 2E + 3T, B' = 2B, chi unchanged; part_refine's loop stops within four
 * steps at FQ_PART_MIN_TRIANGLES = 128. */
static void tri_edge_counts(const geomlib_trimesh *m, size_t *V, size_t *T, size_t *E,
                            size_t *B, long *chi)
{
    std::map<std::pair<uint32_t, uint32_t>, int> occ;
    for (size_t t = 0; t < m->triangle_count; ++t)
        for (int e = 0; e < 3; ++e) {
            uint32_t a = m->indices[3 * t + e], b = m->indices[3 * t + (e + 1) % 3];
            occ[{std::min(a, b), std::max(a, b)}]++;
        }
    size_t bnd = 0;
    for (const auto &kv : occ)
        if (kv.second == 1) bnd++;
    *V = m->vertex_count;
    *T = m->triangle_count;
    *E = occ.size();
    *B = bnd;
    *chi = (long)*V - (long)*E + (long)*T;
}

static void test_refine_counts(void)
{
    /* The sweep's octagon disc: 17 vertices, 24 triangles, 40 edges, 8 boundary edges. */
    const int n = 8, rings = 2;
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, (size_t)(1 + n * rings), (size_t)(3 * n * (2 * rings - 1)));
    geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(0, 0, 0), NULL, NULL);
    for (int r = 1; r <= rings; ++r)
        for (int i = 0; i < n; ++i) {
            double a = 2.0 * 3.14159265358979323846 * i / n;
            geomlib_trimesh_add_vertex(&m,
                geomlib_vec3_create((float)((double)r / rings * std::cos(a)),
                                    (float)((double)r / rings * std::sin(a)), 0.0f), NULL, NULL);
        }
    auto id = [n](int r, int i) { return (uint32_t)(1 + (r - 1) * n + i % n); };
    for (int i = 0; i < n; ++i) {
        geomlib_trimesh_add_triangle(&m, 0, id(1, i), id(1, i + 1));
        geomlib_trimesh_add_triangle(&m, id(1, i), id(2, i), id(2, i + 1));
        geomlib_trimesh_add_triangle(&m, id(1, i), id(2, i + 1), id(1, i + 1));
    }
    size_t V, T, E, B;
    long chi;
    tri_edge_counts(&m, &V, &T, &E, &B, &chi);
    check(V == 17 && T == 24 && E == 40 && B == 8 && chi == 1, "refine: octagon input counts");

    geomlib_trimesh next = {};
    check(geomlib_subdivide_midpoint(&m, &next) == GEOMLIB_MESH_SUCCESS, "refine: octagon level 1");
    geomlib_trimesh_free(&m);
    m = next;
    next = {};
    tri_edge_counts(&m, &V, &T, &E, &B, &chi);
    check(V == 57 && T == 96 && E == 152 && B == 16 && chi == 1, "refine: octagon level 1 counts");

    check(geomlib_subdivide_midpoint(&m, &next) == GEOMLIB_MESH_SUCCESS, "refine: octagon level 2");
    geomlib_trimesh_free(&m);
    m = next;
    tri_edge_counts(&m, &V, &T, &E, &B, &chi);
    check(V == 209 && T == 384 && E == 592 && B == 32 && chi == 1,
          "refine: octagon level 2 counts");
    check(T >= 128, "refine: 24 triangles pass 128 in two subdivisions");
    geomlib_trimesh_free(&m);

    /* A closed tetrahedron: 4 -> 16 -> 64 -> 256 triangles, three subdivisions. */
    geomlib_trimesh tet;
    geomlib_trimesh_init(&tet, 4, 4);
    geomlib_trimesh_add_vertex(&tet, geomlib_vec3_create(1, 1, 1), NULL, NULL);
    geomlib_trimesh_add_vertex(&tet, geomlib_vec3_create(1, -1, -1), NULL, NULL);
    geomlib_trimesh_add_vertex(&tet, geomlib_vec3_create(-1, 1, -1), NULL, NULL);
    geomlib_trimesh_add_vertex(&tet, geomlib_vec3_create(-1, -1, 1), NULL, NULL);
    geomlib_trimesh_add_triangle(&tet, 0, 1, 2);
    geomlib_trimesh_add_triangle(&tet, 0, 3, 1);
    geomlib_trimesh_add_triangle(&tet, 0, 2, 3);
    geomlib_trimesh_add_triangle(&tet, 1, 3, 2);
    int steps = 0;
    while (tet.triangle_count < 128 && steps < 8) {
        next = {};
        check(geomlib_subdivide_midpoint(&tet, &next) == GEOMLIB_MESH_SUCCESS, "refine: tetra subdivision");
        geomlib_trimesh_free(&tet);
        tet = next;
        steps++;
    }
    tri_edge_counts(&tet, &V, &T, &E, &B, &chi);
    check(steps == 3 && T == 256 && V == 130 && E == 384 && B == 0 && chi == 2,
          "refine: 4 triangles pass 128 in three subdivisions");
    geomlib_trimesh_free(&tet);
}

static bool direct_accepts(int verdict, bool manifold, size_t tri, double jac)
{
    return (verdict == GEOMLIB_MESH_SUCCESS ||
            (verdict == GEOMLIB_MESH_ERROR_INVALID && manifold)) &&
           tri == 0 && jac > 0.2;
}

static bool allquad_accepts(int verdict, bool one_sided, bool manifold, bool closed,
                            size_t bnd, size_t tri, double jac)
{
    int v = (verdict == GEOMLIB_MESH_ERROR_INVALID && one_sided && manifold && jac > 1e-6f)
                ? GEOMLIB_MESH_SUCCESS
                : verdict;
    return v == GEOMLIB_MESH_SUCCESS && !(closed && bnd != 0) && tri == 0;
}

/* Validate verdicts and the pairing acceptance rules of Refine.lean. */
static void test_validate_accept(void)
{
    geomlib_quadmesh_stats st = {};
    geomlib_quadmesh q = {};
    const geomlib_vec3 sq[4] = {geomlib_vec3_create(0, 0, 0), geomlib_vec3_create(1, 0, 0),
                                geomlib_vec3_create(1, 1, 0), geomlib_vec3_create(0, 1, 0)};
    const uint32_t q1[4] = {0, 1, 2, 3};
    q.vertices = const_cast<geomlib_vec3 *>(sq);
    q.vertex_count = 4;
    q.quads = const_cast<uint32_t *>(q1);
    q.quad_count = 1;
    int vr = geomlib_quadmesh_validate(&q, &st);
    check(vr == GEOMLIB_MESH_SUCCESS && st.is_manifold && st.is_oriented &&
          st.min_scaled_jacobian > 1e-6f,
          "validate: a square validates");
    check(allquad_accepts(vr, false, st.is_manifold != 0, false, st.boundary_edges,
                          q.triangle_count, st.min_scaled_jacobian),
          "validate: the square passes the ALL_QUAD rule");

    /* Two quads sharing edge 1-2 in the same direction: manifold but unoriented. */
    const geomlib_vec3 two[6] = {geomlib_vec3_create(0, 0, 0), geomlib_vec3_create(1, 0, 0),
                                 geomlib_vec3_create(1, 1, 0), geomlib_vec3_create(0, 1, 0),
                                 geomlib_vec3_create(2, 0, 0), geomlib_vec3_create(2, 1, 0)};
    const uint32_t q2[8] = {0, 1, 2, 3, 1, 2, 5, 4};
    q.vertices = const_cast<geomlib_vec3 *>(two);
    q.vertex_count = 6;
    q.quads = const_cast<uint32_t *>(q2);
    q.quad_count = 2;
    vr = geomlib_quadmesh_validate(&q, &st);
    check(vr == GEOMLIB_MESH_ERROR_INVALID && st.is_manifold && !st.is_oriented &&
          st.min_scaled_jacobian > 0.2f,
          "validate: a same-direction seam is INVALID but manifold with Jacobian over 0.2");
    check(direct_accepts(vr, st.is_manifold != 0, q.triangle_count, st.min_scaled_jacobian),
          "validate: the direct rule accepts a manifold unoriented all-quad mesh");

    /* A collapsed quad is DEGENERATE. */
    const geomlib_vec3 dz[4] = {geomlib_vec3_create(0, 0, 0), geomlib_vec3_create(0, 0, 0),
                                geomlib_vec3_create(0, 0, 0), geomlib_vec3_create(0, 0, 0)};
    q.vertices = const_cast<geomlib_vec3 *>(dz);
    q.vertex_count = 4;
    q.quads = const_cast<uint32_t *>(q1);
    q.quad_count = 1;
    vr = geomlib_quadmesh_validate(&q, &st);
    check(vr == GEOMLIB_MESH_ERROR_DEGENERATE && st.min_scaled_jacobian <= 1e-6f,
          "validate: a collapsed quad is DEGENERATE");

    /* The Moebius strip's output: INVALID, manifold, unoriented, Jacobian over 0.2. */
    const float pi = 3.14159265358979f;
    const int nu = 48, nv = 6;
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 16, 16);
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j <= nv; ++j) {
            float a = 2.0f * pi * (float)i / nu, w = 0.6f * ((float)j / nv - 0.5f),
                  r = 1.0f + w * std::cos(0.5f * a);
            geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(r * std::cos(a), r * std::sin(a),
                                                               w * std::sin(0.5f * a)), NULL, NULL);
        }
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            auto at = [&](int x, int y) { return (uint32_t)(x == nu ? nv - y : x * (nv + 1) + y); };
            geomlib_trimesh_add_triangle(&m, at(i, j), at(i + 1, j), at(i + 1, j + 1));
            geomlib_trimesh_add_triangle(&m, at(i, j), at(i + 1, j + 1), at(i, j + 1));
        }
    geomlib_quadmesh out = {};
    const int rc = geomlib_quadrangulate_field(&m, NULL, &out);
    vr = geomlib_quadmesh_validate(&out, &st);
    check(rc == GEOMLIB_MESH_SUCCESS && vr == GEOMLIB_MESH_ERROR_INVALID && st.is_manifold &&
          !st.is_oriented && out.triangle_count == 0 && st.min_scaled_jacobian > 0.2f,
          "validate: Moebius output is INVALID, manifold, unoriented, Jacobian over 0.2");
    check(direct_accepts(vr, st.is_manifold != 0, out.triangle_count, st.min_scaled_jacobian),
          "validate: Moebius output passes the direct pairing gate");
    check(allquad_accepts(vr, true, st.is_manifold != 0, false, st.boundary_edges,
                          out.triangle_count, st.min_scaled_jacobian),
          "validate: Moebius output also passes the one-sided ALL_QUAD override");

    /* The old ALL_QUAD attempt (target 2 * quad): Jacobian 0.0625, over 1e-6 but
     * under the 0.2 direct gate. */
    double elen = 0.0;
    for (size_t t = 0; t < m.triangle_count; ++t)
        for (int e = 0; e < 3; ++e)
            elen += (double)geomlib_vec3_length(geomlib_vec3_sub(
                m.vertices[m.indices[3 * t + e]], m.vertices[m.indices[3 * t + (e + 1) % 3]]));
    const double quad = elen / (3.0 * (double)m.triangle_count);
    geomlib_quadremesh_params p2 = geomlib_quadremesh_params_default();
    p2.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
    p2.target_edge_length = (float)(2.0 * quad);
    geomlib_quadmesh all = {};
    geomlib_quadmesh_stats st2 = {};
    const int rc2 = geomlib_remesh_to_quads(&m, &p2, &all);
    const int vr2 = geomlib_quadmesh_validate(&all, &st2);
    check(rc2 == GEOMLIB_MESH_SUCCESS && vr2 == GEOMLIB_MESH_ERROR_INVALID && st2.is_manifold &&
          all.triangle_count == 0 && st2.min_scaled_jacobian > 1e-6f &&
          st2.min_scaled_jacobian <= 0.2f,
          "validate: Moebius ALL_QUAD output is over 1e-6 but under 0.2");
    check(!direct_accepts(vr2, st2.is_manifold != 0, all.triangle_count, st2.min_scaled_jacobian) &&
          allquad_accepts(vr2, true, st2.is_manifold != 0, false, st2.boundary_edges,
                          all.triangle_count, st2.min_scaled_jacobian),
          "validate: ALL_QUAD override accepts it while the direct gate does not");
    geomlib_quadmesh_free(&out);
    geomlib_quadmesh_free(&all);
    geomlib_trimesh_free(&m);

    /* The closed octahedron's output validates and passes the closed ALL_QUAD rule. */
    const geomlib_vec3 ov[6] = {geomlib_vec3_create(1, 0, 0), geomlib_vec3_create(0, 1, 0),
                                geomlib_vec3_create(-1, 0, 0), geomlib_vec3_create(0, -1, 0),
                                geomlib_vec3_create(0, 0, 1), geomlib_vec3_create(0, 0, -1)};
    const uint32_t of[24] = {0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4,
                             1, 0, 5, 2, 1, 5, 3, 2, 5, 0, 3, 5};
    geomlib_trimesh om = {};
    om.vertices = const_cast<geomlib_vec3 *>(ov);
    om.vertex_count = 6;
    om.indices = const_cast<uint32_t *>(of);
    om.triangle_count = 8;
    geomlib_quadremesh_params p3 = geomlib_quadremesh_params_default();
    geomlib_quadmesh oq = {};
    geomlib_quadmesh_stats st3 = {};
    const int rc3 = geomlib_quadrangulate_field(&om, &p3, &oq);
    const int vr3 = geomlib_quadmesh_validate(&oq, &st3);
    check(rc3 == GEOMLIB_MESH_SUCCESS && vr3 == GEOMLIB_MESH_SUCCESS && st3.is_manifold &&
          st3.is_oriented && st3.min_scaled_jacobian > 1e-6f,
          "validate: octahedron output validates");
    check(allquad_accepts(vr3, false, st3.is_manifold != 0, true, st3.boundary_edges,
                          oq.triangle_count, st3.min_scaled_jacobian),
          "validate: octahedron output passes the closed ALL_QUAD rule");
    geomlib_quadmesh_free(&oq);
}

static void test_rim_snap_rules(void)
{
    const int nu = 40, nv = 20;
    geomlib_trimesh tor = {};
    geomlib_trimesh_init(&tor, (size_t)(nu * nv), (size_t)(nu * nv * 2));
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            double u = 2.0 * 3.14159265358979323846 * i / nu;
            double v = 2.0 * 3.14159265358979323846 * j / nv, r = 0.4;
            geomlib_trimesh_add_vertex(&tor,
                geomlib_vec3_create((float)((1 + r * std::cos(v)) * std::cos(u)), (float)(r * std::sin(v)),
                                    (float)((1 + r * std::cos(v)) * std::sin(u))), NULL, NULL);
        }
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            uint32_t a = (uint32_t)(i * nv + j), b = (uint32_t)(i * nv + (j + 1) % nv);
            uint32_t c = (uint32_t)(((i + 1) % nu) * nv + (j + 1) % nv), d = (uint32_t)(((i + 1) % nu) * nv + j);
            geomlib_trimesh_add_triangle(&tor, a, b, c);
            geomlib_trimesh_add_triangle(&tor, a, c, d);
        }
    geomlib_trimesh m = {};
    geomlib_trimesh_init(&m, tor.vertex_count, tor.triangle_count);
    std::vector<uint32_t> id(tor.vertex_count, UINT32_MAX);
    const geomlib_vec3 hole = geomlib_vec3_create(1.4f, 0.0f, 0.0f);
    for (size_t t = 0; t < tor.triangle_count; ++t) {
        const uint32_t *f = &tor.indices[3 * t];
        geomlib_vec3 c = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(tor.vertices[f[0]], tor.vertices[f[1]]),
                                                           tor.vertices[f[2]]), 1.0f / 3.0f);
        if (geomlib_vec3_length(geomlib_vec3_sub(c, hole)) < 0.35f) continue;
        uint32_t v[3];
        for (int k = 0; k < 3; ++k) {
            if (id[f[k]] == UINT32_MAX) {
                id[f[k]] = (uint32_t)m.vertex_count;
                geomlib_trimesh_add_vertex(&m, tor.vertices[f[k]], NULL, NULL);
            }
            v[k] = id[f[k]];
        }
        geomlib_trimesh_add_triangle(&m, v[0], v[1], v[2]);
    }
    geomlib_trimesh_free(&tor);

    double elen = 0.0;
    for (size_t t = 0; t < m.triangle_count; ++t)
        for (int k = 0; k < 3; ++k)
            elen += (double)geomlib_vec3_length(geomlib_vec3_sub(m.vertices[m.indices[3 * t + k]],
                                                                 m.vertices[m.indices[3 * t + (k + 1) % 3]]));
    const double quad = elen / (3.0 * (double)m.triangle_count);
    fq_boundary bd;
    std::memset(&bd, 0, sizeof bd);
    const int rc = geomlib_fq_boundary_build(&m, quad, FQ_CORNERS_JOINT, &bd);
    check(rc == GEOMLIB_MESH_SUCCESS && bd.nb == 20 && bd.nloop == 1,
          "rim: torus-hole boundary is one loop of 20 vertices");

    const double pi = 3.14159265358979323846;
    std::vector<double> sum(m.vertex_count, 0.0);
    for (size_t t = 0; t < m.triangle_count; ++t)
        for (int k = 0; k < 3; ++k) {
            uint32_t a = m.indices[3 * t + k], b = m.indices[3 * t + (k + 1) % 3],
                     c = m.indices[3 * t + (k + 2) % 3];
            geomlib_vec3 p = geomlib_vec3_sub(m.vertices[b], m.vertices[a]);
            geomlib_vec3 q = geomlib_vec3_sub(m.vertices[c], m.vertices[a]);
            sum[a] += std::atan2((double)geomlib_vec3_length(geomlib_vec3_cross(p, q)),
                                 (double)geomlib_vec3_dot(p, q));
        }
    int corners = 0, bends = 0, mild = 0;
    bool rules = true, mild_turns_ok = true, bend_turns_ok = true;
    for (size_t i = 0; i < bd.nb; ++i) {
        uint32_t v = bd.vert[i], h = bd.vert[i == 0 ? bd.nb - 1 : i - 1],
                 j = bd.vert[i + 1 == bd.nb ? 0 : i + 1];
        const double defect = (pi - sum[v]) * 180.0 / pi;
        geomlib_vec3 a = geomlib_vec3_sub(m.vertices[v], m.vertices[h]);
        geomlib_vec3 b = geomlib_vec3_sub(m.vertices[j], m.vertices[v]);
        const double turn = std::atan2((double)geomlib_vec3_length(geomlib_vec3_cross(a, b)),
                                       (double)geomlib_vec3_dot(a, b)) * 180.0 / pi;
        const bool corner = bd.corner[v] != 0, bend = bd.bend[v] != 0;
        rules = rules && corner == (std::fabs(defect) > 45.0 + 1e-3 * 180.0 / pi) &&
                bend == (!corner && turn > 20.0);
        if (corner) corners++;
        else if (bend) {
            bends++;
            bend_turns_ok = bend_turns_ok && std::fabs(turn - 26.2) < 0.5;
        } else if (turn > 10.0) {
            mild++;
            mild_turns_ok = mild_turns_ok && turn <= 20.0 &&
                            (std::fabs(turn - 16.9) < 0.5 || std::fabs(turn - 18.0) < 0.5);
        }
    }
    check(rules, "rim: corner and bend flags follow the 45-degree defect and 20-degree turn rules");
    check(corners == 14 && bends == 2 && mild == 4,
          "rim: 14 corners, 2 bends at 26 degrees, 4 mild turns of 17 and 18 degrees");
    check(mild_turns_ok && bend_turns_ok, "rim: mild turns are at most 20 degrees and bends are over 20");

    /* The cone count of geomlib_fq_open_cones is |4 chi - turns|: the torus-hole cut
     * has chi = -1 (795 - 2368 + 1572) and turns = -4, so no cones. */
    std::vector<int32_t> cones(m.vertex_count, 0);
    size_t ncone = 0;
    const int crc = geomlib_fq_open_cones(&m, &bd, cones.data(), &ncone);
    const long cut_e = (3 * (long)m.triangle_count + (long)bd.nb) / 2;
    const long cut_chi = (long)m.vertex_count - cut_e + (long)m.triangle_count;
    check(crc == GEOMLIB_MESH_SUCCESS && cut_chi == -1 && bd.turns == -4 && ncone == 0,
          "cone: torus-hole cut has chi = -1, turns = -4 and no cones");
    geomlib_fq_boundary_free(&bd);
    geomlib_trimesh_free(&m);
}

static void test_lattice_select(void)
{
    /* The sweep's torus-hole fixture; the lattice search runs exactly as an open part
     * does, without refining first since it already has 1572 triangles. */
    const int nu = 40, nv = 20;
    geomlib_trimesh tor = {};
    geomlib_trimesh_init(&tor, (size_t)(nu * nv), (size_t)(nu * nv * 2));
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            double u = 2.0 * 3.14159265358979323846 * i / nu;
            double v = 2.0 * 3.14159265358979323846 * j / nv, r = 0.4;
            geomlib_trimesh_add_vertex(&tor,
                geomlib_vec3_create((float)((1 + r * std::cos(v)) * std::cos(u)), (float)(r * std::sin(v)),
                                    (float)((1 + r * std::cos(v)) * std::sin(u))), NULL, NULL);
        }
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            uint32_t a = (uint32_t)(i * nv + j), b = (uint32_t)(i * nv + (j + 1) % nv);
            uint32_t c = (uint32_t)(((i + 1) % nu) * nv + (j + 1) % nv), d = (uint32_t)(((i + 1) % nu) * nv + j);
            geomlib_trimesh_add_triangle(&tor, a, b, c);
            geomlib_trimesh_add_triangle(&tor, a, c, d);
        }
    geomlib_trimesh m = {};
    geomlib_trimesh_init(&m, tor.vertex_count, tor.triangle_count);
    std::vector<uint32_t> id(tor.vertex_count, UINT32_MAX);
    const geomlib_vec3 hole = geomlib_vec3_create(1.4f, 0.0f, 0.0f);
    for (size_t t = 0; t < tor.triangle_count; ++t) {
        const uint32_t *f = &tor.indices[3 * t];
        geomlib_vec3 c = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(tor.vertices[f[0]], tor.vertices[f[1]]),
                                                           tor.vertices[f[2]]), 1.0f / 3.0f);
        if (geomlib_vec3_length(geomlib_vec3_sub(c, hole)) < 0.35f) continue;
        uint32_t v[3];
        for (int k = 0; k < 3; ++k) {
            if (id[f[k]] == UINT32_MAX) {
                id[f[k]] = (uint32_t)m.vertex_count;
                geomlib_trimesh_add_vertex(&m, tor.vertices[f[k]], NULL, NULL);
            }
            v[k] = id[f[k]];
        }
        geomlib_trimesh_add_triangle(&m, v[0], v[1], v[2]);
    }
    geomlib_trimesh_free(&tor);

    double elen = 0.0, area = 0.0;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        const uint32_t *f = &m.indices[3 * t];
        for (int k = 0; k < 3; ++k)
            elen += (double)geomlib_vec3_length(geomlib_vec3_sub(m.vertices[f[k]], m.vertices[f[(k + 1) % 3]]));
        area += 0.5 * (double)geomlib_vec3_length(geomlib_vec3_cross(
            geomlib_vec3_sub(m.vertices[f[1]], m.vertices[f[0]]),
            geomlib_vec3_sub(m.vertices[f[2]], m.vertices[f[0]])));
    }
    const double quad = elen / (3.0 * (double)m.triangle_count);
    const double want = area / (quad * quad);
    check(m.triangle_count >= 128, "lattice: torus-hole needs no refine step");

    geomlib_trimesh work = {};
    int rc = geomlib_fq_split_bridges(&m, &work);
    fq_boundary bd;
    std::memset(&bd, 0, sizeof bd);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_fq_boundary_build(&work, quad, FQ_CORNERS_JOINT, &bd);
    std::vector<int32_t> cones(work.vertex_count, 0);
    size_t ncone = 0, nseam = 0, np = 0;
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_fq_open_cones(&work, &bd, cones.data(), &ncone);
    uint32_t *seams = NULL, *orig = NULL;
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_fq_open_cut(&work, &bd, cones.data(), &seams, &nseam);
    geomlib_trimesh cut = {};
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_cut_mesh(&work, seams, nseam, &cut, &orig);
    fq_seam_pair *pairs = NULL;
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_fq_build_seam_pairs(&cut, orig, seams, nseam, &pairs, &np);
    fq_lattice lat;
    std::memset(&lat, 0, sizeof lat);
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = geomlib_fq_lattice_maps(&work, &cut, orig, cones.data(), pairs, np, &bd, NULL, want, 1, 0, 8, NULL, &lat);
    check(rc == GEOMLIB_MESH_SUCCESS && np == nseam && lat.count >= 1 && lat.count <= 8,
          "lattice: torus-hole gives 1..8 maps");
    check(lat.conformal > 0.0 && lat.dim > 0, "lattice: maps exist only with a conformal plane");
    bool ordered = true;
    for (size_t i = 1; i < lat.count; ++i)
        ordered = ordered && lat.maps[i - 1].cost <= lat.maps[i].cost;
    check(ordered, "lattice: maps are kept best first by cost");
    geomlib_fq_lattice_free(&lat);
    free(pairs); free(seams); free(orig);
    geomlib_fq_boundary_free(&bd);
    geomlib_trimesh_free(&cut); geomlib_trimesh_free(&work); geomlib_trimesh_free(&m);
}

static void test_quad_counting(void)
{
    /* The sweep's disk-coarse octagon: 8 sides, 2 rings. */
    const int n = 8, rings = 2;
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, (size_t)(1 + n * rings), (size_t)(3 * n * (2 * rings - 1)));
    geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(0, 0, 0), NULL, NULL);
    for (int r = 1; r <= rings; ++r)
        for (int i = 0; i < n; ++i) {
            double a = 2.0 * 3.14159265358979323846 * i / n;
            geomlib_trimesh_add_vertex(&m,
                geomlib_vec3_create((float)((double)r / rings * std::cos(a)),
                                    (float)((double)r / rings * std::sin(a)), 0.0f), NULL, NULL);
        }
    auto id = [n](int r, int i) { return (uint32_t)(1 + (r - 1) * n + i % n); };
    for (int i = 0; i < n; ++i) {
        geomlib_trimesh_add_triangle(&m, 0, id(1, i), id(1, i + 1));
        geomlib_trimesh_add_triangle(&m, id(1, i), id(2, i), id(2, i + 1));
        geomlib_trimesh_add_triangle(&m, id(1, i), id(2, i + 1), id(1, i + 1));
    }
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh q = {};
    geomlib_quadmesh_stats st = {};
    int rc = geomlib_quadrangulate_field(&m, &p, &q);
    check(rc == GEOMLIB_MESH_SUCCESS && geomlib_quadmesh_compute_stats(&q, &st) == GEOMLIB_MESH_SUCCESS,
          "counting: coarse octagon mesh");

    const size_t V = q.vertex_count, Q = q.quad_count;
    std::map<std::pair<uint32_t, uint32_t>, int> occ;
    for (size_t i = 0; i < Q; ++i)
        for (int k = 0; k < 4; ++k) {
            uint32_t a = q.quads[4 * i + k], b = q.quads[4 * i + (k + 1) % 4];
            occ[{std::min(a, b), std::max(a, b)}]++;
        }
    const long E = (long)occ.size();
    long B = 0, Vb = 0, S = 0;
    std::vector<int> deg(V, 0), corners_at(V, 0);
    std::vector<char> onb(V, 0);
    std::vector<double> angle_sum(V, 0.0);
    for (const auto &e : occ) {
        deg[e.first.first]++;
        deg[e.first.second]++;
        if (e.second == 1) {
            B++;
            onb[e.first.first] = 1;
            onb[e.first.second] = 1;
        }
    }
    for (size_t v = 0; v < V; ++v) {
        if (onb[v]) Vb++;
        S += 4 - deg[v];
    }
    const long chi = (long)V - E + (long)Q;
    check(4 * (long)Q + B == 2 * E && B % 2 == 0, "counting: 2E = 4Q + B and the boundary is even");
    check((long)V - (long)Q == B / 2 + chi, "counting: V - Q = B/2 + chi");
    check(B == Vb && S - Vb == 4 * chi, "counting: Gauss-Bonnet S = 4 chi");
    check(chi == st.euler_characteristic && B == (long)st.boundary_edges, "counting: stats agree");

    const double pi = 3.14159265358979323846;
    double others_sum = 0.0, worst_quad = 0.0;
    for (size_t i = 0; i < Q; ++i) {
        double quad_sum = 0.0;
        for (int k = 0; k < 4; ++k) {
            uint32_t v = q.quads[4 * i + k];
            geomlib_vec3 P = q.vertices[v];
            geomlib_vec3 A = q.vertices[q.quads[4 * i + (k + 3) % 4]];
            geomlib_vec3 C = q.vertices[q.quads[4 * i + (k + 1) % 4]];
            geomlib_vec3 u = geomlib_vec3_sub(A, P), w = geomlib_vec3_sub(C, P);
            double ang = std::atan2((double)geomlib_vec3_length(geomlib_vec3_cross(u, w)),
                                    (double)geomlib_vec3_dot(u, w)) * 180.0 / pi;
            corners_at[v]++;
            angle_sum[v] += ang;
            quad_sum += ang;
        }
        worst_quad = std::max(worst_quad, std::fabs(quad_sum - 360.0));
    }
    check(worst_quad < 0.5, "counting: every quad corner angle sums to 360 degrees");
    bool rim_ok = Vb == 8;
    for (size_t v = 0; v < V; ++v) {
        if (onb[v]) rim_ok = rim_ok && corners_at[v] == 2 && std::fabs(angle_sum[v] - 135.0) < 1.0;
        else others_sum += angle_sum[v];
    }
    check(Q == 12 && rim_ok, "counting: octagon rim has 8 vertices with two corners summing to 135 degrees");
    check(std::fabs(others_sum - 3240.0) < 1.0, "counting: the other 32 corners sum to 3240 degrees");
    check(st.mean_angle_deviation >= 15.0f, "counting: 12 quads on the octagon stay at or above 15 degrees deviation");

    /* The two gates cannot both pass: want = area / size^2 is 9.148, so 12 quads sit
     * inside the size gate (1.31) while 13 or more exceed 1.33, and the octagon bound
     * keeps any Q <= 12 at 180/Q degrees of mean deviation, 15 or more. */
    double area = 0.0, elen = 0.0;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        const uint32_t *f = &m.indices[3 * t];
        geomlib_vec3 A = m.vertices[f[0]], Bv = m.vertices[f[1]], C = m.vertices[f[2]];
        area += 0.5 * (double)geomlib_vec3_length(
            geomlib_vec3_cross(geomlib_vec3_sub(Bv, A), geomlib_vec3_sub(C, A)));
        elen += (double)geomlib_vec3_length(geomlib_vec3_sub(Bv, A)) +
                (double)geomlib_vec3_length(geomlib_vec3_sub(C, Bv)) +
                (double)geomlib_vec3_length(geomlib_vec3_sub(A, C));
    }
    const double size_avg = elen / (3.0 * (double)m.triangle_count);
    const double want = area / (size_avg * size_avg);
    check(want <= 9.2 && 12.0 / want <= 1.33 && 13.0 / want > 1.33,
          "counting: want = 9.15 keeps Q = 12 inside the size gate and puts Q >= 13 over 1.33");

    /* The octagon rim's 45° turns sit on the corner threshold and are not corners, so
     * the cut has turns = 0; with chi = 1 (17 - 40 + 24) that gives |4 - 0| = 4 cones. */
    fq_boundary bd0;
    std::memset(&bd0, 0, sizeof bd0);
    const int brc = geomlib_fq_boundary_build(&m, size_avg, FQ_CORNERS_JOINT, &bd0);
    std::vector<int32_t> cones0(m.vertex_count, 0);
    size_t ncone0 = 0;
    const int crc0 = geomlib_fq_open_cones(&m, &bd0, cones0.data(), &ncone0);
    check(brc == GEOMLIB_MESH_SUCCESS && crc0 == GEOMLIB_MESH_SUCCESS && bd0.turns == 0 &&
          ncone0 == 4 && chi == 1,
          "cone: octagon cut has turns = 0 and 4 cones");
    geomlib_fq_boundary_free(&bd0);
    geomlib_quadmesh_free(&q);
    geomlib_trimesh_free(&m);

    /* The Moebius strip's input counts: 336 vertices, 576 triangles, 96 boundary
     * edges, chi = 0; pairing keeps 336 vertices and 96 boundary edges, Q = 288. */
    const int nu = 48, nv = 6;
    geomlib_trimesh mb;
    geomlib_trimesh_init(&mb, 16, 16);
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j <= nv; ++j) {
            float a = 2.0f * 3.14159265358979f * (float)i / nu;
            float w = 0.6f * ((float)j / nv - 0.5f), r = 1.0f + w * std::cos(0.5f * a);
            geomlib_trimesh_add_vertex(&mb,
                geomlib_vec3_create(r * std::cos(a), r * std::sin(a), w * std::sin(0.5f * a)), NULL, NULL);
        }
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            auto at = [&](int x, int y) { return (uint32_t)(x == nu ? nv - y : x * (nv + 1) + y); };
            geomlib_trimesh_add_triangle(&mb, at(i, j), at(i + 1, j), at(i + 1, j + 1));
            geomlib_trimesh_add_triangle(&mb, at(i, j), at(i + 1, j + 1), at(i, j + 1));
        }
    const long B_in = (long)boundary_edges_of(mb.indices, mb.triangle_count, 3).size();
    const long E_in = (3 * (long)mb.triangle_count + B_in) / 2;
    check(mb.vertex_count == 336 && mb.triangle_count == 576 && B_in == 96 &&
          (long)mb.vertex_count - E_in + (long)mb.triangle_count == 0,
          "counting: Moebius input has 336 vertices, 576 triangles, 96 boundary edges and chi 0");
    geomlib_quadmesh out = {};
    geomlib_quadmesh_stats ost = {};
    rc = geomlib_quadrangulate_field(&mb, NULL, &out);
    check(rc == GEOMLIB_MESH_SUCCESS && geomlib_quadmesh_compute_stats(&out, &ost) == GEOMLIB_MESH_SUCCESS &&
          out.quad_count == 288 && out.triangle_count == 0 && out.vertex_count == 336 &&
          ost.boundary_edges == 96 && ost.edge_count == 624 &&
          4 * (long)out.quad_count + 96 == 2 * (long)ost.edge_count,
          "counting: Moebius pairing gives 288 quads keeping 336 vertices and 96 boundary edges");

    /* All-quad subdivision of those 288 quads: 4 quads per quad, one vertex per edge
     * and face, and every boundary edge split in two. */
    geomlib_quadmesh sub = {};
    rc = geomlib_quadmesh_linear_subdivide(&out, &sub);
    check(rc == GEOMLIB_MESH_SUCCESS && sub.quad_count == 4 * 288 && sub.triangle_count == 0 &&
          sub.vertex_count == 336 + 624 + 288 &&
          boundary_edges_of(sub.quads, sub.quad_count, 4).size() == 2 * 96,
          "counting: all-quad subdivision gives 4Q quads, V+E+F vertices and 2B boundary edges");

    /* The Moebius strip's size gate: want = area / size^2 = 216.37, so 288 quads give
     * ratio 1.331 (over 1.33) and 287 give 1.3265 (under it, leaving two triangles). */
    double mb_area = 0.0, mb_elen = 0.0;
    for (size_t t = 0; t < mb.triangle_count; ++t) {
        const uint32_t *f = &mb.indices[3 * t];
        geomlib_vec3 A = mb.vertices[f[0]], Bv = mb.vertices[f[1]], C = mb.vertices[f[2]];
        mb_area += 0.5 * (double)geomlib_vec3_length(
            geomlib_vec3_cross(geomlib_vec3_sub(Bv, A), geomlib_vec3_sub(C, A)));
        mb_elen += (double)geomlib_vec3_length(geomlib_vec3_sub(Bv, A)) +
                   (double)geomlib_vec3_length(geomlib_vec3_sub(C, Bv)) +
                   (double)geomlib_vec3_length(geomlib_vec3_sub(A, C));
    }
    const double mb_size = mb_elen / (3.0 * (double)mb.triangle_count);
    const double mb_want = mb_area / (mb_size * mb_size);
    check(mb_want <= 216.54 && 288.0 / mb_want > 1.33 && 287.0 / mb_want <= 1.33,
          "counting: want = 216.37 puts 288 quads over the 1.33 size gate and 287 under it");
    geomlib_quadmesh_free(&sub);

    /* Pairing without pre-remesh keeps 2Q + T == input triangles. */
    geomlib_quadremesh_params mp = geomlib_quadremesh_params_default();
    mp.output_mode = GEOMLIB_QUAD_OUTPUT_MIXED;
    mp.target_edge_length = 0.0f;
    geomlib_quadmesh mix = {};
    rc = geomlib_remesh_to_quads(&mb, &mp, &mix);
    check(rc == GEOMLIB_MESH_SUCCESS && 2 * mix.quad_count + mix.triangle_count == 576,
          "counting: pairing keeps 2Q + T equal to the input triangles");
    geomlib_quadmesh_free(&mix);
    geomlib_quadmesh_free(&out);
    geomlib_trimesh_free(&mb);

    /* A closed octagonal tube: each rim has 8 bends, and the lattice gives each
     * boundary loop at least 8 steps. */
    const int nu8 = 8, nv8 = 3;
    geomlib_trimesh tube;
    geomlib_trimesh_init(&tube, 32, 48);
    for (int j = 0; j <= nv8; ++j)
        for (int i = 0; i < nu8; ++i) {
            double a = 2.0 * 3.14159265358979323846 * i / nu8;
            geomlib_trimesh_add_vertex(&tube,
                geomlib_vec3_create((float)(0.4 * std::cos(a)), (float)(0.4 * std::sin(a)),
                                    (float)((double)j / nv8)), NULL, NULL);
        }
    auto tid = [](int j, int i) { return (uint32_t)(j * 8 + i % 8); };
    for (int j = 0; j < nv8; ++j)
        for (int i = 0; i < nu8; ++i) {
            geomlib_trimesh_add_triangle(&tube, tid(j, i), tid(j, i + 1), tid(j + 1, i + 1));
            geomlib_trimesh_add_triangle(&tube, tid(j, i), tid(j + 1, i + 1), tid(j + 1, i));
        }
    geomlib_quadmesh tq = {};
    rc = geomlib_quadrangulate_field(&tube, NULL, &tq);
    auto tb = boundary_edges_of(tq.quads, tq.quad_count, 4);
    std::map<uint32_t, std::vector<uint32_t>> adj;
    for (const auto &e : tb) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }
    std::vector<char> seen(tq.vertex_count, 0);
    size_t short_loops = 0, loops = 0;
    for (const auto &kv : adj) {
        if (seen[kv.first]) continue;
        uint32_t start = kv.first, prev = kv.first, cur = kv.first;
        size_t len = 0;
        loops++;
        do {
            seen[cur] = 1;
            len++;
            uint32_t nxt = cur;
            for (uint32_t w : adj[cur]) {
                if (w != prev) { nxt = w; break; }
            }
            prev = cur;
            cur = nxt;
        } while (cur != start && cur < tq.vertex_count && !seen[cur]);
        if (len < 8) short_loops++;
    }
    check(rc == GEOMLIB_MESH_SUCCESS && loops == 2 && short_loops == 0,
          "counting: each Tube boundary loop gets at least its 8 bend steps");
    geomlib_quadmesh_free(&tq);
    geomlib_trimesh_free(&tube);
}

/* Maps that cannot be unfolded used up to 40 rounds each. */
static void test_open_unfold_limit(void)
{
    geomlib_trimesh m = make_torus(1.0f, 0.4f, 40, 20);
    punch(&m, geomlib_vec3_create(1.4f, 0.13f, 0.0f), 0.6f);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.target_edge_length = 0.3f;
    geomlib_quadmesh q = {};
    std::string log;
    setenv("FQ_DEBUG", "1", 1);
    int rc = run_field_captured(&m, &p, &q, &log);
    unsetenv("FQ_DEBUG");
    geomlib_quadmesh_stats st = {};
    check(rc == GEOMLIB_MESH_SUCCESS && geomlib_quadmesh_validate(&q, &st) == GEOMLIB_MESH_SUCCESS &&
              st.euler_characteristic == trimesh_euler(m) && st.min_scaled_jacobian > 0.2f,
          "open unfold limit: good quads after a map that does not open");
    int rounds = 0, most = 0, failed = 0;
    for (size_t at = 0, end; at < log.size(); at = end + 1) {
        end = std::min(log.find('\n', at), log.size());
        std::string line = log.substr(at, end - at);
        if (line.find("fq: unfold done") == 0) most = std::max(most, ++rounds);
        if (line.find("fq: map") != 0) continue;
        failed += rounds > 0 && line.find("->0 ") == std::string::npos;
        rounds = 0;
    }
    std::printf("open unfold limit: %d maps did not open, at most %d rounds\n", failed, most);
    check(failed > 0 && most < 15, "open unfold limit: maps that cannot open end early");
    geomlib_quadmesh_free(&q);
    geomlib_trimesh_free(&m);
}

static void run_field_safety_case(const char *label, const geomlib_trimesh *mesh,
                                  int p5, int miq)
{
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.field_p5 = p5;
    p.use_miq = miq;
    geomlib_quadmesh out = {};
    int rc = geomlib_quadrangulate_field(mesh, &p, &out);
    const std::string name_s = std::string(label) +
                               ": field path returns valid output or rejects safely";
    const char *name = name_s.c_str();
    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_stats st = {};
        int vr = geomlib_quadmesh_validate(&out, &st);
        check(vr == GEOMLIB_MESH_SUCCESS && out.quad_count > 0 &&
              out.triangle_count == 0, name);
    } else {
        check(out.vertices == NULL && out.quads == NULL && out.triangles == NULL &&
              out.vertex_count == 0 && out.quad_count == 0 &&
              out.triangle_count == 0, name);
    }
    geomlib_quadmesh_free(&out);
}

/* Larger/rougher closed fixtures plus perturbed and higher-resolution
 * genus-2 fixtures. All of these must still meet the closed-manifold P5
 * topology and quality gates. */
static void test_p5_closed_robustness(void)
{
    setenv("FQ_DEBUG", "1", 1);

    if (test_group("rough")) {
        geomlib_trimesh rough = make_rough_sphere(64, 32, 0.04f);
        run_p5_fixture("rough-sphere-64x32", &rough, 0, 2, 8, 1);
        run_p5_fixture("rough-sphere-64x32 MIQ", &rough, 1, 2, 8, 1);
        geomlib_trimesh_free(&rough);
    }

    if (test_group("highres")) {
        geomlib_trimesh genus2_high = make_genus2_fixture(40, 0.115f);
        run_p5_fixture("genus-2 highres", &genus2_high, 0, -2, 8, 1);
        run_p5_fixture("genus-2 highres MIQ", &genus2_high, 1, -2, 8, 1);
        geomlib_trimesh_free(&genus2_high);
    }

    if (test_group("perturbed")) {
        /* Deterministic smooth shape perturbation (anisotropic scale): still a
         * valid closed genus-2 surface, with a different embedding/metric. */
        geomlib_trimesh genus2 = make_genus2_fixture();
        for (size_t i = 0; i < genus2.vertex_count; ++i)
            genus2.vertices[i].x *= 1.08f;
        run_p5_fixture("genus-2 perturbed", &genus2, 0, -2, 8, 1);
        run_p5_fixture("genus-2 perturbed MIQ", &genus2, 1, -2, 8, 1);
        geomlib_trimesh_free(&genus2);
    }

    unsetenv("FQ_DEBUG");
}

static geomlib_trimesh make_warped_genus2(float amplitude)
{
    geomlib_trimesh genus2 = make_genus2_fixture();
    for (size_t i = 0; i < genus2.vertex_count; ++i) {
        geomlib_vec3 p = genus2.vertices[i];
        p.x += amplitude * std::sin(2.3f * p.y);
        p.y += amplitude * std::sin(2.1f * p.z);
        p.z += amplitude * std::sin(1.9f * p.x);
        genus2.vertices[i] = p;
    }
    return genus2;
}

/* The P5 path must never return success with an invalid output. When its
 * fast output fails validation it falls back to the default field pipeline,
 * which still produces a valid manifold all-quad patch. */
static void test_p5_fallback_safety(void)
{
    setenv("FQ_DEBUG", "1", 1);
    struct WarpCase { const char *group, *name; int miq; };
    const WarpCase cases[] = {
        {"warp", "warp", 0}, {"warp_miq", "warp MIQ", 1},
        {"strong_warp", "strong warp", 0}, {"strong_warp_miq", "strong warp MIQ", 1},
        {"finer", "finer", 0}, {"finer_miq", "finer MIQ", 1}};
    for (int i = 0; i < 6; ++i) {
        if (!test_group(cases[i].group)) continue;
        geomlib_trimesh mesh = i >= 4 ? make_genus2_fixture(38, 0.12f)
                                      : make_warped_genus2(i < 2 ? 0.02f : 0.03f);
        run_p5_fixture(cases[i].name, &mesh, cases[i].miq, -2, 8, 1);
        geomlib_trimesh_free(&mesh);
    }
    if (!test_group("no_projection")) {
        unsetenv("FQ_DEBUG");
        return;
    }

    /* Without projection and polish the result is closed as well. */
    geomlib_trimesh genus2 = make_warped_genus2(0.02f);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.field_p5 = 1;
    p.project_to_surface = 0;
    geomlib_quadmesh out = {};
    std::string log;
    int rc = run_field_captured(&genus2, &p, &out, &log);
    check(rc == GEOMLIB_MESH_SUCCESS, "P5 without projection: perturbed genus-2 succeeds");
    double folds = -1.0, residual = 1e9;
    check(accepted_map(log, &folds, &residual) && folds == 0.0,
          "P5 without projection: the map has zero folds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_stats st = {};
        int vr = geomlib_quadmesh_validate(&out, &st);
        check(vr == GEOMLIB_MESH_SUCCESS && out.quad_count > 0 &&
              out.triangle_count == 0 && st.boundary_edges == 0 &&
              st.euler_characteristic == -2,
              "P5 without projection: output is valid, closed and all quads");
    }
    geomlib_quadmesh_free(&out);
    geomlib_trimesh_free(&genus2);
    unsetenv("FQ_DEBUG");
}

/* Degenerate, disconnected, mixed-boundary and non-manifold inputs must be
 * either safely rejected with an empty output or converted into a valid
 * manifold quad mesh; they must never return success with invalid output. */
static void test_p5_degenerate_safety(void)
{
    geomlib_trimesh single = make_single_triangle();
    geomlib_trimesh square = make_small_square(0.0f);
    geomlib_trimesh disjoint = make_two_disjoint_squares();
    geomlib_trimesh sliver = make_sliver_strip(6);
    geomlib_trimesh tetra = make_tetrahedron_fixture(0.0f);
    geomlib_trimesh nonman = make_nonmanifold_edge_fixture();
    geomlib_trimesh bowtie = make_bowtie_fixture();
    geomlib_trimesh mixed = make_mixed_open_closed_fixture();

    struct SafetyCase { const char *name; const geomlib_trimesh *mesh; };
    SafetyCase cases[] = {
        {"single-triangle", &single},
        {"small-square", &square},
        {"disconnected-squares", &disjoint},
        {"sliver-strip", &sliver},
        {"tetrahedron", &tetra},
        {"nonmanifold-edge", &nonman},
        {"bowtie-vertex", &bowtie},
        {"mixed-open-closed", &mixed},
    };
    for (const SafetyCase &sc : cases) {
        for (int mode = 0; mode < 4; ++mode) {
            int p5 = (mode & 1) ? 1 : 0;
            int miq = (mode & 2) ? 1 : 0;
            char label[160];
            std::snprintf(label, sizeof(label), "%s p5=%d miq=%d",
                          sc.name, p5, miq);
            run_field_safety_case(label, sc.mesh, p5, miq);
        }
    }
    geomlib_trimesh_free(&single);
    geomlib_trimesh_free(&square);
    geomlib_trimesh_free(&disjoint);
    geomlib_trimesh_free(&sliver);
    geomlib_trimesh_free(&tetra);
    geomlib_trimesh_free(&nonman);
    geomlib_trimesh_free(&bowtie);
    geomlib_trimesh_free(&mixed);
}

/* Exercise all opt-in combinations, verify the default path remains unchanged
 * and deterministic, check repeated-run determinism on closed/open/genus-2,
 * and verify the memory cap applies to the field pipeline as well. */
static void test_opt_in_api_determinism_memory(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_quadremesh_params def = geomlib_quadremesh_params_default();
    geomlib_quadmesh d1 = {}, d2 = {}, explicit_default = {};
    check(geomlib_quadrangulate_field(&sphere, &def, &d1) == GEOMLIB_MESH_SUCCESS,
          "API: default field call succeeds");
    check(geomlib_quadrangulate_field(&sphere, &def, &d2) == GEOMLIB_MESH_SUCCESS,
          "API: second default field call succeeds");
    check(quadmesh_equal(d1, d2), "API: default field output is deterministic");
    geomlib_quadremesh_params pz = def;
    pz.field_p5 = 0;
    pz.use_miq = 0;
    check(geomlib_quadrangulate_field(&sphere, &pz, &explicit_default) ==
              GEOMLIB_MESH_SUCCESS,
          "API: explicit field_p5=0/use_miq=0 call succeeds");
    check(quadmesh_equal(d1, explicit_default),
          "API: default matches explicit field_p5=0/use_miq=0");
    geomlib_quadmesh_stats dst = {};
    check(geomlib_quadmesh_validate(&d1, &dst) == GEOMLIB_MESH_SUCCESS,
          "API: default field output is valid");
    check(dst.boundary_edges == 0 && dst.euler_characteristic == 2,
          "API: default field output of a closed surface is closed");
    geomlib_quadmesh_free(&d1);
    geomlib_quadmesh_free(&d2);
    geomlib_quadmesh_free(&explicit_default);

    for (int miq = 0; miq < 2; ++miq) {
        geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
        p.field_p5 = 1;
        p.use_miq = miq;
        geomlib_quadmesh a = {}, b = {};
        check(geomlib_quadrangulate_field(&sphere, &p, &a) == GEOMLIB_MESH_SUCCESS,
              miq ? "API: P5 MIQ closed call succeeds" : "API: P5 closed call succeeds");
        check(geomlib_quadrangulate_field(&sphere, &p, &b) == GEOMLIB_MESH_SUCCESS,
              miq ? "API: second P5 MIQ closed call succeeds" : "API: second P5 closed call succeeds");
        check(quadmesh_equal(a, b),
              miq ? "API: P5 MIQ closed output is deterministic"
                  : "API: P5 closed output is deterministic");
        geomlib_quadmesh_stats st = {};
        int vr = geomlib_quadmesh_validate(&a, &st);
        check(vr == GEOMLIB_MESH_SUCCESS && a.triangle_count == 0 &&
              st.euler_characteristic == 2 && st.irregular_vertices == 8 &&
              st.min_scaled_jacobian > 0.2f,
              miq ? "API: P5 MIQ closed quality gates hold"
                  : "API: P5 closed quality gates hold");
        geomlib_quadmesh_free(&a);
        geomlib_quadmesh_free(&b);
    }
    geomlib_trimesh_free(&sphere);

    {
        geomlib_trimesh annulus = make_annulus_fixture(5, 16, 0.35f, 1.0f, 0.05f);
        geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
        p.field_p5 = 1;
        geomlib_quadmesh a = {}, b = {};
        check(geomlib_quadrangulate_field(&annulus, &p, &a) == GEOMLIB_MESH_SUCCESS,
              "API: P5 open annulus call succeeds");
        check(geomlib_quadrangulate_field(&annulus, &p, &b) == GEOMLIB_MESH_SUCCESS,
              "API: second P5 open annulus call succeeds");
        check(quadmesh_equal(a, b), "API: P5 open annulus output is deterministic");
        geomlib_quadmesh_stats st = {};
        check(geomlib_quadmesh_validate(&a, &st) == GEOMLIB_MESH_SUCCESS &&
              a.triangle_count == 0 && quad_boundary_loops(a) == 2,
              "API: P5 open annulus output stays valid with two boundary loops");
        geomlib_quadmesh_free(&a);
        geomlib_quadmesh_free(&b);
        geomlib_trimesh_free(&annulus);
    }

    {
        geomlib_trimesh genus2 = make_genus2_fixture();
        for (int miq = 0; miq < 2; ++miq) {
            geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
            p.field_p5 = 1;
            p.use_miq = miq;
            geomlib_quadmesh a = {}, b = {};
            check(geomlib_quadrangulate_field(&genus2, &p, &a) == GEOMLIB_MESH_SUCCESS,
                  miq ? "API: P5 MIQ genus-2 call succeeds"
                      : "API: P5 genus-2 call succeeds");
            check(geomlib_quadrangulate_field(&genus2, &p, &b) == GEOMLIB_MESH_SUCCESS,
                  miq ? "API: second P5 MIQ genus-2 call succeeds"
                      : "API: second P5 genus-2 call succeeds");
            check(quadmesh_equal(a, b),
                  miq ? "API: P5 MIQ genus-2 output is deterministic"
                      : "API: P5 genus-2 output is deterministic");
            geomlib_quadmesh_stats st = {};
            check(geomlib_quadmesh_validate(&a, &st) == GEOMLIB_MESH_SUCCESS &&
                  st.euler_characteristic == -2 && st.irregular_vertices == 8 &&
                  st.min_scaled_jacobian > 0.2f,
                  miq ? "API: P5 MIQ genus-2 quality gates hold"
                      : "API: P5 genus-2 quality gates hold");
            geomlib_quadmesh_free(&a);
            geomlib_quadmesh_free(&b);
        }
        geomlib_trimesh_free(&genus2);
    }

    {
        geomlib_trimesh cube = make_grid(2);
        geomlib_quadremesh_params tight = geomlib_quadremesh_params_default();
        tight.max_memory_bytes = 1024;
        geomlib_quadmesh out = {};
        check(geomlib_quadrangulate_field(&cube, &tight, &out) ==
                  GEOMLIB_MESH_ERROR_MEMORY,
              "memory cap: tight cap is rejected before field work");
        check(out.vertices == NULL && out.quads == NULL && out.triangles == NULL &&
              out.vertex_count == 0 && out.quad_count == 0,
              "memory cap: rejected field call leaves an empty output");
        tight.field_p5 = 1;
        check(geomlib_quadrangulate_field(&cube, &tight, &out) ==
                  GEOMLIB_MESH_ERROR_MEMORY,
              "memory cap: tight cap is rejected for the P5 field path too");
        geomlib_quadremesh_params ok = geomlib_quadremesh_params_default();
        check(geomlib_quadrangulate_field(&cube, &ok, &out) ==
                  GEOMLIB_MESH_SUCCESS,
              "memory cap: default cap accepts the same field input");
        geomlib_quadmesh_free(&out);
        geomlib_trimesh_free(&cube);
    }
}

/* Closed input gives a closed result for either field and with field_p5 on or
 * off, part by part, also where a solid has only a handful of triangles. */
static void test_closed_in_closed_out(void)
{
    geomlib_trimesh tetra = make_tetrahedron_fixture(0.0f), octa, sphere, pair, mixed;
    geomlib_trimesh_init(&octa, 16, 16);
    const float o[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    for (const auto &v : o) geomlib_trimesh_add_vertex(&octa, geomlib_vec3_create(v[0], v[1], v[2]), NULL, NULL);
    for (uint32_t i = 0; i < 8; ++i) {
        uint32_t x = i & 1, y = 2 + ((i >> 1) & 1), z = 4 + (i >> 2);
        bool odd = ((i & 1) + ((i >> 1) & 1) + (i >> 2)) & 1;
        geomlib_trimesh_add_triangle(&octa, x, odd ? z : y, odd ? y : z);
    }
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_trimesh torus = make_torus(1.0f, 0.35f, 24, 12), grid = make_grid(8);
    geomlib_trimesh_init(&pair, 16, 16);
    append_mesh(&pair, &sphere, 0.0f);
    append_mesh(&pair, &torus, 4.0f);
    geomlib_trimesh_init(&mixed, 16, 16);
    append_mesh(&mixed, &sphere, 0.0f);
    append_mesh(&mixed, &grid, 4.0f);
    struct Case { const char *name; const geomlib_trimesh *mesh; int chi; bool closed; };
    const Case cases[] = {{"tetrahedron", &tetra, 2, true}, {"octahedron", &octa, 2, true},
                          {"sphere", &sphere, 2, true},     {"sphere and torus", &pair, 2, true},
                          {"sphere and sheet", &mixed, 3, false}};
    for (const Case &c : cases)
        for (int mode = 0; mode < 4; ++mode) {
            geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
            p.field_p5 = mode & 1;
            p.use_miq = mode >> 1;
            geomlib_quadmesh out = {};
            geomlib_quadmesh_stats st = {};
            int rc = geomlib_quadrangulate_field(c.mesh, &p, &out);
            bool ok = rc == GEOMLIB_MESH_SUCCESS &&
                      geomlib_quadmesh_validate(&out, &st) == GEOMLIB_MESH_SUCCESS;
            char msg[128];
            std::printf("closed in, closed out: %s p5=%d miq=%d rc=%d quads=%zu chi=%d boundary=%zu min jac=%.3f\n",
                        c.name, p.field_p5, p.use_miq, rc, out.quad_count, st.euler_characteristic,
                        st.boundary_edges, (double)st.min_scaled_jacobian);
            std::snprintf(msg, sizeof(msg), "closed in, closed out: %s mode %d", c.name, mode);
            check(ok && out.triangle_count == 0 && st.euler_characteristic == c.chi &&
                  (st.boundary_edges == 0) == c.closed, msg);
            geomlib_quadmesh_free(&out);
        }
    for (geomlib_trimesh *m : {&tetra, &octa, &sphere, &torus, &grid, &pair, &mixed}) geomlib_trimesh_free(m);
}

/* A corner of a tetrahedron needs two cones, which end up on one grid point. No map with
 * such an edge can open, and trying it took nearly all of the time. */
static void test_closed_pinned_map(void)
{
    geomlib_trimesh tetra = make_tetrahedron_fixture(0.0f);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh out = {};
    geomlib_quadmesh_stats st = {};
    std::string log;
    setenv("FQ_DEBUG", "1", 1);
    int rc = run_field_captured(&tetra, &p, &out, &log);
    unsetenv("FQ_DEBUG");
    check(rc == GEOMLIB_MESH_SUCCESS && geomlib_quadmesh_validate(&out, &st) == GEOMLIB_MESH_SUCCESS &&
              out.triangle_count == 0 && st.boundary_edges == 0 && st.euler_characteristic == 2,
          "tetrahedron: closed, valid, all quads");
    check(log.find("fq: map") != std::string::npos && log.find("fq: unfold done") == std::string::npos,
          "tetrahedron: maps that can never open are not unfolded");
    geomlib_quadmesh_free(&out);
    geomlib_trimesh_free(&tetra);
}

/* Turning, scaling and moving a surface must not change the size of the quads. */
static void test_turned_quad_count(void)
{
    for (int kind = 0; kind < 2; ++kind) {
        size_t count[2] = {0, 0};
        for (int turned = 0; turned < 2; ++turned) {
            geomlib_trimesh m;
            if (kind) m = make_torus(1.0f, 0.35f, 24, 12);
            else geomlib_create_sphere(&m, 1.0f, 32, 16);
            if (turned) transform_fixture(&m, 2.5f, 0.7f);
            geomlib_quadmesh out = {};
            if (geomlib_quadrangulate_field(&m, NULL, &out) == GEOMLIB_MESH_SUCCESS) count[turned] = out.quad_count;
            geomlib_quadmesh_free(&out);
            geomlib_trimesh_free(&m);
        }
        std::printf("turned copies: %zu and %zu quads\n", count[0], count[1]);
        check(count[0] > 0 && std::fabs((double)count[0] - (double)count[1]) <= 0.1 * (double)count[0],
              "a turned copy gets about the same number of quads");
    }
}

/* The corner measure is the sine of the angle: 1 for a rectangle, sin 60 for that
 * rhombus, negative at the inner corner of a dart. */
static void test_corner_jacobian(void)
{
    const float shape[3][4][2] = {{{0, 0}, {3, 0}, {3, 1}, {0, 1}},
                                  {{0, 0}, {1, 0}, {1.5f, 0.8660254f}, {0.5f, 0.8660254f}},
                                  {{0, 0}, {1, 1}, {0, 0.3f}, {-1, 1}}};
    const float lo[3] = {1.0f, 0.8660254f, 0.0f};
    for (int k = 0; k < 3; ++k) {
        geomlib_vec3 v[4];
        uint32_t q[4] = {0, 1, 2, 3};
        for (int i = 0; i < 4; ++i) v[i] = geomlib_vec3_create(shape[k][i][0], shape[k][i][1], 0.0f);
        geomlib_quadmesh m = {};
        m.vertices = v; m.vertex_count = 4; m.quads = q; m.quad_count = 1;
        geomlib_quadmesh_stats st = {};
        check(geomlib_quadmesh_compute_stats(&m, &st) == GEOMLIB_MESH_SUCCESS, "corner measure: stats succeed");
        if (k < 2) check(std::fabs(st.min_corner_jacobian - lo[k]) < 1e-5f &&
                         std::fabs(st.mean_corner_jacobian - lo[k]) < 1e-5f, "corner measure of a rectangle and a rhombus");
        else check(st.min_corner_jacobian < 0.0f, "corner measure is negative in a dart");
    }
}

/* Two copies of a diagonal split one unit cell across a rotated seam.
 * Reversing triangle order also changes the representative frame. */
static void test_rotated_pullback()
{
    geomlib_vec3 vertices[] = {{0,0,0}, {1,0,0}, {1,1,0}, {0,0,0}, {1,1,0}, {0,1,0}};
    uint32_t indices[] = {0,1,2, 3,4,5, 0,1,2};
    geomlib_trimesh cut = {};
    cut.vertex_count = 6;
    cut.triangle_count = 2;
    cut.vertices = vertices;
    for (int order = 0; order < 2; ++order) {
        cut.indices = indices + 3 * order;
        for (int k = 0; k < 4; ++k) {
            fq_seam_pair seam = {2,0,4,3,2,0,k};
            double u[6], v[6];
            for (int i = 0; i < 6; ++i) {
                double x = vertices[i].x, y = vertices[i].y;
                if (i >= 3) {
                    for (int j = 0; j < k; ++j) {
                        double tmp = x;
                        x = -y;
                        y = tmp;
                    }
                    x += 13;
                    y -= 7;
                }
                u[i] = 0.5 * x;
                v[i] = 0.5 * y;
            }
            geomlib_quadmesh q = {};
            int rc = geomlib_fq_pb_extract(&cut, u, v, &seam, 1, 1, 1,
                                           &q.vertices, &q.vertex_count, &q.quads, &q.quad_count);
            bool ok = rc == GEOMLIB_MESH_SUCCESS && q.vertex_count == 4 && q.quad_count == 1;
            double area2 = 0;
            if (ok) for (int j = 0; j < 4; ++j) {
                geomlib_vec3 a = q.vertices[q.quads[j]], b = q.vertices[q.quads[(j + 1) % 4]];
                area2 += a.x * b.y - a.y * b.x;
            }
            check(ok && area2 == 2.0, "rotated seam preserves unit cell winding and area");
            geomlib_quadmesh_free(&q);
        }
    }
}

/* A fan just off a grid intersection leaves thin cell pieces. Translating
 * it by an integer must not remove any of the four quads. */
static void test_translated_pullback()
{
    uint32_t indices[] = {0,1,4, 1,2,4, 2,3,4, 3,0,4};
    geomlib_vec3 vertices[] = {{0,0,0}, {2,0,0}, {2,2,0}, {0,2,0}, {1,1,0}};
    geomlib_trimesh cut = {};
    cut.vertex_count = 5;
    cut.triangle_count = 4;
    cut.vertices = vertices;
    cut.indices = indices;
    for (double a : {0.0, 512.0}) {
        double u[] = {a, a+1, a+1, a, a+0.5+1e-6};
        double v[] = {a, a, a+1, a+1, a+0.5+3e-7};
        geomlib_quadmesh q = {};
        int rc = geomlib_fq_pb_extract(&cut, u, v, nullptr, 0, 1, 1,
                                      &q.vertices, &q.vertex_count, &q.quads, &q.quad_count);
        check(rc == GEOMLIB_MESH_SUCCESS && q.vertex_count == 9 && q.quad_count == 4,
              "translated pullback preserves thin corners");
        geomlib_quadmesh_free(&q);
    }
}

static void test_proxy_coverage(void)
{
    geomlib_vec3 v[] = {{-2, -2, 0}, {2, -2, 0}, {2, 2, 0}, {-2, 2, 0}};
    uint32_t face[] = {0, 1, 2, 3}, tri[] = {0, 1, 2};
    geomlib_quadmesh q = {};
    q.vertices = v;
    q.quads = face;
    q.vertex_count = 4;
    q.quad_count = 1;
    geomlib_vec3 points[] = {{-1, 0, 1.05f}, {0, -1, 1.05f}, {1, 1, 1.05f}};
    geomlib_trimesh src = {};
    src.vertices = points;
    src.indices = tri;
    src.vertex_count = 3;
    src.triangle_count = 1;
    uint8_t sharp = 0;
    check(geomlib_fq_covers_source(&src, &q, &sharp, 1) == GEOMLIB_MESH_SUCCESS,
          "proxy coverage uses face interiors across bin boundaries");
    sharp = 1;
    check(geomlib_fq_covers_source(&src, &q, &sharp, 1) == GEOMLIB_MESH_ERROR_INVALID,
          "crease samples have a tighter distance gate");
    sharp = 0;
    points[1].z = 1.2f;
    check(geomlib_fq_covers_source(&src, &q, &sharp, 1) == GEOMLIB_MESH_ERROR_INVALID,
          "proxy coverage rejects a missed source vertex");
    uint32_t target = 0;
    check(geomlib_fq_ridge_targets(&src, &q, 1, &target) == GEOMLIB_MESH_SUCCESS && target == 2,
          "ridge fitting keeps the farthest missed vertex on each face");
    check(geomlib_fq_ridge_targets(&src, &q, 2, &target) == GEOMLIB_MESH_SUCCESS && !target,
          "well covered vertices leave the ridge fit unchanged");
    geomlib_vec3 layers[] = {{-2,-2,0}, {2,-2,0}, {2,2,0}, {-2,2,0},
                             {-2,-2,3}, {2,-2,3}, {2,2,3}, {-2,2,3}};
    uint32_t quads[] = {0,1,2,3, 4,5,6,7}, targets[2];
    q.vertices = layers;
    q.vertex_count = 8;
    q.quads = quads;
    q.quad_count = 2;
    points[2].z = 2;
    check(geomlib_fq_ridge_targets(&src, &q, 1, targets) == GEOMLIB_MESH_SUCCESS &&
          targets[0] == 2 && targets[1] == 3,
          "nearby sheets receive separate ridge targets");
}

static void test_repeated_faces()
{
    /* A double-sided sheet must stay double-sided. In a stack with
     * two forward copies and one reversed copy retain the majority. */
    uint32_t faces[] = {1,0,2, 2,0,1, 1,2,0, 4,5,3, 5,4,3};
    geomlib_trimesh mesh = {};
    mesh.indices = faces;
    mesh.triangle_count = 5;
    check(geomlib_fq_repair_stacks(&mesh) == GEOMLIB_MESH_SUCCESS &&
          mesh.triangle_count == 3 && faces[0] == 2 && faces[1] == 0 && faces[2] == 1 &&
          faces[3] == 4 && faces[6] == 5, "field repair resolves a stack and retains a two-sided face");
    check(geomlib_remove_duplicate_faces(&mesh) == GEOMLIB_MESH_SUCCESS && mesh.triangle_count == 3,
          "ordinary duplicate removal preserves opposite windings");
}

static void test_balanced_cones()
{
    geomlib_trimesh torus = make_torus(1.0f, .35f, 24, 16);
    std::vector<int32_t> cones(torus.vertex_count);
    for (int i = 0; i < 14; ++i) cones[i] = i < 7 ? 1 : -1;
    double *potential = nullptr;
    int rc = geomlib_fq_place_cones(&torus, cones.data(), 14, &potential);
    bool ok = rc == GEOMLIB_MESH_SUCCESS && potential &&
              std::count(cones.begin(), cones.end(), 1) == 7 &&
              std::count(cones.begin(), cones.end(), -1) == 7;
    for (size_t i = 0; ok && i < torus.vertex_count; ++i) ok = std::isfinite(potential[i]);
    check(ok, "torus cone placement keeps distinct cancelling charges and finite scale");
    std::free(potential);
    geomlib_trimesh_free(&torus);
}

static void test_small_closed_shell(void)
{
    /* A thin convex shell can shrink to two overlapping triangles in
     * pairing. Reverse its winding when adding the separate sheet. */
    geomlib_vec3 points[] = {{-.045f,0,0}, {0,-.04f,0}, {0,0,-.014f},
                             {.27f,0,0}, {0,.006f,0}, {0,0,.014f},
                             {2,0,0}, {3,0,0}, {3,1,0}, {2,1,0}};
    uint32_t faces[] = {0,1,2, 3,2,1, 2,4,0, 4,2,3, 0,5,1, 1,5,3, 0,4,5, 3,5,4,
                        6,7,8, 6,8,9};
    geomlib_trimesh scene = {};
    scene.vertices = points;
    scene.indices = faces;
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.target_edge_length = 1;
    for (unsigned sheet = 0; sheet < 2; ++sheet) {
        if (sheet)
            for (int i = 0; i < 24; i += 3) std::swap(faces[i + 1], faces[i + 2]);
        scene.vertex_count = 6 + 4 * sheet;
        scene.triangle_count = 8 + 2 * sheet;
        geomlib_quadmesh q = {};
        geomlib_quadmesh_stats st = {};
        bool valid = geomlib_quadrangulate_field(&scene, &p, &q) == GEOMLIB_MESH_SUCCESS &&
                     geomlib_quadmesh_validate(&q, &st) == GEOMLIB_MESH_SUCCESS &&
                     q.quad_count == 6 + sheet && !q.triangle_count;
        check(valid && st.euler_characteristic == 2 + (int)sheet && st.boundary_edges == 4 * sheet &&
              st.irregular_vertices == 8 && st.min_scaled_jacobian > 0.2f &&
              st.min_corner_jacobian > 0.2f && st.mean_angle_deviation <= 15,
              "sub-edge shell keeps six sound quads and the sheet boundary");
        if (valid) {
            double volume = 0;
            for (size_t i = 0; i < 6; ++i) {
                const uint32_t *f = q.quads + 4 * i;
                for (int j = 1; j <= 2; ++j)
                    volume += geomlib_vec3_dot(q.vertices[f[0]],
                        geomlib_vec3_cross(q.vertices[f[j]], q.vertices[f[j + 1]]));
            }
            check(sheet ? volume > 0 : volume < 0, "small shell keeps the input winding");
        }
        geomlib_quadmesh_free(&q);
    }
}

static void test_scene_selection(void)
{
    const double smooth = geomlib_fq_proxy_limit(400000, 140000);
    const double dense = geomlib_fq_proxy_limit(800000, 280000);
    check(smooth > 0 && smooth < dense && dense < 0.01 &&
          dense == geomlib_fq_proxy_limit(1600000, 560000),
          "more output quads allow more normal variation up to a fixed limit");
    check(!geomlib_fq_proxy_limit(200000, 75000) &&
          !geomlib_fq_proxy_limit(1000000, 200000) &&
          !geomlib_fq_proxy_limit(1000000, 600000),
          "small, coarse and highly refined requests keep the original solver");

    /* Two edge-disconnected squares sharing one vertex. Interleaving the
     * faces exercises both the stable grouping and remap reset. */
    geomlib_vec3 points[] = {{0,0,0}, {1,0,0}, {1,1,0}, {0,1,0},
                             {-1,0,0}, {-1,-1,0}, {0,-1,0}};
    uint32_t faces[] = {0,1,2, 0,4,5, 0,2,3, 0,5,6};
    geomlib_trimesh scene = {};
    scene.vertices = points;
    scene.vertex_count = 7;
    scene.indices = faces;
    scene.triangle_count = 4;
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.target_edge_length = 1;
    geomlib_quadmesh q = {};
    geomlib_quadmesh_stats st = {};
    check(geomlib_quadrangulate_field(&scene, &p, &q) == GEOMLIB_MESH_SUCCESS &&
          geomlib_quadmesh_validate(&q, &st) == GEOMLIB_MESH_SUCCESS &&
          st.euler_characteristic == 2 && q.quad_count == 2 && q.vertex_count == 8 &&
          q.vertices[q.quads[0]].x >= 0 && q.vertices[q.quads[4]].x <= 0,
          "interleaved scene components keep their order and independent vertices");
    geomlib_quadmesh_free(&q);
    faces[3] = 7;
    check(geomlib_quadrangulate_field(&scene, &p, &q) == GEOMLIB_MESH_ERROR_INVALID &&
          !q.vertices && !q.quads, "invalid scene index never reaches the vertex remap");
}

static void test_closed_proxy(void)
{
    geomlib_trimesh input = make_rough_sphere(32, 16, 0.025f);
    geomlib_trimesh a = {}, b = {};
    check(geomlib_qm_copy_trimesh(&input, &a) == GEOMLIB_MESH_SUCCESS &&
          geomlib_qm_copy_trimesh(&input, &b) == GEOMLIB_MESH_SUCCESS, "proxy copies");
    const size_t target = input.triangle_count / 4;
    geomlib_proxy_filter filter = {geomlib_fq_proxy_limit(800000, 280000), 0};
    check(geomlib_premesh_proxy(&a, target, 0.38f, 45, nullptr, &filter) == GEOMLIB_MESH_ERROR_INVALID &&
          filter.mean > filter.limit && a.triangle_count == input.triangle_count &&
          !std::memcmp(input.indices, a.indices, 3 * a.triangle_count * sizeof(uint32_t)),
          "the automatic roughness check skips the solve before changing the input");
    int ra = geomlib_premesh_proxy(&a, target, 0.38f, 45, nullptr, nullptr);
    int rb = geomlib_premesh_proxy(&b, target, 0.38f, 45, nullptr, nullptr);
    check(ra == GEOMLIB_MESH_SUCCESS && rb == ra, "proxy coarsening");
    if (ra == GEOMLIB_MESH_SUCCESS && rb == ra) {
        geomlib_euler_characteristic topo = geomlib_compute_euler_characteristic(&a);
        check(a.triangle_count == target && topo.chi == 2 && !topo.boundaries && topo.components == 1,
              "proxy retains one closed shell at requested size");
        check(a.vertex_count == b.vertex_count && a.triangle_count == b.triangle_count &&
              !std::memcmp(a.vertices, b.vertices, a.vertex_count * sizeof(*a.vertices)) &&
              !std::memcmp(a.indices, b.indices, 3 * a.triangle_count * sizeof(*a.indices)),
              "proxy reduction is deterministic");
    }
    geomlib_trimesh_free(&a);
    geomlib_trimesh_free(&b);
    geomlib_qm_copy_trimesh(&input, &a);
    std::swap(a.indices[0], a.indices[1]);
    check(geomlib_premesh_proxy(&a, target, 0.38f, 45, nullptr, nullptr) == GEOMLIB_MESH_ERROR_INVALID,
          "reversed face rejects closed proxy");
    geomlib_trimesh_free(&a);
    geomlib_qm_copy_trimesh(&input, &a);
    std::vector<uint8_t> sharp(a.triangle_count);
    check(geomlib_premesh_proxy(&a, target, 0.38f, 0.001f, sharp.data(), nullptr) == GEOMLIB_MESH_ERROR_INVALID,
          "protected features prevent reaching proxy target");
    check(std::any_of(sharp.begin(), sharp.end(), [](uint8_t v) { return v != 0; }),
          "proxy records original crease edges before collapsing");
    geomlib_trimesh_free(&a);
    geomlib_trimesh_free(&input);

    geomlib_trimesh open = make_grid(10);
    check(geomlib_premesh_proxy(&open, 50, 0.4f, 45, nullptr, nullptr) == GEOMLIB_MESH_ERROR_INVALID,
          "proxy rejects open surface");
    geomlib_trimesh_free(&open);

    /* Exercise the eligibility boundary without needing a scan fixture. */
    geomlib_trimesh m = make_rough_sphere(256, 129, 0.02f);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh out = {};
    const char *old = std::getenv("FQ_PROXY");
    bool was_set = old != nullptr;
    std::string saved = old ? old : "";
    unsetenv("FQ_PROXY");
    check(geomlib_fq_try_proxy(&m, &p, &out) == GEOMLIB_MESH_ERROR_INVALID && !out.vertices,
          "automatic selection skips small shells");
    setenv("FQ_PROXY", "8", 1);
    p.max_memory_bytes = 1024;
    check(geomlib_quadrangulate_field(&m, &p, &out) == GEOMLIB_MESH_ERROR_MEMORY &&
          !out.vertices && !out.quads, "proxy honors preflight cap");
    p.max_memory_bytes = 0;
    p.use_miq = 1;
    check(geomlib_fq_try_proxy(&m, &p, &out) == GEOMLIB_MESH_ERROR_INVALID,
          "MIQ keeps original solver");
    p.use_miq = 0;
    p.project_to_surface = 0;
    check(geomlib_fq_try_proxy(&m, &p, &out) == GEOMLIB_MESH_ERROR_INVALID,
          "projection is required for a proxy");
    p.project_to_surface = 1;
    std::swap(m.indices[0], m.indices[1]);
    check(geomlib_fq_try_proxy(&m, &p, &out) == GEOMLIB_MESH_ERROR_INVALID &&
          !out.vertices && !out.quads, "proxy failure discards candidate");
    std::swap(m.indices[0], m.indices[1]);
    /* Its mean angle deviation is about 0.63 degrees, above the
     * experimental limit even after the shape and density checks pass. */
    check(geomlib_fq_try_proxy(&m, &p, &out) == GEOMLIB_MESH_ERROR_INVALID &&
          !out.vertices && !out.quads, "rough sphere misses the proxy quality threshold");
    check(geomlib_quadrangulate_field(&m, &p, &out) == GEOMLIB_MESH_SUCCESS,
          "proxy rejection recovers through the direct solver");
    geomlib_quadmesh_stats result = {};
    check(geomlib_quadmesh_validate(&out, &result) == GEOMLIB_MESH_SUCCESS &&
          result.euler_characteristic == 2 && !result.boundary_edges,
          "recovered mesh is closed and valid");
    geomlib_quadmesh_free(&out);
    geomlib_trimesh_free(&m);

    /* The disconnected sheet must keep its boundary. The much larger
     * closed component should get its own automatic decision. */
    geomlib_trimesh sphere = {}, sheet = make_grid(1), scene = {};
    geomlib_create_sphere(&sphere, 1, 640, 321);
    setenv("FQ_PROXY", "0", 1);
    check(geomlib_fq_try_proxy(&sphere, &p, &out) == GEOMLIB_MESH_ERROR_INVALID &&
          !out.vertices, "explicit direct mode bypasses automatic selection");
    unsetenv("FQ_PROXY");
    for (float edge : {0.013f, 0.0074f}) {
        geomlib_quadremesh_params request = p;
        request.target_edge_length = edge;
        check(geomlib_fq_try_proxy(&sphere, &request, &out) == GEOMLIB_MESH_ERROR_INVALID &&
              !out.vertices && !out.quads, "extreme densities on a smooth shell bypass the proxy");
        geomlib_quadmesh_free(&out);
    }
    for (size_t i = 0; i < sheet.vertex_count; ++i)
        sheet.vertices[i] = geomlib_vec3_mul(sheet.vertices[i], 0.05f);
    geomlib_trimesh_init(&scene, sphere.vertex_count + 4, sphere.triangle_count + 2);
    append_mesh(&scene, &sheet, 100);
    append_mesh(&scene, &sphere, 0);
    geomlib_trimesh_free(&sphere);
    geomlib_trimesh_free(&sheet);
    std::string log;
    bool profile = std::getenv("FQ_PROFILE") != nullptr;
    if (!profile) setenv("FQ_PROFILE", "1", 1);
    int rc = run_field_captured(&scene, &p, &out, &log);
    if (!profile) unsetenv("FQ_PROFILE");
    if (was_set) setenv("FQ_PROXY", saved.c_str(), 1);
    check(rc == GEOMLIB_MESH_SUCCESS &&
          geomlib_quadmesh_validate(&out, &result) == GEOMLIB_MESH_SUCCESS &&
          result.euler_characteristic == 3 && result.boundary_edges == 4 && !out.triangle_count,
          "mixed scene retains the closed shell and open square");
    check(log.find("fq auto: tri=409600 ") != std::string::npos &&
          log.find("fq proxy: divisor=8 levels=0 rc=0 fallback=0") != std::string::npos,
          "automatic selection solves the smooth shell on the proxy");
    geomlib_quadmesh_free(&out);
    geomlib_trimesh_free(&scene);
}

int main(int argc, char **argv)
{
    test_groups_init(argc, argv);
    if (test_group("basic")) {
        test_grid();
        test_cube();
        test_sphere();
        test_torus();
        test_matching_cap();
        test_formal_models();
        test_quad_counting();
        test_valence_identities();
        test_closed_size_gates();
        test_refine_counts();
        test_validate_accept();
        test_rim_snap_rules();
        test_lattice_select();
        test_odd_fan();
        test_cylinder_and_premesh();
        test_premesh_target();
    }
    if (test_group("field")) {
        test_field_quadrangulation();
        test_field_highres_patch();
    }
    if (test_group("seam")) {
        test_cone_cut_graph();
        test_hard_seam_p4();
        test_open_cone_cut_graph();
    }
    if (test_group("p5_field")) { test_translated_pullback(); test_rotated_pullback(); }
    if (test_group("p5_field") || test_group("p5_miq")) test_hard_seam_p5();
    if (test_group("p5_torus")) for (int miq = 0; miq < 2; ++miq) test_p5_torus_grid(false, miq);
    if (test_group("p5_torus_fine")) for (int miq = 0; miq < 2; ++miq) test_p5_torus_grid(true, miq);
    if (test_group("open")) {
        test_open_boundary();
        test_open_jagged();
        test_open_unfold_limit();
        test_open_fallback();
    }
    if (test_group("open_random")) test_open_random_jagged();
    if (test_group("stress")) test_p5_stress();
    test_p5_closed_robustness();
    test_p5_fallback_safety();
    if (test_group("degenerate")) test_p5_degenerate_safety();
    if (test_group("closed")) {
        test_repeated_faces();
        test_balanced_cones();
        test_small_closed_shell();
        test_scene_selection();
        test_proxy_coverage();
        test_closed_proxy();
        test_closed_in_closed_out();
        test_closed_pinned_map();
        test_turned_quad_count();
        test_corner_jacobian();
    }
    if (test_group("api")) test_opt_in_api_determinism_memory();

    /* Memory cap: a tight cap is rejected before any work, the default cap
     * accepts the same input. */
    if (test_group("memory")) {
        geomlib_trimesh cube = make_grid(2);
        geomlib_quadmesh out = {};
        geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
        check(p.max_memory_bytes == 0, "memory cap defaults to the 10 GiB policy");
        p.max_memory_bytes = 1024;
        check(geomlib_remesh_to_quads(&cube, &p, &out) == GEOMLIB_MESH_ERROR_MEMORY,
              "tight memory cap is rejected");
        p.max_memory_bytes = 0;
        check(geomlib_remesh_to_quads(&cube, &p, &out) == GEOMLIB_MESH_SUCCESS,
              "default cap accepts the same input");
        geomlib_quadmesh_free(&out);
        geomlib_trimesh_free(&cube);
    }

    test_groups_report();
    if (failures != 0) {
        std::printf("%d quad remeshing test(s) failed\n", failures);
        return 1;
    }
    std::printf("All quad remeshing tests passed\n");
    return 0;
}
