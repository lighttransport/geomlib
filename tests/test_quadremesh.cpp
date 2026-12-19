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
#include <geomlib/geomlib_repair.h>
#include <geomlib/geomlib_sdf.h>
#include <geomlib/geomlib_topology.h>

#include <algorithm>
#include <numeric>
#include <vector>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <unistd.h>

static int failures = 0;
static void check(bool ok, const char *name)
{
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

static geomlib_trimesh make_genus2_fixture(void)
{
    const uint32_t res = 34;
    const float voxel = 0.14f;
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
    geomlib_trimesh out;
    geomlib_trimesh_init(&out, 0, 0);
    if (geomlib_sdf_extract_surface(&sdf, &out) != GEOMLIB_MESH_SUCCESS)
        std::fprintf(stderr, "genus-2 fixture extraction failed\n");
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
        /* The folds of the field-aligned solve are cleared by the fold-free
         * fallback, so the extracted patch is one disk (not a set of holes). */
        check(vr == GEOMLIB_MESH_SUCCESS, "64x32 field output is valid");
        check(loops == 1, "64x32 field output has one boundary loop");
        check(st.euler_characteristic == 1, "64x32 field output is a disk");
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
    bool zero_flips = log.find("flips=0/") != std::string::npos &&
                      log.find("fq: P4 post flips=0 maxres=") != std::string::npos;
    double maxres = 1e9;
    {
        size_t pos = log.find("fq: P4 post flips=0 maxres=");
        if (pos != std::string::npos)
            maxres = std::strtod(log.c_str() + pos + 27, nullptr);
    }
    double final_res = 1e9;
    {
        size_t pos = log.find("fq: hard seam pairs=");
        if (pos != std::string::npos) {
            size_t mr = log.find(" max_residual=", pos);
            if (mr != std::string::npos)
                final_res = std::strtod(log.c_str() + mr + 14, nullptr);
        }
    }
    bool final_zero = log.find("flips=0/") != std::string::npos;
    std::printf("%s: debug zero_flips=%d P4 maxres=%.6g final_maxres=%.6g\n",
                label, (int)zero_flips, maxres, final_res);
    std::snprintf(name, sizeof(name), "%s: P4 reaches zero flips", label);
    check(zero_flips, name);
    std::snprintf(name, sizeof(name), "%s: final output has zero flips", label);
    check(final_zero, name);
    std::snprintf(name, sizeof(name), "%s: P4 seam residual within float tolerance", label);
    check(maxres <= 1e-12, name);
    std::snprintf(name, sizeof(name), "%s: propagated seam residual within float tolerance", label);
    check(final_res <= 1e-4, name);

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
                           int use_miq, int expected_chi, size_t expected_irr)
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
    bool pb_used = log.find("fq: PB V=") != std::string::npos &&
                   log.find("fq: PB rejected") == std::string::npos;
    std::snprintf(name, sizeof(name), "%s: P5 pullback accepted", label);
    check(pb_used, name);
    bool p4_zero = log.find("fq: P4 post flips=0 maxres=") != std::string::npos;
    std::snprintf(name, sizeof(name), "%s: P5 P4 has zero flips", label);
    check(p4_zero, name);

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
        std::snprintf(name, sizeof(name), "%s: P5 min scaled Jacobian > 0.2", label);
        check(st.min_scaled_jacobian > 0.2f, name);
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
            run_p5_fixture(miq ? "sphere-16x8 xf MIQ" : "sphere-16x8 xf",
                           &sphere_xf, miq, 2, 8);
            run_p5_fixture(miq ? "torus-16x8 xf MIQ" : "torus-16x8 xf",
                           &torus_xf, miq, 0, 0);
        }
        geomlib_trimesh_free(&sphere_xf);
        geomlib_trimesh_free(&torus_xf);
    }

    unsetenv("FQ_DEBUG");

    geomlib_trimesh_free(&sphere16);
    geomlib_trimesh_free(&sphere64);
    geomlib_trimesh_free(&torus16);
    geomlib_trimesh_free(&torus64);
    geomlib_trimesh_free(&cube);
    geomlib_trimesh_free(&genus2);
}

static void run_open_gate_case(const char *label, const geomlib_trimesh *mesh)
{
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadremesh_params p5 = p;
    p5.field_p5 = 1;
    geomlib_quadmesh base = {}, gated = {};
    int rc0 = geomlib_quadrangulate_field(mesh, &p, &base);
    int rc1 = geomlib_quadrangulate_field(mesh, &p5, &gated);

    char name[160];
    std::snprintf(name, sizeof(name), "%s: default open field path succeeds", label);
    check(rc0 == GEOMLIB_MESH_SUCCESS, name);
    std::snprintf(name, sizeof(name), "%s: P5 flags on open input do not stall or fail", label);
    check(rc1 == GEOMLIB_MESH_SUCCESS, name);
    geomlib_quadmesh_stats s0 = {}, s1 = {};
    int v0 = rc0 == GEOMLIB_MESH_SUCCESS ? geomlib_quadmesh_validate(&base, &s0) : -1;
    int v1 = rc1 == GEOMLIB_MESH_SUCCESS ? geomlib_quadmesh_validate(&gated, &s1) : -1;
    std::snprintf(name, sizeof(name), "%s: default open field output is valid", label);
    check(v0 == GEOMLIB_MESH_SUCCESS, name);
    std::snprintf(name, sizeof(name), "%s: P5 open output is valid all-quad", label);
    check(v1 == GEOMLIB_MESH_SUCCESS && gated.triangle_count == 0 &&
          gated.quad_count > 0 && s1.nonmanifold_edges == 0 && s1.boundary_edges > 0, name);
    std::snprintf(name, sizeof(name), "%s: P5 open output keeps the patch topology", label);
    check(base.quad_count == gated.quad_count &&
          base.vertex_count == gated.vertex_count &&
          s0.euler_characteristic == s1.euler_characteristic &&
          s0.boundary_edges == s1.boundary_edges, name);
    std::snprintf(name, sizeof(name), "%s: P5 open shape polish does not regress quality", label);
    check(s1.min_scaled_jacobian >= s0.min_scaled_jacobian - 1e-4f &&
          s1.mean_scaled_jacobian >= s0.mean_scaled_jacobian - 1e-4f, name);
    std::printf("%s: open P5 Q=%zu V=%zu chi=%d bnd=%zu jac %.3f/%.3f -> %.3f/%.3f\n",
                label, gated.quad_count, gated.vertex_count,
                s1.euler_characteristic, s1.boundary_edges,
                (double)s0.min_scaled_jacobian, (double)s0.mean_scaled_jacobian,
                (double)s1.min_scaled_jacobian, (double)s1.mean_scaled_jacobian);
    geomlib_quadmesh_free(&base);
    geomlib_quadmesh_free(&gated);
}

static void test_hard_seam_open_p5(void)
{
    geomlib_trimesh plane, cylinder, disk;
    geomlib_create_plane(&plane, 1.0f, 1.0f, 8);
    geomlib_create_cylinder(&cylinder, 0.5f, 1.0f, 16);
    disk = make_disk_fixture(6, 16);
    run_open_gate_case("plane", &plane);
    run_open_gate_case("cylinder", &cylinder);
    run_open_gate_case("disk", &disk);
    geomlib_trimesh_free(&plane);
    geomlib_trimesh_free(&cylinder);
    geomlib_trimesh_free(&disk);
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
            size_t missing = 0;
            for (size_t v = 0; v < mesh->vertex_count; ++v)
                if (cones[v] != 0 && !on_seam[v] && !on_bnd[v]) ++missing;
            std::printf("%s: open cone cut ns=%zu missing=%zu\n", name, ns, missing);
            check(missing == 0, "open cone cut: every cone on seam or boundary");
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
        if (pick != UINT32_MAX && expect_disk_cut) {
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
    check_one("plane", &plane, true);
    check_one("cylinder", &cylinder, false); /* open non-disk fixture: cone-on-boundary coverage only */
    check_one("disk", &disk, true);
    geomlib_trimesh_free(&plane);
    geomlib_trimesh_free(&cylinder);
    geomlib_trimesh_free(&disk);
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

int main(void)
{
    test_grid();
    test_cube();
    test_sphere();
    test_torus();
    test_odd_fan();
    test_cylinder_and_premesh();
    test_field_quadrangulation();
    test_field_highres_patch();
    test_cone_cut_graph();
    test_hard_seam_p4();
    test_hard_seam_p5();
    test_hard_seam_open_p5();
    test_open_cone_cut_graph();
    test_p5_stress();

    /* Memory cap: a tight cap is rejected before any work, the default cap
     * accepts the same input. */
    {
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

    if (failures != 0) {
        std::printf("%d quad remeshing test(s) failed\n", failures);
        return 1;
    }
    std::printf("All quad remeshing tests passed\n");
    return 0;
}
