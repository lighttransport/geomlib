/*
 * field_bench - quality table for the two quad remeshing paths.
 *
 * For each fixture it runs the triangle-pairing path, the field-aligned
 * pipeline with the default field and the field-aligned pipeline with the MIQ
 * field, and reports the same geometric metrics for all of them together with
 * the field diagnostics (cone count, index sum, intrinsic roughness, cone-cut
 * size) and the quad patch topology (boundary loops, closedness).
 *
 * Usage: field_bench [--p5] [--time] [fixture-name ...]
 *   --p5    also run the gated P5 pullback rows (closed manifold fixtures only)
 *   --time  print per-path TIMING lines
 */
#include <geomlib/geomlib_cross_field.h>
#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_optimize.h>
#include <geomlib/geomlib_parameterization.h>
#include <geomlib/geomlib_quadremesh.h>
#include <geomlib/geomlib_sdf.h>
#include <geomlib/geomlib_topology.h>

#include "metrics.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <string>
#include <vector>

struct Fixture {
    std::string name;
    geomlib_trimesh mesh;
};

/* Field diagnostics measured on the input mesh (not on the pipeline's copy). */
struct FieldStats {
    int cones = 0;        /* |4 chi| unit cones */
    int index_sum = 0;    /* quarter-index sum (4 chi) */
    int rough_edges = 0;  /* edges with > 20 degree transport residual */
    int edges = 0;
    double energy = 0.0;  /* sum of squared residuals (radians^2) */
    size_t cone_cut = 0;  /* seam edges of the cone cut graph */
    bool ok = false;
};

static geomlib_trimesh make_torus(int nu, int nv) {
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, (size_t)nu * nv, (size_t)nu * nv * 2);
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            float a = 6.2831853f * i / nu, b = 6.2831853f * j / nv;
            float rr = 1.0f + 0.35f * cosf(b);
            geomlib_trimesh_add_vertex(
                &t, geomlib_vec3_create(rr * cosf(a), rr * sinf(a), 0.35f * sinf(b)), 0, 0);
        }
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            uint32_t a = (uint32_t)(j * nu + i), b = (uint32_t)(j * nu + (i + 1) % nu);
            uint32_t c = (uint32_t)(((j + 1) % nv) * nu + (i + 1) % nu);
            uint32_t d = (uint32_t)(((j + 1) % nv) * nu + i);
            geomlib_trimesh_add_triangle(&t, a, b, c);
            geomlib_trimesh_add_triangle(&t, a, c, d);
        }
    return t;
}

/* Welded unit cube (geomlib_create_box returns a per-face soup). */
static geomlib_trimesh make_cube(void) {
    geomlib_trimesh soup;
    geomlib_create_box(&soup, 1.0f, 1.0f, 1.0f);
    geomlib_weld_result wr = geomlib_weld_vertices(&soup, 1e-6f);
    if (wr.unique_vertex_count == 0 || geomlib_apply_weld_result(&soup, &wr) != GEOMLIB_MESH_SUCCESS)
        std::fprintf(stderr, "field_bench: cube weld failed, using the soup\n");
    geomlib_weld_result_free(&wr);
    return soup;
}

/* Curved open disk: a polar grid with a shallow dome, genus 0, one boundary. */
static geomlib_trimesh make_disk(int rings, int sectors) {
    geomlib_trimesh t;
    geomlib_trimesh_init(&t, (size_t)(1 + rings * sectors),
                         (size_t)(sectors + 2 * (rings - 1) * sectors));
    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(0.0f, 0.0f, 0.06f), 0, 0);
    for (int r = 1; r <= rings; ++r) {
        float rad = (float)r / (float)rings;
        float z = 0.06f * (1.0f - rad * rad);
        for (int s = 0; s < sectors; ++s) {
            float a = 6.2831853f * (float)s / (float)sectors;
            geomlib_trimesh_add_vertex(
                &t, geomlib_vec3_create(rad * cosf(a), rad * sinf(a), z), 0, 0);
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

/* Genus-2 fixture: the union of two overlapping solid tori (two donuts fused
 * across a bridge), extracted from an analytic signed distance field. */
static float torus_sdf(geomlib_vec3 p, float cx, float major, float minor) {
    float qx = sqrtf((p.x - cx) * (p.x - cx) + p.y * p.y) - major;
    return sqrtf(qx * qx + p.z * p.z) - minor;
}

static geomlib_trimesh make_genus2(void) {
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
                geomlib_vec3 p = geomlib_vec3_create(sdf.origin.x + voxel * (float)x,
                                                     sdf.origin.y + voxel * (float)y,
                                                     sdf.origin.z + voxel * (float)z);
                float f1 = torus_sdf(p, -0.6f, 0.8f, 0.45f);
                float f2 = torus_sdf(p, 0.6f, 0.8f, 0.45f);
                values[(size_t)z * res * res + (size_t)y * res + x] = fminf(f1, f2);
            }
    sdf.values = values.data();
    geomlib_trimesh out;
    geomlib_trimesh_init(&out, 0, 0);
    if (geomlib_sdf_extract_surface(&sdf, &out) != GEOMLIB_MESH_SUCCESS)
        std::fprintf(stderr, "field_bench: genus-2 extraction failed\n");
    return out;
}

/* Intrinsic field quality: cones, quarter index sum and the transport residual
 * (same metric as tests/test_cross_field.cpp). */
static FieldStats measure_field(const geomlib_trimesh &m, const geomlib_orientation_field &of) {
    FieldStats fs;
    if (of.count != m.vertex_count) return fs;
    fs.ok = true;
    int32_t *idx = nullptr;
    if (geomlib_orientation_field_index(&m, &of, &idx) == GEOMLIB_MESH_SUCCESS && idx) {
        long long sum = 0;
        for (size_t i = 0; i < m.vertex_count; ++i) sum += idx[i];
        fs.index_sum = (int)sum;
        std::free(idx);
    }
    int32_t *cones = nullptr;
    size_t ncones = 0;
    if (geomlib_orientation_field_cones(&m, &of, &cones, &ncones) == GEOMLIB_MESH_SUCCESS) {
        fs.cones = (int)ncones;
        uint32_t *seams = nullptr;
        size_t ns = 0;
        if (geomlib_cut_graph_through_cones(&m, cones, &seams, &ns) == GEOMLIB_MESH_SUCCESS) {
            fs.cone_cut = ns;
            std::free(seams);
        }
        std::free(cones);
    }
    geomlib_vertex_adjacency adj = geomlib_build_vertex_adjacency(&m);
    if (adj.neighbor_counts) {
        const float q = 1.57079632679f;
        for (size_t i = 0; i < of.count; ++i)
            for (size_t k = 0; k < adj.neighbor_counts[i]; ++k) {
                uint32_t nb = adj.neighbors[i][k];
                if (i >= nb) continue;
                float delta = 0.0f;
                if (geomlib_transport_angle(&m, (uint32_t)i, nb, &delta) != GEOMLIB_MESH_SUCCESS)
                    continue;
                float ai = atan2f(geomlib_vec3_dot(of.directions[i], of.frame_y[i]),
                                  geomlib_vec3_dot(of.directions[i], of.frame_x[i]));
                float aj = atan2f(geomlib_vec3_dot(of.directions[nb], of.frame_y[nb]),
                                  geomlib_vec3_dot(of.directions[nb], of.frame_x[nb]));
                float diff = aj + delta - ai;
                diff -= floorf(diff / q + 0.5f) * q;
                ++fs.edges;
                if (fabsf(diff) > 0.2f) ++fs.rough_edges;
                fs.energy += (double)diff * (double)diff;
            }
        geomlib_vertex_adjacency_free(&adj);
    }
    return fs;
}

/* Number of boundary loops of the output patch (0 when closed). */
static size_t boundary_loop_count(const geomlib_quadmesh &q) {
    std::vector<std::pair<uint32_t, uint32_t>> edges;
    auto add_face = [&](const uint32_t *f, int n) {
        for (int i = 0; i < n; ++i) {
            uint32_t a = f[i], b = f[(i + 1) % n];
            if (a > b) std::swap(a, b);
            edges.push_back({a, b});
        }
    };
    for (size_t i = 0; i < q.quad_count; ++i) add_face(&q.quads[4 * i], 4);
    for (size_t i = 0; i < q.triangle_count; ++i) add_face(&q.triangles[3 * i], 3);
    std::sort(edges.begin(), edges.end());
    std::vector<std::pair<uint32_t, uint32_t>> bedges;
    for (size_t i = 0; i < edges.size();) {
        size_t j = i;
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
    for (const auto &e : bedges) {
        uint32_t a = find(e.first), b = find(e.second);
        if (a != b) parent[a] = b;
        isb[e.first] = isb[e.second] = 1;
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

static void report(const char *fixture, const char *path, geomlib_quadmesh *q,
                   const geomlib_trimesh *input, const FieldStats *fs,
                   double seconds = -1.0) {
    CompareResult r;
    r.method = path;
    r.input = fixture;
    r.input_triangles = input->triangle_count;
    geomlib_quadmesh_compute_stats(q, &r.stats);
    add_hausdorff(r, *input, *q);
    const geomlib_quadmesh_stats &st = r.stats;
    size_t loops = boundary_loop_count(*q);
    std::printf("%-14s %-7s Q=%4zu T=%3zu jac=%.3f/%.3f plan=%.5f hd=%.3f(%.3f) "
                "irr=%3zu bnd=%4zu loops=%2zu nm=%zu chi=%2d closed=%d",
                fixture, path, q->quad_count, q->triangle_count, st.min_scaled_jacobian,
                st.mean_scaled_jacobian, st.mean_planarity_error, r.hausdorff_lower,
                r.hausdorff_upper, st.irregular_vertices, st.boundary_edges,
                loops, st.nonmanifold_edges, st.euler_characteristic,
                st.boundary_edges == 0 ? 1 : 0);
    if (fs && fs->ok) {
        std::printf(" cones=%3d isum=%3d rough=%4d/%d energy=%.3f cutE=%3zu", fs->cones,
                    fs->index_sum, fs->rough_edges, fs->edges, fs->energy, fs->cone_cut);
    } else if (fs) {
        std::printf(" cones=  ? isum=  ? rough=   ?/? energy=? cutE=  ?");
    }
    geomlib_quadmesh_stats vst = {};
    if (geomlib_quadmesh_validate(q, &vst) != GEOMLIB_MESH_SUCCESS)
        std::printf(" INVALID");
    if (seconds >= 0.0)
        std::printf(" time=%.3fs", seconds);
    std::printf("\n");
    if (std::getenv("FQ_HIST")) {
        std::fprintf(stderr, "fq: hist %s %s V=%zu Q=%zu T=%zu val:", fixture, path,
                     st.vertex_count, st.quad_count, st.triangle_count);
        for (int vi = 0; vi < 16; ++vi)
            if (st.valence_histogram[vi])
                std::fprintf(stderr, " %d:%u", vi, st.valence_histogram[vi]);
        std::fprintf(stderr, " irr=%zu\n", st.irregular_vertices);
    }
}

static bool input_is_closed_manifold(const geomlib_trimesh &m)
{
    geomlib_manifold_analysis a = geomlib_analyze_manifold(&m);
    bool ok = a.is_manifold && a.is_closed;
    geomlib_manifold_analysis_free(&a);
    return ok;
}

static void run_p5(const Fixture &fx, bool use_miq, const FieldStats *fs,
                   bool timing);

static void run(const Fixture &fx, bool include_p5, bool timing) {
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh q = {};
    auto tp0 = std::chrono::steady_clock::now();
    int prc = geomlib_remesh_to_quads(&fx.mesh, &p, &q);
    auto tp1 = std::chrono::steady_clock::now();
    double psec = std::chrono::duration<double>(tp1 - tp0).count();
    if (timing)
        std::printf("TIMING %-14s %-9s rc=%d %.3fs\n", fx.name.c_str(), "pair",
                    prc, psec);
    if (prc == GEOMLIB_MESH_SUCCESS) {
        report(fx.name.c_str(), "pair", &q, &fx.mesh, nullptr,
               timing ? psec : -1.0);
        geomlib_quadmesh_free(&q);
    } else {
        std::printf("%-14s pair    (failed)\n", fx.name.c_str());
    }

    geomlib_orientation_field of = geomlib_orientation_field_create(0);
    FieldStats plain;
    if (geomlib_compute_orientation_field(&fx.mesh, &of) == GEOMLIB_MESH_SUCCESS) {
        plain = measure_field(fx.mesh, of);
        q = {};
        unsetenv("FQ_MIQ");
        {
            auto t0 = std::chrono::steady_clock::now();
            int frc = geomlib_quadrangulate_field(&fx.mesh, &p, &q);
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            if (timing)
                std::printf("TIMING %-14s %-9s rc=%d %.3fs\n", fx.name.c_str(),
                            "field", frc, sec);
            if (frc == GEOMLIB_MESH_SUCCESS) {
                report(fx.name.c_str(), "field", &q, &fx.mesh, &plain,
                       timing ? sec : -1.0);
                geomlib_quadmesh_free(&q);
            } else {
                std::printf("%-14s field   (failed rc=%d)\n", fx.name.c_str(), frc);
            }
        }
    }
    geomlib_orientation_field_free(&of);

    geomlib_orientation_field mf = geomlib_orientation_field_create(0);
    FieldStats miq;
    if (geomlib_compute_orientation_field_miq(&fx.mesh, &mf) == GEOMLIB_MESH_SUCCESS) {
        miq = measure_field(fx.mesh, mf);
        q = {};
        setenv("FQ_MIQ", "1", 1);
        {
            auto t0 = std::chrono::steady_clock::now();
            int frc = geomlib_quadrangulate_field(&fx.mesh, &p, &q);
            auto t1 = std::chrono::steady_clock::now();
            double sec = std::chrono::duration<double>(t1 - t0).count();
            if (timing)
                std::printf("TIMING %-14s %-9s rc=%d %.3fs\n", fx.name.c_str(),
                            "field-miq", frc, sec);
            if (frc == GEOMLIB_MESH_SUCCESS) {
                report(fx.name.c_str(), "field-miq", &q, &fx.mesh, &miq,
                       timing ? sec : -1.0);
                geomlib_quadmesh_free(&q);
            } else {
                std::printf("%-14s field-miq (failed rc=%d)\n", fx.name.c_str(), frc);
            }
        }
        unsetenv("FQ_MIQ");
    }
    geomlib_orientation_field_free(&mf);

    if (include_p5) {
        if (!input_is_closed_manifold(fx.mesh)) {
            std::printf("%-14s %-9s (skipped: input is not a closed manifold)\n",
                        fx.name.c_str(), "p5");
            std::printf("%-14s %-9s (skipped: input is not a closed manifold)\n",
                        fx.name.c_str(), "p5-miq");
        } else {
            run_p5(fx, false, &plain, timing);
            run_p5(fx, true, &miq, timing);
        }
    }
}

static void run_p5(const Fixture &fx, bool use_miq, const FieldStats *fs,
                   bool timing) {
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    geomlib_quadmesh q = {};
    const char *path = use_miq ? "p5-miq" : "p5";
    /* Full closed-fixture P5 gate from plan.md/docs: the three core flags plus
     * P4 early and no-unpinch; without them sphere/torus fall back to legacy. */
    setenv("FQ_QEX", "1", 1);
    setenv("FQ_HARD_SEAM", "1", 1);
    setenv("FQ_CONECUT", "1", 1);
    setenv("FQ_P4_EARLY", "1", 1);
    setenv("FQ_NO_UNPINCH", "1", 1);
    if (use_miq) setenv("FQ_MIQ", "1", 1);
    else unsetenv("FQ_MIQ");
    auto t0 = std::chrono::steady_clock::now();
    int frc = geomlib_quadrangulate_field(&fx.mesh, &p, &q);
    auto t1 = std::chrono::steady_clock::now();
    double sec = std::chrono::duration<double>(t1 - t0).count();
    if (timing)
        std::printf("TIMING %-14s %-9s rc=%d %.3fs\n", fx.name.c_str(), path,
                    frc, sec);
    if (frc == GEOMLIB_MESH_SUCCESS) {
        report(fx.name.c_str(), path, &q, &fx.mesh, fs,
               timing ? sec : -1.0);
        geomlib_quadmesh_free(&q);
    } else {
        std::printf("%-14s %-9s (failed rc=%d)\n", fx.name.c_str(), path, frc);
    }
    unsetenv("FQ_MIQ");
    unsetenv("FQ_QEX");
    unsetenv("FQ_HARD_SEAM");
    unsetenv("FQ_CONECUT");
    unsetenv("FQ_P4_EARLY");
    unsetenv("FQ_NO_UNPINCH");
}

int main(int argc, char **argv) {
    bool include_p5 = false;
    bool timing = false;
    std::vector<std::string> selected_names;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--p5")) include_p5 = true;
        else if (!std::strcmp(argv[i], "--time")) timing = true;
        else if (argv[i][0] == '-') {
            std::fprintf(stderr, "field_bench: unknown option %s\n", argv[i]);
            return 2;
        } else selected_names.push_back(argv[i]);
    }
    std::vector<Fixture> fixtures;
    {
        Fixture fx;
        fx.name = "cube";
        fx.mesh = make_cube();
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "sphere-16x8";
        geomlib_create_sphere(&fx.mesh, 1.0f, 16, 8);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "sphere-64x32";
        geomlib_create_sphere(&fx.mesh, 1.0f, 64, 32);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "torus-16x8";
        fx.mesh = make_torus(16, 8);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "torus-64x32";
        fx.mesh = make_torus(64, 32);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "cylinder";
        geomlib_create_cylinder(&fx.mesh, 0.5f, 1.0f, 32);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "disk";
        fx.mesh = make_disk(6, 16);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "plane";
        geomlib_create_plane(&fx.mesh, 1.0f, 1.0f, 8);
        fixtures.push_back(fx);
    }
    {
        Fixture fx;
        fx.name = "genus-2";
        fx.mesh = make_genus2();
        fixtures.push_back(fx);
    }
    std::printf("fixture        path    metrics (min/mean scaled Jacobian, mean planarity, "
                "Hausdorff lower(upper), irregular, boundary, loops, nonmanifold, Euler, "
                "closed; field: cones, index sum, rough edges, residual energy, cone-cut edges)\n");
    for (const Fixture &fx : fixtures) {
        bool selected = selected_names.empty();
        for (const std::string &name : selected_names)
            if (fx.name == name) selected = true;
        if (selected) run(fx, include_p5, timing);
    }
    for (Fixture &fx : fixtures) geomlib_trimesh_free(&fx.mesh);
    return 0;
}
