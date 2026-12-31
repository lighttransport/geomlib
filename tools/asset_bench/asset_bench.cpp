/* UV atlas quality on generated shapes, or on the mesh files given as arguments.
 * `--shape name` runs one shape, `--mode name` one mode, to run several side by side.
 * `--repair` repairs broken shapes instead; `--cells n` sets how fine they are,
 * `--grid n` the grid of the volumetric repair.
 * `--scan` reconstructs sampled shapes instead, from `--points n` points each; `--capture name`
 * picks how they were sampled ("splats" for splats). */
#include "scan_fixtures.h"

#include <chrono>
#include <cstdio>
#include <string>

struct mode {
    const char *name;
    geomlib_atlas_segmentation segmentation;
    geomlib_atlas_packing packing;
    geomlib_param_method method;
};

static const mode modes[] = {
    {"normals", GEOMLIB_ATLAS_SEG_AUTO, GEOMLIB_ATLAS_PACK_MAXRECTS, GEOMLIB_PARAM_LSCM},
    {"planar", GEOMLIB_ATLAS_SEG_PLANARITY, GEOMLIB_ATLAS_PACK_MAXRECTS, GEOMLIB_PARAM_LSCM},
    {"quality", GEOMLIB_ATLAS_SEG_MERGE, GEOMLIB_ATLAS_PACK_BITMAP, GEOMLIB_PARAM_SLIM},
};

static std::string only_shape, only_mode, only_capture;

static void run(const char *name, const geomlib_trimesh &input)
{
    double size = geomlib_vec3_length(geomlib_aabb_size(geomlib_trimesh_compute_aabb(&input)));
    for (const mode &m : modes) {
        if (!only_mode.empty() && only_mode != m.name) continue;
        geomlib_trimesh mesh;
        geomlib_trimesh_init(&mesh, input.vertex_count, input.triangle_count);
        for (size_t i = 0; i < input.vertex_count; ++i)
            geomlib_trimesh_add_vertex(&mesh, input.vertices[i], NULL, NULL);
        for (size_t t = 0; t < input.triangle_count; ++t)
            geomlib_trimesh_add_triangle(&mesh, input.indices[3 * t], input.indices[3 * t + 1],
                                         input.indices[3 * t + 2]);
        geomlib_atlas_params params = geomlib_atlas_params_default();
        params.segmentation = m.segmentation;
        params.packing = m.packing;
        params.parameterization = m.method;
        geomlib_atlas atlas = geomlib_atlas_create(64);
        auto start = std::chrono::steady_clock::now();
        int rc = geomlib_generate_atlas(&mesh, &params, &atlas);
        double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        if (rc) {
            std::printf("%-12s %-8s tris=%zu failed (%d) %.2fs\n", name, m.name, input.triangle_count, rc, s);
        } else {
            asset::uv_report r = asset::check_uvs(mesh, atlas, 1024, 4);
            std::printf("%-12s %-8s tris=%zu charts=%zu seam=%.2f stretch99=%.2f flipped=%zu "
                        "overlap=%zu close=%zu cover=%.1f%% %.2fs\n",
                        name, m.name, input.triangle_count, atlas.chart_count, r.seam / size, r.stretch99,
                        r.flipped, r.overlap, r.close, 100 * r.coverage, s);
        }
        std::fflush(stdout);
        geomlib_atlas_free(&atlas);
        geomlib_trimesh_free(&mesh);
    }
}

static void repair_line(const char *name, const char *how, int rc, const geomlib_trimesh *m, double s)
{
    if (rc) { std::printf("%-12s %-8s failed (%d) %.2fs\n", name, how, rc, s); return; }
    broken::report r = broken::check(*m);
    std::printf("%-12s %-8s tris=%zu parts=%d chi=%d open=%zu crowded=%zu turned=%zu pinched=%zu "
                "crossing=%zu volume=%.3f %.2fs\n", name, how, m->triangle_count, r.parts, r.chi, r.open,
                r.crowded, r.turned, r.pinched, r.crossing, r.volume, s);
    std::fflush(stdout);
}

static int run_repair(int cells, uint32_t grid)
{
    for (const broken::shape &shape : broken::all()) {
        if (!only_shape.empty() && only_shape != shape.name) continue;
        broken::soup soup = shape.build(cells);
        for (const char *how : {"input", "mesh", "wrap", "surface", "winding", "ball", "auto"}) {
            if (!only_mode.empty() && only_mode != how) continue;
            geomlib_trimesh m, out;
            if (!soup.mesh(&m)) return 1;
            int rc = 0;
            bool made = false;
            auto start = std::chrono::steady_clock::now();
            if (!std::strcmp(how, "mesh")) rc = geomlib_repair_mesh(&m, true);
            if (!std::strcmp(how, "surface")) rc = geomlib_repair_surface(&m, NULL, NULL);
            if (!std::strcmp(how, "winding") || !std::strcmp(how, "ball") || !std::strcmp(how, "auto")) {
                geomlib_volume_repair_params p = geomlib_volume_repair_params_default();
                geomlib_volume_repair_stats st;
                p.mode = how[0] == 'w' ? GEOMLIB_VOLUME_WINDING : how[0] == 'b' ? GEOMLIB_VOLUME_WRAP
                                                                                : GEOMLIB_VOLUME_AUTO;
                p.cells = grid;
                p.num_threads = 4;
                rc = geomlib_repair_volume(&m, &p, &out, &st);
                made = rc == 0;
                std::printf("  mode %d closed %zu thin %zu cavities %zu left %zu memory %.1f MiB\n", (int)st.mode,
                            st.closed_edges, st.thin_points, st.cavities, st.crossing_pairs, st.peak_memory / 1048576.0);
            }
            if (!std::strcmp(how, "wrap")) {
                geomlib_alpha_wrap_params p = geomlib_alpha_wrap_params_default();
                p.resolution = 128;
                rc = geomlib_alpha_wrap(&m, &p, &out);
                made = rc == 0;
            }
            double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            repair_line(shape.name, how, rc, made ? &out : &m, s);
            if (made) geomlib_trimesh_free(&out);
            geomlib_trimesh_free(&m);
        }
    }
    return 0;
}

static int run_scan(size_t points, uint32_t grid, int depth)
{
    std::vector<std::string> captures = scan::captures();
    captures.push_back("splats");
    for (const scan::shape &shape : scan::shapes()) {
        if (!only_shape.empty() && only_shape != shape.name) continue;
        for (const std::string &capture : captures) {
            if (!only_capture.empty() && only_capture != capture) continue;
            geomlib_pointcloud cloud;
            if (capture == "splats") {
                scan::splats s = scan::capture_splats(shape, points);
                geomlib_gaussians_sample_points(s.position.data(), s.scale.data(), s.rotation.data(), s.count(), 4,
                                                &cloud);
            } else {
                scan::capture(shape, capture, points).pointcloud(&cloud, true);
            }
            for (const char *how : {"poisson_true", "poisson", "cubes", "screened"}) {
                if (!only_mode.empty() && only_mode != how) continue;
                geomlib_trimesh out;
                int rc;
                if (capture == "splats" && !std::strcmp(how, "poisson_true")) continue;
                auto start = std::chrono::steady_clock::now();
                if (!std::strcmp(how, "screened")) {
                    geomlib_pointcloud ready;
                    geomlib_prepare_params pp = geomlib_prepare_params_default();
                    geomlib_screened_poisson_params sp = geomlib_screened_poisson_params_default();
                    geomlib_screened_poisson_stats st;
                    pp.normals = capture == "splats" ? GEOMLIB_POINT_NORMALS_ORIENT : GEOMLIB_POINT_NORMALS_ESTIMATE;
                    pp.num_threads = sp.num_threads = 4;
                    if (capture == "splats") {
                        scan::splats s = scan::capture_splats(shape, points);
                        geomlib_pointcloud_free(&cloud);
                        geomlib_splats_to_points(s.position.data(), s.scale.data(), s.rotation.data(),
                                                 s.opacity.data(), s.count(), NULL, &cloud, NULL);
                    }
                    sp.depth = depth;
                    geomlib_prepare_stats ps;
                    rc = geomlib_prepare_points(&cloud, &pp, &ready, NULL, &ps);
                    sp.min_cell = 3 * ps.noise;
                    double before = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                    if (!rc) rc = geomlib_reconstruct_screened_poisson(&ready, &sp, &out, NULL, &st);
                    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                    std::string name = std::string(shape.name) + "/" + capture;
                    if (rc) { std::printf("%-15s %-12s failed (%d) %.2fs\n", name.c_str(), how, rc, s); continue; }
                    broken::report r = broken::check(out, false);
                    scan::fit f = scan::compare(out, shape);
                    double cell = st.cell_size;
                    std::printf("%-15s %-12s tris=%zu parts=%d/%d chi=%d/%d bad=%zu cross=%zu depth=%d cells: mean=%.2f "
                                "worst=%.1f back=%.2f gap=%.1f it=%d %.0f MiB %.2f+%.2fs\n", name.c_str(), how,
                                out.triangle_count, r.parts, shape.parts, r.chi, shape.chi,
                                r.open + r.crowded + r.turned + r.pinched, st.crossing_pairs, st.depth, f.mean / cell,
                                f.worst / cell, f.back / cell, f.gap / cell, st.iterations,
                                st.peak_memory / 1048576.0, before, s - before);
                    std::fflush(stdout);
                    geomlib_trimesh_free(&out);
                    geomlib_pointcloud_free(&ready);
                    continue;
                }
                geomlib_vec3 *given = cloud.normals;
                std::vector<geomlib_vec3> normals(cloud.point_count);
                if (std::strcmp(how, "poisson_true")) {
                    geomlib_normal_orient_params o = geomlib_normal_orient_params_default();
                    o.use_emst = false;
                    geomlib_normal_estimate_orient(cloud.points, cloud.point_count, &o, normals.data(), NULL);
                    cloud.normals = normals.data();
                }
                if (std::strcmp(how, "cubes")) {
                    geomlib_poisson_params p = geomlib_poisson_params_default();
                    p.resolution = grid;
                    rc = geomlib_reconstruct_poisson(&cloud, &p, &out);
                } else {
                    geomlib_surface_params p = geomlib_surface_params_default(GEOMLIB_SURFACE_MARCHING_CUBES);
                    p.voxel_size = 2.4f * shape.reach / (float)grid;
                    rc = geomlib_reconstruct_surface(&cloud, &p, &out);
                }
                cloud.normals = given;
                double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                std::string name = std::string(shape.name) + "/" + capture;
                if (rc) { std::printf("%-15s %-12s failed (%d) %.2fs\n", name.c_str(), how, rc, s); continue; }
                broken::report r = broken::check(out, false);
                scan::fit f = scan::compare(out, shape);
                double cell = 2.0 * shape.reach / grid;
                std::printf("%-15s %-12s tris=%zu parts=%d/%d chi=%d/%d open=%zu cells: mean=%.2f worst=%.1f "
                            "back=%.2f gap=%.1f %.2fs\n", name.c_str(), how, out.triangle_count, r.parts,
                            shape.parts, r.chi, shape.chi, r.open, f.mean / cell, f.worst / cell, f.back / cell,
                            f.gap / cell, s);
                std::fflush(stdout);
                geomlib_trimesh_free(&out);
            }
            geomlib_pointcloud_free(&cloud);
        }
    }
    return 0;
}

int main(int argc, char **argv)
{
    geomlib_trimesh m;
    std::vector<std::string> files;
    bool repair = false, scans = false;
    size_t points = 20000;
    int depth = 8;
    int cells = 40;
    uint32_t grid = 128;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--shape" && i + 1 < argc) only_shape = argv[++i];
        else if (a == "--mode" && i + 1 < argc) only_mode = argv[++i];
        else if (a == "--cells" && i + 1 < argc) cells = std::atoi(argv[++i]);
        else if (a == "--grid" && i + 1 < argc) grid = (uint32_t)std::atoi(argv[++i]);
        else if (a == "--repair") repair = true;
        else if (a == "--scan") scans = true;
        else if (a == "--depth" && i + 1 < argc) depth = std::atoi(argv[++i]);
        else if (a == "--points" && i + 1 < argc) points = (size_t)std::atol(argv[++i]);
        else if (a == "--capture" && i + 1 < argc) only_capture = argv[++i];
        else files.push_back(a);
    }
    if (repair) return run_repair(cells, grid);
    if (scans) return run_scan(points, grid, depth);
    for (size_t i = 0; i < files.size(); ++i) {
        std::FILE *f = std::fopen(files[i].c_str(), "rb");
        std::string data;
        std::vector<char> buffer(65536);
        size_t n;
        if (!f) { std::printf("cannot open input %zu\n", i + 1); return 1; }
        while ((n = std::fread(buffer.data(), 1, buffer.size(), f)) > 0) data.append(buffer.data(), n);
        std::fclose(f);
        if (geomlib_mesh_load_mem(&m, NULL, data.data(), data.size()) != GEOMLIB_IO_SUCCESS) {
            std::printf("cannot read input %zu\n", i + 1);
            return 1;
        }
        run(("input" + std::to_string(i + 1)).c_str(), m);
        geomlib_trimesh_free(&m);
    }
    if (!files.empty()) return 0;
    const std::pair<const char *, std::function<bool()>> shapes[] = {
        {"bevel_box", [&] { return asset::bevel_box(&m); }},
        {"genus2", [&] { return asset::genus2(48, &m); }},
        {"shell", [&] { return asset::shell(56, &m); }},
        {"scan_patch", [&] { return asset::scan_patch(80, &m); }},
        {"blob", [&] { return asset::blob(48, 0.0f, &m); }},
        {"noisy_blob", [&] { return asset::blob(64, 0.04f, &m); }},
        {"noisy_fine", [&] { return asset::blob(128, 0.04f, &m); }},
    };
    for (auto &s : shapes) {
        if (!only_shape.empty() && only_shape != s.first) continue;
        if (!s.second()) { std::printf("%s: cannot build\n", s.first); return 1; }
        run(s.first, m);
        geomlib_trimesh_free(&m);
    }
    return 0;
}
