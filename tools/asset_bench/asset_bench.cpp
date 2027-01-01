/* UV atlas quality on generated shapes, or on the mesh files given as arguments.
 * `--shape name` runs one shape, `--mode name` one mode, to run several side by side.
 * `--repair` repairs broken shapes instead; `--cells n` sets how fine they are,
 * `--grid n` the grid of the volumetric repair.
 * `--scan` reconstructs sampled shapes instead, from `--points n` points each; `--capture name`
 * picks how they were sampled ("splats" for splats). */
#include "converted.h"
#include "scan_fixtures.h"

#include <chrono>
#include <cmath>
#include <cstdlib>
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

/* A file from scripts/convert_asset.py with points or splats -> a mesh with colors */
static int run_points(const std::string &path, int depth, float trim, float length, float tunnel, int smooth,
                      bool preserve_regular, const geomlib_vec3 *viewpoint,
                      const std::vector<geomlib_aabb> &protected_regions,
                      const std::vector<float> &box, const std::string &to)
{
    converted c;
    if (!read_converted(path.c_str(), &c) || c.faces) { std::printf("cannot read points or splats\n"); return 1; }
    geomlib_from_points_params p = geomlib_from_points_params_default();
    geomlib_from_points_stats st;
    geomlib_trimesh out;
    float *colors = NULL;
    int rc;
    p.num_threads = 4;
    p.poisson.depth = depth;
    p.poisson.trim = trim;
    p.clean.target_length = length;
    p.smoothing_iterations = smooth;
    p.clean.preserve_regular_tunnels = preserve_regular;
    p.clean.protected_tunnel_regions = protected_regions.data();
    p.clean.protected_tunnel_region_count = protected_regions.size();
    p.prepare.viewpoint = viewpoint;
    if (tunnel >= 0) p.max_tunnel = tunnel;
    if (box.size() == 6) {
        p.crop = true;
        p.region.min = geomlib_vec3_create(box[0], box[1], box[2]);
        p.region.max = geomlib_vec3_create(box[3], box[4], box[5]);
    }
    auto start = std::chrono::steady_clock::now();
    if (c.splats.count()) {
        rc = geomlib_mesh_from_splats(c.splats.position.data(), c.splats.scale.data(), c.splats.rotation.data(),
                                      c.splats.opacity.data(), c.splats.count(), c.splats.color.data(), 3, &p, &out,
                                      &colors, &st);
    } else {
        std::vector<float> given;
        for (geomlib_vec3 v : c.points.colors) { given.push_back(v.x); given.push_back(v.y); given.push_back(v.z); }
        geomlib_pointcloud cloud;
        std::memset(&cloud, 0, sizeof cloud);
        cloud.points = c.points.points.data();
        cloud.normals = c.points.normals.empty() ? NULL : c.points.normals.data();
        cloud.point_count = c.points.points.size();
        rc = geomlib_mesh_from_points(&cloud, given.empty() ? NULL : given.data(), 3, &p, &out,
                                      given.empty() ? NULL : &colors, &st);
    }
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::printf("prepare: repeated=%zu outliers=%zu small=%zu used=%zu spacing=%g noise=%g disagree=%.4f\n",
                st.prepare.repeated, st.prepare.outliers, st.prepare.small_groups, st.points_used, st.prepare.spacing,
                st.prepare.noise, st.prepare.disagreement);
    if (rc) { std::printf("failed (%d) %.2fs\n", rc, s); return 1; }
    std::printf("tunnels: %zu of %zu removed, %zu blocked\n", st.tunnels.removed, st.tunnels.before, st.tunnels.blocked);
    broken::report r = broken::check(out, false);
    std::printf("mesh: tris=%zu parts=%d chi=%d open=%zu bad=%zu cross=%zu depth=%d cell=%g %.0f MiB %.2fs\n",
                out.triangle_count, r.parts, r.chi, r.open, r.crowded + r.turned + r.pinched, st.poisson.crossing_pairs,
                st.poisson.depth, st.poisson.cell_size, st.poisson.peak_memory / 1048576.0, s);
    if (!to.empty()) {
        std::FILE *f = std::fopen(to.c_str(), "wb");
        if (!f) { std::printf("cannot write\n"); return 1; }
        for (size_t v = 0; v < out.vertex_count; ++v) {
            std::fprintf(f, "v %.7g %.7g %.7g", out.vertices[v].x, out.vertices[v].y, out.vertices[v].z);
            if (colors) std::fprintf(f, " %.4g %.4g %.4g", colors[3 * v], colors[3 * v + 1], colors[3 * v + 2]);
            std::fputc('\n', f);
        }
        for (size_t t = 0; t < out.triangle_count; ++t)
            std::fprintf(f, "f %u %u %u\n", out.indices[3 * t] + 1, out.indices[3 * t + 1] + 1, out.indices[3 * t + 2] + 1);
        std::fclose(f);
    }
    std::free(colors);
    geomlib_trimesh_free(&out);
    return 0;
}

int main(int argc, char **argv)
{
    geomlib_trimesh m;
    std::vector<std::string> files;
    bool repair = false, scans = false;
    size_t points = 20000;
    int depth = 8;
    int smooth = 0;
    bool preserve_regular = false, have_viewpoint = false;
    geomlib_vec3 viewpoint = {};
    float trim = 0, length = 0, tunnel = -1;
    std::string from, to;
    std::vector<float> box;
    std::vector<geomlib_aabb> protected_regions;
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
        else if (a == "--from" && i + 1 < argc) from = argv[++i];     /* points or splats */
        else if (a == "--to" && i + 1 < argc) to = argv[++i];
        else if (a == "--box" && i + 6 < argc)                        /* min x y z max x y z */
            for (int k = 0; k < 6; ++k) box.push_back((float)std::atof(argv[++i]));
        else if (a == "--protect-tunnel") {
            if (argc - i <= 6) return 1;
            float bounds[6];
            for (float &value : bounds) {
                char *end = NULL;
                value = std::strtof(argv[++i], &end);
                if (end == argv[i] || *end || !std::isfinite(value)) return 1;
            }
            for (int k = 0; k < 3; ++k) if (bounds[k] > bounds[k + 3]) return 1;
            protected_regions.push_back({{bounds[0], bounds[1], bounds[2]}, {bounds[3], bounds[4], bounds[5]}});
        }
        else if (a == "--preserve-regular") preserve_regular = true;
        else if (a == "--viewpoint" && i + 3 < argc) {
            viewpoint.x = (float)std::atof(argv[++i]);
            viewpoint.y = (float)std::atof(argv[++i]);
            viewpoint.z = (float)std::atof(argv[++i]);
            have_viewpoint = true;
        }
        else if (a == "--smooth" && i + 1 < argc) smooth = std::atoi(argv[++i]);
        else if (a == "--tunnel" && i + 1 < argc) tunnel = (float)std::atof(argv[++i]);   /* in cells */
        else if (a == "--trim" && i + 1 < argc) trim = (float)std::atof(argv[++i]);
        else if (a == "--length" && i + 1 < argc) length = (float)std::atof(argv[++i]);
        else if (a == "--depth" && i + 1 < argc) depth = std::atoi(argv[++i]);
        else if (a == "--points" && i + 1 < argc) points = (size_t)std::atol(argv[++i]);
        else if (a == "--capture" && i + 1 < argc) only_capture = argv[++i];
        else files.push_back(a);
    }
    if (!from.empty())
        return run_points(from, depth, trim, length, tunnel, smooth, preserve_regular,
                          have_viewpoint ? &viewpoint : NULL, protected_regions, box, to);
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
