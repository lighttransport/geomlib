/* UV atlas quality on generated shapes, or on the mesh files given as arguments. */
#include "asset_fixtures.h"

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
};

static void run(const char *name, const geomlib_trimesh &input)
{
    double size = geomlib_vec3_length(geomlib_aabb_size(geomlib_trimesh_compute_aabb(&input)));
    for (const mode &m : modes) {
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

int main(int argc, char **argv)
{
    geomlib_trimesh m;
    if (argc > 1) {
        for (int i = 1; i < argc; ++i) {
            std::FILE *f = std::fopen(argv[i], "rb");
            std::string data;
            char buffer[65536];
            size_t n;
            if (!f) { std::printf("cannot open input %d\n", i); return 1; }
            while ((n = std::fread(buffer, 1, sizeof(buffer), f)) > 0) data.append(buffer, n);
            std::fclose(f);
            if (geomlib_mesh_load_mem(&m, NULL, data.data(), data.size()) != GEOMLIB_IO_SUCCESS) {
                std::printf("cannot read input %d\n", i);
                return 1;
            }
            run(("input" + std::to_string(i)).c_str(), m);
            geomlib_trimesh_free(&m);
        }
        return 0;
    }
    if (asset::bevel_box(&m)) { run("bevel_box", m); geomlib_trimesh_free(&m); }
    if (asset::genus2(48, &m)) { run("genus2", m); geomlib_trimesh_free(&m); }
    if (asset::shell(56, &m)) { run("shell", m); geomlib_trimesh_free(&m); }
    if (asset::scan_patch(80, &m)) { run("scan_patch", m); geomlib_trimesh_free(&m); }
    if (asset::blob(48, 0.0f, &m)) { run("blob", m); geomlib_trimesh_free(&m); }
    if (asset::blob(64, 0.04f, &m)) { run("noisy_blob", m); geomlib_trimesh_free(&m); }
    if (asset::blob(128, 0.04f, &m)) { run("noisy_fine", m); geomlib_trimesh_free(&m); }
    return 0;
}
