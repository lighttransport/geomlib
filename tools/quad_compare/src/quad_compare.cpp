#include "metrics.h"
#include "obj_poly.h"

#include <geomlib/geomlib_io.h>
#include <geomlib/geomlib_quadremesh.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

static void usage(const char *argv0)
{
    std::fprintf(stderr,
        "usage: %s --method geomlib|metrics --input in.obj [options]\n"
        "  --output out.obj          write the remeshed polygons\n"
        "  --reference ref.obj       reference triangle mesh for Hausdorff\n"
        "  --target-edge-length L    enable isotropic pre-remeshing\n"
        "  --pre-remesh-passes N     pre-remesh pass budget (default 4)\n"
        "  --all-quad                emit all quads (linear split)\n"
        "  --greedy                  greedy matching only\n"
        "  --no-project              disable surface projection\n"
        "  --smoothing N             relaxation iterations\n"
        "  --label NAME              method label in the metrics\n"
        "  --json                    print JSON (default)\n"
        "  --csv                     print one CSV row\n"
        "  --csv-header              print the CSV header instead\n",
        argv0);
}

static bool read_file(const char *path, std::vector<char> &data)
{
    std::ifstream fp(path, std::ios::binary);
    if (!fp) return false;
    fp.seekg(0, std::ios::end);
    std::streamoff size = fp.tellg();
    fp.seekg(0, std::ios::beg);
    if (size < 0) return false;
    data.resize((size_t)size);
    if (size > 0) fp.read(data.data(), size);
    return true;
}

int main(int argc, char **argv)
{
    const char *method = "geomlib";
    const char *input = nullptr;
    const char *output = nullptr;
    const char *reference = nullptr;
    const char *label = nullptr;
    float target_edge_length = 0.0f;
    int pre_remesh_passes = 4;
    int smoothing = -1;
    bool all_quad = false;
    bool greedy = false;
    bool project = true;
    bool csv = false;
    bool csv_header = false;

    for (int i = 1; i < argc; ++i) {
        const char *a = argv[i];
        auto next = [&](const char *what) -> const char * {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "missing value for %s\n", what);
                std::exit(2);
            }
            return argv[++i];
        };
        if (!std::strcmp(a, "--method")) method = next(a);
        else if (!std::strcmp(a, "--input")) input = next(a);
        else if (!std::strcmp(a, "--output")) output = next(a);
        else if (!std::strcmp(a, "--reference")) reference = next(a);
        else if (!std::strcmp(a, "--target-edge-length"))
            target_edge_length = (float)std::atof(next(a));
        else if (!std::strcmp(a, "--pre-remesh-passes"))
            pre_remesh_passes = std::atoi(next(a));
        else if (!std::strcmp(a, "--smoothing")) smoothing = std::atoi(next(a));
        else if (!std::strcmp(a, "--label")) label = next(a);
        else if (!std::strcmp(a, "--all-quad")) all_quad = true;
        else if (!std::strcmp(a, "--greedy")) greedy = true;
        else if (!std::strcmp(a, "--no-project")) project = false;
        else if (!std::strcmp(a, "--csv")) csv = true;
        else if (!std::strcmp(a, "--csv-header")) csv_header = true;
        else if (!std::strcmp(a, "--json")) csv = false;
        else if (!std::strcmp(a, "--help") || !std::strcmp(a, "-h")) {
            usage(argv[0]);
            return 0;
        } else {
            std::fprintf(stderr, "unknown option %s\n", a);
            usage(argv[0]);
            return 2;
        }
    }

    if (csv_header) {
        print_csv_header(stdout);
        return 0;
    }
    if (!input) {
        usage(argv[0]);
        return 2;
    }

    CompareResult result;
    result.method = label ? label : method;
    result.input = input;

    if (!std::strcmp(method, "metrics")) {
        PolyMesh poly;
        std::string err;
        if (!load_obj_poly(input, poly, err)) {
            std::fprintf(stderr, "obj: %s\n", err.c_str());
            return 1;
        }
        geomlib_quadmesh qm;
        if (poly_to_quadmesh(poly, &qm) != GEOMLIB_MESH_SUCCESS) {
            std::fprintf(stderr, "cannot convert polygons\n");
            return 1;
        }
        int rc = geomlib_quadmesh_compute_stats(&qm, &result.stats);
        if (rc != GEOMLIB_MESH_SUCCESS) {
            std::fprintf(stderr, "invalid polygon mesh\n");
            geomlib_quadmesh_free(&qm);
            return 1;
        }
        add_loop_metrics(result, qm);
        if (output) {
            std::string werr;
            if (!save_obj_poly(output, poly, werr)) {
                std::fprintf(stderr, "%s\n", werr.c_str());
                geomlib_quadmesh_free(&qm);
                return 1;
            }
        }
        if (reference) {
            std::vector<char> buf;
            geomlib_trimesh ref;
            if (read_file(reference, buf) &&
                geomlib_mesh_load_mem(&ref, "obj", buf.data(), buf.size()) ==
                    GEOMLIB_MESH_SUCCESS) {
                result.input_triangles = ref.triangle_count;
                add_hausdorff(result, ref, qm);
                geomlib_trimesh_free(&ref);
            }
        }
        geomlib_quadmesh_free(&qm);
    } else if (!std::strcmp(method, "geomlib")) {
        std::vector<char> buf;
        geomlib_trimesh input_mesh;
        if (!read_file(input, buf)) {
            std::fprintf(stderr, "cannot read %s\n", input);
            return 1;
        }
        int rc = geomlib_mesh_load_mem(&input_mesh, "obj", buf.data(),
                                       buf.size());
        if (rc != GEOMLIB_MESH_SUCCESS) {
            std::fprintf(stderr, "cannot parse %s as OBJ\n", input);
            return 1;
        }
        std::vector<char>().swap(buf); /* the text is no longer needed */
        result.input_triangles = input_mesh.triangle_count;

        geomlib_quadremesh_params params = geomlib_quadremesh_params_default();
        params.target_edge_length = target_edge_length;
        params.pre_remesh_passes = pre_remesh_passes;
        if (smoothing >= 0) params.smoothing_iterations = smoothing;
        if (all_quad) params.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
        if (greedy) params.match_mode = GEOMLIB_QUAD_MATCH_GREEDY;
        if (!project) params.project_to_surface = 0;

        geomlib_quadmesh out;
        auto t0 = std::chrono::steady_clock::now();
        rc = geomlib_remesh_to_quads(&input_mesh, &params, &out);
        auto t1 = std::chrono::steady_clock::now();
        result.seconds =
            std::chrono::duration<double>(t1 - t0).count();
        if (rc != GEOMLIB_MESH_SUCCESS) {
            std::fprintf(stderr, "quad remeshing failed (%d)\n", rc);
            geomlib_trimesh_free(&input_mesh);
            return 1;
        }
        rc = geomlib_quadmesh_compute_stats(&out, &result.stats);
        if (rc != GEOMLIB_MESH_SUCCESS) {
            std::fprintf(stderr, "output statistics failed\n");
            geomlib_quadmesh_free(&out);
            geomlib_trimesh_free(&input_mesh);
            return 1;
        }
        add_loop_metrics(result, out);
        if (output) {
            PolyMesh poly;
            std::string err;
            quadmesh_to_poly(out, poly);
            if (!save_obj_poly(output, poly, err)) {
                std::fprintf(stderr, "%s\n", err.c_str());
                geomlib_quadmesh_free(&out);
                geomlib_trimesh_free(&input_mesh);
                return 1;
            }
        }
        add_hausdorff(result, input_mesh, out);
        geomlib_quadmesh_free(&out);
        geomlib_trimesh_free(&input_mesh);
    } else {
        std::fprintf(stderr, "unknown method %s\n", method);
        return 2;
    }

    if (csv) print_csv(result, stdout);
    else print_json(result, stdout);
    return 0;
}
