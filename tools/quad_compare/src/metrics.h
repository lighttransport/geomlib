#ifndef GEOMLIB_QUAD_COMPARE_METRICS_H
#define GEOMLIB_QUAD_COMPARE_METRICS_H

#include <geomlib/geomlib_quadremesh.h>

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

/* Closed straight-through edge-loop metrics (used for the lcqremesh
 * baseline, but computed for every reported mesh). A chain runs through
 * interior valence-4 vertices, exiting along the edge that shares no quad
 * face with the entry edge; a chain that closes on itself without touching
 * a boundary vertex is a closed loop. Loop families group loops where every
 * vertex of each loop is within graph distance 3 of the other loop. */
struct LoopMetrics {
    size_t closed_loops = 0;
    size_t loop_edges = 0;
    double loop_edge_fraction = 0.0;
    size_t loop_length_min = 0;
    double loop_length_mean = 0.0;
    size_t loop_length_max = 0;
    size_t loop_family_count = 0;
    std::vector<size_t> loop_family_sizes; /* sorted descending */
    size_t loop_family_max = 0;
    double loop_family_variety = 0.0;
    /* Interior vertices only (no incident boundary edge). Bin 15 collects
     * valence >= 15, matching geomlib_quadmesh_stats.valence_histogram. */
    uint32_t interior_valence_histogram[16] = {};
};

struct CompareResult {
    std::string method;
    std::string input;
    size_t input_triangles = 0;
    geomlib_quadmesh_stats stats = {};
    double seconds = 0.0;
    bool has_hausdorff = false;
    float hausdorff_lower = 0.0f;
    float hausdorff_upper = 0.0f;
    LoopMetrics loop_metrics;
};

/* Fill the Hausdorff fields from the input triangle mesh and the remeshed
 * output. Returns false when the distance query fails. */
bool add_hausdorff(CompareResult &result, const geomlib_trimesh &input,
                   const geomlib_quadmesh &output);

/* Fill the closed-loop and interior-valence fields from a quad/triangle
 * mesh. Degenerate or empty meshes yield zeroed metrics rather than
 * failing; faces with out-of-range or repeated indices are skipped. */
bool add_loop_metrics(CompareResult &result, const geomlib_quadmesh &mesh);

void print_json(const CompareResult &result, std::FILE *out);
void print_csv_header(std::FILE *out);
void print_csv(const CompareResult &result, std::FILE *out);

#endif
