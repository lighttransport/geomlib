#ifndef GEOMLIB_QUAD_COMPARE_METRICS_H
#define GEOMLIB_QUAD_COMPARE_METRICS_H

#include <geomlib/geomlib_quadremesh.h>

#include <cstdio>
#include <string>

struct CompareResult {
    std::string method;
    std::string input;
    size_t input_triangles = 0;
    geomlib_quadmesh_stats stats = {};
    double seconds = 0.0;
    bool has_hausdorff = false;
    float hausdorff_lower = 0.0f;
    float hausdorff_upper = 0.0f;
};

/* Fill the Hausdorff fields from the input triangle mesh and the remeshed
 * output. Returns false when the distance query fails. */
bool add_hausdorff(CompareResult &result, const geomlib_trimesh &input,
                   const geomlib_quadmesh &output);

void print_json(const CompareResult &result, std::FILE *out);
void print_csv_header(std::FILE *out);
void print_csv(const CompareResult &result, std::FILE *out);

#endif
