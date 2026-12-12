#include "metrics.h"

#include <geomlib/geomlib_distance.h>

#include <cstddef>

bool add_hausdorff(CompareResult &result, const geomlib_trimesh &input,
                   const geomlib_quadmesh &output)
{
    geomlib_trimesh tris;
    geomlib_hausdorff_result hd;
    int rc = geomlib_quadmesh_to_trimesh(&output, &tris);
    if (rc != GEOMLIB_MESH_SUCCESS) return false;
    rc = geomlib_hausdorff_bounded(&input, &tris, &hd);
    geomlib_trimesh_free(&tris);
    if (rc != GEOMLIB_MESH_SUCCESS) return false;
    result.has_hausdorff = true;
    result.hausdorff_lower = hd.lower_bound;
    result.hausdorff_upper = hd.upper_bound;
    return true;
}

void print_json(const CompareResult &r, std::FILE *out)
{
    const geomlib_quadmesh_stats &s = r.stats;
    std::fprintf(out, "{");
    std::fprintf(out, "\"method\":\"%s\",", r.method.c_str());
    std::fprintf(out, "\"input\":\"%s\",", r.input.c_str());
    std::fprintf(out, "\"input_triangles\":%zu,", r.input_triangles);
    std::fprintf(out, "\"seconds\":%.6f,", r.seconds);
    std::fprintf(out, "\"vertices\":%zu,", s.vertex_count);
    std::fprintf(out, "\"quads\":%zu,", s.quad_count);
    std::fprintf(out, "\"triangles\":%zu,", s.triangle_count);
    std::fprintf(out, "\"edge_count\":%zu,", s.edge_count);
    std::fprintf(out, "\"boundary_edges\":%zu,", s.boundary_edges);
    std::fprintf(out, "\"nonmanifold_edges\":%zu,", s.nonmanifold_edges);
    std::fprintf(out, "\"irregular_vertices\":%zu,", s.irregular_vertices);
    std::fprintf(out, "\"euler_characteristic\":%d,", s.euler_characteristic);
    std::fprintf(out, "\"is_manifold\":%s,", s.is_manifold ? "true" : "false");
    std::fprintf(out, "\"is_oriented\":%s,", s.is_oriented ? "true" : "false");
    std::fprintf(out, "\"all_quad_ratio\":%.6f,", s.all_quad_ratio);
    std::fprintf(out, "\"min_scaled_jacobian\":%.6f,", s.min_scaled_jacobian);
    std::fprintf(out, "\"mean_scaled_jacobian\":%.6f,", s.mean_scaled_jacobian);
    std::fprintf(out, "\"min_angle\":%.6f,", s.min_angle);
    std::fprintf(out, "\"max_angle\":%.6f,", s.max_angle);
    std::fprintf(out, "\"mean_angle_deviation\":%.6f,", s.mean_angle_deviation);
    std::fprintf(out, "\"max_planarity_error\":%.6f,", s.max_planarity_error);
    std::fprintf(out, "\"mean_planarity_error\":%.6f,", s.mean_planarity_error);
    std::fprintf(out, "\"min_aspect_ratio\":%.6f,", s.min_aspect_ratio);
    std::fprintf(out, "\"max_aspect_ratio\":%.6f,", s.max_aspect_ratio);
    if (r.has_hausdorff) {
        std::fprintf(out, "\"hausdorff_lower\":%.6f,", r.hausdorff_lower);
        std::fprintf(out, "\"hausdorff_upper\":%.6f,", r.hausdorff_upper);
    } else {
        std::fprintf(out, "\"hausdorff_lower\":null,");
        std::fprintf(out, "\"hausdorff_upper\":null,");
    }
    std::fprintf(out, "\"valence_histogram\":[");
    for (int i = 0; i < 16; ++i)
        std::fprintf(out, "%s%u", i ? "," : "", s.valence_histogram[i]);
    std::fprintf(out, "]}");
    std::fprintf(out, "\n");
}

void print_csv_header(std::FILE *out)
{
    std::fprintf(out,
        "method,input,input_triangles,seconds,vertices,quads,triangles,"
        "edge_count,boundary_edges,nonmanifold_edges,irregular_vertices,"
        "euler_characteristic,is_manifold,is_oriented,all_quad_ratio,"
        "min_scaled_jacobian,mean_scaled_jacobian,min_angle,max_angle,"
        "mean_angle_deviation,max_planarity_error,mean_planarity_error,"
        "min_aspect_ratio,max_aspect_ratio,hausdorff_lower,hausdorff_upper\n");
}

void print_csv(const CompareResult &r, std::FILE *out)
{
    const geomlib_quadmesh_stats &s = r.stats;
    std::fprintf(out, "%s,%s,%zu,%.6f,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%d,%d,%d,"
                      "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f",
                 r.method.c_str(), r.input.c_str(), r.input_triangles,
                 r.seconds, s.vertex_count, s.quad_count, s.triangle_count,
                 s.edge_count, s.boundary_edges, s.nonmanifold_edges,
                 s.irregular_vertices, s.euler_characteristic,
                 s.is_manifold, s.is_oriented, s.all_quad_ratio,
                 s.min_scaled_jacobian, s.mean_scaled_jacobian, s.min_angle,
                 s.max_angle, s.mean_angle_deviation, s.max_planarity_error,
                 s.mean_planarity_error, s.min_aspect_ratio,
                 s.max_aspect_ratio);
    if (r.has_hausdorff)
        std::fprintf(out, ",%.6f,%.6f\n", r.hausdorff_lower,
                     r.hausdorff_upper);
    else
        std::fprintf(out, ",,\n");
}
