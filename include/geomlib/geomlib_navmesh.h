/**
 * @file geomlib_navmesh.h
 * @brief Navigation mesh generation and path queries for ground agents.
 *
 * Builds a walkable triangle navmesh from a triangle-mesh environment
 * (+Z is up) with a voxel heightfield pipeline:
 *
 *  1. rasterize triangles into a heightfield of solid spans
 *     (cell_size in X/Y, cell_height in Z); a span is walkable when its top
 *     surface slope is at most agent_max_slope_deg;
 *  2. filter: low obstacles (<= climb) on walkable spans become walkable,
 *     spans with less than agent_height of free space above are removed;
 *  3. open spans are linked to their 4 neighbours when the step is
 *     <= agent_max_climb and the shared clearance >= agent_height;
 *  4. erode the walkable area by agent_radius (chamfer distance to border);
 *  5. monotone sweep partitioning into regions (no holes, no overlap);
 *  6. trace region contours on cell corners, simplify them with
 *     Douglas-Peucker while keeping every vertex where the neighbouring
 *     region changes (so shared boundaries agree);
 *  7. triangulate each region (constrained Delaunay of its contours) and
 *     link triangles that share an edge, or overlapping collinear boundary
 *     edges of different regions (portals).
 *
 * Path queries run A* over triangles (portal-midpoint metric) followed by the
 * "simple stupid funnel" string pulling (Lee & Preparata funnel), so the
 * returned polyline is the taut path through the portal corridor.
 *
 * References (algorithm descriptions only): Mononen, "Recast navigation"
 * talks/blog (heightfield, regions, funnel); Lee & Preparata, "Euclidean
 * shortest paths in the presence of rectilinear barriers", Networks 1984;
 * Hart, Nilsson, Raphael, "A formal basis for the heuristic determination of
 * minimum cost paths", 1968.
 */
#ifndef GEOMLIB_NAVMESH_H
#define GEOMLIB_NAVMESH_H

#include <stddef.h>
#include <stdint.h>

#include "geomlib_linalg.h"
#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_NAVMESH_SUCCESS 0
#define GEOMLIB_NAVMESH_ERROR_INVALID (-1)
#define GEOMLIB_NAVMESH_ERROR_MEMORY (-2)
#define GEOMLIB_NAVMESH_NO_POLY (-3)          /* query point not on the navmesh */
#define GEOMLIB_NAVMESH_NO_PATH (-4)          /* start and end not connected */
#define GEOMLIB_NAVMESH_BUFFER_TOO_SMALL (-5) /* path truncated to max_points */

typedef struct geomlib_navmesh_params {
    float cell_size;           /* X/Y voxel size (default 0.2) */
    float cell_height;         /* Z voxel size (default 0.1) */
    float agent_height;        /* required clearance (default 1.5) */
    float agent_radius;        /* erosion radius (default 0.4) */
    float agent_max_climb;     /* max step height (default 0.35) */
    float agent_max_slope_deg; /* max walkable slope (default 45) */
    float max_edge_error;      /* contour simplification tolerance; 0 = 1.3*cell_size */
    uint32_t min_region_area;  /* regions with fewer spans are dropped (default 4) */
} geomlib_navmesh_params;

/** Directed link from `poly` to `neighbor` through segment [a,b]. */
typedef struct geomlib_navmesh_portal {
    uint32_t poly;
    uint32_t neighbor;
    geomlib_vec3 a, b;
} geomlib_navmesh_portal;

typedef struct geomlib_navmesh {
    geomlib_vec3 *vertices;
    size_t vertex_count;
    uint32_t *triangles;        /* 3 per polygon, CCW seen from +Z */
    size_t triangle_count;
    uint32_t *triangle_region;  /* region id per triangle */
    uint32_t region_count;
    geomlib_navmesh_portal *portals; /* sorted by poly */
    size_t portal_count;
    uint32_t *portal_offsets;   /* triangle_count + 1 (CSR into portals) */
    size_t walkable_spans;      /* open spans after erosion (diagnostic) */
    geomlib_navmesh_params params;
} geomlib_navmesh;

geomlib_navmesh_params geomlib_navmesh_params_default(void);
void geomlib_navmesh_init(geomlib_navmesh *nm);
void geomlib_navmesh_free(geomlib_navmesh *nm);

/** Build a navmesh from an environment mesh (upward faces wound CCW from +Z). */
int geomlib_navmesh_build(const geomlib_trimesh *env,
                          const geomlib_navmesh_params *params,
                          geomlib_navmesh *out);

/**
 * Locate the polygon under/over `p`: triangles containing p in X/Y (or within
 * agent_radius + 2*cell_size of it) whose surface is within `max_vertical` of
 * p.z; the closest wins. `projected` receives p snapped onto the polygon.
 */
int geomlib_navmesh_find_poly(const geomlib_navmesh *nm, geomlib_vec3 p,
                              float max_vertical, uint32_t *poly,
                              geomlib_vec3 *projected);

/** Connected component label per triangle (portal graph). Returns count. */
size_t geomlib_navmesh_components(const geomlib_navmesh *nm, uint32_t *labels);

/**
 * Shortest corridor path (A*) pulled taut with the funnel algorithm.
 * `points` receives start, the corridor corners and end (projected onto the
 * navmesh). `length` (optional) receives the 3D polyline length.
 * Returns SUCCESS, NO_POLY, NO_PATH or BUFFER_TOO_SMALL (truncated).
 */
int geomlib_navmesh_find_path(const geomlib_navmesh *nm, geomlib_vec3 start,
                              geomlib_vec3 end, geomlib_vec3 *points,
                              size_t max_points, size_t *point_count,
                              float *length);

/**
 * Walk the 2D segment start->end over the navmesh surface. Returns 1 if it
 * hits a navmesh boundary (t_hit in [0,1) along the segment), 0 if the end is
 * reached (t_hit = 1), or a negative error code.
 */
int geomlib_navmesh_raycast(const geomlib_navmesh *nm, geomlib_vec3 start,
                            geomlib_vec3 end, float *t_hit);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_NAVMESH_H */
