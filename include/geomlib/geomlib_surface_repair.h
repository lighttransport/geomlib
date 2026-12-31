/*
 * geomlib - Repair of meshes that are mostly good
 *
 * Closes gaps between borders, removes small and hidden parts and slivers, orients and
 * fills holes. See docs/contracts/surface_repair.md. For parts that cross or surfaces
 * beyond that, see geomlib_volume_repair.h.
 */

#ifndef GEOMLIB_SURFACE_REPAIR_H
#define GEOMLIB_SURFACE_REPAIR_H

#include "geomlib_mesh.h"

#include <stdbool.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* What is wrong with a mesh */
typedef struct geomlib_surface_report {
    size_t parts;            /* pieces connected by vertices */
    size_t open_edges;       /* edges of one face */
    size_t crowded_edges;    /* edges of three or more faces */
    size_t turned_edges;     /* edges whose two faces disagree on the winding */
    size_t pinched_vertices; /* vertices of several fans of faces */
    size_t crossing_pairs;   /* pairs of faces that cross, if asked for */
    double volume;           /* signed, negative when inside out; closed meshes only */
} geomlib_surface_report;

/* Lengths are fractions of the diagonal of the bounding box. */
typedef struct geomlib_surface_repair_params {
    float weld;              /* merge points this close (default 1e-6) */
    float gap;               /* close gaps up to this wide (default 0.002, 0 = none) */
    float min_part;          /* drop parts with a smaller diagonal (default 0.03, 0 = none) */
    bool remove_hidden;      /* drop parts that cannot be seen from outside (default true) */
    float sliver;            /* height over longest edge of faces to remove
                              * (default 1e-3, 0 = none) */
    int max_hole_edges;      /* longest hole to fill (default 100, 0 = none, -1 = any) */
} geomlib_surface_repair_params;

/* What a repair did */
typedef struct geomlib_surface_repair_stats {
    size_t merged_vertices;  /* at gaps */
    size_t split_edges;      /* at gaps */
    size_t detached_faces;
    size_t small_parts, hidden_parts;
    size_t turned_faces;
    size_t slivers;
    size_t filled_holes;
} geomlib_surface_repair_stats;

geomlib_surface_repair_params geomlib_surface_repair_params_default(void);

/* Count the defects of a mesh. `crossing` also looks for faces that cross, which is slower.
 * Every index must be in range. */
int geomlib_report_surface(const geomlib_trimesh *mesh, bool crossing,
                           geomlib_surface_report *report);

/* Whether the report shows a closed, oriented manifold mesh. */
bool geomlib_surface_is_clean(const geomlib_surface_report *report);

/* Repair in place. Normals and texture coordinates are dropped and normals computed anew.
 * params and stats may be NULL. The mesh is unchanged on failure. Returns
 * GEOMLIB_MESH_ERROR_INVALID also when nothing would be left. */
int geomlib_repair_surface(geomlib_trimesh *mesh, const geomlib_surface_repair_params *params,
                           geomlib_surface_repair_stats *stats);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_SURFACE_REPAIR_H */
