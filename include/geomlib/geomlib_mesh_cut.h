/*
 * geomlib - Exact cutting: booleans that keep edges
 *
 * See docs/contracts/mesh_cut.md. For input that is not closed, or where only a clean result of
 * limited detail is needed, see geomlib_boolean.h and geomlib_volume_repair.h.
 */

#ifndef GEOMLIB_MESH_CUT_H
#define GEOMLIB_MESH_CUT_H

#include "geomlib_boolean.h"
#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct geomlib_cut_stats {
    double step;             /* grid that input was rounded to */
    size_t cut_faces;        /* faces that were divided */
    size_t new_points;       /* points where edges and faces cross */
    size_t open_edges;       /* why input was refused */
    size_t crossing_pairs;   /* faces of the result that cross, after rounding to float */
} geomlib_cut_stats;

/* Both meshes closed and facing out. `out` is a new mesh without normals or UVs, possibly
 * empty. stats may be NULL. */
int geomlib_mesh_cut(const geomlib_trimesh *a, const geomlib_trimesh *b, geomlib_boolean_op op,
                     geomlib_trimesh *out, geomlib_cut_stats *stats);

/* Union of everything in one closed mesh: parts that cross merge, and what is inside goes. */
int geomlib_resolve_crossings(const geomlib_trimesh *mesh, geomlib_trimesh *out, geomlib_cut_stats *stats);

/* Reject residual crossings with GEOMLIB_MESH_ERROR_DEGENERATE, empty output
 * and the detected pair count in stats. Empty Boolean results are valid. */
int geomlib_mesh_cut_checked(const geomlib_trimesh *a, const geomlib_trimesh *b, geomlib_boolean_op op,
                             geomlib_trimesh *out, geomlib_cut_stats *stats);
int geomlib_resolve_crossings_checked(const geomlib_trimesh *mesh, geomlib_trimesh *out, geomlib_cut_stats *stats);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_MESH_CUT_H */
