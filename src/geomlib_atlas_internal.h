/*
 * geomlib - Internal parts of the texture atlas: disk charts and bitmap packing.
 * Not part of the public API.
 */

#ifndef GEOMLIB_ATLAS_INTERNAL_H
#define GEOMLIB_ATLAS_INTERNAL_H

#include "geomlib/geomlib_atlas.h"

/* Connectivity for charts that are topological disks. */
typedef struct geomlib_chart_graph {
    const geomlib_trimesh *mesh;
    uint32_t *twin;          /* corner on the other side of the edge that starts at a corner;
                              * UINT32_MAX where charts must end */
    uint32_t *start, *corner; /* corners by vertex */
    geomlib_vec3 *normal;    /* smoothed, one per face */
    float *area;
    uint32_t *label;         /* chart of each face, UINT32_MAX = none */
} geomlib_chart_graph;

int geomlib_chart_graph_init(geomlib_chart_graph *g, const geomlib_trimesh *mesh,
                             const uint32_t *face_labels);
void geomlib_chart_graph_free(geomlib_chart_graph *g);

/* Append a chart that holds a copy of the triangles. */
int geomlib_atlas_add_chart(geomlib_atlas *atlas, const uint32_t *triangles, size_t count);

/* Whether the faces can be flattened as params asks: no fold, no overlap and at most
 * the allowed stretch. */
int geomlib_atlas_can_flatten(const geomlib_trimesh *mesh, const uint32_t *faces, size_t count,
                              float max_stretch, uint32_t *local, bool *ok);

/* GEOMLIB_ATLAS_SEG_MERGE */
int geomlib_atlas_segment_merge(const geomlib_trimesh *mesh, const geomlib_atlas_params *params,
                                geomlib_atlas *atlas);

/* Append at least two disk charts that cover the faces (two or more). */
int geomlib_atlas_split_faces(geomlib_chart_graph *g, const uint32_t *faces, size_t count,
                              geomlib_atlas *atlas);

/* GEOMLIB_ATLAS_PACK_BITMAP. Returns GEOMLIB_MESH_ERROR_INVALID when the charts do not fit. */
int geomlib_atlas_pack_bitmap(const geomlib_trimesh *mesh, geomlib_atlas *atlas,
                              const geomlib_atlas_params *params);

#endif
