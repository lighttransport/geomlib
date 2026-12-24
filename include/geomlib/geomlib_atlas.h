/*
 * geomlib - Texture Atlas Generation
 * Automatic UV atlas generation with chart segmentation and packing
 */

#ifndef GEOMLIB_ATLAS_H
#define GEOMLIB_ATLAS_H

#include "geomlib_mesh.h"
#include "geomlib_parameterization.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Chart segmentation methods */
typedef enum geomlib_atlas_segmentation {
    GEOMLIB_ATLAS_SEG_AUTO,           /* Automatic based on curvature/boundaries */
    GEOMLIB_ATLAS_SEG_PLANARITY,      /* Nearly flat charts: see
                                       * geomlib_atlas_segment_mesh */
    GEOMLIB_ATLAS_SEG_NORMAL_CLUSTER, /* Segment by normal clustering */
    GEOMLIB_ATLAS_SEG_DISTORTION      /* Segment by parameterization distortion */
} geomlib_atlas_segmentation;

/* Chart packing methods */
typedef enum geomlib_atlas_packing {
    GEOMLIB_ATLAS_PACK_SHELF,         /* Shelf packing (bottom-left) */
    GEOMLIB_ATLAS_PACK_MAXRECTS,      /* MaxRects rectangle packing */
    GEOMLIB_ATLAS_PACK_GUILLOTINE     /* Guillotine packing */
} geomlib_atlas_packing;

/* Chart structure */
typedef struct geomlib_atlas_chart {
    uint32_t *triangles;              /* Triangle indices in this chart */
    size_t triangle_count;
    geomlib_vec2 *uvs;                /* UV coordinates for chart vertices */
    size_t vertex_count;
    uint32_t *vertex_map;             /* Maps chart vertices to mesh vertices */

    /* Bounding box in UV space */
    geomlib_vec2 uv_min;
    geomlib_vec2 uv_max;

    /* Placement in atlas */
    geomlib_vec2 atlas_offset;
    geomlib_vec2 atlas_scale;
} geomlib_atlas_chart;

/* Atlas generation parameters */
typedef struct geomlib_atlas_params {
    geomlib_atlas_segmentation segmentation;
    geomlib_atlas_packing packing;
    geomlib_param_method parameterization;  /* LSCM or Harmonic. LSCM charts
                                             * that fold or overlap themselves
                                             * use the harmonic map instead. */

    /* Segmentation parameters */
    float normal_threshold;           /* Normal angle threshold (degrees) */
    float distortion_threshold;       /* Max stretch ratio for chart */

    /* Packing parameters */
    float gutter_width;               /* Space between charts (in atlas units) */
    bool normalize_charts;            /* Give all charts the same texel density
                                       * (done by geomlib_generate_atlas) */

    /* Quality parameters */
    bool optimize_rotation;           /* Rotate charts for better packing */
} geomlib_atlas_params;

/* Atlas generation result */
typedef struct geomlib_atlas {
    geomlib_atlas_chart *charts;
    size_t chart_count;

    /* Final UVs for the whole mesh, filled by geomlib_atlas_apply_to_mesh. */
    geomlib_vec2 *uvs;
    size_t uv_count;

    /* Atlas statistics */
    float coverage;                   /* Percentage of atlas used */
    float avg_stretch;                /* Average stretch ratio */
    float max_stretch;                /* Maximum stretch ratio */

    size_t chart_capacity;            /* Charts that fit in `charts` */
} geomlib_atlas;

/* Default atlas parameters */
geomlib_atlas_params geomlib_atlas_params_default(void);

/* Create atlas structure with room for max_charts charts. Segmentation adds room
 * when the mesh needs more, so every triangle always gets a chart. */
geomlib_atlas geomlib_atlas_create(size_t max_charts);

/* Free atlas */
void geomlib_atlas_free(geomlib_atlas *atlas);

/* Generate texture atlas for mesh. A vertex holds one UV, so vertices on the
 * border between charts are duplicated: vertex_count can grow and indices change,
 * while triangle order, positions and normals stay. See
 * geomlib_atlas_apply_to_mesh. */
int geomlib_generate_atlas(
    geomlib_trimesh *mesh,
    const geomlib_atlas_params *params,
    geomlib_atlas *atlas
);

/* Chart segmentation - segment mesh into charts. Every triangle ends up in
 * exactly one chart. Charts already in `atlas` are replaced. Takes about linear time.
 * - AUTO, NORMAL_CLUSTER: triangles connected by edges whose normal is within
 *   normal_threshold of that of the first triangle of the chart.
 * - PLANARITY: in addition, less than 90 degrees from it, and with all corners within 1%
 *   of the bounding box diagonal of its plane. Such charts always have a boundary and
 *   are hardly stretched, but curved surfaces get many: about 200 for a sphere.
 * - DISTORTION: triangles connected by shared edges whose edge length ratio
 *   is within a factor of that of the first triangle of the chart. Every chart
 *   passes each directed edge at most once, so it has a boundary and can unfold.
 * Returns GEOMLIB_MESH_ERROR_INVALID if an index is out of range. */
int geomlib_atlas_segment_mesh(
    const geomlib_trimesh *mesh,
    const geomlib_atlas_params *params,
    geomlib_atlas *atlas
);

/* Parameterize all charts */
int geomlib_atlas_parameterize_charts(
    const geomlib_trimesh *mesh,
    geomlib_atlas *atlas,
    geomlib_param_method method
);

/* Pack charts into the unit square. All charts get the same atlas_scale. Gutters
 * become narrower than gutter_width when there are too many charts for it. */
int geomlib_atlas_pack_charts(
    geomlib_atlas *atlas,
    const geomlib_atlas_params *params
);

/* Apply atlas UVs to mesh and publish the whole-mesh UV array on `atlas`
 * (atlas->uvs / atlas->uv_count). A vertex used by several charts keeps the UV of
 * the first one; each further chart gets a copy, appended after the existing
 * vertices. The indices and the charts' vertex_map refer to the copies. To get a
 * connected surface again, weld the mesh by position. */
int geomlib_atlas_apply_to_mesh(
    geomlib_trimesh *mesh,
    geomlib_atlas *atlas
);

/* Compute atlas statistics */
void geomlib_atlas_compute_stats(
    const geomlib_trimesh *mesh,
    geomlib_atlas *atlas
);

/* Get chart for triangle */
int geomlib_atlas_get_chart_for_triangle(
    const geomlib_atlas *atlas,
    uint32_t triangle_idx
);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_ATLAS_H */
