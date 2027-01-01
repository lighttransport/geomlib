/*
 * geomlib - Simplification of meshes with UVs
 *
 * Makes levels of detail that share the texture of the input, baked or not. See
 * docs/contracts/decimate_textured.md.
 */

#ifndef GEOMLIB_DECIMATE_TEXTURED_H
#define GEOMLIB_DECIMATE_TEXTURED_H

#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct geomlib_lod_params {
    uint32_t texture_size;   /* texels per UV unit (default 1024) */
    float max_uv_error;      /* farthest the texture may shift, in texels (default 4, 0 = no
                              * limit). Keep it below half the padding between charts. */
    float max_error;         /* farthest the surface may move (default 0 = no limit) */
    float uv_weight;         /* of UVs against positions in the order (default 1) */
} geomlib_lod_params;

typedef struct geomlib_lod {
    geomlib_trimesh mesh;
    uint32_t *source;        /* per vertex: the input vertex it is */
    float uv_error;          /* largest texture shift, in texels */
    float error;             /* largest distance of an input vertex across the surface */
} geomlib_lod;

geomlib_lod_params geomlib_lod_params_default(void);

/* Simplify to each of `count` triangle counts, in descending order. Levels may have more than
 * asked for, as seams and limits allow. lods[] needs geomlib_lods_free after success. */
int geomlib_make_lods(const geomlib_trimesh *mesh, const size_t *triangle_counts, size_t count,
                      const geomlib_lod_params *params, geomlib_lod *lods);
void geomlib_lods_free(geomlib_lod *lods, size_t count);

/* One level, in place. The mesh is unchanged on failure. uv_error may be NULL. */
int geomlib_decimate_textured(geomlib_trimesh *mesh, size_t triangle_count, const geomlib_lod_params *params,
                              float *uv_error);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_DECIMATE_TEXTURED_H */
