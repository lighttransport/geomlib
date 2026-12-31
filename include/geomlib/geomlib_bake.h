/*
 * geomlib - Texture baking
 *
 * Transfers normals, positions, ambient occlusion and any other data of a detailed mesh
 * to the texture of a simple mesh with UVs. See docs/contracts/bake.md.
 */

#ifndef GEOMLIB_BAKE_H
#define GEOMLIB_BAKE_H

#include "geomlib_mesh.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Maps to make */
#define GEOMLIB_BAKE_NORMAL         0x01u  /* 3 floats, tangent space, -1 to 1 */
#define GEOMLIB_BAKE_OBJECT_NORMAL  0x02u  /* 3 floats, object space */
#define GEOMLIB_BAKE_POSITION       0x04u  /* 3 floats, point on the source */
#define GEOMLIB_BAKE_AO             0x08u  /* 1 float, 1 = open */
#define GEOMLIB_BAKE_ATTRIBUTE      0x10u  /* attribute_channels floats */

/* Texel states in geomlib_bake_result.coverage */
#define GEOMLIB_BAKE_EMPTY   0
#define GEOMLIB_BAKE_COVERED 1
#define GEOMLIB_BAKE_PADDED  2

/* Look up data of the source at a point of one of its triangles, for example in its
 * texture. Writes attribute_channels floats. Called from several threads at once. */
typedef void (*geomlib_bake_sample_fn)(void *user, uint32_t triangle, const float barycentric[3],
                                       float *out);

typedef struct geomlib_bake_params {
    uint32_t width, height;         /* 1 to 16384 (default 1024) */
    uint32_t maps;                  /* default NORMAL */
    uint32_t page;                  /* UVs with u in [page, page + 1] (default 0) */
    int supersample;                /* samples per texel side, 1 to 8 (default 2) */
    float cage_distance;            /* how far source and target may lie apart
                                     * (0 = 2% of the diagonal of the target) */
    uint32_t padding;               /* rings of texels to fill around charts (default 4) */

    int ao_samples;                 /* rays per sample, 1 to 4096 (default 32) */
    float ao_distance;              /* longest ray (0 = no limit) */

    /* ATTRIBUTE: values per source vertex, interpolated, or a function */
    uint32_t attribute_channels;    /* 1 to 16 */
    const float *vertex_attributes; /* attribute_channels per source vertex */
    geomlib_bake_sample_fn sample;  /* used instead when set */
    void *user;

    unsigned num_threads;           /* 0 = all */
} geomlib_bake_params;

typedef struct geomlib_bake_result {
    uint32_t width, height;
    float *normal, *object_normal, *position, *ao, *attribute; /* NULL if not asked for */
    uint8_t *coverage;              /* a GEOMLIB_BAKE_ state per texel */
    size_t hits, closest, misses;   /* samples by projection, by closest point, neither */
} geomlib_bake_result;

geomlib_bake_params geomlib_bake_params_default(void);

/* target needs normals and texture coordinates. source may be the same mesh; its normals
 * are interpolated if it has any, otherwise its faces are flat. Returns
 * GEOMLIB_MESH_SUCCESS or an error; out needs freeing only on success. */
int geomlib_bake(const geomlib_trimesh *target, const geomlib_trimesh *source,
                 const geomlib_bake_params *params, geomlib_bake_result *out);

void geomlib_bake_free(geomlib_bake_result *result);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_BAKE_H */
