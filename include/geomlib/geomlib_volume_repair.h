/*
 * geomlib - Repair of badly broken meshes through a sparse grid
 *
 * Makes one closed manifold surface from parts that cross, holes, inner walls and faces that
 * point anywhere. See docs/contracts/volume_repair.md. For input that is mostly good, see
 * geomlib_surface_repair.h, which leaves good faces alone.
 */

#ifndef GEOMLIB_VOLUME_REPAIR_H
#define GEOMLIB_VOLUME_REPAIR_H

#include "geomlib_mesh.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* How to tell inside from outside */
typedef enum geomlib_volume_mode {
    GEOMLIB_VOLUME_AUTO,
    GEOMLIB_VOLUME_WINDING,  /* winding number: faces mostly agree and close up */
    GEOMLIB_VOLUME_WRAP      /* what a ball from outside cannot reach: any input */
} geomlib_volume_mode;

typedef struct geomlib_volume_repair_params {
    geomlib_volume_mode mode;
    uint32_t cells;          /* along the longest side, 8 to 1024 (default 256) */
    float alpha;             /* WRAP: radius of the ball. Openings up to twice as wide are closed.
                              * (0 = 2% of the diagonal; at least 1.5 cells and 1/250 of the longest side) */
    bool keep_thin;          /* keep sheets and walls thinner than a cell (default true) */
    bool keep_cavities;      /* keep closed spaces inside (default false) */
    size_t max_memory;       /* bytes of working memory (0 = 1 GiB) */
    unsigned num_threads;    /* 0 = all */
} geomlib_volume_repair_params;

typedef struct geomlib_volume_repair_stats {
    geomlib_volume_mode mode;    /* the one used */
    float cell_size;
    size_t surface_cells;
    size_t closed_edges;         /* grid edges cut by new surface, away from the input */
    size_t thin_points;          /* grid points added to keep thin parts */
    size_t cavities;             /* removed */
    size_t crossing_pairs;       /* faces that still cross */
    size_t peak_memory;
} geomlib_volume_repair_stats;

geomlib_volume_repair_params geomlib_volume_repair_params_default(void);

/* params and stats may be NULL. Returns GEOMLIB_MESH_SUCCESS, GEOMLIB_MESH_ERROR_INVALID, also
 * when there is no solid to find, or GEOMLIB_MESH_ERROR_MEMORY, also when max_memory is too
 * small. out needs freeing only on success. */
int geomlib_repair_volume(const geomlib_trimesh *mesh, const geomlib_volume_repair_params *params,
                          geomlib_trimesh *out, geomlib_volume_repair_stats *stats);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_VOLUME_REPAIR_H */
