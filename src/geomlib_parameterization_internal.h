/*
 * geomlib - Parameterization helpers shared between modules (not public)
 */

#ifndef GEOMLIB_PARAMETERIZATION_INTERNAL_H
#define GEOMLIB_PARAMETERIZATION_INTERNAL_H

#include "geomlib/geomlib_parameterization.h"

/* geomlib_parameterize_lscm_free with the iterative solver, which is inaccurate
 * on large meshes. Only for the quad pipeline: with accurate UVs the P5 stage
 * with the MIQ field picks a far coarser grid on a 64x32 torus. */
int geomlib_parameterize_lscm_iterative(const geomlib_trimesh *mesh,
                                        uint32_t pin_a, uint32_t pin_b,
                                        geomlib_uv_coords *uvs);

#endif
