#ifndef GEOMLIB_CLOSEST_INTERNAL_H
#define GEOMLIB_CLOSEST_INTERNAL_H

#include "geomlib/geomlib_accel.h"

/* Reuse a previous primitive as a search bound. UINT32_MAX means no hint. */
bool geomlib_bvh_project_hint(const geomlib_bvh *bvh, geomlib_vec3 q, geomlib_vec3 *pt,
                              uint32_t *hint);
bool geomlib_accel_project_hint(const geomlib_accel *a, geomlib_vec3 q, geomlib_vec3 *pt,
                                uint32_t *hint);

#endif
