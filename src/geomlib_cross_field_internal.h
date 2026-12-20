#ifndef GEOMLIB_CROSS_FIELD_INTERNAL_H
#define GEOMLIB_CROSS_FIELD_INTERNAL_H

#include "geomlib/geomlib_cross_field.h"

/* Keep cone selection consistent across field construction and seam cuts. */
int geomlib_field_cones_internal(const geomlib_trimesh *mesh,
                                 const geomlib_orientation_field *field,
                                 int32_t **cones, size_t *count, int interior);
int geomlib_field_miq_internal(const geomlib_trimesh *mesh,
                               geomlib_orientation_field *out, int interior);

#endif
