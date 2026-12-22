/*
 * geomlib - Internal curvature tensors.
 *
 * Not part of the public API.
 */

#ifndef GEOMLIB_CURVATURE_INTERNAL_H
#define GEOMLIB_CURVATURE_INTERNAL_H

#include "geomlib/geomlib_mesh.h"
#include "geomlib/geomlib_metric.h"

/* out += weight * u v^T, symmetrized. */
void geomlib_tensor_add(geomlib_metric3 *out, double weight, geomlib_vec3 u, geomlib_vec3 v);

/* Curvature tensor of every vertex, from mesh->normals (required). `tensors`
 * holds vertex_count entries. The result turns with the mesh and is positive
 * where the surface bends away from the normal, as on a sphere. */
int geomlib_curvature_tensors(const geomlib_trimesh *mesh, geomlib_metric3 *tensors);

/* Principal directions and signed curvatures within the plane of the unit
 * `normal`, strongest bending first. t1 is any unit vector in that plane; it is
 * returned as d1 where all directions bend alike. */
void geomlib_principal_axes(const geomlib_metric3 *tensor, geomlib_vec3 normal, geomlib_vec3 t1,
                            geomlib_vec3 *d1, geomlib_vec3 *d2, double *k1, double *k2);

#endif /* GEOMLIB_CURVATURE_INTERNAL_H */
