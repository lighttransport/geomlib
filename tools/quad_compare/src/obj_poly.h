#ifndef GEOMLIB_QUAD_COMPARE_OBJ_POLY_H
#define GEOMLIB_QUAD_COMPARE_OBJ_POLY_H

#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_quadremesh.h>

#include <string>
#include <vector>

/* Minimal polygon-preserving OBJ container. Faces may have any arity; the
 * metrics converter fan-triangulates faces with more than four corners. */
struct PolyMesh {
    std::vector<geomlib_vec3> vertices;
    std::vector<std::vector<uint32_t>> faces;
};

/* Parse `v` and `f` records. Texture/normal indices and other records are
 * ignored. Negative (relative) indices are supported. Returns false on a
 * malformed record and fills `error`. */
bool load_obj_poly(const char *path, PolyMesh &out, std::string &error);

/* Write `v` and `f` records. Returns false when the file cannot be opened. */
bool save_obj_poly(const char *path, const PolyMesh &mesh, std::string &error);

/* Convert polygons to the mixed quad/triangle representation. Faces with more
 * than four corners are fan-triangulated; faces with fewer than three corners
 * are rejected. */
int poly_to_quadmesh(const PolyMesh &in, geomlib_quadmesh *out);

/* Convert a geomlib quad mesh to polygons for OBJ output. */
void quadmesh_to_poly(const geomlib_quadmesh &in, PolyMesh &out);

#endif
