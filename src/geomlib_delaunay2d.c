/*
 * geomlib - 2D Delaunay triangulation (see geomlib_delaunay2d.h)
 *
 * Runs the shared incremental core in geomlib_tri2d.c and drops its ghost
 * triangles. C11, no dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_delaunay2d.h"
#include "geomlib_tri2d.h"

#include <stdlib.h>
#include <string.h>

geomlib_delaunay2d_result geomlib_delaunay2d_result_create(void)
{
    geomlib_delaunay2d_result r;
    memset(&r, 0, sizeof(r));
    return r;
}

void geomlib_delaunay2d_result_free(geomlib_delaunay2d_result *r)
{
    if (!r) return;
    free(r->triangles);
    memset(r, 0, sizeof(*r));
}

int geomlib_delaunay2d(const geomlib_vec2 *points, size_t count,
                       geomlib_delaunay2d_result *out)
{
    geomlib_delaunay2d_result result = geomlib_delaunay2d_result_create();
    geomlib_tri2d t;
    int rc;

    if (!points || !out || count < 3) return GEOMLIB_MESH_ERROR_INVALID;
    rc = geomlib_tri2d_build(points, count, &t);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (!t.edge_count && t.line_count < 3) rc = GEOMLIB_MESH_ERROR_INVALID;
    else rc = geomlib_tri2d_triangles(&t, &result.triangles, &result.triangle_count);
    geomlib_tri2d_free(&t);
    if (rc == GEOMLIB_MESH_SUCCESS) *out = result;
    return rc;
}
