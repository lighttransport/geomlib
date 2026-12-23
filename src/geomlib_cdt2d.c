/*
 * geomlib - 2D constrained Delaunay triangulation (see geomlib_cdt2d.h)
 *
 * Clean-room implementation on the shared core in geomlib_tri2d.c, which
 * triangulates the points and forces the segments in. This file only turns its
 * result into the public arrays.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_cdt2d.h"
#include "geomlib_tri2d.h"

#include <stdlib.h>
#include <string.h>

geomlib_cdt2d geomlib_cdt2d_create(void)
{
    geomlib_cdt2d c;
    memset(&c, 0, sizeof(c));
    return c;
}

void geomlib_cdt2d_free(geomlib_cdt2d *c)
{
    if (!c) return;
    free(c->vertices);
    free(c->triangles);
    free(c->constraints);
    memset(c, 0, sizeof(*c));
}

typedef struct {
    double along;            /* position on the segment, times a constant */
    uint32_t segment, a, b;
} piece;

static int cmp_piece(const void *pa, const void *pb)
{
    const piece *x = (const piece *)pa, *y = (const piece *)pb;
    if (x->segment != y->segment) return x->segment < y->segment ? -1 : 1;
    if (x->along != y->along) return x->along < y->along ? -1 : 1;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    return x->b < y->b ? -1 : x->b > y->b;
}

/* List every constrained edge once, in the order and direction of the input
 * segments. */
static int list_constraints(const geomlib_tri2d *t, const uint32_t *segments,
                            geomlib_cdt2d *out)
{
    const geomlib_vec2 *p = t->points;
    piece *s;
    size_t i, n = 0;
    for (i = 0; i < t->edge_count; ++i)
        n += t->seg[i] != GEOMLIB_TRI2D_NONE && i < t->twin[i];
    s = (piece *)malloc((n ? n : 1) * sizeof(*s));
    out->constraints = (uint32_t *)malloc((n ? n : 1) * 2 * sizeof(uint32_t));
    if (!s || !out->constraints) { free(s); return GEOMLIB_MESH_ERROR_MEMORY; }
    n = 0;
    for (i = 0; i < t->edge_count; ++i) {
        uint32_t id = t->seg[i], a, b;
        geomlib_vec2 from, to;
        double dx, dy, pa, pb;
        if (id == GEOMLIB_TRI2D_NONE || i > t->twin[i]) continue;
        a = t->org[i];
        b = t->org[t->twin[i]];
        from = p[segments[2 * (size_t)id]];
        to = p[segments[2 * (size_t)id + 1]];
        dx = (double)to.x - from.x;
        dy = (double)to.y - from.y;
        pa = dx * p[a].x + dy * p[a].y;
        pb = dx * p[b].x + dy * p[b].y;
        s[n].segment = id;
        s[n].along = pa + pb;
        s[n].a = pa <= pb ? a : b;
        s[n].b = pa <= pb ? b : a;
        n++;
    }
    qsort(s, n, sizeof(*s), cmp_piece);
    for (i = 0; i < n; ++i) {
        out->constraints[2 * i] = s[i].a;
        out->constraints[2 * i + 1] = s[i].b;
    }
    out->constraint_count = n;
    free(s);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_cdt2d_build(const geomlib_vec2 *points, size_t count,
                        const uint32_t *segments, size_t segment_count,
                        geomlib_cdt2d *out)
{
    geomlib_cdt2d result = geomlib_cdt2d_create();
    geomlib_tri2d t;
    int rc;

    if (!out || !points || count < 3) return GEOMLIB_MESH_ERROR_INVALID;
    rc = geomlib_tri2d_build(points, count, &t);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    /* also rejects collinear points, which give no triangles */
    rc = geomlib_tri2d_constrain(&t, segments, segment_count);
    if (rc == GEOMLIB_MESH_SUCCESS)
        rc = geomlib_tri2d_triangles(&t, &result.triangles, &result.triangle_count);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = list_constraints(&t, segments, &result);
    if (rc == GEOMLIB_MESH_SUCCESS) {
        result.vertices = t.points;
        result.vertex_count = t.point_count;
        t.points = NULL;
        *out = result;
    } else {
        geomlib_cdt2d_free(&result);
    }
    geomlib_tri2d_free(&t);
    return rc;
}

int geomlib_cdt2d_has_edge(const geomlib_cdt2d *c, uint32_t a, uint32_t b)
{
    size_t i;
    if (!c || !c->triangles) return 0;
    for (i = 0; i < c->triangle_count; ++i) {
        uint32_t x=c->triangles[i*3], y=c->triangles[i*3+1], z=c->triangles[i*3+2];
        if ((x==a&&y==b)||(y==a&&x==b)||(x==a&&z==b)||
            (z==a&&x==b)||(y==a&&z==b)||(z==a&&y==b)) return 1;
    }
    return 0;
}
