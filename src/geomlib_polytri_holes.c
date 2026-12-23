/*
 * geomlib - Polygon triangulation with holes (see geomlib_polytri_holes.h)
 *
 * Clean-room implementation: build a constrained Delaunay triangulation with
 * every outer and hole edge constrained. No ring passes through the regions
 * between constrained edges, so one point of each region decides whether it lies
 * inside the outer polygon and outside all holes.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_polytri_holes.h"
#include "geomlib_tri2d.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

geomlib_polytri_result geomlib_polytri_result_create(void)
{
    geomlib_polytri_result r;
    memset(&r, 0, sizeof(r));
    return r;
}

void geomlib_polytri_result_free(geomlib_polytri_result *r)
{
    if (!r) return;
    free(r->triangles);
    free(r->vertices);
    memset(r, 0, sizeof(*r));
}

typedef struct {
    const geomlib_vec2 *p;
    size_t n;
    geomlib_vec2 lo, hi;
} ring;

static ring make_ring(const geomlib_vec2 *p, size_t n)
{
    ring r;
    size_t i;
    memset(&r, 0, sizeof(r));
    r.p = p;
    r.n = n;
    if (n) r.lo = r.hi = p[0];
    for (i = 1; i < n; ++i) {
        r.lo.x = fminf(r.lo.x, p[i].x); r.lo.y = fminf(r.lo.y, p[i].y);
        r.hi.x = fmaxf(r.hi.x, p[i].x); r.hi.y = fmaxf(r.hi.y, p[i].y);
    }
    return r;
}

static int inside_ring(double x, double y, const ring *r)
{
    const geomlib_vec2 *p = r->p;
    size_t i;
    int inside = 0;
    if (x < r->lo.x || x > r->hi.x || y < r->lo.y || y > r->hi.y) return 0;
    for (i = 0; i < r->n; ++i) {
        size_t j=(i+1)%r->n;
        if (((p[i].y>y)!=(p[j].y>y)) &&
            (x < ((double)p[j].x-p[i].x)*(y-p[i].y)/((double)p[j].y-p[i].y)+p[i].x))
            inside=!inside;
    }
    return inside;
}

/* Is the region that contains triangle t part of the polygon? */
static int keep_region(const geomlib_tri2d *t, const uint32_t *tris, size_t n,
                       const ring *rings, size_t nr)
{
    double best = -1.0, x = 0.0, y = 0.0;
    size_t i;
    for (i = 0; i < n; ++i) {
        const uint32_t *v = t->org + tris[i];
        geomlib_vec2 a = t->points[v[0]], b = t->points[v[1]], c = t->points[v[2]];
        double area = ((double)b.x-a.x)*((double)c.y-a.y)
                    - ((double)b.y-a.y)*((double)c.x-a.x);
        if (area > best) {
            best = area;
            x = ((double)a.x+b.x+c.x)/3.0;
            y = ((double)a.y+b.y+c.y)/3.0;
        }
    }
    if (!inside_ring(x, y, &rings[0])) return 0;
    for (i = 1; i < nr; ++i)
        if (inside_ring(x, y, &rings[i])) return 0;
    return 1;
}

/* Collect the triangles of every region that belongs to the polygon. */
static int select_triangles(const geomlib_tri2d *t, const ring *rings, size_t nr,
                            geomlib_polytri_result *out)
{
    size_t nt = t->edge_count/3, i, q, kept = 0;
    uint32_t *region = (uint32_t *)malloc(nt*sizeof(uint32_t));
    uint8_t *seen = (uint8_t *)calloc(nt, 1);
    out->triangles = (uint32_t *)malloc(nt*3*sizeof(uint32_t));
    if (!region || !seen || !out->triangles) {
        free(region); free(seen);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < nt; ++i) {
        size_t n = 0;
        int k;
        if (seen[i] || geomlib_tri2d_ghost(t, (uint32_t)(3*i))) continue;
        seen[i] = 1;
        region[n++] = (uint32_t)(3*i);
        for (q = 0; q < n; ++q)
            for (k = 0; k < 3; ++k) {
                uint32_t h = region[q]+(uint32_t)k, g = t->twin[h];
                if (t->seg[h] != GEOMLIB_TRI2D_NONE || seen[g/3] ||
                    geomlib_tri2d_ghost(t, g)) continue;
                seen[g/3] = 1;
                region[n++] = g-g%3u;
            }
        if (!keep_region(t, region, n, rings, nr)) continue;
        for (q = 0; q < n; ++q)
            memcpy(out->triangles+3*kept++, t->org+region[q], 3*sizeof(uint32_t));
    }
    out->triangle_count = kept;
    free(region); free(seen);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_triangulate_with_holes(const geomlib_vec2 *outer, size_t no,
                                   const geomlib_vec2 *const *holes,
                                   const size_t *hole_sizes, size_t nh,
                                   geomlib_polytri_result *out)
{
    geomlib_polytri_result result = geomlib_polytri_result_create();
    geomlib_tri2d t;
    geomlib_vec2 *verts = NULL;
    uint32_t *cons = NULL;
    ring *rings = NULL;
    size_t nv, h, i;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (!out || !outer || no < 3) return GEOMLIB_MESH_ERROR_INVALID;
    if (nh && (!holes || !hole_sizes)) return GEOMLIB_MESH_ERROR_INVALID;
    if (nh >= SIZE_MAX/sizeof(*rings)) return GEOMLIB_MESH_ERROR_INVALID;
    nv = no;
    for (h = 0; h < nh; ++h) {
        if ((hole_sizes[h] && !holes[h]) || hole_sizes[h] > SIZE_MAX-nv)
            return GEOMLIB_MESH_ERROR_INVALID;
        nv += hole_sizes[h];
    }
    if (nv > UINT32_MAX || nv > SIZE_MAX/sizeof(*verts)) return GEOMLIB_MESH_ERROR_INVALID;

    memset(&t, 0, sizeof(t));
    verts = (geomlib_vec2 *)malloc(nv*sizeof(*verts));
    cons = (uint32_t *)malloc(nv*2*sizeof(*cons));
    rings = (ring *)malloc((nh+1)*sizeof(*rings));
    if (!verts || !cons || !rings) goto cleanup;
    rings[0] = make_ring(outer, no);
    for (h = 0; h < nh; ++h) rings[h+1] = make_ring(holes[h], hole_sizes[h]);
    nv = 0;
    for (h = 0; h <= nh; ++h) {
        for (i = 0; i < rings[h].n; ++i) {
            verts[nv+i] = rings[h].p[i];
            cons[2*(nv+i)] = (uint32_t)(nv+i);
            cons[2*(nv+i)+1] = (uint32_t)(nv+(i+1)%rings[h].n);
        }
        nv += rings[h].n;
    }

    rc = geomlib_tri2d_build(verts, nv, &t);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_tri2d_constrain(&t, cons, nv);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = select_triangles(&t, rings, nh+1, &result);
    if (rc == GEOMLIB_MESH_SUCCESS) {
        result.vertices = t.points;
        result.vertex_count = t.point_count;
        t.points = NULL;
        *out = result;
    }

cleanup:
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_polytri_result_free(&result);
    geomlib_tri2d_free(&t);
    free(verts); free(cons); free(rings);
    return rc;
}
