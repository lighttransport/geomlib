/*
 * geomlib - 2D Voronoi diagram (see geomlib_voronoi2d.h)
 *
 * Clean-room half-plane intersection: a cell is the bounding box clipped by the
 * perpendicular bisectors of the site and its Delaunay neighbours, the only
 * sites that can share an edge with it. Coordinates are taken relative to the
 * site: |x|^2 <= |x - d|^2  <=>  d.x <= |d|^2 / 2.
 * Clipping uses Sutherland-Hodgman and preserves the CCW winding of the box.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_voronoi2d.h"
#include "geomlib_tri2d.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

geomlib_voronoi2d geomlib_voronoi2d_create(void)
{
    geomlib_voronoi2d v;
    memset(&v, 0, sizeof(v));
    return v;
}

void geomlib_voronoi2d_free(geomlib_voronoi2d *v)
{
    if (!v) return;
    free(v->sites);
    free(v->cells);
    free(v->offsets);
    free(v->neighbors);
    free(v->neighbor_offsets);
    memset(v, 0, sizeof(*v));
}

typedef struct { double x, y; } point2;

static int near_equal(point2 a, point2 b, double tol)
{
    return fabs(a.x-b.x) < tol && fabs(a.y-b.y) < tol;
}

/* Clip a CCW polygon to n.x <= c; returns the new vertex count, at most 2 nin.
 * The tolerances are relative to `size`, the longer side of the box. */
static size_t clip_halfplane(const point2 *in, size_t nin,
                             double nx, double ny, double c,
                             double size, point2 *out)
{
    size_t nout = 0, i;
    const double eps = 1e-14*size*(fabs(nx)+fabs(ny)), tol = 1e-10*size;
    if (!nin) return 0;
    for (i = 0; i < nin; ++i) {
        point2 a = in[i], b = in[(i+1)%nin];
        double fa = nx*a.x + ny*a.y - c;
        double fb = nx*b.x + ny*b.y - c;
        int ain = fa <= eps, bin = fb <= eps;
        if (ain && (nout == 0 || !near_equal(out[nout-1], a, tol))) out[nout++] = a;
        if (ain != bin) {
            double t = fa / (fa - fb);
            point2 q;
            q.x = a.x + t*(b.x-a.x);
            q.y = a.y + t*(b.y-a.y);
            if (nout == 0 || !near_equal(out[nout-1], q, tol)) out[nout++] = q;
        }
    }
    if (nout > 1 && near_equal(out[0], out[nout-1], tol)) nout--;
    return nout;
}

static size_t cell_hash(double x, double y, size_t mask)
{
    uint64_t a, b;
    x += 0.0; y += 0.0;      /* no negative zero */
    memcpy(&a, &x, sizeof(a));
    memcpy(&b, &y, sizeof(b));
    a = (a ^ (a >> 32))*0x9e3779b97f4a7c15u + b;
    a = (a ^ (a >> 32))*0xd6e8feb86659fd93u;
    return (size_t)(a ^ (a >> 32)) & mask;
}

/* Copy the points without those closer than tol to an earlier copied one. A
 * hash grid of cells of size tol finds these. Returns 0 when out of memory. */
static size_t unique_sites(const geomlib_vec2 *points, size_t count, double tol,
                           geomlib_vec2 *sites)
{
    size_t size = 16, n = 0, i;
    uint32_t *head, *next;
    while (size < 2*count) size *= 2;
    head = (uint32_t *)malloc(size*sizeof(uint32_t));
    next = (uint32_t *)malloc(count*sizeof(uint32_t));
    if (head && next) {
        for (i = 0; i < size; ++i) head[i] = UINT32_MAX;
        for (i = 0; i < count; ++i) {
            double cx = floor(points[i].x/tol), cy = floor(points[i].y/tol);
            int k, dup = 0;
            size_t h;
            for (k = 0; k < 9 && !dup; ++k) {
                uint32_t j = head[cell_hash(cx+k%3-1, cy+k/3-1, size-1)];
                for (; j != UINT32_MAX && !dup; j = next[j]) {
                    double dx = (double)sites[j].x-points[i].x;
                    double dy = (double)sites[j].y-points[i].y;
                    dup = (dx == 0.0 && dy == 0.0) || dx*dx+dy*dy < tol*tol;
                }
            }
            if (dup) continue;
            h = cell_hash(cx, cy, size-1);
            sites[n] = points[i];
            next[n] = head[h];
            head[h] = (uint32_t)n++;
        }
    }
    free(head); free(next);
    return n;
}

/* Fill the Delaunay neighbours of every site, each list in index order. */
static int find_neighbors(geomlib_voronoi2d *v)
{
    geomlib_tri2d t;
    size_t n = v->site_count, pairs = 0, i, k;
    uint32_t *from = NULL, *to = NULL;
    size_t *start;
    int rc = geomlib_tri2d_build(v->sites, n, &t);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    k = t.edge_count ? t.edge_count : 2*t.line_count;
    from = (uint32_t *)malloc((k+1)*sizeof(uint32_t));
    to = (uint32_t *)malloc((k+1)*sizeof(uint32_t));
    start = (size_t *)calloc(n+1, sizeof(size_t));
    v->neighbor_offsets = (size_t *)calloc(n+1, sizeof(size_t));
    if (!from || !to || !start || !v->neighbor_offsets) goto done;
    for (i = 0; i < t.edge_count; ++i) {
        uint32_t a = t.org[i], b = t.org[t.twin[i]];
        if (a == GEOMLIB_TRI2D_NONE || b == GEOMLIB_TRI2D_NONE) continue;
        from[pairs] = a; to[pairs++] = b;
    }
    for (i = 1; i < t.line_count; ++i) {
        from[pairs] = t.line[i-1]; to[pairs++] = t.line[i];
        from[pairs] = t.line[i]; to[pairs++] = t.line[i-1];
    }
    v->neighbors = (uint32_t *)malloc((pairs+1)*sizeof(uint32_t));
    if (!v->neighbors) goto done;
    /* Two stable counting sorts, by neighbour and then by site. */
    for (i = 0; i < pairs; ++i) v->neighbor_offsets[from[i]+1]++;
    for (i = 0; i < n; ++i) v->neighbor_offsets[i+1] += v->neighbor_offsets[i];
    memcpy(start, v->neighbor_offsets, (n+1)*sizeof(size_t));
    for (i = 0; i < pairs; ++i) v->neighbors[start[to[i]]++] = from[i];
    for (i = 0, k = 0; i < n; ++i)      /* pairs are symmetric: same counts */
        for (; k < v->neighbor_offsets[i+1]; ++k) { from[k] = v->neighbors[k]; to[k] = (uint32_t)i; }
    memcpy(start, v->neighbor_offsets, (n+1)*sizeof(size_t));
    for (i = 0; i < pairs; ++i) v->neighbors[start[from[i]]++] = to[i];
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(from); free(to); free(start);
    geomlib_tri2d_free(&t);
    return rc;
}

static int reserve_bytes(void **p, size_t *cap, size_t want, size_t size)
{
    size_t n = *cap ? *cap : 64;
    void *g;
    if (want <= *cap) return 1;
    if (want > SIZE_MAX/2/size) return 0;
    while (n < want) n *= 2;
    g = realloc(*p, n*size);
    if (!g) return 0;
    *p = g;
    *cap = n;
    return 1;
}

int geomlib_compute_voronoi2d(const geomlib_vec2 *points, size_t count,
                              geomlib_vec2 bmin, geomlib_vec2 bmax,
                              geomlib_voronoi2d *out)
{
    geomlib_voronoi2d result = geomlib_voronoi2d_create();
    double minx, miny, maxx, maxy, size;
    void *buf[2] = {NULL, NULL}, *cells = NULL;
    size_t cap[2] = {0, 0}, cell_cap = 0, i, j;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (!points || !out || count < 1 || count > SIZE_MAX/64 || count >= UINT32_MAX/2)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (!isfinite(bmin.x) || !isfinite(bmin.y) || !isfinite(bmax.x) || !isfinite(bmax.y))
        return GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < count; ++i)
        if (!isfinite(points[i].x) || !isfinite(points[i].y)) return GEOMLIB_MESH_ERROR_INVALID;
    minx = (bmin.x < bmax.x) ? bmin.x : bmax.x;
    maxx = (bmin.x < bmax.x) ? bmax.x : bmin.x;
    miny = (bmin.y < bmax.y) ? bmin.y : bmax.y;
    maxy = (bmin.y < bmax.y) ? bmax.y : bmin.y;
    if (!(maxx > minx) || !(maxy > miny)) return GEOMLIB_MESH_ERROR_INVALID;
    size = fmax(maxx-minx, maxy-miny);

    result.sites = (geomlib_vec2 *)malloc(count*sizeof(geomlib_vec2));
    result.offsets = (size_t *)malloc((count+1)*sizeof(size_t));
    if (!result.sites || !result.offsets) goto fail;
    result.site_count = unique_sites(points, count, 1e-9*fmin(size, 1.0), result.sites);
    if (!result.site_count) goto fail;
    rc = find_neighbors(&result);
    if (rc != GEOMLIB_MESH_SUCCESS) goto fail;
    rc = GEOMLIB_MESH_ERROR_MEMORY;

    for (i = 0; i < result.site_count; ++i) {
        double px = result.sites[i].x, py = result.sites[i].y;
        size_t n = 4, k;
        int cur = 0;
        point2 *poly;
        if (!reserve_bytes(&buf[0], &cap[0], n, sizeof(point2))) goto fail;
        poly = (point2 *)buf[0];
        poly[0].x = poly[3].x = minx-px;
        poly[1].x = poly[2].x = maxx-px;
        poly[0].y = poly[1].y = miny-py;
        poly[2].y = poly[3].y = maxy-py;
        for (j = result.neighbor_offsets[i]; j < result.neighbor_offsets[i+1]; ++j) {
            geomlib_vec2 q = result.sites[result.neighbors[j]];
            double nx = q.x-px, ny = q.y-py;
            if (!reserve_bytes(&buf[!cur], &cap[!cur], 2*n, sizeof(point2))) goto fail;
            n = clip_halfplane((const point2 *)buf[cur], n, nx, ny, 0.5*(nx*nx+ny*ny),
                               size, (point2 *)buf[!cur]);
            cur = !cur;
            if (n < 3) { n = 0; break; }
        }
        result.offsets[i] = result.vertex_count;
        if (!reserve_bytes(&cells, &cell_cap, result.vertex_count+n+1, sizeof(geomlib_vec2)))
            goto fail;
        result.cells = (geomlib_vec2 *)cells;
        poly = (point2 *)buf[cur];
        for (k = 0; k < n; ++k)
            result.cells[result.vertex_count++] = geomlib_vec2_create(
                (float)(px+poly[k].x), (float)(py+poly[k].y));
    }
    result.offsets[result.site_count] = result.vertex_count;
    result.bounds_min = bmin;
    result.bounds_max = bmax;
    free(buf[0]); free(buf[1]);
    *out = result;
    return GEOMLIB_MESH_SUCCESS;

fail:
    free(buf[0]); free(buf[1]);
    geomlib_voronoi2d_free(&result);
    return rc;
}

static double site_dist2(const geomlib_voronoi2d *v, size_t i, geomlib_vec2 q)
{
    double dx = (double)q.x - v->sites[i].x;
    double dy = (double)q.y - v->sites[i].y;
    return dx*dx + dy*dy;
}

size_t geomlib_voronoi2d_locate(const geomlib_voronoi2d *v, geomlib_vec2 q)
{
    size_t i, step = 1, best = 0;
    double best_d;
    int moved = 1;
    if (!v || !v->sites || !v->site_count) return (size_t)-1;
    if (!(q.x >= fminf(v->bounds_min.x, v->bounds_max.x) &&
          q.x <= fmaxf(v->bounds_min.x, v->bounds_max.x) &&
          q.y >= fminf(v->bounds_min.y, v->bounds_max.y) &&
          q.y <= fmaxf(v->bounds_min.y, v->bounds_max.y))) return (size_t)-1;
    /* Start at the best of about cbrt(n) sites. From any site but the nearest,
     * some Delaunay neighbour is nearer. */
    if (v->neighbors && v->neighbor_offsets)
        while (step*step*step < v->site_count && step < 1000) step++;
    if (step > 1) step = v->site_count/step;
    best_d = site_dist2(v, 0, q);
    for (i = step; i < v->site_count; i += step) {
        double d = site_dist2(v, i, q);
        if (d < best_d) { best_d = d; best = i; }
    }
    if (step == 1) return best;
    while (moved) {
        size_t at = best, k;
        moved = 0;
        for (k = v->neighbor_offsets[at]; k < v->neighbor_offsets[at+1]; ++k) {
            size_t j = v->neighbors[k];
            double d = site_dist2(v, j, q);
            if (d < best_d || (d == best_d && j < best)) { best_d = d; best = j; moved = 1; }
        }
    }
    return best;
}

double geomlib_voronoi2d_cell_area(const geomlib_voronoi2d *v, size_t i)
{
    size_t a, b, n;
    double s = 0.0;
    if (!v || !v->offsets || i >= v->site_count) return 0.0;
    a = v->offsets[i]; b = v->offsets[i+1];
    if (b <= a+2) return 0.0;
    for (n = a; n < b; ++n) {
        size_t nx = (n+1 < b) ? n+1 : a;
        s += (double)v->cells[n].x*v->cells[nx].y
           - (double)v->cells[nx].x*v->cells[n].y;
    }
    return 0.5*fabs(s);
}
