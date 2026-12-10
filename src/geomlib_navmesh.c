/*
 * geomlib - Navigation mesh generation and path queries (see geomlib_navmesh.h)
 *
 * Clean-room implementation from the published algorithm descriptions only
 * (heightfield voxelization, monotone region partitioning, contour tracing,
 * Douglas-Peucker, A*, simple stupid funnel). C11, no external dependencies.
 */

#include "geomlib/geomlib_navmesh.h"
#include "geomlib/geomlib_cdt2d.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NM_CEIL_INF 0x3fffffff

static const int DX[4] = {-1, 0, 1, 0};
static const int DY[4] = {0, 1, 0, -1};

/* ------------------------------------------------------------------------ */
/* Small helpers                                                             */
/* ------------------------------------------------------------------------ */

static float cross2(float ax, float ay, float bx, float by) { return ax * by - ay * bx; }
static float tri2(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    return cross2(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y);
}
static float dist3(geomlib_vec3 a, geomlib_vec3 b)
{
    float dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
    return sqrtf(dx * dx + dy * dy + dz * dz);
}
static geomlib_vec3 v3(float x, float y, float z)
{
    geomlib_vec3 r;
    r.x = x; r.y = y; r.z = z;
    return r;
}
static int imax(int a, int b) { return a > b ? a : b; }
static int imin(int a, int b) { return a < b ? a : b; }

typedef struct { void *p; size_t n, cap, esz; } vec_t;
static int vpush(vec_t *v, const void *e)
{
    if (v->n == v->cap) {
        size_t nc = v->cap ? v->cap * 2 : 64;
        void *np = realloc(v->p, nc * v->esz);
        if (!np) return 0;
        v->p = np; v->cap = nc;
    }
    memcpy((char *)v->p + v->n * v->esz, e, v->esz);
    v->n++;
    return 1;
}

geomlib_navmesh_params geomlib_navmesh_params_default(void)
{
    geomlib_navmesh_params p;
    p.cell_size = 0.2f;
    p.cell_height = 0.1f;
    p.agent_height = 1.5f;
    p.agent_radius = 0.4f;
    p.agent_max_climb = 0.35f;
    p.agent_max_slope_deg = 45.0f;
    p.max_edge_error = 0.0f;
    p.min_region_area = 4;
    return p;
}

void geomlib_navmesh_init(geomlib_navmesh *nm)
{
    if (!nm) return;
    memset(nm, 0, sizeof(*nm));
    nm->params = geomlib_navmesh_params_default();
}

void geomlib_navmesh_free(geomlib_navmesh *nm)
{
    if (!nm) return;
    free(nm->vertices);
    free(nm->triangles);
    free(nm->triangle_region);
    free(nm->portals);
    free(nm->portal_offsets);
    geomlib_navmesh_init(nm);
}

/* ------------------------------------------------------------------------ */
/* Heightfield                                                               */
/* ------------------------------------------------------------------------ */

typedef struct { int smin, smax, walk, next; } solid_span;

typedef struct {
    int w, h;
    float cs, ch;
    geomlib_vec3 bmin;
    int *head;            /* per column, -1 = empty */
    solid_span *pool;
    int pool_n, pool_cap, free_list;
} heightfield;

static int hf_alloc(heightfield *hf)
{
    int i;
    if (hf->free_list >= 0) {
        i = hf->free_list;
        hf->free_list = hf->pool[i].next;
        return i;
    }
    if (hf->pool_n == hf->pool_cap) {
        int nc = hf->pool_cap ? hf->pool_cap * 2 : 1024;
        solid_span *np = (solid_span *)realloc(hf->pool, (size_t)nc * sizeof(solid_span));
        if (!np) return -1;
        hf->pool = np; hf->pool_cap = nc;
    }
    return hf->pool_n++;
}

static int hf_add_span(heightfield *hf, int col, int smin, int smax, int walk, int climb)
{
    int prev = -1, cur = hf->head[col], ni;
    while (cur >= 0) {
        solid_span *c = &hf->pool[cur];
        if (c->smax < smin) { prev = cur; cur = c->next; continue; }
        if (c->smin > smax) break;
        /* merge overlapping span; the top surface decides walkability */
        {
            int cw = c->walk, ctop = c->smax, nxt = c->next;
            if (ctop > smax + climb) walk = cw;
            else if (smax <= ctop + climb) walk = walk || cw;
            if (c->smin < smin) smin = c->smin;
            if (ctop > smax) smax = ctop;
            if (prev >= 0) hf->pool[prev].next = nxt; else hf->head[col] = nxt;
            c->next = hf->free_list; hf->free_list = cur;
            cur = nxt;
        }
    }
    ni = hf_alloc(hf);
    if (ni < 0) return 0;
    hf->pool[ni].smin = smin; hf->pool[ni].smax = smax; hf->pool[ni].walk = walk;
    hf->pool[ni].next = cur;
    if (prev >= 0) hf->pool[prev].next = ni; else hf->head[col] = ni;
    return 1;
}

/* Sutherland-Hodgman clip against axis-aligned plane: keep v[axis]*sgn >= val*sgn. */
static int clip_poly(const geomlib_vec3 *in, int n, geomlib_vec3 *out, int axis, float val, float sgn)
{
    int i, m = 0;
    for (i = 0; i < n; ++i) {
        geomlib_vec3 a = in[i], b = in[(i + 1) % n];
        float da = sgn * ((&a.x)[axis] - val), db = sgn * ((&b.x)[axis] - val);
        if (da >= 0) out[m++] = a;
        if ((da >= 0) != (db >= 0)) {
            float t = da / (da - db);
            out[m++] = v3(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t, a.z + (b.z - a.z) * t);
        }
    }
    return m;
}

static int rasterize(heightfield *hf, const geomlib_trimesh *m, float cos_slope, int climb)
{
    size_t t;
    for (t = 0; t < m->triangle_count; ++t) {
        geomlib_vec3 tv[3], rowp[12], tmp[12], cellp[12];
        float nx, ny, nz, nl, bx0, bx1, by0, by1;
        int walk, x0, x1, y0, y1, x, y, k;
        for (k = 0; k < 3; ++k) {
            geomlib_vec3 p = m->vertices[m->indices[t * 3 + k]];
            tv[k] = v3(p.x - hf->bmin.x, p.y - hf->bmin.y, p.z - hf->bmin.z);
        }
        {
            float ex = tv[1].x - tv[0].x, ey = tv[1].y - tv[0].y, ez = tv[1].z - tv[0].z;
            float fx = tv[2].x - tv[0].x, fy = tv[2].y - tv[0].y, fz = tv[2].z - tv[0].z;
            nx = ey * fz - ez * fy; ny = ez * fx - ex * fz; nz = ex * fy - ey * fx;
            nl = sqrtf(nx * nx + ny * ny + nz * nz);
        }
        if (nl <= 0.0f) continue;
        walk = (nz / nl) >= cos_slope;
        bx0 = bx1 = tv[0].x; by0 = by1 = tv[0].y;
        for (k = 1; k < 3; ++k) {
            if (tv[k].x < bx0) bx0 = tv[k].x;
            if (tv[k].x > bx1) bx1 = tv[k].x;
            if (tv[k].y < by0) by0 = tv[k].y;
            if (tv[k].y > by1) by1 = tv[k].y;
        }
        x0 = imax(0, (int)floorf(bx0 / hf->cs)); x1 = imin(hf->w - 1, (int)floorf(bx1 / hf->cs));
        y0 = imax(0, (int)floorf(by0 / hf->cs)); y1 = imin(hf->h - 1, (int)floorf(by1 / hf->cs));
        for (y = y0; y <= y1; ++y) {
            int nr = clip_poly(tv, 3, tmp, 1, (float)y * hf->cs, 1.0f);
            nr = clip_poly(tmp, nr, rowp, 1, (float)(y + 1) * hf->cs, -1.0f);
            if (nr == 0) continue;
            for (x = x0; x <= x1; ++x) {
                int nc = clip_poly(rowp, nr, tmp, 0, (float)x * hf->cs, 1.0f);
                float zmin = FLT_MAX, zmax = -FLT_MAX;
                int smin, smax;
                nc = clip_poly(tmp, nc, cellp, 0, (float)(x + 1) * hf->cs, -1.0f);
                if (nc == 0) continue;
                for (k = 0; k < nc; ++k) {
                    if (cellp[k].z < zmin) zmin = cellp[k].z;
                    if (cellp[k].z > zmax) zmax = cellp[k].z;
                }
                smin = (int)floorf(zmin / hf->ch + 1e-3f);
                smax = (int)ceilf(zmax / hf->ch - 1e-3f);
                if (smin < 0) smin = 0;
                if (smax < smin) smax = smin;
                if (!hf_add_span(hf, y * hf->w + x, smin, smax, walk, climb)) return 0;
            }
        }
    }
    return 1;
}

/* ------------------------------------------------------------------------ */
/* Compact (open-span) heightfield                                           */
/* ------------------------------------------------------------------------ */

typedef struct {
    int w, h;
    int *cell_start, *cell_count;
    int n;
    int *floor_, *ceil_;
    int *con;    /* 4 per span, -1 none */
    int *region;
    int *dist;
    int *cx, *cy;
} compact_hf;

static void chf_free(compact_hf *c)
{
    free(c->cell_start); free(c->cell_count); free(c->floor_); free(c->ceil_);
    free(c->con); free(c->region); free(c->dist); free(c->cx); free(c->cy);
}

static int build_compact(const heightfield *hf, int hcells, int climb, compact_hf *c)
{
    int x, y, i, d, n = 0;
    memset(c, 0, sizeof(*c));
    c->w = hf->w; c->h = hf->h;
    for (i = 0; i < hf->w * hf->h; ++i)
        for (x = hf->head[i]; x >= 0; x = hf->pool[x].next)
            if (hf->pool[x].walk) n++;
    c->n = n;
    c->cell_start = (int *)calloc((size_t)(hf->w * hf->h), sizeof(int));
    c->cell_count = (int *)calloc((size_t)(hf->w * hf->h), sizeof(int));
    c->floor_ = (int *)malloc((size_t)(n + 1) * sizeof(int));
    c->ceil_ = (int *)malloc((size_t)(n + 1) * sizeof(int));
    c->con = (int *)malloc((size_t)(n + 1) * 4 * sizeof(int));
    c->region = (int *)calloc((size_t)(n + 1), sizeof(int));
    c->dist = (int *)malloc((size_t)(n + 1) * sizeof(int));
    c->cx = (int *)malloc((size_t)(n + 1) * sizeof(int));
    c->cy = (int *)malloc((size_t)(n + 1) * sizeof(int));
    if (!c->cell_start || !c->cell_count || !c->floor_ || !c->ceil_ || !c->con ||
        !c->region || !c->dist || !c->cx || !c->cy) return 0;
    n = 0;
    for (y = 0; y < hf->h; ++y)
        for (x = 0; x < hf->w; ++x) {
            int col = y * hf->w + x, s;
            c->cell_start[col] = n;
            for (s = hf->head[col]; s >= 0; s = hf->pool[s].next) {
                if (!hf->pool[s].walk) continue;
                c->floor_[n] = hf->pool[s].smax;
                c->ceil_[n] = hf->pool[s].next >= 0 ? hf->pool[hf->pool[s].next].smin : NM_CEIL_INF;
                c->cx[n] = x; c->cy[n] = y;
                n++;
            }
            c->cell_count[col] = n - c->cell_start[col];
        }
    for (i = 0; i < n; ++i) {
        for (d = 0; d < 4; ++d) {
            int nx = c->cx[i] + DX[d], ny = c->cy[i] + DY[d], k, ncol;
            c->con[i * 4 + d] = -1;
            if (nx < 0 || ny < 0 || nx >= c->w || ny >= c->h) continue;
            ncol = ny * c->w + nx;
            for (k = c->cell_start[ncol]; k < c->cell_start[ncol] + c->cell_count[ncol]; ++k) {
                int bot = imax(c->floor_[i], c->floor_[k]);
                int top = imin(c->ceil_[i], c->ceil_[k]);
                if (top - bot >= hcells && abs(c->floor_[i] - c->floor_[k]) <= climb) {
                    c->con[i * 4 + d] = k;
                    break;
                }
            }
        }
    }
    return 1;
}

static void distance_field(compact_hf *c, const int *alive)
{
    int i, pass;
    for (i = 0; i < c->n; ++i) {
        int d, cnt = 0;
        for (d = 0; d < 4; ++d) cnt += c->con[i * 4 + d] >= 0;
        c->dist[i] = (!alive[i]) ? 0 : (cnt < 4 ? 0 : 0xffff);
    }
    for (pass = 0; pass < 2; ++pass) {
        int ii;
        for (ii = 0; ii < c->n; ++ii) {
            /* spans are stored in row-major cell order: forward then backward */
            int s = pass == 0 ? ii : c->n - 1 - ii;
            int da = pass == 0 ? 0 : 2, db = pass == 0 ? 3 : 1, k;
            int dirs[2];
            dirs[0] = da; dirs[1] = db;
            for (k = 0; k < 2; ++k) {
                int a = c->con[s * 4 + dirs[k]];
                if (a < 0) continue;
                if (c->dist[a] + 2 < c->dist[s]) c->dist[s] = c->dist[a] + 2;
                {
                    int dd = (dirs[k] + (pass == 0 ? 3 : 3)) & 3; /* diagonal turn */
                    int b = c->con[a * 4 + dd];
                    if (b >= 0 && c->dist[b] + 3 < c->dist[s]) c->dist[s] = c->dist[b] + 3;
                }
            }
        }
    }
}

/* Monotone sweep partitioning. Returns region count (ids 1..count). */
static int partition_monotone(compact_hf *c, const int *alive, uint32_t min_area)
{
    int *src = (int *)malloc((size_t)(c->n + 1) * sizeof(int));
    int cap = c->w + 4;
    int *sw_nei = NULL, *sw_ns = NULL, *sw_id = NULL, *prev = NULL;
    int nreg = 1, y, x, i;
    int prev_cap = 1024;
    if (!src) return -1;
    sw_nei = (int *)malloc((size_t)cap * 4 * sizeof(int));
    sw_ns = (int *)malloc((size_t)cap * 4 * sizeof(int));
    sw_id = (int *)malloc((size_t)cap * 4 * sizeof(int));
    prev = (int *)calloc((size_t)prev_cap, sizeof(int));
    if (!sw_nei || !sw_ns || !sw_id || !prev) { free(src); free(sw_nei); free(sw_ns); free(sw_id); free(prev); return -1; }
    cap *= 4;
    for (y = 0; y < c->h; ++y) {
        int nsw = 1;
        memset(prev, 0, (size_t)prev_cap * sizeof(int));
        for (x = 0; x < c->w; ++x) {
            int col = y * c->w + x;
            for (i = c->cell_start[col]; i < c->cell_start[col] + c->cell_count[col]; ++i) {
                int pid = 0, a, b;
                src[i] = 0;
                if (!alive[i]) continue;
                a = c->con[i * 4 + 0];
                if (a >= 0 && alive[a] && src[a]) pid = src[a];
                if (!pid) {
                    if (nsw >= cap) {
                        int nc = cap * 2;
                        int *p1 = (int *)realloc(sw_nei, (size_t)nc * sizeof(int));
                        int *p2, *p3;
                        if (!p1) goto fail;
                        sw_nei = p1;
                        p2 = (int *)realloc(sw_ns, (size_t)nc * sizeof(int));
                        if (!p2) goto fail;
                        sw_ns = p2;
                        p3 = (int *)realloc(sw_id, (size_t)nc * sizeof(int));
                        if (!p3) goto fail;
                        sw_id = p3; cap = nc;
                    }
                    pid = nsw++;
                    sw_nei[pid] = 0; sw_ns[pid] = 0;
                }
                src[i] = pid;
                b = c->con[i * 4 + 3];
                if (b >= 0 && alive[b] && c->region[b]) {
                    int nr = c->region[b];
                    if (sw_nei[pid] == 0 || sw_nei[pid] == nr) {
                        sw_nei[pid] = nr;
                        sw_ns[pid]++;
                        if (nr >= prev_cap) {
                            int nc = imax(prev_cap * 2, nr + 1);
                            int *pp = (int *)realloc(prev, (size_t)nc * sizeof(int));
                            if (!pp) goto fail;
                            memset(pp + prev_cap, 0, (size_t)(nc - prev_cap) * sizeof(int));
                            prev = pp; prev_cap = nc;
                        }
                        prev[nr]++;
                    } else {
                        sw_nei[pid] = -1;
                    }
                }
            }
        }
        for (i = 1; i < nsw; ++i) {
            if (sw_nei[i] > 0 && prev[sw_nei[i]] == sw_ns[i]) sw_id[i] = sw_nei[i];
            else sw_id[i] = nreg++;
        }
        for (x = 0; x < c->w; ++x) {
            int col = y * c->w + x;
            for (i = c->cell_start[col]; i < c->cell_start[col] + c->cell_count[col]; ++i)
                if (alive[i] && src[i]) c->region[i] = sw_id[src[i]];
        }
    }
    /* drop tiny regions */
    if (min_area > 0) {
        int *cnt = (int *)calloc((size_t)nreg + 1, sizeof(int));
        if (!cnt) goto fail;
        for (i = 0; i < c->n; ++i) cnt[c->region[i]]++;
        for (i = 0; i < c->n; ++i)
            if (c->region[i] && (uint32_t)cnt[c->region[i]] < min_area) c->region[i] = 0;
        free(cnt);
    }
    free(src); free(sw_nei); free(sw_ns); free(sw_id); free(prev);
    return nreg - 1;
fail:
    free(src); free(sw_nei); free(sw_ns); free(sw_id); free(prev);
    return -1;
}

/* ------------------------------------------------------------------------ */
/* Contours                                                                  */
/* ------------------------------------------------------------------------ */

typedef struct { int x, y, z, label; } cvert;
typedef struct { int region; size_t start, count; } loop_t;

static int corner_height(const compact_hf *c, int i, int d)
{
    int h = c->floor_[i], d1 = (d + 1) & 3;
    int a = c->con[i * 4 + d], b = c->con[i * 4 + d1];
    if (a >= 0) {
        h = imax(h, c->floor_[a]);
        if (c->con[a * 4 + d1] >= 0) h = imax(h, c->floor_[c->con[a * 4 + d1]]);
    }
    if (b >= 0) {
        h = imax(h, c->floor_[b]);
        if (c->con[b * 4 + d] >= 0) h = imax(h, c->floor_[c->con[b * 4 + d]]);
    }
    return h;
}

static int nb_region(const compact_hf *c, int i, int d)
{
    int a = c->con[i * 4 + d];
    return a >= 0 ? c->region[a] : 0;
}

/* Douglas-Peucker on raw[lo..hi] (circular indices), marks keep[]. */
static void dp_simplify(const cvert *raw, size_t n, size_t lo, size_t hi, float tol, unsigned char *keep)
{
    size_t span = (hi + n - lo) % n, k, best = 0;
    float bestd = -1.0f, ax, ay, bx, by, len;
    if (span < 2) return;
    ax = (float)raw[lo].x; ay = (float)raw[lo].y;
    bx = (float)raw[hi].x; by = (float)raw[hi].y;
    len = sqrtf((bx - ax) * (bx - ax) + (by - ay) * (by - ay));
    for (k = 1; k < span; ++k) {
        size_t j = (lo + k) % n;
        float px = (float)raw[j].x, py = (float)raw[j].y, d;
        if (len > 1e-6f) d = fabsf(cross2(bx - ax, by - ay, px - ax, py - ay)) / len;
        else d = sqrtf((px - ax) * (px - ax) + (py - ay) * (py - ay));
        if (d > bestd) { bestd = d; best = j; }
    }
    if (bestd > tol) {
        keep[best] = 1;
        dp_simplify(raw, n, lo, best, tol, keep);
        dp_simplify(raw, n, best, hi, tol, keep);
    }
}

static int trace_contours(const compact_hf *c, float tol_cells, vec_t *verts, vec_t *loops)
{
    unsigned char *flags = (unsigned char *)calloc((size_t)c->n + 1, 1);
    vec_t raw; unsigned char *keep = NULL; size_t keep_cap = 0;
    int i, d;
    memset(&raw, 0, sizeof(raw)); raw.esz = sizeof(cvert);
    if (!flags) return 0;
    for (i = 0; i < c->n; ++i) {
        if (!c->region[i]) continue;
        for (d = 0; d < 4; ++d)
            if (nb_region(c, i, d) != c->region[i]) flags[i] |= (unsigned char)(1u << d);
    }
    for (i = 0; i < c->n; ++i) {
        int sd;
        for (sd = 0; sd < 4; ++sd) {
            int cur = i, dir = sd, x = c->cx[i], y = c->cy[i], iter = 0;
            size_t n, k, nk = 0, first_mand = (size_t)-1;
            loop_t lp;
            if (!(flags[i] & (1u << sd))) continue;
            raw.n = 0;
            do {
                if (flags[cur] & (1u << dir)) {
                    cvert v;
                    v.x = x + (dir == 1 || dir == 2);
                    v.y = y + (dir == 0 || dir == 1);
                    v.z = corner_height(c, cur, dir);
                    v.label = nb_region(c, cur, dir);
                    if (!vpush(&raw, &v)) goto fail;
                    flags[cur] &= (unsigned char)~(1u << dir);
                    dir = (dir + 1) & 3;
                } else {
                    int nx = c->con[cur * 4 + dir];
                    if (nx < 0) break; /* should not happen */
                    cur = nx; x += DX[dir]; y += DY[dir];
                    dir = (dir + 3) & 3;
                }
                if (++iter > 4 * c->n + 16) break;
            } while (!(cur == i && dir == sd));
            n = raw.n;
            if (n < 3) continue;
            if (keep_cap < n) {
                unsigned char *nkp = (unsigned char *)realloc(keep, n);
                if (!nkp) goto fail;
                keep = nkp; keep_cap = n;
            }
            memset(keep, 0, n);
            {
                const cvert *rv = (const cvert *)raw.p;
                for (k = 0; k < n; ++k)
                    if (rv[k].label != rv[(k + 1) % n].label) keep[k] = 1;
                for (k = 0; k < n; ++k) if (keep[k]) { first_mand = k; break; }
                if (first_mand == (size_t)-1) {
                    size_t lo = 0, hi = 0;
                    for (k = 1; k < n; ++k) {
                        if (rv[k].x < rv[lo].x || (rv[k].x == rv[lo].x && rv[k].y < rv[lo].y)) lo = k;
                        if (rv[k].x > rv[hi].x || (rv[k].x == rv[hi].x && rv[k].y > rv[hi].y)) hi = k;
                    }
                    keep[lo] = keep[hi] = 1;
                    first_mand = lo < hi ? lo : hi;
                }
                /* simplify each run between consecutive mandatory vertices */
                {
                    size_t a = first_mand, steps = 0;
                    unsigned char *mand = (unsigned char *)malloc(n);
                    if (!mand) goto fail;
                    memcpy(mand, keep, n);
                    do {
                        size_t b = (a + 1) % n;
                        while (!mand[b]) b = (b + 1) % n;
                        dp_simplify(rv, n, a, b, tol_cells, keep);
                        steps += (b + n - a) % n ? (b + n - a) % n : n;
                        a = b;
                    } while (a != first_mand && steps <= n);
                    free(mand);
                }
                lp.region = c->region[i];
                lp.start = verts->n;
                for (k = 0; k < n; ++k)
                    if (keep[k]) { if (!vpush(verts, &rv[k])) goto fail; nk++; }
                lp.count = nk;
                if (nk >= 3) { if (!vpush(loops, &lp)) goto fail; }
                else verts->n = lp.start;
            }
        }
    }
    free(flags); free(raw.p); free(keep);
    return 1;
fail:
    free(flags); free(raw.p); free(keep);
    return 0;
}

/* ------------------------------------------------------------------------ */
/* Triangulation and adjacency                                               */
/* ------------------------------------------------------------------------ */

static int point_in_loops(float px, float py, const geomlib_vec2 *pts, const size_t *starts,
                          const size_t *counts, size_t nl)
{
    size_t l, i;
    int inside = 0;
    for (l = 0; l < nl; ++l) {
        const geomlib_vec2 *p = pts + starts[l];
        size_t n = counts[l];
        for (i = 0; i < n; ++i) {
            size_t j = (i + 1) % n;
            if (((p[i].y > py) != (p[j].y > py)) &&
                (px < (p[j].x - p[i].x) * (py - p[i].y) / (p[j].y - p[i].y) + p[i].x))
                inside = !inside;
        }
    }
    return inside;
}

typedef struct { uint32_t a, b, tri, edge; } dedge;

static int dedge_cmp(const void *pa, const void *pb)
{
    const dedge *x = (const dedge *)pa, *y = (const dedge *)pb;
    uint32_t xa = x->a < x->b ? x->a : x->b, xb = x->a < x->b ? x->b : x->a;
    uint32_t ya = y->a < y->b ? y->a : y->b, yb = y->a < y->b ? y->b : y->a;
    if (xa != ya) return xa < ya ? -1 : 1;
    if (xb != yb) return xb < yb ? -1 : 1;
    return 0;
}

static int portal_cmp(const void *pa, const void *pb)
{
    const geomlib_navmesh_portal *x = (const geomlib_navmesh_portal *)pa;
    const geomlib_navmesh_portal *y = (const geomlib_navmesh_portal *)pb;
    if (x->poly != y->poly) return x->poly < y->poly ? -1 : 1;
    if (x->neighbor != y->neighbor) return x->neighbor < y->neighbor ? -1 : 1;
    return 0;
}

static int add_portal_pair(vec_t *portals, uint32_t t0, uint32_t t1, geomlib_vec3 a, geomlib_vec3 b)
{
    geomlib_navmesh_portal p;
    p.poly = t0; p.neighbor = t1; p.a = a; p.b = b;
    if (!vpush(portals, &p)) return 0;
    p.poly = t1; p.neighbor = t0;
    return vpush(portals, &p);
}

int geomlib_navmesh_build(const geomlib_trimesh *env, const geomlib_navmesh_params *params,
                          geomlib_navmesh *out)
{
    geomlib_navmesh_params P;
    heightfield hf;
    compact_hf chf;
    int *alive = NULL;
    vec_t cverts, loops, overts, otris, oreg, portals, edges;
    geomlib_vec3 bmin, bmax;
    int hcells, climb, rcells, nreg, rc = GEOMLIB_NAVMESH_ERROR_MEMORY;
    size_t i;
    float cos_slope;

    if (!env || !out || !env->vertices || !env->indices || env->triangle_count == 0)
        return GEOMLIB_NAVMESH_ERROR_INVALID;
    P = params ? *params : geomlib_navmesh_params_default();
    if (!(P.cell_size > 0) || !(P.cell_height > 0) || P.agent_height < 0 || P.agent_radius < 0 ||
        P.agent_max_climb < 0)
        return GEOMLIB_NAVMESH_ERROR_INVALID;
    if (P.max_edge_error <= 0) P.max_edge_error = 1.3f * P.cell_size;
    geomlib_navmesh_init(out);

    memset(&hf, 0, sizeof(hf));
    memset(&chf, 0, sizeof(chf));
    memset(&cverts, 0, sizeof(vec_t)); cverts.esz = sizeof(cvert);
    memset(&loops, 0, sizeof(vec_t)); loops.esz = sizeof(loop_t);
    memset(&overts, 0, sizeof(vec_t)); overts.esz = sizeof(geomlib_vec3);
    memset(&otris, 0, sizeof(vec_t)); otris.esz = sizeof(uint32_t);
    memset(&oreg, 0, sizeof(vec_t)); oreg.esz = sizeof(uint32_t);
    memset(&portals, 0, sizeof(vec_t)); portals.esz = sizeof(geomlib_navmesh_portal);
    memset(&edges, 0, sizeof(vec_t)); edges.esz = sizeof(dedge);

    bmin = bmax = env->vertices[0];
    for (i = 1; i < env->vertex_count; ++i) {
        geomlib_vec3 p = env->vertices[i];
        if (p.x < bmin.x) bmin.x = p.x;
        if (p.y < bmin.y) bmin.y = p.y;
        if (p.z < bmin.z) bmin.z = p.z;
        if (p.x > bmax.x) bmax.x = p.x;
        if (p.y > bmax.y) bmax.y = p.y;
        if (p.z > bmax.z) bmax.z = p.z;
    }
    hf.cs = P.cell_size; hf.ch = P.cell_height; hf.bmin = bmin;
    hf.w = imax(1, (int)ceilf((bmax.x - bmin.x) / P.cell_size));
    hf.h = imax(1, (int)ceilf((bmax.y - bmin.y) / P.cell_size));
    if ((double)hf.w * hf.h > 1e8) return GEOMLIB_NAVMESH_ERROR_INVALID;
    hf.free_list = -1;
    hf.head = (int *)malloc((size_t)hf.w * (size_t)hf.h * sizeof(int));
    if (!hf.head) goto done;
    for (i = 0; i < (size_t)hf.w * (size_t)hf.h; ++i) hf.head[i] = -1;

    hcells = (int)ceilf(P.agent_height / P.cell_height - 1e-3f);
    climb = (int)floorf(P.agent_max_climb / P.cell_height + 1e-3f);
    rcells = (int)ceilf(P.agent_radius / P.cell_size - 1e-3f);
    cos_slope = cosf(P.agent_max_slope_deg * 3.14159265358979f / 180.0f);

    if (!rasterize(&hf, env, cos_slope, climb)) goto done;

    /* filters: low-hanging obstacles, then clearance */
    for (i = 0; i < (size_t)hf.w * (size_t)hf.h; ++i) {
        int s, prevw = 0, prevtop = 0;
        for (s = hf.head[i]; s >= 0; s = hf.pool[s].next) {
            int w0 = hf.pool[s].walk;
            if (!w0 && prevw && hf.pool[s].smax - prevtop <= climb) hf.pool[s].walk = 1;
            prevw = w0; prevtop = hf.pool[s].smax;
        }
        for (s = hf.head[i]; s >= 0; s = hf.pool[s].next) {
            int nx = hf.pool[s].next;
            int ceil_ = nx >= 0 ? hf.pool[nx].smin : NM_CEIL_INF;
            if (ceil_ - hf.pool[s].smax < hcells) hf.pool[s].walk = 0;
        }
    }

    if (!build_compact(&hf, hcells, climb, &chf)) goto done;
    alive = (int *)malloc((size_t)(chf.n + 1) * sizeof(int));
    if (!alive) goto done;
    for (i = 0; i < (size_t)chf.n; ++i) alive[i] = 1;

    /* erode by agent radius */
    if (rcells > 0) {
        int k, d;
        distance_field(&chf, alive);
        for (k = 0; k < chf.n; ++k) if (chf.dist[k] < rcells * 2) alive[k] = 0;
        for (k = 0; k < chf.n; ++k)
            for (d = 0; d < 4; ++d) {
                int a = chf.con[k * 4 + d];
                if (!alive[k] || (a >= 0 && !alive[a])) chf.con[k * 4 + d] = -1;
            }
    }
    {
        int k;
        out->walkable_spans = 0;
        for (k = 0; k < chf.n; ++k) out->walkable_spans += (size_t)alive[k];
    }

    nreg = partition_monotone(&chf, alive, P.min_region_area);
    if (nreg < 0) goto done;

    if (!trace_contours(&chf, P.max_edge_error / P.cell_size, &cverts, &loops)) goto done;

    /* triangulate each region from all its loops */
    {
        loop_t *L = (loop_t *)loops.p;
        cvert *CV = (cvert *)cverts.p;
        size_t nl = loops.n, li = 0;
        loop_t *sorted = (loop_t *)malloc((nl + 1) * sizeof(loop_t));
        if (!sorted) goto done;
        memcpy(sorted, L, nl * sizeof(loop_t));
        /* group loops by region (insertion sort by region is fine: stable) */
        {
            size_t a, b;
            for (a = 1; a < nl; ++a) {
                loop_t t = sorted[a];
                b = a;
                while (b > 0 && sorted[b - 1].region > t.region) { sorted[b] = sorted[b - 1]; --b; }
                sorted[b] = t;
            }
        }
        while (li < nl) {
            size_t lj = li, npts = 0, k, q, nseg = 0;
            geomlib_vec2 *pts; float *pz; uint32_t *segs; size_t *st, *ct;
            geomlib_cdt2d cdt = geomlib_cdt2d_create();
            uint32_t vbase;
            int region = sorted[li].region;
            while (lj < nl && sorted[lj].region == region) { npts += sorted[lj].count; ++lj; }
            pts = (geomlib_vec2 *)malloc(npts * sizeof(geomlib_vec2));
            pz = (float *)malloc(npts * sizeof(float));
            segs = (uint32_t *)malloc(npts * 2 * sizeof(uint32_t));
            st = (size_t *)malloc((lj - li) * sizeof(size_t));
            ct = (size_t *)malloc((lj - li) * sizeof(size_t));
            if (!pts || !pz || !segs || !st || !ct) {
                free(pts); free(pz); free(segs); free(st); free(ct); free(sorted); goto done;
            }
            npts = 0;
            for (k = li; k < lj; ++k) {
                st[k - li] = npts; ct[k - li] = sorted[k].count;
                for (q = 0; q < sorted[k].count; ++q) {
                    cvert cv = CV[sorted[k].start + q];
                    pts[npts + q].x = bmin.x + (float)cv.x * P.cell_size;
                    pts[npts + q].y = bmin.y + (float)cv.y * P.cell_size;
                    pz[npts + q] = bmin.z + (float)cv.z * P.cell_height;
                    segs[nseg * 2] = (uint32_t)(npts + q);
                    segs[nseg * 2 + 1] = (uint32_t)(npts + (q + 1) % sorted[k].count);
                    nseg++;
                }
                npts += sorted[k].count;
            }
            if (geomlib_cdt2d_build(pts, npts, segs, nseg, &cdt) == GEOMLIB_MESH_SUCCESS) {
                vbase = (uint32_t)overts.n;
                for (k = 0; k < cdt.vertex_count; ++k) {
                    geomlib_vec3 p;
                    p.x = cdt.vertices[k].x; p.y = cdt.vertices[k].y;
                    if (k < npts) p.z = pz[k];
                    else {
                        /* Steiner point: interpolate along the nearest constraint */
                        float bd = FLT_MAX; size_t s;
                        p.z = pz[0];
                        for (s = 0; s < nseg; ++s) {
                            geomlib_vec2 a = pts[segs[s * 2]], b = pts[segs[s * 2 + 1]];
                            float ex = b.x - a.x, ey = b.y - a.y, l2 = ex * ex + ey * ey, t = 0, dx, dy, dd;
                            if (l2 > 0) t = ((p.x - a.x) * ex + (p.y - a.y) * ey) / l2;
                            if (t < 0) t = 0;
                            if (t > 1) t = 1;
                            dx = a.x + t * ex - p.x; dy = a.y + t * ey - p.y; dd = dx * dx + dy * dy;
                            if (dd < bd) { bd = dd; p.z = pz[segs[s * 2]] + t * (pz[segs[s * 2 + 1]] - pz[segs[s * 2]]); }
                        }
                    }
                    if (!vpush(&overts, &p)) { geomlib_cdt2d_free(&cdt); free(pts); free(pz); free(segs); free(st); free(ct); free(sorted); goto done; }
                }
                for (k = 0; k < cdt.triangle_count; ++k) {
                    uint32_t t3[3];
                    geomlib_vec2 a, b, cc;
                    float cxm, cym, ar;
                    uint32_t r = (uint32_t)region;
                    t3[0] = cdt.triangles[k * 3]; t3[1] = cdt.triangles[k * 3 + 1]; t3[2] = cdt.triangles[k * 3 + 2];
                    a = cdt.vertices[t3[0]]; b = cdt.vertices[t3[1]]; cc = cdt.vertices[t3[2]];
                    ar = cross2(b.x - a.x, b.y - a.y, cc.x - a.x, cc.y - a.y);
                    if (fabsf(ar) < 1e-9f * P.cell_size * P.cell_size) continue;
                    cxm = (a.x + b.x + cc.x) / 3.0f; cym = (a.y + b.y + cc.y) / 3.0f;
                    if (!point_in_loops(cxm, cym, pts, st, ct, lj - li)) continue;
                    if (ar < 0) { uint32_t tt = t3[1]; t3[1] = t3[2]; t3[2] = tt; }
                    for (q = 0; q < 3; ++q) {
                        uint32_t vi = vbase + t3[q];
                        if (!vpush(&otris, &vi)) { geomlib_cdt2d_free(&cdt); free(pts); free(pz); free(segs); free(st); free(ct); free(sorted); goto done; }
                    }
                    if (!vpush(&oreg, &r)) { geomlib_cdt2d_free(&cdt); free(pts); free(pz); free(segs); free(st); free(ct); free(sorted); goto done; }
                }
            }
            geomlib_cdt2d_free(&cdt);
            free(pts); free(pz); free(segs); free(st); free(ct);
            li = lj;
        }
        free(sorted);
    }

    out->vertices = (geomlib_vec3 *)overts.p; out->vertex_count = overts.n; overts.p = NULL;
    out->triangles = (uint32_t *)otris.p; out->triangle_count = otris.n / 3; otris.p = NULL;
    out->triangle_region = (uint32_t *)oreg.p; oreg.p = NULL;
    out->region_count = (uint32_t)nreg;
    out->params = P;

    /* adjacency: shared vertex indices, then geometric overlap for the rest */
    {
        size_t nt = out->triangle_count, e, ne;
        dedge *E;
        dedge *B = NULL; size_t nb = 0;
        for (i = 0; i < nt; ++i) {
            uint32_t k;
            for (k = 0; k < 3; ++k) {
                dedge de;
                de.a = out->triangles[i * 3 + k]; de.b = out->triangles[i * 3 + (k + 1) % 3];
                de.tri = (uint32_t)i; de.edge = k;
                if (!vpush(&edges, &de)) goto done;
            }
        }
        E = (dedge *)edges.p; ne = edges.n;
        if (ne) qsort(E, ne, sizeof(dedge), dedge_cmp);
        B = (dedge *)malloc((ne + 1) * sizeof(dedge));
        if (!B) goto done;
        for (e = 0; e < ne;) {
            size_t f = e + 1;
            while (f < ne && dedge_cmp(&E[e], &E[f]) == 0) ++f;
            if (f - e == 2 && E[e].a == E[e + 1].b && E[e].b == E[e + 1].a) {
                if (!add_portal_pair(&portals, E[e].tri, E[e + 1].tri,
                                     out->vertices[E[e].a], out->vertices[E[e].b])) { free(B); goto done; }
            } else if (f - e == 1) {
                B[nb++] = E[e];
            }
            e = f;
        }
        {
            float eps = 1e-3f * P.cell_size;
            float ztol = P.agent_max_climb + 2.0f * P.cell_height;
            size_t a, b;
            for (a = 0; a < nb; ++a) {
                geomlib_vec3 p = out->vertices[B[a].a], q = out->vertices[B[a].b];
                float ex = q.x - p.x, ey = q.y - p.y, L = sqrtf(ex * ex + ey * ey);
                if (L <= eps) continue;
                for (b = a + 1; b < nb; ++b) {
                    geomlib_vec3 r, s;
                    float tr, ts, t0, t1, zr, zs, d1, d2;
                    if (B[a].tri == B[b].tri) continue;
                    r = out->vertices[B[b].a]; s = out->vertices[B[b].b];
                    d1 = cross2(ex, ey, r.x - p.x, r.y - p.y) / L;
                    if (fabsf(d1) > eps) continue;
                    d2 = cross2(ex, ey, s.x - p.x, s.y - p.y) / L;
                    if (fabsf(d2) > eps) continue;
                    if (ex * (s.x - r.x) + ey * (s.y - r.y) >= 0) continue;
                    tr = ((r.x - p.x) * ex + (r.y - p.y) * ey) / L;
                    ts = ((s.x - p.x) * ex + (s.y - p.y) * ey) / L;
                    t0 = tr < ts ? tr : ts; t1 = tr < ts ? ts : tr;
                    if (t0 < 0) t0 = 0;
                    if (t1 > L) t1 = L;
                    if (t1 - t0 <= 10.0f * eps) continue;
                    {
                        /* heights at overlap ends along both edges */
                        float za0 = p.z + (q.z - p.z) * t0 / L, za1 = p.z + (q.z - p.z) * t1 / L;
                        float den = ts - tr;
                        zr = r.z + (s.z - r.z) * (t0 - tr) / den;
                        zs = r.z + (s.z - r.z) * (t1 - tr) / den;
                        if (fabsf(za0 - zr) > ztol || fabsf(za1 - zs) > ztol) continue;
                        if (!add_portal_pair(&portals, B[a].tri, B[b].tri,
                                             v3(p.x + ex * t0 / L, p.y + ey * t0 / L, 0.5f * (za0 + zr)),
                                             v3(p.x + ex * t1 / L, p.y + ey * t1 / L, 0.5f * (za1 + zs)))) { free(B); goto done; }
                    }
                }
            }
        }
        free(B);
        if (portals.n) qsort(portals.p, portals.n, sizeof(geomlib_navmesh_portal), portal_cmp);
        out->portals = (geomlib_navmesh_portal *)portals.p; portals.p = NULL;
        out->portal_count = portals.n;
        out->portal_offsets = (uint32_t *)calloc(nt + 1, sizeof(uint32_t));
        if (!out->portal_offsets) goto done;
        for (e = 0; e < out->portal_count; ++e) out->portal_offsets[out->portals[e].poly + 1]++;
        for (e = 0; e < nt; ++e) out->portal_offsets[e + 1] += out->portal_offsets[e];
    }
    rc = GEOMLIB_NAVMESH_SUCCESS;

done:
    free(hf.head); free(hf.pool);
    chf_free(&chf);
    free(alive);
    free(cverts.p); free(loops.p); free(overts.p); free(otris.p); free(oreg.p);
    free(portals.p); free(edges.p);
    if (rc != GEOMLIB_NAVMESH_SUCCESS) geomlib_navmesh_free(out);
    return rc;
}

/* ------------------------------------------------------------------------ */
/* Queries                                                                   */
/* ------------------------------------------------------------------------ */

/* Closest point of triangle t to (px,py) in 2D, with z on the triangle plane. */
static float tri_closest_2d(const geomlib_navmesh *nm, size_t t, float px, float py, geomlib_vec3 *outp)
{
    geomlib_vec3 a = nm->vertices[nm->triangles[t * 3]];
    geomlib_vec3 b = nm->vertices[nm->triangles[t * 3 + 1]];
    geomlib_vec3 c = nm->vertices[nm->triangles[t * 3 + 2]];
    float area = cross2(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y);
    float w0, w1, w2, qx = px, qy = py, d = 0;
    if (fabsf(area) < 1e-12f) { *outp = a; return FLT_MAX; }
    w0 = cross2(b.x - px, b.y - py, c.x - px, c.y - py) / area;
    w1 = cross2(c.x - px, c.y - py, a.x - px, a.y - py) / area;
    w2 = 1.0f - w0 - w1;
    if (w0 < 0 || w1 < 0 || w2 < 0) {
        /* project onto the closest edge */
        geomlib_vec3 V[3];
        int k;
        float best = FLT_MAX;
        V[0] = a; V[1] = b; V[2] = c;
        for (k = 0; k < 3; ++k) {
            geomlib_vec3 p = V[k], q = V[(k + 1) % 3];
            float ex = q.x - p.x, ey = q.y - p.y, l2 = ex * ex + ey * ey, t = 0, dx, dy, dd;
            if (l2 > 0) t = ((px - p.x) * ex + (py - p.y) * ey) / l2;
            if (t < 0) t = 0;
            if (t > 1) t = 1;
            dx = p.x + t * ex - px; dy = p.y + t * ey - py; dd = dx * dx + dy * dy;
            if (dd < best) { best = dd; qx = p.x + t * ex; qy = p.y + t * ey; }
        }
        d = sqrtf(best);
        w0 = cross2(b.x - qx, b.y - qy, c.x - qx, c.y - qy) / area;
        w1 = cross2(c.x - qx, c.y - qy, a.x - qx, a.y - qy) / area;
        w2 = 1.0f - w0 - w1;
    }
    *outp = v3(qx, qy, w0 * a.z + w1 * b.z + w2 * c.z);
    return d;
}

int geomlib_navmesh_find_poly(const geomlib_navmesh *nm, geomlib_vec3 p, float max_vertical,
                              uint32_t *poly, geomlib_vec3 *projected)
{
    size_t t;
    float best = FLT_MAX, reach;
    int found = 0;
    if (!nm || !nm->triangles) return GEOMLIB_NAVMESH_ERROR_INVALID;
    reach = nm->params.agent_radius + 2.0f * nm->params.cell_size;
    for (t = 0; t < nm->triangle_count; ++t) {
        geomlib_vec3 q;
        float d2 = tri_closest_2d(nm, t, p.x, p.y, &q), dz = fabsf(q.z - p.z), score;
        if (d2 > reach || dz > max_vertical) continue;
        score = d2 + 1e-3f * dz;
        if (score < best) {
            best = score; found = 1;
            if (poly) *poly = (uint32_t)t;
            if (projected) *projected = q;
        }
    }
    return found ? GEOMLIB_NAVMESH_SUCCESS : GEOMLIB_NAVMESH_NO_POLY;
}

static uint32_t uf_find(uint32_t *p, uint32_t x)
{
    while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
    return x;
}

size_t geomlib_navmesh_components(const geomlib_navmesh *nm, uint32_t *labels)
{
    size_t i, n, count = 0;
    uint32_t *par, *map;
    if (!nm || !nm->triangle_count) return 0;
    n = nm->triangle_count;
    par = (uint32_t *)malloc(n * sizeof(uint32_t));
    map = (uint32_t *)malloc(n * sizeof(uint32_t));
    if (!par || !map) { free(par); free(map); return 0; }
    for (i = 0; i < n; ++i) { par[i] = (uint32_t)i; map[i] = UINT32_MAX; }
    for (i = 0; i < nm->portal_count; ++i) {
        uint32_t a = uf_find(par, nm->portals[i].poly), b = uf_find(par, nm->portals[i].neighbor);
        if (a != b) par[a] = b;
    }
    for (i = 0; i < n; ++i) {
        uint32_t r = uf_find(par, (uint32_t)i);
        if (map[r] == UINT32_MAX) map[r] = (uint32_t)count++;
        if (labels) labels[i] = map[r];
    }
    free(par); free(map);
    return count;
}

typedef struct { float f; uint32_t node; } heap_item;

static void heap_push(heap_item *h, size_t *n, heap_item it)
{
    size_t i = (*n)++;
    while (i > 0) {
        size_t p = (i - 1) / 2;
        if (h[p].f <= it.f) break;
        h[i] = h[p]; i = p;
    }
    h[i] = it;
}

static heap_item heap_pop(heap_item *h, size_t *n)
{
    heap_item top = h[0], last = h[--(*n)];
    size_t i = 0;
    for (;;) {
        size_t l = 2 * i + 1, r = l + 1, m = i;
        float fm = last.f;
        if (l < *n && h[l].f < fm) { m = l; fm = h[l].f; }
        if (r < *n && h[r].f < fm) m = r;
        if (m == i) break;
        h[i] = h[m]; i = m;
    }
    if (*n) h[i] = last;
    return top;
}

static const geomlib_navmesh_portal *find_link(const geomlib_navmesh *nm, uint32_t a, uint32_t b)
{
    uint32_t k;
    for (k = nm->portal_offsets[a]; k < nm->portal_offsets[a + 1]; ++k)
        if (nm->portals[k].neighbor == b) return &nm->portals[k];
    return NULL;
}

static geomlib_vec3 tri_centroid(const geomlib_navmesh *nm, uint32_t t)
{
    geomlib_vec3 a = nm->vertices[nm->triangles[t * 3]];
    geomlib_vec3 b = nm->vertices[nm->triangles[t * 3 + 1]];
    geomlib_vec3 c = nm->vertices[nm->triangles[t * 3 + 2]];
    return v3((a.x + b.x + c.x) / 3.0f, (a.y + b.y + c.y) / 3.0f, (a.z + b.z + c.z) / 3.0f);
}

static int veq2(geomlib_vec3 a, geomlib_vec3 b)
{
    float dx = a.x - b.x, dy = a.y - b.y;
    return dx * dx + dy * dy < 1e-10f;
}

int geomlib_navmesh_find_path(const geomlib_navmesh *nm, geomlib_vec3 start, geomlib_vec3 end,
                              geomlib_vec3 *points, size_t max_points, size_t *point_count,
                              float *length)
{
    uint32_t sp, ep, *parent = NULL, *corr = NULL;
    float *g = NULL;
    geomlib_vec3 *pos = NULL, *pl = NULL, *pr = NULL;
    unsigned char *closed = NULL;
    heap_item *heap = NULL;
    size_t nh = 0, n, ncorr = 0, np = 0, k;
    int rc;
    float len = 0;

    if (point_count) *point_count = 0;
    if (length) *length = 0;
    if (!nm || !points || max_points == 0 || !nm->triangle_count) return GEOMLIB_NAVMESH_ERROR_INVALID;
    rc = geomlib_navmesh_find_poly(nm, start, nm->params.agent_height, &sp, &start);
    if (rc != GEOMLIB_NAVMESH_SUCCESS) return rc;
    rc = geomlib_navmesh_find_poly(nm, end, nm->params.agent_height, &ep, &end);
    if (rc != GEOMLIB_NAVMESH_SUCCESS) return rc;

    n = nm->triangle_count;
    parent = (uint32_t *)malloc(n * sizeof(uint32_t));
    g = (float *)malloc(n * sizeof(float));
    pos = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
    closed = (unsigned char *)calloc(n, 1);
    heap = (heap_item *)malloc((nm->portal_count + 2) * sizeof(heap_item));
    if (!parent || !g || !pos || !closed || !heap) { rc = GEOMLIB_NAVMESH_ERROR_MEMORY; goto done; }
    for (k = 0; k < n; ++k) { g[k] = FLT_MAX; parent[k] = UINT32_MAX; }
    g[sp] = 0; pos[sp] = start;
    {
        heap_item it; it.f = dist3(start, end); it.node = sp;
        heap_push(heap, &nh, it);
    }
    rc = GEOMLIB_NAVMESH_NO_PATH;
    while (nh) {
        heap_item it = heap_pop(heap, &nh);
        uint32_t cur = it.node, e;
        if (closed[cur]) continue;
        closed[cur] = 1;
        if (cur == ep) { rc = GEOMLIB_NAVMESH_SUCCESS; break; }
        for (e = nm->portal_offsets[cur]; e < nm->portal_offsets[cur + 1]; ++e) {
            const geomlib_navmesh_portal *pt = &nm->portals[e];
            uint32_t nb = pt->neighbor;
            geomlib_vec3 mid;
            float ng;
            if (closed[nb]) continue;
            mid = nb == ep ? end : v3(0.5f * (pt->a.x + pt->b.x), 0.5f * (pt->a.y + pt->b.y), 0.5f * (pt->a.z + pt->b.z));
            ng = g[cur] + dist3(pos[cur], mid);
            if (ng < g[nb]) {
                heap_item ni;
                g[nb] = ng; parent[nb] = cur; pos[nb] = mid;
                ni.f = ng + dist3(mid, end); ni.node = nb;
                if (nh < nm->portal_count + 2) heap_push(heap, &nh, ni);
            }
        }
    }
    if (rc != GEOMLIB_NAVMESH_SUCCESS) goto done;

    /* corridor */
    {
        uint32_t t = ep;
        size_t cnt = 1;
        while (t != sp) { t = parent[t]; cnt++; }
        corr = (uint32_t *)malloc(cnt * sizeof(uint32_t));
        if (!corr) { rc = GEOMLIB_NAVMESH_ERROR_MEMORY; goto done; }
        t = ep; ncorr = cnt;
        while (cnt) { corr[--cnt] = t; if (t != sp) t = parent[t]; }
    }
    pl = (geomlib_vec3 *)malloc((ncorr + 1) * sizeof(geomlib_vec3));
    pr = (geomlib_vec3 *)malloc((ncorr + 1) * sizeof(geomlib_vec3));
    if (!pl || !pr) { rc = GEOMLIB_NAVMESH_ERROR_MEMORY; goto done; }
    pl[0] = pr[0] = start;
    for (k = 0; k + 1 < ncorr; ++k) {
        const geomlib_navmesh_portal *pt = find_link(nm, corr[k], corr[k + 1]);
        geomlib_vec3 c = tri_centroid(nm, corr[k]);
        geomlib_vec3 m = v3(0.5f * (pt->a.x + pt->b.x), 0.5f * (pt->a.y + pt->b.y), 0);
        if (cross2(m.x - c.x, m.y - c.y, pt->a.x - c.x, pt->a.y - c.y) > 0) { pl[k + 1] = pt->a; pr[k + 1] = pt->b; }
        else { pl[k + 1] = pt->b; pr[k + 1] = pt->a; }
    }
    pl[ncorr] = pr[ncorr] = end;

    /* simple stupid funnel */
    {
        size_t npt = ncorr + 1, apex_i = 0, left_i = 0, right_i = 0, i;
        geomlib_vec3 apex = start, fl = start, fr = start;
        points[np++] = start;
        for (i = 1; i < npt; ++i) {
            geomlib_vec3 l = pl[i], r = pr[i];
            if (tri2(apex, fr, r) >= 0.0f) {
                if (veq2(apex, fr) || tri2(apex, fl, r) < 0.0f) { fr = r; right_i = i; }
                else {
                    if (!veq2(points[np - 1], fl)) {
                        if (np >= max_points) { rc = GEOMLIB_NAVMESH_BUFFER_TOO_SMALL; break; }
                        points[np++] = fl;
                    }
                    apex = fl; apex_i = left_i;
                    fl = fr = apex; left_i = right_i = apex_i;
                    i = apex_i;
                    continue;
                }
            }
            if (tri2(apex, fl, l) <= 0.0f) {
                if (veq2(apex, fl) || tri2(apex, fr, l) > 0.0f) { fl = l; left_i = i; }
                else {
                    if (!veq2(points[np - 1], fr)) {
                        if (np >= max_points) { rc = GEOMLIB_NAVMESH_BUFFER_TOO_SMALL; break; }
                        points[np++] = fr;
                    }
                    apex = fr; apex_i = right_i;
                    fl = fr = apex; left_i = right_i = apex_i;
                    i = apex_i;
                    continue;
                }
            }
        }
        if (rc == GEOMLIB_NAVMESH_SUCCESS && (np == 1 || !veq2(points[np - 1], end) ||
                                              fabsf(points[np - 1].z - end.z) > 1e-6f)) {
            if (np >= max_points) rc = GEOMLIB_NAVMESH_BUFFER_TOO_SMALL;
            else points[np++] = end;
        }
    }
    for (k = 1; k < np; ++k) len += dist3(points[k - 1], points[k]);
    if (point_count) *point_count = np;
    if (length) *length = len;

done:
    free(parent); free(g); free(pos); free(closed); free(heap); free(corr); free(pl); free(pr);
    return rc;
}

static float seg_point_dist2(geomlib_vec3 a, geomlib_vec3 b, float px, float py)
{
    float ex = b.x - a.x, ey = b.y - a.y, l2 = ex * ex + ey * ey, t = 0, dx, dy;
    if (l2 > 0) t = ((px - a.x) * ex + (py - a.y) * ey) / l2;
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    dx = a.x + t * ex - px; dy = a.y + t * ey - py;
    return dx * dx + dy * dy;
}

int geomlib_navmesh_raycast(const geomlib_navmesh *nm, geomlib_vec3 start, geomlib_vec3 end,
                            float *t_hit)
{
    uint32_t cur, prev = UINT32_MAX;
    size_t iter;
    float dx = end.x - start.x, dy = end.y - start.y;
    float tol = 1e-3f * (nm ? nm->params.cell_size : 1.0f);
    int rc;
    if (t_hit) *t_hit = 0;
    if (!nm || !nm->triangle_count) return GEOMLIB_NAVMESH_ERROR_INVALID;
    rc = geomlib_navmesh_find_poly(nm, start, nm->params.agent_height, &cur, NULL);
    if (rc != GEOMLIB_NAVMESH_SUCCESS) return rc;
    for (iter = 0; iter < nm->triangle_count + 8; ++iter) {
        float texit = FLT_MAX, px, py;
        uint32_t k, next = UINT32_MAX;
        for (k = 0; k < 3; ++k) {
            geomlib_vec3 p = nm->vertices[nm->triangles[cur * 3 + k]];
            geomlib_vec3 q = nm->vertices[nm->triangles[cur * 3 + (k + 1) % 3]];
            float den = cross2(q.x - p.x, q.y - p.y, dx, dy);
            float num = cross2(q.x - p.x, q.y - p.y, start.x - p.x, start.y - p.y);
            if (den < 0) {
                float t = -num / den;
                if (t < texit) texit = t;
            }
        }
        if (texit >= 1.0f) { if (t_hit) *t_hit = 1.0f; return 0; }
        if (texit < 0) texit = 0;
        px = start.x + dx * texit; py = start.y + dy * texit;
        {
            float bestd = tol * tol * 100.0f;
            for (k = nm->portal_offsets[cur]; k < nm->portal_offsets[cur + 1]; ++k) {
                const geomlib_navmesh_portal *pt = &nm->portals[k];
                float d2;
                if (pt->neighbor == prev) continue;
                d2 = seg_point_dist2(pt->a, pt->b, px, py);
                if (d2 < bestd) { bestd = d2; next = pt->neighbor; }
            }
        }
        if (next == UINT32_MAX) { if (t_hit) *t_hit = texit; return 1; }
        prev = cur; cur = next;
    }
    if (t_hit) *t_hit = 1.0f;
    return 0;
}
