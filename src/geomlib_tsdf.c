/* Voxel-hashed TSDF fusion (Curless & Levoy 1996; Newcombe et al. 2011;
 * block hashing after Niessner et al. 2013). See docs/contracts/tsdf.md. */
#include "geomlib/geomlib_tsdf.h"
#include "geomlib/geomlib_parallel.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#if defined(GEOMLIB_HAVE_TINYVDB)
#include "tinyvdb_sparse.h"
#include "tinyvdb_sparse_tools.h"
#endif

#define BD GEOMLIB_TSDF_BLOCK_DIM
#define BV (BD * BD * BD)

geomlib_tsdf_params geomlib_tsdf_params_default(void) {
    geomlib_tsdf_params p;
    memset(&p, 0, sizeof(p));
    p.voxel_size = 0.01f;
    p.truncation = 0.04f;
    p.max_weight = 64.0f;
    p.max_depth = 0.0f;
    p.use_bounds = false;
    p.dense = false;
    p.num_threads = 0;
    return p;
}

static int32_t floor_div(int32_t a, int32_t b) {
    int32_t q = a / b;
    if ((a % b != 0) && ((a < 0) != (b < 0))) q--;
    return q;
}

static uint32_t hash3(int32_t x, int32_t y, int32_t z) {
    uint32_t h = (uint32_t)x * 73856093u ^ (uint32_t)y * 19349663u ^ (uint32_t)z * 83492791u;
    h ^= h >> 16;
    h *= 0x7feb352dU;
    h ^= h >> 15;
    return h;
}

static int64_t find_block(const geomlib_tsdf *t, int32_t bx, int32_t by, int32_t bz) {
    if (!t->table_capacity) return -1;
    size_t mask = t->table_capacity - 1;
    size_t s = hash3(bx, by, bz) & mask;
    for (;;) {
        uint32_t e = t->table[s];
        if (!e) return -1;
        const int32_t *c = t->block_coords + 3 * (size_t)(e - 1);
        if (c[0] == bx && c[1] == by && c[2] == bz) return (int64_t)(e - 1);
        s = (s + 1) & mask;
    }
}

static void table_put(uint32_t *table, size_t cap, const int32_t *c, uint32_t entry) {
    size_t s = hash3(c[0], c[1], c[2]) & (cap - 1);
    while (table[s]) s = (s + 1) & (cap - 1);
    table[s] = entry;
}

static int64_t alloc_block(geomlib_tsdf *t, int32_t bx, int32_t by, int32_t bz) {
    int64_t found = find_block(t, bx, by, bz);
    if (found >= 0) return found;
    if (t->block_count >= UINT32_MAX - 1) return -1;
    if (t->block_count == t->block_capacity) {
        size_t cap = t->block_capacity ? t->block_capacity * 2 : 64;
        int32_t *nc = (int32_t *)realloc(t->block_coords, cap * 3 * sizeof(int32_t));
        if (!nc) return -1;
        t->block_coords = nc;
        float *ns = (float *)realloc(t->tsdf, cap * BV * sizeof(float));
        if (!ns) return -1;
        t->tsdf = ns;
        float *nw = (float *)realloc(t->weight, cap * BV * sizeof(float));
        if (!nw) return -1;
        t->weight = nw;
        uint32_t *st = (uint32_t *)realloc(t->stamp, cap * sizeof(uint32_t));
        if (!st) return -1;
        t->stamp = st;
        t->block_capacity = cap;
    }
    if ((t->block_count + 1) * 2 > t->table_capacity) {
        size_t cap = t->table_capacity ? t->table_capacity * 2 : 256;
        uint32_t *nt = (uint32_t *)calloc(cap, sizeof(uint32_t));
        if (!nt) return -1;
        for (size_t i = 0; i < t->block_count; i++)
            table_put(nt, cap, t->block_coords + 3 * i, (uint32_t)(i + 1));
        free(t->table);
        t->table = nt;
        t->table_capacity = cap;
    }
    size_t b = t->block_count++;
    t->block_coords[3 * b] = bx;
    t->block_coords[3 * b + 1] = by;
    t->block_coords[3 * b + 2] = bz;
    for (size_t i = 0; i < BV; i++) {
        t->tsdf[b * BV + i] = t->params.truncation;
        t->weight[b * BV + i] = 0.0f;
    }
    t->stamp[b] = 0;
    table_put(t->table, t->table_capacity, t->block_coords + 3 * b, (uint32_t)(b + 1));
    return (int64_t)b;
}

static bool block_in_bounds(const geomlib_tsdf *t, int32_t bx, int32_t by, int32_t bz) {
    if (!t->params.use_bounds) return true;
    float e = t->params.voxel_size * BD;
    const geomlib_aabb *a = &t->params.bounds;
    return !((float)(bx + 1) * e < a->min.x || (float)bx * e > a->max.x ||
             (float)(by + 1) * e < a->min.y || (float)by * e > a->max.y ||
             (float)(bz + 1) * e < a->min.z || (float)bz * e > a->max.z);
}

int geomlib_tsdf_init(geomlib_tsdf *tsdf, const geomlib_tsdf_params *params) {
    if (!tsdf) return GEOMLIB_TSDF_ERROR_INVALID;
    memset(tsdf, 0, sizeof(*tsdf));
    geomlib_tsdf_params p = params ? *params : geomlib_tsdf_params_default();
    if (!(p.voxel_size > 0.0f) || !isfinite(p.voxel_size) || !(p.truncation > 0.0f) ||
        !isfinite(p.truncation) || !(p.max_weight > 0.0f) || !(p.max_depth >= 0.0f))
        return GEOMLIB_TSDF_ERROR_INVALID;
    if (p.dense && !p.use_bounds) return GEOMLIB_TSDF_ERROR_INVALID;
    if (p.use_bounds && !(p.bounds.max.x >= p.bounds.min.x && p.bounds.max.y >= p.bounds.min.y &&
                          p.bounds.max.z >= p.bounds.min.z))
        return GEOMLIB_TSDF_ERROR_INVALID;
    tsdf->params = p;
    if (p.dense) {
        float e = p.voxel_size * BD;
        int32_t lo[3], hi[3];
        const float mn[3] = {p.bounds.min.x, p.bounds.min.y, p.bounds.min.z};
        const float mx[3] = {p.bounds.max.x, p.bounds.max.y, p.bounds.max.z};
        double total = 1.0;
        for (int a = 0; a < 3; a++) {
            lo[a] = (int32_t)floorf(mn[a] / e);
            hi[a] = (int32_t)floorf(mx[a] / e);
            total *= (double)(hi[a] - lo[a] + 1);
        }
        if (total > 1e7) return GEOMLIB_TSDF_ERROR_MEMORY;
        for (int32_t z = lo[2]; z <= hi[2]; z++)
            for (int32_t y = lo[1]; y <= hi[1]; y++)
                for (int32_t x = lo[0]; x <= hi[0]; x++)
                    if (alloc_block(tsdf, x, y, z) < 0) {
                        geomlib_tsdf_free(tsdf);
                        return GEOMLIB_TSDF_ERROR_MEMORY;
                    }
    }
    return GEOMLIB_TSDF_SUCCESS;
}

void geomlib_tsdf_free(geomlib_tsdf *tsdf) {
    if (!tsdf) return;
    free(tsdf->block_coords);
    free(tsdf->tsdf);
    free(tsdf->weight);
    free(tsdf->table);
    free(tsdf->stamp);
    memset(tsdf, 0, sizeof(*tsdf));
}

/* ---- integration ---- */

typedef struct integrate_ctx {
    geomlib_tsdf *t;
    const geomlib_tsdf_intrinsics *in;
    const float *m; /* camera_to_world column-major */
    const float *depth;
    const uint32_t *blocks;
} integrate_ctx;

static void integrate_blocks(size_t begin, size_t end, unsigned tid, void *user) {
    (void)tid;
    integrate_ctx *c = (integrate_ctx *)user;
    geomlib_tsdf *t = c->t;
    const float *m = c->m;
    const float vs = t->params.voxel_size, tr = t->params.truncation;
    const float maxd = t->params.max_depth;
    for (size_t bi = begin; bi < end; bi++) {
        size_t b = c->blocks[bi];
        const int32_t *bc = t->block_coords + 3 * b;
        for (int k = 0; k < BD; k++)
            for (int j = 0; j < BD; j++)
                for (int i = 0; i < BD; i++) {
                    float px = ((float)(bc[0] * BD + i) + 0.5f) * vs;
                    float py = ((float)(bc[1] * BD + j) + 0.5f) * vs;
                    float pz = ((float)(bc[2] * BD + k) + 0.5f) * vs;
                    if (t->params.use_bounds) {
                        const geomlib_aabb *a = &t->params.bounds;
                        if (px < a->min.x || px > a->max.x || py < a->min.y || py > a->max.y ||
                            pz < a->min.z || pz > a->max.z) continue;
                    }
                    float dx = px - m[12], dy = py - m[13], dz = pz - m[14];
                    float cx = m[0] * dx + m[1] * dy + m[2] * dz;
                    float cy = m[4] * dx + m[5] * dy + m[6] * dz;
                    float cz = m[8] * dx + m[9] * dy + m[10] * dz;
                    if (!(cz > 0.0f)) continue;
                    float u = c->in->fx * cx / cz + c->in->cx;
                    float v = c->in->fy * cy / cz + c->in->cy;
                    if (!(u >= 0.0f) || !(v >= 0.0f)) continue;
                    uint32_t ui = (uint32_t)u, vi = (uint32_t)v;
                    if (ui >= c->in->width || vi >= c->in->height) continue;
                    float d = c->depth[(size_t)vi * c->in->width + ui];
                    if (!(d > 0.0f) || !isfinite(d)) continue;
                    if (maxd > 0.0f && d > maxd) continue;
                    float sdf = d - cz;
                    if (sdf < -tr) continue;
                    if (sdf > tr) sdf = tr;
                    size_t idx = b * BV + (size_t)((k * BD + j) * BD + i);
                    float w = t->weight[idx];
                    t->tsdf[idx] = (t->tsdf[idx] * w + sdf) / (w + 1.0f);
                    w += 1.0f;
                    t->weight[idx] = w < t->params.max_weight ? w : t->params.max_weight;
                }
    }
}

int geomlib_tsdf_integrate(geomlib_tsdf *tsdf, const geomlib_tsdf_intrinsics *intr,
                           const geomlib_mat4 *pose, const float *depth) {
    if (!tsdf || !intr || !pose || !depth || !(intr->fx > 0.0f) || !(intr->fy > 0.0f) ||
        !intr->width || !intr->height || !tsdf->params.voxel_size)
        return GEOMLIB_TSDF_ERROR_INVALID;
    for (int i = 0; i < 16; i++)
        if (!isfinite(pose->m[i])) return GEOMLIB_TSDF_ERROR_INVALID;
    const float *m = pose->m;
    const float vs = tsdf->params.voxel_size, tr = tsdf->params.truncation;
    const float be = vs * BD;
    uint32_t frame = ++tsdf->frame;
    size_t touched_cap = 256, touched_n = 0;
    uint32_t *touched = NULL;

    if (tsdf->params.dense) {
        touched_n = tsdf->block_count;
        touched = (uint32_t *)malloc((touched_n ? touched_n : 1) * sizeof(uint32_t));
        if (!touched) return GEOMLIB_TSDF_ERROR_MEMORY;
        for (size_t i = 0; i < touched_n; i++) touched[i] = (uint32_t)i;
    } else {
        touched = (uint32_t *)malloc(touched_cap * sizeof(uint32_t));
        if (!touched) return GEOMLIB_TSDF_ERROR_MEMORY;
        /* Allocation: walk each pixel ray through [d - tr, d + tr] in z. */
        for (uint32_t v = 0; v < intr->height; v++) {
            for (uint32_t u = 0; u < intr->width; u++) {
                float d = depth[(size_t)v * intr->width + u];
                if (!(d > 0.0f) || !isfinite(d)) continue;
                if (tsdf->params.max_depth > 0.0f && d > tsdf->params.max_depth) continue;
                float rx = ((float)u + 0.5f - intr->cx) / intr->fx;
                float ry = ((float)v + 0.5f - intr->cy) / intr->fy;
                float len = sqrtf(rx * rx + ry * ry + 1.0f);
                float z0 = d - tr > 0.0f ? d - tr : 0.0f, z1 = d + tr;
                int steps = (int)ceilf((z1 - z0) * len / (0.5f * vs)) + 1;
                int32_t lb[3] = {INT32_MIN, INT32_MIN, INT32_MIN};
                for (int s = 0; s <= steps; s++) {
                    float z = z0 + (z1 - z0) * (float)s / (float)steps;
                    float cx = rx * z, cy = ry * z;
                    float wx = m[0] * cx + m[4] * cy + m[8] * z + m[12];
                    float wy = m[1] * cx + m[5] * cy + m[9] * z + m[13];
                    float wz = m[2] * cx + m[6] * cy + m[10] * z + m[14];
                    int32_t b3[3] = {(int32_t)floorf(wx / be), (int32_t)floorf(wy / be),
                                     (int32_t)floorf(wz / be)};
                    if (b3[0] == lb[0] && b3[1] == lb[1] && b3[2] == lb[2]) continue;
                    lb[0] = b3[0]; lb[1] = b3[1]; lb[2] = b3[2];
                    if (!block_in_bounds(tsdf, b3[0], b3[1], b3[2])) continue;
                    int64_t b = alloc_block(tsdf, b3[0], b3[1], b3[2]);
                    if (b < 0) { free(touched); return GEOMLIB_TSDF_ERROR_MEMORY; }
                    if (tsdf->stamp[b] == frame) continue;
                    tsdf->stamp[b] = frame;
                    if (touched_n == touched_cap) {
                        touched_cap *= 2;
                        uint32_t *nt = (uint32_t *)realloc(touched, touched_cap * sizeof(uint32_t));
                        if (!nt) { free(touched); return GEOMLIB_TSDF_ERROR_MEMORY; }
                        touched = nt;
                    }
                    touched[touched_n++] = (uint32_t)b;
                }
            }
        }
    }
    integrate_ctx ctx = {tsdf, intr, m, depth, touched};
    if (touched_n)
        geomlib_parallel_for(touched_n, 4, tsdf->params.num_threads, integrate_blocks, &ctx);
    free(touched);
    return GEOMLIB_TSDF_SUCCESS;
}

/* ---- queries ---- */

bool geomlib_tsdf_get_voxel(const geomlib_tsdf *t, int32_t i, int32_t j, int32_t k,
                            float *value, float *weight) {
    if (!t) return false;
    int64_t b = find_block(t, floor_div(i, BD), floor_div(j, BD), floor_div(k, BD));
    if (b < 0) return false;
    int li = i - floor_div(i, BD) * BD, lj = j - floor_div(j, BD) * BD,
        lk = k - floor_div(k, BD) * BD;
    size_t idx = (size_t)b * BV + (size_t)((lk * BD + lj) * BD + li);
    if (value) *value = t->tsdf[idx];
    if (weight) *weight = t->weight[idx];
    return true;
}

bool geomlib_tsdf_sample(const geomlib_tsdf *t, geomlib_vec3 p, float min_weight, float *value) {
    if (!t || !t->block_count) return false;
    float vs = t->params.voxel_size;
    float g[3] = {p.x / vs - 0.5f, p.y / vs - 0.5f, p.z / vs - 0.5f};
    if (!isfinite(g[0]) || !isfinite(g[1]) || !isfinite(g[2])) return false;
    int32_t i0[3];
    float f[3];
    for (int a = 0; a < 3; a++) {
        float fl = floorf(g[a]);
        if (fabsf(fl) > 1e9f) return false;
        i0[a] = (int32_t)fl;
        f[a] = g[a] - fl;
    }
    float acc = 0.0f;
    for (int c = 0; c < 8; c++) {
        int dx = c & 1, dy = (c >> 1) & 1, dz = (c >> 2) & 1;
        float val, w;
        if (!geomlib_tsdf_get_voxel(t, i0[0] + dx, i0[1] + dy, i0[2] + dz, &val, &w)) return false;
        if (!(w > 0.0f) || w < min_weight) return false;
        float wt = (dx ? f[0] : 1.0f - f[0]) * (dy ? f[1] : 1.0f - f[1]) * (dz ? f[2] : 1.0f - f[2]);
        acc += wt * val;
    }
    if (value) *value = acc;
    return true;
}

static geomlib_vec3 v3(float x, float y, float z) {
    geomlib_vec3 r = {x, y, z};
    return r;
}

bool geomlib_tsdf_raycast(const geomlib_tsdf *t, geomlib_vec3 o, geomlib_vec3 d, float t_max,
                          float min_weight, float *t_out, geomlib_vec3 *pos_out,
                          geomlib_vec3 *n_out) {
    if (!t || !t->block_count || !(t_max > 0.0f)) return false;
    float len = sqrtf(d.x * d.x + d.y * d.y + d.z * d.z);
    if (!(len > 0.0f) || !isfinite(len)) return false;
    d = v3(d.x / len, d.y / len, d.z / len);
    const float vs = t->params.voxel_size;
    float tc = 0.0f, prev_t = 0.0f, prev_v = 0.0f;
    bool have_prev = false;
    while (tc <= t_max) {
        geomlib_vec3 p = v3(o.x + d.x * tc, o.y + d.y * tc, o.z + d.z * tc);
        float val;
        if (geomlib_tsdf_sample(t, p, min_weight, &val)) {
            if (have_prev && prev_v > 0.0f && val <= 0.0f) {
                float th = prev_t + (tc - prev_t) * prev_v / (prev_v - val);
                geomlib_vec3 h = v3(o.x + d.x * th, o.y + d.y * th, o.z + d.z * th);
                if (t_out) *t_out = th;
                if (pos_out) *pos_out = h;
                if (n_out) {
                    float e = 0.5f * vs, a, b, gx = 0, gy = 0, gz = 0;
                    if (geomlib_tsdf_sample(t, v3(h.x + e, h.y, h.z), 0.0f, &a) &&
                        geomlib_tsdf_sample(t, v3(h.x - e, h.y, h.z), 0.0f, &b)) gx = a - b;
                    if (geomlib_tsdf_sample(t, v3(h.x, h.y + e, h.z), 0.0f, &a) &&
                        geomlib_tsdf_sample(t, v3(h.x, h.y - e, h.z), 0.0f, &b)) gy = a - b;
                    if (geomlib_tsdf_sample(t, v3(h.x, h.y, h.z + e), 0.0f, &a) &&
                        geomlib_tsdf_sample(t, v3(h.x, h.y, h.z - e), 0.0f, &b)) gz = a - b;
                    float gl = sqrtf(gx * gx + gy * gy + gz * gz);
                    *n_out = gl > 0.0f ? v3(gx / gl, gy / gl, gz / gl) : v3(-d.x, -d.y, -d.z);
                }
                return true;
            }
            have_prev = true;
            prev_t = tc;
            prev_v = val;
            float step = 0.5f * val;
            tc += step > 0.5f * vs ? step : 0.5f * vs;
        } else {
            have_prev = false;
            tc += 0.5f * vs;
        }
    }
    return false;
}

bool geomlib_tsdf_bounds(const geomlib_tsdf *t, geomlib_aabb *bounds) {
    if (!t || !t->block_count) return false;
    int32_t lo[3] = {INT32_MAX, INT32_MAX, INT32_MAX}, hi[3] = {INT32_MIN, INT32_MIN, INT32_MIN};
    for (size_t b = 0; b < t->block_count; b++)
        for (int a = 0; a < 3; a++) {
            int32_t c = t->block_coords[3 * b + a];
            if (c < lo[a]) lo[a] = c;
            if (c > hi[a]) hi[a] = c;
        }
    float vs = t->params.voxel_size;
    if (bounds) {
        bounds->min = v3(((float)(lo[0] * BD) + 0.5f) * vs, ((float)(lo[1] * BD) + 0.5f) * vs,
                         ((float)(lo[2] * BD) + 0.5f) * vs);
        bounds->max = v3(((float)(hi[0] * BD + BD - 1) + 0.5f) * vs,
                         ((float)(hi[1] * BD + BD - 1) + 0.5f) * vs,
                         ((float)(hi[2] * BD + BD - 1) + 0.5f) * vs);
    }
    return true;
}

int geomlib_tsdf_to_sdf(const geomlib_tsdf *t, float min_weight, geomlib_sdf *out,
                        uint8_t **observed) {
    if (!t || !out) return GEOMLIB_TSDF_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (observed) *observed = NULL;
    if (!t->block_count) return GEOMLIB_TSDF_ERROR_EMPTY;
    int32_t lo[3] = {INT32_MAX, INT32_MAX, INT32_MAX}, hi[3] = {INT32_MIN, INT32_MIN, INT32_MIN};
    for (size_t b = 0; b < t->block_count; b++)
        for (int a = 0; a < 3; a++) {
            int32_t c = t->block_coords[3 * b + a];
            if (c < lo[a]) lo[a] = c;
            if (c > hi[a]) hi[a] = c;
        }
    uint32_t res[3];
    double total = 1.0;
    for (int a = 0; a < 3; a++) {
        res[a] = (uint32_t)(hi[a] - lo[a] + 1) * BD;
        total *= res[a];
    }
    if (total > 4e8) return GEOMLIB_TSDF_ERROR_MEMORY;
    size_t n = (size_t)total;
    float *vals = (float *)malloc(n * sizeof(float));
    uint8_t *obs = (uint8_t *)calloc(n, 1);
    if (!vals || !obs) { free(vals); free(obs); return GEOMLIB_TSDF_ERROR_MEMORY; }
    float tr = t->params.truncation;
    for (size_t i = 0; i < n; i++) vals[i] = tr;
    for (size_t b = 0; b < t->block_count; b++) {
        const int32_t *bc = t->block_coords + 3 * b;
        for (int k = 0; k < BD; k++)
            for (int j = 0; j < BD; j++)
                for (int i = 0; i < BD; i++) {
                    size_t src = b * BV + (size_t)((k * BD + j) * BD + i);
                    float w = t->weight[src];
                    if (!(w > 0.0f) || w < min_weight) continue;
                    size_t x = (size_t)((bc[0] - lo[0]) * BD + i);
                    size_t y = (size_t)((bc[1] - lo[1]) * BD + j);
                    size_t z = (size_t)((bc[2] - lo[2]) * BD + k);
                    size_t dst = (z * res[1] + y) * res[0] + x;
                    vals[dst] = t->tsdf[src];
                    obs[dst] = 1;
                }
    }
    float vs = t->params.voxel_size;
    out->values = vals;
    out->origin = v3((float)(lo[0] * BD) * vs, (float)(lo[1] * BD) * vs, (float)(lo[2] * BD) * vs);
    out->extent = v3((float)res[0] * vs, (float)res[1] * vs, (float)res[2] * vs);
    out->voxel_size = vs;
    out->resolution[0] = res[0];
    out->resolution[1] = res[1];
    out->resolution[2] = res[2];
    out->total_voxels = n;
    out->is_narrow_band = true;
    out->narrow_band_width = tr / vs;
    out->is_sparse = false;
    out->stored_voxels = n;
    out->bounds.min = out->origin;
    out->bounds.max = v3(out->origin.x + out->extent.x, out->origin.y + out->extent.y,
                         out->origin.z + out->extent.z);
    out->band = NULL;
    if (observed) *observed = obs;
    else free(obs);
    return GEOMLIB_TSDF_SUCCESS;
}

int geomlib_tsdf_extract_mesh(const geomlib_tsdf *t, float min_weight, geomlib_trimesh *out) {
    if (!t || !out) return GEOMLIB_TSDF_ERROR_INVALID;
    geomlib_sdf sdf;
    uint8_t *obs = NULL;
    int r = geomlib_tsdf_to_sdf(t, min_weight, &sdf, &obs);
#if defined(GEOMLIB_HAVE_TINYVDB)
    if (r == GEOMLIB_TSDF_ERROR_MEMORY) return geomlib_tsdf_extract_mesh_sparse(t, min_weight, out);
#endif
    if (r == GEOMLIB_TSDF_ERROR_EMPTY) {
        return geomlib_trimesh_init(out, 0, 0) == GEOMLIB_MESH_SUCCESS ? GEOMLIB_TSDF_SUCCESS
                                                                       : GEOMLIB_TSDF_ERROR_MEMORY;
    }
    if (r != GEOMLIB_TSDF_SUCCESS) return r;
    geomlib_trimesh raw;
    memset(&raw, 0, sizeof(raw));
    r = geomlib_sdf_to_mesh(&sdf, 0.0f, &raw);
    if (r != GEOMLIB_MESH_SUCCESS) {
        free(obs);
        geomlib_sdf_free(&sdf);
        return r == GEOMLIB_MESH_ERROR_MEMORY ? GEOMLIB_TSDF_ERROR_MEMORY : GEOMLIB_TSDF_ERROR_INVALID;
    }
    /* Drop triangles from cells that touch unobserved voxels. A marching-cubes
     * triangle's centroid lies inside its cell, whose corners are the voxel
     * centers floor((c - origin)/vs - 0.5) + {0,1}^3. */
    uint32_t *remap = (uint32_t *)malloc((raw.vertex_count ? raw.vertex_count : 1) * sizeof(uint32_t));
    geomlib_trimesh mesh;
    memset(&mesh, 0, sizeof(mesh));
    if (!remap || geomlib_trimesh_init(&mesh, 0, 0) != GEOMLIB_MESH_SUCCESS) {
        free(remap); free(obs); geomlib_sdf_free(&sdf); geomlib_trimesh_free(&raw);
        return GEOMLIB_TSDF_ERROR_MEMORY;
    }
    for (size_t i = 0; i < raw.vertex_count; i++) remap[i] = UINT32_MAX;
    const float vs = sdf.voxel_size;
    r = GEOMLIB_TSDF_SUCCESS;
    for (size_t f = 0; f < raw.triangle_count && r == GEOMLIB_TSDF_SUCCESS; f++) {
        const uint32_t *tri = raw.indices + 3 * f;
        geomlib_vec3 a = raw.vertices[tri[0]], b = raw.vertices[tri[1]], c = raw.vertices[tri[2]];
        float g[3] = {((a.x + b.x + c.x) / 3.0f - sdf.origin.x) / vs - 0.5f,
                      ((a.y + b.y + c.y) / 3.0f - sdf.origin.y) / vs - 0.5f,
                      ((a.z + b.z + c.z) / 3.0f - sdf.origin.z) / vs - 0.5f};
        bool ok = true;
        long cell[3];
        for (int ax = 0; ax < 3; ax++) {
            cell[ax] = (long)floorf(g[ax]);
            if (cell[ax] < 0 || cell[ax] + 1 >= (long)sdf.resolution[ax]) ok = false;
        }
        for (int q = 0; ok && q < 8; q++) {
            size_t x = (size_t)(cell[0] + (q & 1)), y = (size_t)(cell[1] + ((q >> 1) & 1)),
                   z = (size_t)(cell[2] + ((q >> 2) & 1));
            if (!obs[(z * sdf.resolution[1] + y) * sdf.resolution[0] + x]) ok = false;
        }
        if (!ok) continue;
        uint32_t ni[3];
        for (int k = 0; k < 3; k++) {
            if (remap[tri[k]] == UINT32_MAX) {
                if (geomlib_trimesh_add_vertex(&mesh, raw.vertices[tri[k]],
                                               raw.normals ? &raw.normals[tri[k]] : NULL, NULL) !=
                    GEOMLIB_MESH_SUCCESS) { r = GEOMLIB_TSDF_ERROR_MEMORY; break; }
                remap[tri[k]] = (uint32_t)(mesh.vertex_count - 1);
            }
            ni[k] = remap[tri[k]];
        }
        if (r == GEOMLIB_TSDF_SUCCESS &&
            geomlib_trimesh_add_triangle(&mesh, ni[0], ni[1], ni[2]) != GEOMLIB_MESH_SUCCESS)
            r = GEOMLIB_TSDF_ERROR_MEMORY;
    }
    free(remap);
    free(obs);
    geomlib_sdf_free(&sdf);
    geomlib_trimesh_free(&raw);
    if (r != GEOMLIB_TSDF_SUCCESS) { geomlib_trimesh_free(&mesh); return r; }
    *out = mesh;
    return GEOMLIB_TSDF_SUCCESS;
}

#if defined(GEOMLIB_HAVE_TINYVDB)
static bool voxel_observed(const geomlib_tsdf *t, int32_t i, int32_t j, int32_t k, float min_weight) {
    float w = 0.0f;
    if (!geomlib_tsdf_get_voxel(t, i, j, k, NULL, &w)) return false;
    return w > 0.0f && w >= min_weight;
}
#endif

int geomlib_tsdf_extract_mesh_sparse(const geomlib_tsdf *t, float min_weight, geomlib_trimesh *out) {
#if defined(GEOMLIB_HAVE_TINYVDB)
    if (!t || !out) return GEOMLIB_TSDF_ERROR_INVALID;
    const float vs = t->params.voxel_size, tr = t->params.truncation;
    tvdb_sparse_grid sg;
    tvdb_sparse_grid_init(&sg);
    int r = geomlib_tsdf_to_vdb_sparse(t, min_weight, &sg);
    if (r != GEOMLIB_TSDF_SUCCESS) { tvdb_sparse_grid_free(&sg); return r; }
    if (sg.count == 0) {
        tvdb_sparse_grid_free(&sg);
        return geomlib_trimesh_init(out, 0, 0) == GEOMLIB_MESH_SUCCESS ? GEOMLIB_TSDF_SUCCESS
                                                                       : GEOMLIB_TSDF_ERROR_MEMORY;
    }
    /* A standard float 5/4/3 tree with transform "index i at i * vs" to
     * build the TSDF tree on: the level set of one small triangle. */
    tvdb_triangle_mesh tri;
    tvdb_vec3f tv[3] = {{0, 0, 0}, {vs, 0, 0}, {0, vs, 0}};
    tvdb_triangle tf = {0, 1, 2};
    tvdb_triangle_mesh_init(&tri);
    tri.vertices = tv;
    tri.vertex_count = 3;
    tri.faces = &tf;
    tri.face_count = 1;
    tvdb_mesh_level_set_options_t opt;
    memset(&opt, 0, sizeof(opt));
    opt.voxel_size = vs;
    opt.exterior_width = vs;
    opt.interior_width = vs;
    tvdb_grid_t tmpl, g;
    memset(&tmpl, 0, sizeof(tmpl));
    memset(&g, 0, sizeof(g));
    tvdb_error_t err;
    memset(&err, 0, sizeof(err));
    if (tvdb_mesh_to_level_set(&tri, &opt, NULL, &tmpl, NULL, &err) != TVDB_OK) {
        tvdb_sparse_grid_free(&sg);
        return GEOMLIB_TSDF_ERROR_MEMORY;
    }
    bool ok = tvdb_grid_from_sparse_using_template(&tmpl, &sg, "tsdf", tr, &g);
    tvdb_grid_destroy_owned(&tmpl);
    tvdb_sparse_grid_free(&sg);
    if (!ok) return GEOMLIB_TSDF_ERROR_MEMORY;
    tvdb_triangle_mesh tm;
    tvdb_triangle_mesh_init(&tm);
    tvdb_status_t st = tvdb_grid_volume_to_mesh(&g, 0.0f, 0.0, (size_t)1 << 31, &tm, &err);
    tvdb_grid_destroy_owned(&g);
    if (st != TVDB_OK) { tvdb_triangle_mesh_free(&tm); return GEOMLIB_TSDF_ERROR_MEMORY; }

    /* tinyvdb places index i at i * vs; TSDF voxel i is centered at
     * (i + 0.5) * vs. Drop triangles whose cell touches an unobserved voxel
     * (unobserved space reads as +truncation and would invent surface). */
    geomlib_trimesh mesh;
    uint32_t *remap = (uint32_t *)malloc((tm.vertex_count ? tm.vertex_count : 1) * sizeof(uint32_t));
    if (!remap || geomlib_trimesh_init(&mesh, tm.vertex_count, tm.face_count) != GEOMLIB_MESH_SUCCESS) {
        free(remap);
        tvdb_triangle_mesh_free(&tm);
        return GEOMLIB_TSDF_ERROR_MEMORY;
    }
    for (size_t i = 0; i < tm.vertex_count; i++) remap[i] = UINT32_MAX;
    for (size_t f = 0; f < tm.face_count; f++) {
        const uint32_t vi[3] = {tm.faces[f].v0, tm.faces[f].v1, tm.faces[f].v2};
        float c[3] = {0, 0, 0};
        for (int k = 0; k < 3; k++) {
            c[0] += tm.vertices[vi[k]].x;
            c[1] += tm.vertices[vi[k]].y;
            c[2] += tm.vertices[vi[k]].z;
        }
        int32_t cell[3];
        for (int a = 0; a < 3; a++) cell[a] = (int32_t)floorf(c[a] / (3.0f * vs));
        bool keep = true;
        for (int q = 0; keep && q < 8; q++)
            keep = voxel_observed(t, cell[0] + (q & 1), cell[1] + ((q >> 1) & 1), cell[2] + ((q >> 2) & 1),
                                  min_weight);
        if (!keep) continue;
        uint32_t ni[3];
        for (int k = 0; k < 3; k++) {
            if (remap[vi[k]] == UINT32_MAX) {
                remap[vi[k]] = (uint32_t)mesh.vertex_count;
                mesh.vertices[mesh.vertex_count++] =
                    v3(tm.vertices[vi[k]].x + 0.5f * vs, tm.vertices[vi[k]].y + 0.5f * vs,
                       tm.vertices[vi[k]].z + 0.5f * vs);
            }
            ni[k] = remap[vi[k]];
        }
        mesh.indices[3 * mesh.triangle_count] = ni[0];
        mesh.indices[3 * mesh.triangle_count + 1] = ni[1];
        mesh.indices[3 * mesh.triangle_count + 2] = ni[2];
        mesh.triangle_count++;
    }
    free(remap);
    tvdb_triangle_mesh_free(&tm);
    geomlib_trimesh_compute_normals(&mesh);
    *out = mesh;
    return GEOMLIB_TSDF_SUCCESS;
#else
    (void)t;
    (void)min_weight;
    (void)out;
    return GEOMLIB_TSDF_ERROR_UNAVAILABLE;
#endif
}

int geomlib_tsdf_to_vdb_sparse(const geomlib_tsdf *t, float min_weight, void *grid_out) {
#if defined(GEOMLIB_HAVE_TINYVDB)
    if (!t || !grid_out) return GEOMLIB_TSDF_ERROR_INVALID;
    tvdb_sparse_grid *sg = (tvdb_sparse_grid *)grid_out;
    size_t n = 0;
    for (size_t i = 0; i < t->block_count * BV; i++)
        if (t->weight[i] > 0.0f && t->weight[i] >= min_weight) n++;
    if (!tvdb_sparse_grid_reserve(sg, sg->count + n)) return GEOMLIB_TSDF_ERROR_MEMORY;
    for (size_t b = 0; b < t->block_count; b++) {
        const int32_t *bc = t->block_coords + 3 * b;
        for (int k = 0; k < BD; k++)
            for (int j = 0; j < BD; j++)
                for (int i = 0; i < BD; i++) {
                    size_t s = b * BV + (size_t)((k * BD + j) * BD + i);
                    if (!(t->weight[s] > 0.0f) || t->weight[s] < min_weight) continue;
                    sg->coords[sg->count].x = bc[0] * BD + i;
                    sg->coords[sg->count].y = bc[1] * BD + j;
                    sg->coords[sg->count].z = bc[2] * BD + k;
                    sg->values[sg->count] = t->tsdf[s];
                    sg->count++;
                }
    }
    sg->voxel_size = t->params.voxel_size;
    sg->ox = sg->oy = sg->oz = 0.0f;
    return GEOMLIB_TSDF_SUCCESS;
#else
    (void)t;
    (void)min_weight;
    (void)grid_out;
    return GEOMLIB_TSDF_ERROR_UNAVAILABLE;
#endif
}
