/*
 * geomlib - Packing of chart shapes as bitmaps. See docs/contracts/atlas.md.
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_atlas_internal.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MAX_CELLS 512u       /* cells per side: larger textures use cells of 2, 4, .. texels */
#define MAX_WORDS (MAX_CELLS / 64u)

/* A run of covered cells in one row of a chart */
typedef struct { uint32_t row, first, last; } span;

typedef struct {
    span *spans;
    size_t count, capacity;
    uint32_t w, h;
} shape;

typedef struct { double w, h; uint32_t chart; } item;

typedef struct { float x, y; uint32_t page; uint8_t turns; } place;

typedef struct {
    const geomlib_atlas *atlas;
    geomlib_vec2 *points;    /* three per triangle, relative to uv_min */
    size_t *first;           /* first triangle of each chart */
    item *items;
    place *places;
    uint64_t *used;          /* pages * cells rows of MAX_WORDS */
    uint8_t *mask;
    size_t mask_size;
    uint32_t cells, gap, margin, pages;
} packer;

static int compare_items(const void *pa, const void *pb)
{
    const item *a = (const item *)pa, *b = (const item *)pb;
    double x = fmax(a->w, a->h), y = fmax(b->w, b->h);
    if (x != y) return x > y ? -1 : 1;
    return a->chart < b->chart ? -1 : a->chart > b->chart;
}

static geomlib_vec2 turn(geomlib_vec2 p, double w, double h, int turns)
{
    switch (turns) {
        case 1: return (geomlib_vec2){(float)(h - p.y), p.x};
        case 2: return (geomlib_vec2){(float)(w - p.x), (float)(h - p.y)};
        case 3: return (geomlib_vec2){p.y, (float)(w - p.x)};
        default: return p;
    }
}

/* Every cell that a triangle of the chart touches. 1 = done, 0 = larger than a page. */
static int rasterize(packer *k, const item *it, double scale, int turns, shape *s)
{
    double w = turns & 1 ? it->h : it->w, h = turns & 1 ? it->w : it->h;
    double limit = (double)(k->cells - 2 * k->margin);
    size_t need;
    s->count = 0;
    if (!(w * scale <= limit) || !(h * scale <= limit)) return 0;
    s->w = (uint32_t)(w * scale) + 1;
    s->h = (uint32_t)(h * scale) + 1;
    if (s->w > (uint32_t)limit) s->w = (uint32_t)limit;
    if (s->h > (uint32_t)limit) s->h = (uint32_t)limit;
    need = (size_t)s->w * s->h;
    if (need > k->mask_size) {
        uint8_t *grown = (uint8_t *)realloc(k->mask, need);
        if (!grown) return -1;
        k->mask = grown;
        k->mask_size = need;
    }
    memset(k->mask, 0, need);
    for (size_t t = k->first[it->chart]; t < k->first[it->chart + 1]; ++t) {
        double x[3], y[3], lo = INFINITY, hi = -INFINITY;
        for (int i = 0; i < 3; ++i) {
            geomlib_vec2 p = turn(k->points[3 * t + i], it->w, it->h, turns);
            x[i] = p.x * scale;
            y[i] = p.y * scale;
            lo = fmin(lo, y[i]);
            hi = fmax(hi, y[i]);
        }
        for (int row = (int)fmax(0.0, floor(lo - 1e-3)); row < (int)s->h && row <= hi + 1e-3; ++row) {
            /* Extent of the triangle within the row */
            double y0 = row - 1e-3, y1 = row + 1.0 + 1e-3, x0 = INFINITY, x1 = -INFINITY;
            int a, b;
            for (int i = 0; i < 3; ++i) {
                int j = (i + 1) % 3;
                double ends[2] = {y0, y1};
                if (y[i] >= y0 && y[i] <= y1) { x0 = fmin(x0, x[i]); x1 = fmax(x1, x[i]); }
                for (int e = 0; e < 2; ++e) {
                    double u = y[i] - ends[e], v = y[j] - ends[e], cut;
                    if (!((u < 0.0 && v > 0.0) || (u > 0.0 && v < 0.0))) continue;
                    cut = x[i] + (x[j] - x[i]) * (u / (u - v));
                    x0 = fmin(x0, cut);
                    x1 = fmax(x1, cut);
                }
            }
            if (!(x1 >= x0)) continue;
            a = (int)fmax(0.0, floor(x0 - 1e-3));
            b = (int)fmin((double)s->w - 1.0, floor(x1 + 1e-3));
            if (a > (int)s->w - 1) a = (int)s->w - 1;
            if (b >= a) memset(k->mask + (size_t)row * s->w + a, 1, (size_t)(b - a + 1));
        }
    }
    for (uint32_t row = 0; row < s->h; ++row)
        for (uint32_t c = 0; c < s->w;) {
            uint32_t first;
            const uint8_t *m = k->mask + (size_t)row * s->w;
            if (!m[c]) { c++; continue; }
            first = c;
            while (c < s->w && m[c]) c++;
            if (s->count == s->capacity) {
                size_t capacity = s->capacity ? 2 * s->capacity : 64;
                span *grown = (span *)realloc(s->spans, capacity * sizeof(span));
                if (!grown) return -1;
                s->spans = grown;
                s->capacity = capacity;
            }
            s->spans[s->count++] = (span){row, first, c - 1};
        }
    return 1;
}

static uint32_t lowest_bit(uint64_t v)
{
    uint32_t n = 0;
    while (!(v & 0xffu)) { v >>= 8; n += 8; }
    while (!(v & 1u)) { v >>= 1; n++; }
    return n;
}

/* out |= in >> n */
static void or_shifted(uint64_t *out, const uint64_t *in, uint32_t n)
{
    uint32_t words = n / 64, bits = n % 64;
    for (uint32_t i = 0; i + words < MAX_WORDS; ++i) {
        uint64_t v = in[i + words] >> bits;
        if (bits && i + words + 1 < MAX_WORDS) v |= in[i + words + 1] << (64 - bits);
        out[i] |= v;
    }
}

/* First free column for the shape with its lowest row at y, or UINT32_MAX. */
static uint32_t fit_row(const packer *k, const uint64_t *used, const shape *s, uint32_t y)
{
    uint64_t blocked[MAX_WORDS] = {0};
    uint32_t limit = k->cells - k->margin - s->w; /* last allowed column */
    for (uint32_t x = 0; x < k->margin; ++x) blocked[x / 64] |= (uint64_t)1 << (x % 64);
    for (size_t i = 0; i < s->count; ++i) {
        const span *p = &s->spans[i];
        uint64_t row[MAX_WORDS];
        uint32_t reach = 1, n = p->last - p->first + 1;
        bool full = true;
        /* Bit x: a used cell in [x, x + n) */
        memcpy(row, used + (size_t)(y + p->row) * MAX_WORDS, sizeof(row));
        while (reach < n) {
            uint32_t step = reach < n - reach ? reach : n - reach;
            uint64_t copy[MAX_WORDS];
            memcpy(copy, row, sizeof(copy));
            or_shifted(row, copy, step);
            reach += step;
        }
        or_shifted(blocked, row, p->first);
        for (uint32_t w = 0; w < MAX_WORDS && full; ++w) full = blocked[w] == ~(uint64_t)0;
        if (full) return UINT32_MAX;
    }
    for (uint32_t w = 0; w < MAX_WORDS; ++w)
        if (~blocked[w]) {
            uint32_t x = 64 * w + lowest_bit(~blocked[w]);
            return x <= limit ? x : UINT32_MAX;
        }
    return UINT32_MAX;
}

static void mark(const packer *k, uint64_t *used, const shape *s, uint32_t x, uint32_t y)
{
    for (size_t i = 0; i < s->count; ++i) {
        const span *p = &s->spans[i];
        uint32_t a = x + p->first, b = x + p->last + k->gap, row = y + p->row;
        uint32_t top = row + k->gap < k->cells ? row + k->gap : k->cells - 1;
        a = a > k->gap ? a - k->gap : 0;
        if (b >= k->cells) b = k->cells - 1;
        for (uint32_t r = row > k->gap ? row - k->gap : 0; r <= top; ++r)
            for (uint32_t c = a; c <= b; ++c)
                used[(size_t)r * MAX_WORDS + c / 64] |= (uint64_t)1 << (c % 64);
    }
}

/* Place all charts, `scale` cells per unit. 1 = done, 0 = no room, -1 = no memory. */
static int pack_at(packer *k, double scale, shape shapes[4])
{
    size_t count = k->atlas->chart_count, page_words = (size_t)k->cells * MAX_WORDS;
    uint32_t low = 0, low_page = 0;
    uint64_t low_size = 0;
    memset(k->used, 0, k->pages * page_words * sizeof(uint64_t));
    for (size_t i = 0; i < count; ++i) {
        const item *it = &k->items[i];
        uint32_t best_x = 0, best_y = UINT32_MAX, best_top = UINT32_MAX, page, first_page = 0;
        int best = -1;
        uint64_t size;
        for (int r = 0; r < 4; ++r) {
            int ok = rasterize(k, it, scale, r, &shapes[r]);
            if (ok < 0) return -1;
            if (!ok) shapes[r].h = 0;
        }
        /* Charts of the same size as the last one search on from its place. That skips
         * few gaps and keeps thousands of small charts fast. */
        size = ((uint64_t)shapes[0].w << 32) | shapes[0].h;
        if (size != low_size) low = low_page = 0;
        low_size = size;
        first_page = low_page;
        for (page = first_page; page < k->pages && best < 0; ++page) {
            const uint64_t *used = k->used + page * page_words;
            for (int r = 0; r < 4; ++r) {
                const shape *s = &shapes[r];
                uint32_t y = page == low_page && low > k->margin ? low : k->margin;
                if (!s->h) continue;
                for (; y + s->h + k->margin <= k->cells && y + s->h < best_top; ++y) {
                    uint32_t x = fit_row(k, used, s, y);
                    if (x == UINT32_MAX) continue;
                    best = r;
                    best_x = x;
                    best_y = y;
                    best_top = y + s->h;
                    break;
                }
            }
            if (best >= 0) break;
        }
        if (best < 0) return 0;
        low = best_y;
        low_page = page;
        mark(k, k->used + page * page_words, &shapes[best], best_x, best_y);
        k->places[it->chart] = (place){(float)best_x, (float)best_y, page, (uint8_t)best};
    }
    return 1;
}

int geomlib_atlas_pack_bitmap(const geomlib_trimesh *mesh, geomlib_atlas *atlas,
                              const geomlib_atlas_params *params)
{
    size_t count = atlas->chart_count, triangles = 0;
    uint32_t texture = params->texture_size ? params->texture_size : 1024, cell = 1;
    uint32_t *local = NULL;
    double area = 0.0, largest = 0.0, scale = 0.0;
    shape shapes[4];
    packer k;
    int rc = GEOMLIB_MESH_ERROR_MEMORY, fits;

    if (!count) return GEOMLIB_MESH_SUCCESS;
    if (texture < 16 || texture > 65536 || params->max_pages > 1024 ||
        count >= UINT32_MAX) return GEOMLIB_MESH_ERROR_INVALID;
    memset(&k, 0, sizeof(k));
    memset(shapes, 0, sizeof(shapes));
    while ((texture + cell - 1) / cell > MAX_CELLS) cell *= 2;
    k.atlas = atlas;
    k.cells = texture / cell;
    k.gap = (params->padding_pixels + cell - 1) / cell;
    k.margin = (params->padding_pixels / 2 + cell - 1) / cell;
    k.pages = params->max_pages ? params->max_pages : 1;
    if (2 * k.margin + 1 >= k.cells) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t c = 0; c < count; ++c) triangles += atlas->charts[c].triangle_count;
    local = (uint32_t *)malloc((mesh->vertex_count + 1) * sizeof(uint32_t));
    k.points = (geomlib_vec2 *)calloc(3 * triangles + 1, sizeof(geomlib_vec2));
    k.first = (size_t *)malloc((count + 1) * sizeof(size_t));
    k.items = (item *)malloc(count * sizeof(item));
    k.places = (place *)malloc(count * sizeof(place));
    k.used = (uint64_t *)malloc((size_t)k.pages * k.cells * MAX_WORDS * sizeof(uint64_t));
    if (!local || !k.points || !k.first || !k.items || !k.places || !k.used) goto done;

    k.first[0] = 0;
    for (size_t c = 0; c < count; ++c) {
        const geomlib_atlas_chart *chart = &atlas->charts[c];
        double w = (double)chart->uv_max.x - chart->uv_min.x, h = (double)chart->uv_max.y - chart->uv_min.y;
        k.first[c + 1] = k.first[c] + chart->triangle_count;
        if (!chart->uvs || !isfinite(w) || !isfinite(h) || w < 0.0 || h < 0.0) w = h = 0.0;
        else for (size_t i = 0; i < chart->vertex_count; ++i) local[chart->vertex_map[i]] = (uint32_t)i;
        for (size_t i = 0; chart->uvs && i < 3 * chart->triangle_count; ++i) {
            geomlib_vec2 u = chart->uvs[local[mesh->indices[3 * (size_t)chart->triangles[i / 3] + i % 3]]];
            geomlib_vec2 *p = &k.points[3 * k.first[c] + i];
            *p = (geomlib_vec2){u.x - chart->uv_min.x, u.y - chart->uv_min.y};
            if (!isfinite(p->x) || !isfinite(p->y)) *p = (geomlib_vec2){0, 0};
        }
        for (size_t t = k.first[c]; t < k.first[c + 1]; ++t) {
            const geomlib_vec2 *p = &k.points[3 * t];
            area += 0.5 * fabs(((double)p[1].x - p[0].x) * ((double)p[2].y - p[0].y) -
                               ((double)p[1].y - p[0].y) * ((double)p[2].x - p[0].x));
        }
        k.items[c] = (item){w, h, (uint32_t)c};
        largest = fmax(largest, fmax(w, h));
    }
    qsort(k.items, count, sizeof(item), compare_items);

    if (params->texels_per_unit > 0.0f) {
        scale = (double)params->texels_per_unit / cell;
        fits = pack_at(&k, scale, shapes);
    } else {
        /* Largest scale that fits: at first the charts could fill everything. */
        double inner = k.cells - 2.0 * k.margin, high, lowest = 0.0;
        high = largest > 0.0 ? inner / largest : 1.0;
        if (area > 0.0) high = fmin(high, inner * sqrt(k.pages / area));
        scale = high;
        fits = pack_at(&k, scale, shapes);
        while (fits == 0 && scale > high * 1e-4) {
            lowest = scale * 0.8;
            fits = pack_at(&k, lowest, shapes);
            if (fits == 0) scale = lowest;
        }
        if (fits > 0 && lowest > 0.0) {
            double bad = scale;
            for (int step = 0; step < 5; ++step) {
                double middle = 0.5 * (lowest + bad);
                fits = pack_at(&k, middle, shapes);
                if (fits < 0) break;
                if (fits) lowest = middle; else bad = middle;
            }
            scale = lowest;
            if (fits >= 0) fits = pack_at(&k, scale, shapes);
        }
    }
    if (fits <= 0) { rc = fits < 0 ? GEOMLIB_MESH_ERROR_MEMORY : GEOMLIB_MESH_ERROR_INVALID; goto done; }

    {
        float unit = (float)((double)cell / texture);
        atlas->page_count = 0;
        for (size_t i = 0; i < count; ++i) {
            const item *it = &k.items[i];
            geomlib_atlas_chart *chart = &atlas->charts[it->chart];
            const place *p = &k.places[it->chart];
            for (size_t v = 0; chart->uvs && v < chart->vertex_count; ++v) {
                geomlib_vec2 u = {chart->uvs[v].x - chart->uv_min.x, chart->uvs[v].y - chart->uv_min.y};
                chart->uvs[v] = turn(u, it->w, it->h, p->turns);
            }
            chart->uv_min = (geomlib_vec2){0, 0};
            chart->uv_max = p->turns & 1 ? (geomlib_vec2){(float)it->h, (float)it->w}
                                         : (geomlib_vec2){(float)it->w, (float)it->h};
            chart->page = p->page;
            chart->atlas_scale = (geomlib_vec2){(float)(scale * unit), (float)(scale * unit)};
            chart->atlas_offset = (geomlib_vec2){p->x * unit + (float)p->page, p->y * unit};
            if (p->page + 1 > atlas->page_count) atlas->page_count = p->page + 1;
        }
        atlas->texture_size = texture;
        atlas->texels_per_unit = (float)(scale * cell);
    }
    rc = GEOMLIB_MESH_SUCCESS;

done:
    for (int r = 0; r < 4; ++r) free(shapes[r].spans);
    free(local); free(k.points); free(k.first); free(k.items); free(k.places);
    free(k.used); free(k.mask);
    return rc;
}
