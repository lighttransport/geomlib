/*
 * geomlib - Texture baking (see geomlib_bake.h and docs/contracts/bake.md)
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_bake.h"
#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_tangent.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NONE UINT32_MAX
#define MAX_CHANNELS 16

typedef struct { double x, y, z; } vec;

static vec to_vec(geomlib_vec3 a) { return (vec){a.x, a.y, a.z}; }
static geomlib_vec3 to_vec3(vec a) { return geomlib_vec3_create((float)a.x, (float)a.y, (float)a.z); }
static vec add_scaled(vec a, vec b, double s) { return (vec){a.x + b.x * s, a.y + b.y * s, a.z + b.z * s}; }
static double dot(vec a, vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static vec cross(vec a, vec b)
{
    return (vec){a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
static vec unit(vec a)
{
    double l = sqrt(dot(a, a));
    return l > 0.0 ? (vec){a.x / l, a.y / l, a.z / l} : (vec){0, 0, 0};
}

typedef struct {
    const geomlib_trimesh *target, *source;
    geomlib_bake_params p;
    geomlib_bake_result *out;
    geomlib_accel *accel;
    geomlib_tangent_field tangents;
    uint32_t *samples;       /* triangle at each sample point, ss * ss per texel in rows */
    uint32_t *touched;       /* per texel: triangle to use when no sample is covered */
    double (*directions)[3]; /* occlusion rays around z */
    double cage, offset;
    size_t *counts;          /* hits, closest, misses per row */
} baker;

geomlib_bake_params geomlib_bake_params_default(void)
{
    geomlib_bake_params p;
    memset(&p, 0, sizeof(p));
    p.width = p.height = 1024;
    p.maps = GEOMLIB_BAKE_NORMAL;
    p.supersample = 2;
    p.padding = 4;
    p.ao_samples = 32;
    return p;
}

void geomlib_bake_free(geomlib_bake_result *r)
{
    if (!r) return;
    free(r->normal); free(r->object_normal); free(r->position); free(r->ao);
    free(r->attribute); free(r->coverage);
    memset(r, 0, sizeof(*r));
}

/* UVs of a triangle in texels. False when it is not on the page. */
static bool texel_corners(const baker *b, size_t t, double x[3], double y[3])
{
    double middle = 0.0;
    for (int k = 0; k < 3; ++k) {
        geomlib_vec2 uv = b->target->texcoords[b->target->indices[3 * t + k]];
        x[k] = ((double)uv.x - b->p.page) * b->p.width;
        y[k] = (double)uv.y * b->p.height;
        middle += uv.x / 3.0;
        if (!isfinite(x[k]) || !isfinite(y[k])) return false;
    }
    /* Pages above 0 start where the one before ends. */
    return b->p.page ? middle > b->p.page && middle < b->p.page + 1.0 : middle < 1.0;
}

static double edge_side(const double x[3], const double y[3], int k, double px, double py)
{
    int n = (k + 1) % 3;
    return (x[n] - x[k]) * (py - y[k]) - (y[n] - y[k]) * (px - x[k]);
}

/* Barycentric coordinates of the point of the triangle closest to (px, py), and its
 * squared distance. */
static double closest_barycentric(const double x[3], const double y[3], double px, double py,
                                  double w[3])
{
    double area = edge_side(x, y, 0, x[2], y[2]), best = INFINITY;
    if (area != 0.0) {
        for (int k = 0; k < 3; ++k) w[(k + 2) % 3] = edge_side(x, y, k, px, py) / area;
        if (w[0] >= 0.0 && w[1] >= 0.0 && w[2] >= 0.0) return 0.0;
    }
    for (int k = 0; k < 3; ++k) {
        int n = (k + 1) % 3;
        double dx = x[n] - x[k], dy = y[n] - y[k], l = dx * dx + dy * dy, s, d;
        s = l > 0.0 ? ((px - x[k]) * dx + (py - y[k]) * dy) / l : 0.0;
        s = s < 0.0 ? 0.0 : s > 1.0 ? 1.0 : s;
        d = (x[k] + s * dx - px) * (x[k] + s * dx - px) + (y[k] + s * dy - py) * (y[k] + s * dy - py);
        if (d < best) {
            best = d;
            w[k] = 1.0 - s;
            w[n] = s;
            w[(n + 1) % 3] = 0.0;
        }
    }
    return best;
}

/* Whether the triangle and the texel share any area. */
static bool touches(const double x[3], const double y[3], double area, int i, int j)
{
    for (int k = 0; k < 3; ++k) {
        /* The corner of the texel furthest inside of this edge */
        int n = (k + 1) % 3;
        double nx = -(y[n] - y[k]) * area, ny = (x[n] - x[k]) * area;
        if (!(edge_side(x, y, k, i + (nx > 0.0), j + (ny > 0.0)) * area > 0.0)) return false;
    }
    return true;
}

static int clamp_int(double v, int hi) { return v < 0.0 ? 0 : v > hi ? hi : (int)v; }

static void rasterize(baker *b)
{
    int ss = b->p.supersample, w = (int)b->p.width, h = (int)b->p.height;
    /* Last to first: the lowest index stays on top. */
    for (size_t t = b->target->triangle_count; t-- > 0;) {
        double x[3], y[3], area;
        int x0, x1, y0, y1;
        if (!texel_corners(b, t, x, y)) continue;
        area = edge_side(x, y, 0, x[2], y[2]);
        if (area == 0.0) continue;
        area = area > 0.0 ? 1.0 : -1.0;
        x0 = clamp_int(floor(fmin(x[0], fmin(x[1], x[2]))), w);
        x1 = clamp_int(ceil(fmax(x[0], fmax(x[1], x[2]))), w);
        y0 = clamp_int(floor(fmin(y[0], fmin(y[1], y[2]))), h);
        y1 = clamp_int(ceil(fmax(y[0], fmax(y[1], y[2]))), h);
        for (int j = y0; j < y1; ++j)
            for (int i = x0; i < x1; ++i) {
                size_t texel = (size_t)j * (size_t)w + (size_t)i;
                if (!touches(x, y, area, i, j)) continue;
                b->touched[texel] = (uint32_t)t;
                for (int s = 0; s < ss * ss; ++s) {
                    double px = i + (s % ss + 0.5) / ss, py = j + (s / ss + 0.5) / ss;
                    if (edge_side(x, y, 0, px, py) * area >= 0.0 &&
                        edge_side(x, y, 1, px, py) * area >= 0.0 &&
                        edge_side(x, y, 2, px, py) * area >= 0.0)
                        b->samples[texel * (size_t)(ss * ss) + (size_t)s] = (uint32_t)t;
                }
            }
    }
}

typedef struct { uint32_t triangle; double w[3]; vec position, normal; } surface_point;

/* Weights of the corners at a point of a source triangle, and the normal there. */
static vec face_normal(const geomlib_trimesh *m, uint32_t t)
{
    const uint32_t *v = &m->indices[3 * (size_t)t];
    vec a = to_vec(m->vertices[v[0]]);
    return unit(cross(add_scaled(to_vec(m->vertices[v[1]]), a, -1.0),
                      add_scaled(to_vec(m->vertices[v[2]]), a, -1.0)));
}

static void locate(const geomlib_trimesh *m, uint32_t t, vec p, surface_point *s)
{
    const uint32_t *v = &m->indices[3 * (size_t)t];
    vec c[3], e1, e2, d, n, smooth = {0, 0, 0};
    double nn, sum = 0.0;
    for (int k = 0; k < 3; ++k) c[k] = to_vec(m->vertices[v[k]]);
    e1 = add_scaled(c[1], c[0], -1.0);
    e2 = add_scaled(c[2], c[0], -1.0);
    d = add_scaled(p, c[0], -1.0);
    n = cross(e1, e2);
    nn = dot(n, n);
    s->triangle = t;
    s->position = p;
    s->w[1] = nn > 0.0 ? dot(cross(d, e2), n) / nn : 0.0;
    s->w[2] = nn > 0.0 ? dot(cross(e1, d), n) / nn : 0.0;
    s->w[0] = 1.0 - s->w[1] - s->w[2];
    for (int k = 0; k < 3; ++k) { if (!(s->w[k] > 0.0)) s->w[k] = 0.0; sum += s->w[k]; }
    for (int k = 0; k < 3; ++k) s->w[k] /= sum;
    s->normal = unit(n);
    if (m->normals) {
        for (int k = 0; k < 3; ++k) smooth = add_scaled(smooth, to_vec(m->normals[v[k]]), s->w[k]);
        smooth = unit(smooth);
        if (dot(smooth, smooth) > 0.0) s->normal = smooth;
    }
}

/* Nearest front side of the source along a ray, or a negative distance. */
static double trace_front(const baker *b, vec origin, vec direction, vec facing, uint32_t *triangle)
{
    double start = 0.0;
    for (int tries = 0; tries < 16; ++tries) {
        geomlib_ray_hit hit;
        geomlib_ray ray = geomlib_ray_create(to_vec3(add_scaled(origin, direction, start)),
                                             to_vec3(direction));
        ray.t_min = 0.0f;
        ray.t_max = (float)(b->cage - start);
        if (!(ray.t_max > 0.0f) || !geomlib_accel_trace_ray(b->accel, &ray, &hit)) return -1.0;
        if (dot(face_normal(b->source, hit.primitive_id), facing) > 0.0) {
            *triangle = hit.primitive_id;
            return start + hit.t;
        }
        start += hit.t + b->offset;
    }
    return -1.0;
}

static uint32_t mix(uint32_t h)
{
    h ^= h >> 16; h *= 0x7feb352du;
    h ^= h >> 15; h *= 0x846ca68bu;
    return h ^ (h >> 16);
}

static double occlusion(const baker *b, const surface_point *s, uint32_t seed)
{
    vec n = s->normal, up = fabs(n.z) < 0.9 ? (vec){0, 0, 1} : (vec){1, 0, 0};
    vec t = unit(cross(up, n)), c = cross(n, t);
    /* Turn the same directions by another angle at every sample. */
    double angle = 2.0 * M_PI * (mix(seed) / 4294967296.0), ca = cos(angle), sa = sin(angle);
    vec origin = add_scaled(s->position, face_normal(b->source, s->triangle), b->offset);
    int open = 0;
    for (int i = 0; i < b->p.ao_samples; ++i) {
        const double *d = b->directions[i];
        double x = ca * d[0] - sa * d[1], y = sa * d[0] + ca * d[1];
        vec direction = {x * t.x + y * c.x + d[2] * n.x, x * t.y + y * c.y + d[2] * n.y,
                         x * t.z + y * c.z + d[2] * n.z};
        geomlib_ray ray = geomlib_ray_create(to_vec3(origin), to_vec3(direction));
        ray.t_min = 0.0f;
        if (b->p.ao_distance > 0.0f) ray.t_max = b->p.ao_distance;
        open += !geomlib_accel_occluded(b->accel, &ray);
    }
    return (double)open / b->p.ao_samples;
}

typedef struct { double normal[3], object[3], position[3], ao, attribute[MAX_CHANNELS]; } texel_sum;

static void add_sample(const baker *b, uint32_t t, double px, double py, uint32_t seed, size_t *counts,
                       texel_sum *sum)
{
    const geomlib_trimesh *m = b->target;
    const uint32_t *v = &m->indices[3 * (size_t)t];
    double x[3], y[3], w[3], ahead, behind;
    vec p = {0, 0, 0}, n = {0, 0, 0}, facing;
    surface_point s;
    uint32_t front = 0, back = 0;
    bool found = true;

    texel_corners(b, t, x, y);
    closest_barycentric(x, y, px, py, w);
    for (int k = 0; k < 3; ++k) {
        p = add_scaled(p, to_vec(m->vertices[v[k]]), w[k]);
        n = add_scaled(n, to_vec(m->normals[v[k]]), w[k]);
    }
    facing = unit(n);
    if (!(dot(facing, facing) > 0.0)) facing = face_normal(m, t);

    ahead = trace_front(b, p, facing, facing, &front);
    behind = trace_front(b, p, (vec){-facing.x, -facing.y, -facing.z}, facing, &back);
    if (ahead >= 0.0 && (behind < 0.0 || ahead <= behind)) {
        locate(b->source, front, add_scaled(p, facing, ahead), &s);
        counts[0]++;
    } else if (behind >= 0.0) {
        locate(b->source, back, add_scaled(p, facing, -behind), &s);
        counts[0]++;
    } else {
        geomlib_vec3 q = {0, 0, 0};
        float distance = INFINITY;
        uint32_t triangle = 0;
        found = geomlib_accel_closest_point(b->accel, to_vec3(p), &q, &distance, &triangle);
        if (found) locate(b->source, triangle, to_vec(q), &s);
        if (found && distance <= b->cage && dot(face_normal(b->source, triangle), facing) > 0.0) {
            counts[1]++;
        } else {
            counts[2]++;
            s.position = p;
            s.normal = facing;
        }
    }

    if (b->p.maps & GEOMLIB_BAKE_NORMAL) {
        vec tangent = {0, 0, 0}, side, r0, r1, r2, local;
        double sign = 0.0, det;
        for (int k = 0; k < 3; ++k) {
            geomlib_vec4 f = b->tangents.tangents[3 * (size_t)t + k];
            tangent = add_scaled(tangent, (vec){f.x, f.y, f.z}, w[k]);
            sign += f.w * w[k];
        }
        side = cross(n, tangent);
        if (sign < 0.0) side = (vec){-side.x, -side.y, -side.z};
        /* Solve x.T + y.B + z.N = normal */
        r0 = cross(side, n);
        r1 = cross(n, tangent);
        r2 = cross(tangent, side);
        det = dot(tangent, r0);
        if (fabs(det) > 1e-12)
            local = unit((vec){dot(r0, s.normal) / det, dot(r1, s.normal) / det, dot(r2, s.normal) / det});
        else
            local = (vec){0, 0, 1};
        sum->normal[0] += local.x; sum->normal[1] += local.y; sum->normal[2] += local.z;
    }
    sum->object[0] += s.normal.x; sum->object[1] += s.normal.y; sum->object[2] += s.normal.z;
    sum->position[0] += s.position.x; sum->position[1] += s.position.y; sum->position[2] += s.position.z;
    if ((b->p.maps & GEOMLIB_BAKE_AO) && found) sum->ao += occlusion(b, &s, seed);
    if ((b->p.maps & GEOMLIB_BAKE_ATTRIBUTE) && found) {
        float value[MAX_CHANNELS] = {0};
        uint32_t channels = b->p.attribute_channels;
        if (b->p.sample) {
            float bary[3] = {(float)s.w[0], (float)s.w[1], (float)s.w[2]};
            b->p.sample(b->p.user, s.triangle, bary, value);
            for (uint32_t c = 0; c < channels; ++c) sum->attribute[c] += value[c];
        } else {
            const uint32_t *q = &b->source->indices[3 * (size_t)s.triangle];
            for (uint32_t c = 0; c < channels; ++c)
                for (int k = 0; k < 3; ++k)
                    sum->attribute[c] += s.w[k] * b->p.vertex_attributes[(size_t)q[k] * channels + c];
        }
    }
}

static void store_mean(float *map, size_t texel, const double *sum, uint32_t channels, double count)
{
    if (map)
        for (uint32_t c = 0; c < channels; ++c) map[texel * channels + c] = (float)(sum[c] / count);
}

static void store_unit(float *map, size_t texel, const double *sum)
{
    vec n;
    if (!map) return;
    n = unit((vec){sum[0], sum[1], sum[2]});
    if (!(dot(n, n) > 0.0)) n.z = 1.0;
    map[3 * texel] = (float)n.x;
    map[3 * texel + 1] = (float)n.y;
    map[3 * texel + 2] = (float)n.z;
}

static void bake_rows(size_t begin, size_t end, unsigned worker, void *user)
{
    baker *b = (baker *)user;
    int ss = b->p.supersample;
    size_t width = b->p.width, per_texel = (size_t)(ss * ss);
    (void)worker;
    for (size_t j = begin; j < end; ++j)
        for (size_t i = 0; i < width; ++i) {
            size_t texel = j * width + i, count = 0;
            texel_sum sum;
            if (b->touched[texel] == NONE) continue;
            memset(&sum, 0, sizeof(sum));
            for (size_t s = 0; s < per_texel; ++s) {
                uint32_t t = b->samples[texel * per_texel + s];
                if (t == NONE) continue;
                add_sample(b, t, (double)i + ((double)(s % (size_t)ss) + 0.5) / ss,
                           (double)j + ((double)(s / (size_t)ss) + 0.5) / ss,
                           (uint32_t)(texel * per_texel + s), &b->counts[3 * j], &sum);
                count++;
            }
            if (!count) {
                add_sample(b, b->touched[texel], (double)i + 0.5, (double)j + 0.5,
                           (uint32_t)(texel * per_texel), &b->counts[3 * j], &sum);
                count = 1;
            }
            store_unit(b->out->normal, texel, sum.normal);
            store_unit(b->out->object_normal, texel, sum.object);
            store_mean(b->out->position, texel, sum.position, 3, (double)count);
            store_mean(b->out->ao, texel, &sum.ao, 1, (double)count);
            store_mean(b->out->attribute, texel, sum.attribute, b->p.attribute_channels, (double)count);
            b->out->coverage[texel] = GEOMLIB_BAKE_COVERED;
        }
}

/* Fill rings of empty texels with the mean of their filled neighbors. */
static int pad(const geomlib_bake_params *p, geomlib_bake_result *r)
{
    size_t w = r->width, h = r->height, count = 0, next_count = 0;
    struct { float *map; uint32_t channels; bool normalize; } maps[5];
    uint32_t *ring, *next, *swap;
    uint8_t *state = r->coverage;
    maps[0].map = r->normal; maps[1].map = r->object_normal; maps[2].map = r->position;
    maps[3].map = r->ao; maps[4].map = r->attribute;
    for (int k = 0; k < 5; ++k) { maps[k].channels = 3; maps[k].normalize = k < 2; }
    maps[3].channels = 1;
    maps[4].channels = p->attribute_channels;
    if (!p->padding) return GEOMLIB_MESH_SUCCESS;
    ring = (uint32_t *)malloc(w * h * sizeof(uint32_t));
    next = (uint32_t *)malloc(w * h * sizeof(uint32_t));
    if (!ring || !next) { free(ring); free(next); return GEOMLIB_MESH_ERROR_MEMORY; }
    /* Texels waiting to be filled have state 3. */
    for (size_t i = 0; i < w * h; ++i) if (state[i] == GEOMLIB_BAKE_COVERED) ring[count++] = (uint32_t)i;
    for (uint32_t pass = 0; pass < p->padding && count; ++pass) {
        next_count = 0;
        for (size_t i = 0; i < count; ++i) {
            size_t x = ring[i] % w, y = ring[i] / w;
            for (size_t v = y ? y - 1 : 0; v <= y + 1 && v < h; ++v)
                for (size_t u = x ? x - 1 : 0; u <= x + 1 && u < w; ++u)
                    if (state[v * w + u] == GEOMLIB_BAKE_EMPTY) {
                        state[v * w + u] = 3;
                        next[next_count++] = (uint32_t)(v * w + u);
                    }
        }
        for (size_t i = 0; i < next_count; ++i) {
            size_t x = next[i] % w, y = next[i] / w;
            for (int k = 0; k < 5; ++k) {
                double sum[MAX_CHANNELS] = {0};
                double n = 0.0;
                if (!maps[k].map) continue;
                for (size_t v = y ? y - 1 : 0; v <= y + 1 && v < h; ++v)
                    for (size_t u = x ? x - 1 : 0; u <= x + 1 && u < w; ++u) {
                        size_t from = v * w + u;
                        if (state[from] != GEOMLIB_BAKE_COVERED && state[from] != GEOMLIB_BAKE_PADDED) continue;
                        for (uint32_t c = 0; c < maps[k].channels; ++c)
                            sum[c] += maps[k].map[from * maps[k].channels + c];
                        n += 1.0;
                    }
                if (maps[k].normalize) store_unit(maps[k].map, next[i], sum);
                else store_mean(maps[k].map, next[i], sum, maps[k].channels, n);
            }
        }
        for (size_t i = 0; i < next_count; ++i) state[next[i]] = GEOMLIB_BAKE_PADDED;
        swap = ring; ring = next; next = swap;
        count = next_count;
    }
    free(ring); free(next);
    return GEOMLIB_MESH_SUCCESS;
}

static bool valid_mesh(const geomlib_trimesh *m)
{
    if (!m || !m->vertices || !m->indices || !m->triangle_count || m->triangle_count >= NONE / 3)
        return false;
    for (size_t c = 0; c < 3 * m->triangle_count; ++c)
        if (m->indices[c] >= m->vertex_count) return false;
    return true;
}

int geomlib_bake(const geomlib_trimesh *target, const geomlib_trimesh *source,
                 const geomlib_bake_params *params, geomlib_bake_result *out)
{
    baker b;
    size_t texels, per_texel;
    float diagonal;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (!out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    memset(&b, 0, sizeof(b));
    b.p = params ? *params : geomlib_bake_params_default();
    if (!valid_mesh(target) || !valid_mesh(source) || !target->normals || !target->texcoords ||
        !b.p.width || !b.p.height || b.p.width > 16384 || b.p.height > 16384 || !b.p.maps ||
        b.p.supersample < 1 || b.p.supersample > 8 || !(b.p.cage_distance >= 0.0f))
        return GEOMLIB_MESH_ERROR_INVALID;
    if ((b.p.maps & GEOMLIB_BAKE_AO) && (b.p.ao_samples < 1 || b.p.ao_samples > 4096))
        return GEOMLIB_MESH_ERROR_INVALID;
    if ((b.p.maps & GEOMLIB_BAKE_ATTRIBUTE) &&
        (!b.p.attribute_channels || b.p.attribute_channels > MAX_CHANNELS ||
         (!b.p.vertex_attributes && !b.p.sample))) return GEOMLIB_MESH_ERROR_INVALID;

    b.target = target;
    b.source = source;
    b.out = out;
    diagonal = geomlib_vec3_length(geomlib_aabb_size(geomlib_trimesh_compute_aabb(target)));
    b.cage = b.p.cage_distance > 0.0f ? b.p.cage_distance : 0.02 * diagonal;
    b.offset = 1e-5 * diagonal;
    texels = (size_t)b.p.width * b.p.height;
    per_texel = (size_t)(b.p.supersample * b.p.supersample);
    if (texels > SIZE_MAX / (MAX_CHANNELS * sizeof(float)) ||
        texels > SIZE_MAX / (per_texel * sizeof(uint32_t))) return GEOMLIB_MESH_ERROR_MEMORY;

    out->width = b.p.width;
    out->height = b.p.height;
    out->coverage = (uint8_t *)calloc(texels, 1);
    b.samples = (uint32_t *)malloc(texels * per_texel * sizeof(uint32_t));
    b.touched = (uint32_t *)malloc(texels * sizeof(uint32_t));
    b.counts = (size_t *)calloc(3 * (size_t)b.p.height, sizeof(size_t));
    if (!out->coverage || !b.samples || !b.touched || !b.counts) goto done;
    if (b.p.maps & GEOMLIB_BAKE_NORMAL) {
        geomlib_tangent_options options = geomlib_tangent_options_default();
        if (!(out->normal = (float *)calloc(3 * texels, sizeof(float)))) goto done;
        rc = geomlib_mikktspace_compute(target, &options, &b.tangents);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        rc = GEOMLIB_MESH_ERROR_MEMORY;
    }
    if ((b.p.maps & GEOMLIB_BAKE_OBJECT_NORMAL) &&
        !(out->object_normal = (float *)calloc(3 * texels, sizeof(float)))) goto done;
    if ((b.p.maps & GEOMLIB_BAKE_POSITION) &&
        !(out->position = (float *)calloc(3 * texels, sizeof(float)))) goto done;
    if ((b.p.maps & GEOMLIB_BAKE_ATTRIBUTE) &&
        !(out->attribute = (float *)calloc(b.p.attribute_channels * texels, sizeof(float)))) goto done;
    if (b.p.maps & GEOMLIB_BAKE_AO) {
        out->ao = (float *)calloc(texels, sizeof(float));
        b.directions = (double (*)[3])malloc((size_t)b.p.ao_samples * sizeof(*b.directions));
        if (!out->ao || !b.directions) goto done;
        for (int i = 0; i < b.p.ao_samples; ++i) {
            /* Even in area on the disk below the hemisphere, so cosine-weighted above it */
            double r2 = (i + 0.5) / b.p.ao_samples, angle = i * M_PI * (3.0 - sqrt(5.0));
            b.directions[i][0] = sqrt(r2) * cos(angle);
            b.directions[i][1] = sqrt(r2) * sin(angle);
            b.directions[i][2] = sqrt(1.0 - r2);
        }
    }
    b.accel = geomlib_accel_create(source, GEOMLIB_ACCEL_AUTO);
    if (!b.accel) goto done;
    memset(b.samples, 0xff, texels * per_texel * sizeof(uint32_t));
    memset(b.touched, 0xff, texels * sizeof(uint32_t));
    rasterize(&b);
    geomlib_parallel_for(b.p.height, 4, b.p.num_threads, bake_rows, &b);
    for (size_t j = 0; j < b.p.height; ++j) {
        out->hits += b.counts[3 * j];
        out->closest += b.counts[3 * j + 1];
        out->misses += b.counts[3 * j + 2];
    }
    rc = pad(&b.p, out);

done:
    geomlib_accel_free(b.accel);
    geomlib_tangent_field_free(&b.tangents);
    free(b.samples); free(b.touched); free(b.counts); free(b.directions);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_bake_free(out);
    return rc;
}
