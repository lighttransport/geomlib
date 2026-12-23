/*
 * geomlib - Texture Atlas Generation Implementation
 */

#include "geomlib/geomlib_atlas.h"
#include "geomlib/geomlib_healing.h"
#include "geomlib_corners.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Default parameters */
geomlib_atlas_params geomlib_atlas_params_default(void) {
    geomlib_atlas_params params;
    params.segmentation = GEOMLIB_ATLAS_SEG_AUTO;
    params.packing = GEOMLIB_ATLAS_PACK_SHELF;
    params.parameterization = GEOMLIB_PARAM_LSCM;

    params.normal_threshold = 60.0f;      /* 60 degree threshold */
    params.distortion_threshold = 2.0f;   /* Max 2x stretch */

    params.gutter_width = 0.005f;         /* 0.5% gutter */
    params.normalize_charts = true;
    params.optimize_rotation = true;

    return params;
}

/* Create atlas */
geomlib_atlas geomlib_atlas_create(size_t max_charts) {
    geomlib_atlas atlas;
    atlas.charts = max_charts ? calloc(max_charts, sizeof(geomlib_atlas_chart)) : NULL;
    atlas.chart_capacity = atlas.charts ? max_charts : 0;
    atlas.chart_count = 0;
    atlas.uvs = NULL;
    atlas.uv_count = 0;
    atlas.coverage = 0.0f;
    atlas.avg_stretch = 1.0f;
    atlas.max_stretch = 1.0f;
    return atlas;
}

/* Free atlas */
void geomlib_atlas_free(geomlib_atlas *atlas) {
    if (!atlas) return;

    for (size_t i = 0; i < atlas->chart_count; i++) {
        free(atlas->charts[i].triangles);
        free(atlas->charts[i].uvs);
        free(atlas->charts[i].vertex_map);
    }
    free(atlas->charts);
    free(atlas->uvs);

    memset(atlas, 0, sizeof(geomlib_atlas));
}

/* Helper: Triangle normal */
static geomlib_vec3 compute_triangle_normal(
    geomlib_vec3 v0,
    geomlib_vec3 v1,
    geomlib_vec3 v2
) {
    geomlib_vec3 e1 = geomlib_vec3_sub(v1, v0);
    geomlib_vec3 e2 = geomlib_vec3_sub(v2, v0);
    geomlib_vec3 n = geomlib_vec3_cross(e1, e2);
    return geomlib_vec3_normalize(n);
}

/* Helper: Triangle area */


/* Remove the charts of an earlier segmentation, keeping the array. */
static void clear_charts(geomlib_atlas *atlas)
{
    for (size_t i = 0; i < atlas->chart_count; i++) {
        free(atlas->charts[i].triangles);
        free(atlas->charts[i].uvs);
        free(atlas->charts[i].vertex_map);
    }
    atlas->chart_count = 0;
}

/* Append a chart holding a copy of `triangles`, growing the array when full. */
static int add_chart(geomlib_atlas *atlas, const uint32_t *triangles, size_t count)
{
    geomlib_atlas_chart *chart;
    if (!atlas->charts || atlas->chart_count >= atlas->chart_capacity) {
        size_t capacity = atlas->chart_count < 8 ? 16 : atlas->chart_count * 2;
        geomlib_atlas_chart *charts;
        if (capacity > SIZE_MAX / sizeof(*charts)) return GEOMLIB_MESH_ERROR_MEMORY;
        charts = realloc(atlas->charts, capacity * sizeof(*charts));
        if (!charts) return GEOMLIB_MESH_ERROR_MEMORY;
        atlas->charts = charts;
        atlas->chart_capacity = capacity;
    }
    chart = &atlas->charts[atlas->chart_count];
    memset(chart, 0, sizeof(*chart));
    chart->atlas_scale = (geomlib_vec2){1.0f, 1.0f};
    chart->triangles = malloc(count * sizeof(uint32_t));
    if (!chart->triangles) return GEOMLIB_MESH_ERROR_MEMORY;
    memcpy(chart->triangles, triangles, count * sizeof(uint32_t));
    chart->triangle_count = count;
    atlas->chart_count++;
    return GEOMLIB_MESH_SUCCESS;
}

/* Whether `candidate` joins the chart started at `seed`, next to `current`. */
typedef bool (*chart_predicate)(const geomlib_trimesh *mesh, size_t seed, size_t current,
                                size_t candidate, const void *context);

/* Grow charts until every triangle belongs to exactly one. */
static int segment_by_predicate(const geomlib_trimesh *mesh, geomlib_atlas *atlas,
                                chart_predicate accepts, const void *context)
{
    int rc = GEOMLIB_MESH_SUCCESS;
    size_t count = mesh->triangle_count;
    clear_charts(atlas);
    if (!count) return rc;
    bool *assigned = calloc(count, sizeof(bool));
    uint32_t *stack = malloc(count * sizeof(uint32_t));
    uint32_t *members = malloc(count * sizeof(uint32_t));
    if (!assigned || !stack || !members) rc = GEOMLIB_MESH_ERROR_MEMORY;

    for (size_t seed = 0; seed < count && rc == GEOMLIB_MESH_SUCCESS; ++seed) {
        size_t stacked = 0, member_count = 0;
        if (assigned[seed]) continue;
        stack[stacked++] = (uint32_t)seed;
        assigned[seed] = true;
        while (stacked > 0) {
            uint32_t current = stack[--stacked];
            members[member_count++] = current;
            for (size_t t = 0; t < count; ++t) {
                if (assigned[t] || !accepts(mesh, seed, current, t, context)) continue;
                assigned[t] = true;
                stack[stacked++] = (uint32_t)t;
            }
        }
        rc = add_chart(atlas, members, member_count);
    }

    free(assigned);
    free(stack);
    free(members);
    if (rc != GEOMLIB_MESH_SUCCESS) clear_charts(atlas);
    return rc;
}

/* An undirected edge, a <= b. Both are the same vertex in a triangle that repeats it. */
typedef struct {
    uint32_t a, b;
    uint32_t next;              /* edge in the same bucket */
    uint32_t corner;            /* list of the corners c whose edge to the next corner
                                 * of their triangle is this one */
    uint32_t chart;             /* last chart that looked at the edge */
} mesh_edge;

typedef struct {
    mesh_edge *edges;
    size_t count;
    uint32_t *buckets, mask;
    uint32_t *next_corner;
    bool loops;                 /* some triangle repeats a vertex */
} edge_table;

static uint32_t *edge_bucket(const edge_table *table, uint32_t a, uint32_t b)
{
    uint64_t h = (((uint64_t)a << 32) | b) * 0x9e3779b97f4a7c15u;
    h = (h ^ (h >> 32)) * 0xff51afd7ed558ccdu;
    return &table->buckets[(h >> 32) & table->mask];
}

static mesh_edge *find_edge(const edge_table *table, uint32_t a, uint32_t b)
{
    uint32_t e;
    if (a > b) { uint32_t swap = a; a = b; b = swap; }
    for (e = *edge_bucket(table, a, b); e != UINT32_MAX; e = table->edges[e].next)
        if (table->edges[e].a == a && table->edges[e].b == b) return &table->edges[e];
    return NULL;
}

static void free_edge_table(edge_table *table)
{
    free(table->edges);
    free(table->buckets);
    free(table->next_corner);
}

/* All edges of the mesh, also those of more than two triangles. */
static int build_edge_table(const geomlib_trimesh *mesh, edge_table *table)
{
    size_t corners = mesh->triangle_count * 3, buckets = 16;
    memset(table, 0, sizeof(*table));
    if (mesh->triangle_count > GEOMLIB_CORNERS_MAX_TRIANGLES ||
        corners > SIZE_MAX / sizeof(mesh_edge)) return GEOMLIB_MESH_ERROR_MEMORY;
    while (buckets < corners / 2) buckets *= 2;
    table->mask = (uint32_t)(buckets - 1);
    table->edges = (mesh_edge *)malloc(corners * sizeof(mesh_edge));
    table->buckets = (uint32_t *)malloc(buckets * sizeof(uint32_t));
    table->next_corner = (uint32_t *)malloc(corners * sizeof(uint32_t));
    if (!table->edges || !table->buckets || !table->next_corner) {
        free_edge_table(table);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    memset(table->buckets, 0xff, buckets * sizeof(uint32_t));
    for (uint32_t c = 0; c < corners; ++c) {
        uint32_t a = mesh->indices[c], b = mesh->indices[geomlib_corner_next(c)];
        mesh_edge *edge = find_edge(table, a, b);
        if (!edge) {
            uint32_t *bucket;
            if (a > b) { uint32_t swap = a; a = b; b = swap; }
            bucket = edge_bucket(table, a, b);
            edge = &table->edges[table->count];
            *edge = (mesh_edge){a, b, *bucket, GEOMLIB_NO_CORNER, UINT32_MAX};
            *bucket = (uint32_t)table->count++;
        }
        table->next_corner[c] = edge->corner;
        edge->corner = c;
        if (a == b) table->loops = true;
    }
    return GEOMLIB_MESH_SUCCESS;
}

static int compare_uint32(const void *pa, const void *pb)
{
    uint32_t a = *(const uint32_t *)pa, b = *(const uint32_t *)pb;
    return a < b ? -1 : a > b;
}

/* Grow charts across shared edges until every triangle belongs to exactly one. A
 * triangle joins if its normal is close to that of the seed. That does not depend on
 * the triangle next to it, so a chart looks at every edge once, which keeps edges with
 * many triangles cheap. */
static int grow_charts(const geomlib_trimesh *mesh, geomlib_atlas *atlas,
                       const geomlib_vec3 *normals, float cos_threshold)
{
    size_t count = mesh->triangle_count;
    edge_table table;
    bool *assigned;
    uint32_t *stack, *members;
    int rc = build_edge_table(mesh, &table);

    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    assigned = (bool *)calloc(count, sizeof(bool));
    stack = (uint32_t *)malloc(count * sizeof(uint32_t));
    members = (uint32_t *)malloc(count * sizeof(uint32_t));
    if (!assigned || !stack || !members) rc = GEOMLIB_MESH_ERROR_MEMORY;

    for (size_t seed = 0; seed < count && rc == GEOMLIB_MESH_SUCCESS; ++seed) {
        const uint32_t chart = (uint32_t)atlas->chart_count;
        size_t stacked = 0, member_count = 0;
        if (assigned[seed]) continue;
        stack[stacked++] = (uint32_t)seed;
        assigned[seed] = true;
        while (stacked > 0) {
            uint32_t current = stack[--stacked];
            const uint32_t *v = &mesh->indices[(size_t)current * 3];
            size_t first = stacked;
            members[member_count++] = current;
            /* Without an area there is no normal, and nothing is close to it. */
            if (cos_threshold > 0.0f && !(geomlib_vec3_dot(normals[seed], normals[seed]) > 0.0f))
                break;
            for (int k = 0; k < (table.loops ? 6 : 3); ++k) {
                mesh_edge *edge = find_edge(&table, v[k % 3], k < 3 ? v[(k + 1) % 3] : v[k - 3]);
                uint32_t c;
                if (!edge || edge->chart == chart) continue;
                edge->chart = chart;
                for (c = edge->corner; c != GEOMLIB_NO_CORNER; c = table.next_corner[c]) {
                    uint32_t t = c / 3;
                    if (assigned[t] ||
                        !(geomlib_vec3_dot(normals[seed], normals[t]) >= cos_threshold)) continue;
                    assigned[t] = true;
                    stack[stacked++] = t;
                }
            }
            if (stacked - first > 1)
                qsort(stack + first, stacked - first, sizeof(*stack), compare_uint32);
        }
        rc = add_chart(atlas, members, member_count);
    }

    free(assigned);
    free(stack);
    free(members);
    free_edge_table(&table);
    if (rc != GEOMLIB_MESH_SUCCESS) clear_charts(atlas);
    return rc;
}

/* Segment mesh by normal clustering */
static int segment_by_normals(
    const geomlib_trimesh *mesh,
    const geomlib_atlas_params *params,
    geomlib_atlas *atlas
) {
    geomlib_vec3 *normals = malloc(mesh->triangle_count * sizeof(geomlib_vec3));
    int rc;
    if (!normals) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t t = 0; t < mesh->triangle_count; t++) {
        const uint32_t *v = &mesh->indices[t * 3];
        normals[t] = compute_triangle_normal(mesh->vertices[v[0]], mesh->vertices[v[1]],
                                             mesh->vertices[v[2]]);
    }
    rc = grow_charts(mesh, atlas, normals, cosf(params->normal_threshold * M_PI / 180.0f));
    free(normals);
    return rc;
}

typedef struct { uint32_t a, b; } chart_edge;

static int compare_chart_edges(const void *pa, const void *pb)
{
    const chart_edge *x = (const chart_edge *)pa, *y = (const chart_edge *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    return x->b < y->b ? -1 : x->b > y->b;
}

/* A boundary edge in UV space, with p.x <= q.x. */
typedef struct { geomlib_vec2 p, q; uint32_t a, b; } uv_segment;

static int compare_segments(const void *pa, const void *pb)
{
    float x = ((const uv_segment *)pa)->p.x, y = ((const uv_segment *)pb)->p.x;
    return x < y ? -1 : x > y;
}

static double uv_cross(geomlib_vec2 a, geomlib_vec2 b, geomlib_vec2 c)
{
    return ((double)b.x - a.x) * ((double)c.y - a.y) - ((double)b.y - a.y) * ((double)c.x - a.x);
}

/* Whether the UVs neither fold over nor let the chart overlap itself: all
 * triangles face the same way and no two boundary edges cross. */
static int check_injective(const geomlib_trimesh *chart, const geomlib_vec2 *uvs, bool *injective)
{
    size_t n = chart->triangle_count * 3, boundary = 0;
    bool positive = false, negative = false;
    chart_edge *edges;
    uv_segment *segments;

    *injective = false;
    for (size_t t = 0; t < chart->triangle_count; ++t) {
        const uint32_t *v = &chart->indices[t * 3];
        double area = uv_cross(uvs[v[0]], uvs[v[1]], uvs[v[2]]);
        if (!isfinite(area)) return GEOMLIB_MESH_SUCCESS;
        if (area > 1e-9) positive = true;       /* the UVs span about one unit; */
        else if (area < -1e-9) negative = true; /* ignore slivers */
    }
    if (positive == negative) return GEOMLIB_MESH_SUCCESS;

    edges = (chart_edge *)malloc((n + 1) * sizeof(*edges));
    segments = (uv_segment *)malloc((n + 1) * sizeof(*segments));
    if (!edges || !segments) {
        free(edges);
        free(segments);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t i = 0; i < n; ++i) {
        uint32_t a = chart->indices[i], b = chart->indices[i - i % 3 + (i + 1) % 3];
        edges[i] = a < b ? (chart_edge){a, b} : (chart_edge){b, a};
    }
    qsort(edges, n, sizeof(*edges), compare_chart_edges);
    for (size_t i = 0, j; i < n; i = j) {
        for (j = i + 1; j < n && !compare_chart_edges(&edges[i], &edges[j]); ++j) {}
        if (j - i == 1) {
            uint32_t a = edges[i].a, b = edges[i].b;
            if (uvs[a].x > uvs[b].x) { uint32_t t = a; a = b; b = t; }
            segments[boundary++] = (uv_segment){uvs[a], uvs[b], a, b};
        }
    }
    qsort(segments, boundary, sizeof(*segments), compare_segments);
    *injective = true;
    for (size_t i = 0; i < boundary && *injective; ++i) {
        const uv_segment *s = &segments[i];
        for (size_t j = i + 1; j < boundary && segments[j].p.x <= s->q.x; ++j) {
            const uv_segment *r = &segments[j];
            if (s->a == r->a || s->a == r->b || s->b == r->a || s->b == r->b) continue;
            if (uv_cross(s->p, s->q, r->p) * uv_cross(s->p, s->q, r->q) < 0.0 &&
                uv_cross(r->p, r->q, s->p) * uv_cross(r->p, r->q, s->q) < 0.0) {
                *injective = false;
                break;
            }
        }
    }
    free(edges);
    free(segments);
    return GEOMLIB_MESH_SUCCESS;
}

/* Parameterize a single chart. `local` has an entry per mesh vertex, UINT32_MAX before
 * and after the call. */
static int parameterize_chart(
    const geomlib_trimesh *mesh,
    geomlib_atlas_chart *chart,
    geomlib_param_method method,
    uint32_t *local
) {
    size_t vertex_count = 0;
    geomlib_trimesh chart_mesh;
    uint32_t *map, *shrunk;
    int result = GEOMLIB_MESH_SUCCESS;

    free(chart->uvs);
    free(chart->vertex_map);
    chart->uvs = NULL;
    chart->vertex_map = NULL;
    chart->vertex_count = 0;

    /* The vertices of the chart in the order of the mesh */
    if (chart->triangle_count > SIZE_MAX / (3 * sizeof(uint32_t))) return GEOMLIB_MESH_ERROR_MEMORY;
    map = malloc((chart->triangle_count * 3 + 1) * sizeof(uint32_t));
    if (!map) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t i = 0; i < chart->triangle_count * 3; i++) {
        uint32_t v = mesh->indices[(size_t)chart->triangles[i / 3] * 3 + i % 3];
        if (local[v] != UINT32_MAX) continue;
        local[v] = 0;
        map[vertex_count++] = v;
    }
    qsort(map, vertex_count, sizeof(*map), compare_uint32);
    for (size_t i = 0; i < vertex_count; i++) local[map[i]] = (uint32_t)i;
    shrunk = realloc(map, (vertex_count + 1) * sizeof(uint32_t));
    if (shrunk) map = shrunk;
    chart->vertex_map = map;
    chart->vertex_count = vertex_count;

    /* Build chart mesh */
    result = geomlib_trimesh_init(&chart_mesh, vertex_count, chart->triangle_count);
    for (size_t i = 0; i < vertex_count && result == GEOMLIB_MESH_SUCCESS; i++)
        result = geomlib_trimesh_add_vertex(&chart_mesh, mesh->vertices[chart->vertex_map[i]],
                                            NULL, NULL);
    for (size_t t = 0; t < chart->triangle_count && result == GEOMLIB_MESH_SUCCESS; t++) {
        const uint32_t *v = &mesh->indices[(size_t)chart->triangles[t] * 3];
        result = geomlib_trimesh_add_triangle(&chart_mesh, local[v[0]], local[v[1]], local[v[2]]);
    }
    for (size_t i = 0; i < vertex_count; i++) local[chart->vertex_map[i]] = UINT32_MAX;
    if (result != GEOMLIB_MESH_SUCCESS) {
        geomlib_trimesh_free(&chart_mesh);
        return result;
    }

    /* Parameterize */
    geomlib_param_params uv_params = geomlib_param_params_default(method);
    geomlib_uv_coords uv_coords = geomlib_uv_coords_create(vertex_count,
                                                           chart->triangle_count);

    result = uv_coords.uvs ? geomlib_parameterize(&chart_mesh, &uv_params, &uv_coords)
                           : GEOMLIB_MESH_ERROR_MEMORY;
    if (method == GEOMLIB_PARAM_LSCM && result != GEOMLIB_MESH_ERROR_MEMORY) {
        bool injective = false;
        if (result == GEOMLIB_MESH_SUCCESS)
            result = check_injective(&chart_mesh, uv_coords.uvs, &injective);
        if (!injective && result != GEOMLIB_MESH_ERROR_MEMORY) {
            uv_params = geomlib_param_params_default(GEOMLIB_PARAM_HARMONIC);
            /* The harmonic solver starts from the UVs it is given. */
            memset(uv_coords.uvs, 0, vertex_count * sizeof(geomlib_vec2));
            result = geomlib_parameterize(&chart_mesh, &uv_params, &uv_coords);
        }
    }

    if (result == GEOMLIB_MESH_SUCCESS) {
        chart->uvs = uv_coords.uvs;
        uv_coords.uvs = NULL;

        /* Compute bounding box */
        chart->uv_min = (geomlib_vec2){FLT_MAX, FLT_MAX};
        chart->uv_max = (geomlib_vec2){-FLT_MAX, -FLT_MAX};

        for (size_t i = 0; i < vertex_count; i++) {
            geomlib_vec2 uv = chart->uvs[i];
            if (uv.x < chart->uv_min.x) chart->uv_min.x = uv.x;
            if (uv.y < chart->uv_min.y) chart->uv_min.y = uv.y;
            if (uv.x > chart->uv_max.x) chart->uv_max.x = uv.x;
            if (uv.y > chart->uv_max.y) chart->uv_max.y = uv.y;
        }
    }

    geomlib_trimesh_free(&chart_mesh);
    geomlib_uv_coords_free(&uv_coords);

    return result;
}

/* Planarity criterion: similar normal and vertices close to the chart plane. */
typedef struct {
    geomlib_vec3 *normals;
    float cos_threshold;
    float distance_epsilon;
} planarity_context;

static bool accepts_planar(const geomlib_trimesh *mesh, size_t seed, size_t current,
                           size_t candidate, const void *ctx)
{
    const planarity_context *c = (const planarity_context *)ctx;
    geomlib_vec3 point = mesh->vertices[mesh->indices[current*3]];
    geomlib_vec3 normal = c->normals[current];
    (void)seed;
    if (geomlib_vec3_dot(normal, c->normals[candidate]) < c->cos_threshold) return 0;
    for (int k = 0; k < 3; ++k) {
        uint32_t v = mesh->indices[candidate*3+k];
        geomlib_vec3 d = geomlib_vec3_sub(mesh->vertices[v], point);
        if (fabsf(geomlib_vec3_dot(d, normal)) > c->distance_epsilon) return 0;
    }
    return 1;
}

static int segment_by_planarity(const geomlib_trimesh *mesh,
                                const geomlib_atlas_params *params,
                                geomlib_atlas *atlas)
{
    planarity_context ctx;
    size_t t;
    ctx.normals = (geomlib_vec3 *)malloc(mesh->triangle_count * sizeof(geomlib_vec3));
    if (!ctx.normals) return GEOMLIB_MESH_ERROR_MEMORY;
    for (t = 0; t < mesh->triangle_count; ++t) {
        uint32_t i0 = mesh->indices[t*3], i1 = mesh->indices[t*3+1], i2 = mesh->indices[t*3+2];
        ctx.normals[t] = compute_triangle_normal(mesh->vertices[i0], mesh->vertices[i1],
                                                 mesh->vertices[i2]);
    }
    ctx.cos_threshold = cosf(params->normal_threshold * (float)M_PI / 180.0f);
    {
        geomlib_aabb box = geomlib_trimesh_compute_aabb(mesh);
        geomlib_vec3 size = geomlib_aabb_size(box);
        float diag = geomlib_vec3_length(size);
        ctx.distance_epsilon = 0.01f * diag;
    }
    int rc = segment_by_predicate(mesh, atlas, accepts_planar, &ctx);
    free(ctx.normals);
    return rc;
}

/* Distortion criterion: triangles with comparable shape anisotropy. */
static float triangle_anisotropy(const geomlib_trimesh *mesh, size_t t)
{
    uint32_t i0 = mesh->indices[t*3], i1 = mesh->indices[t*3+1], i2 = mesh->indices[t*3+2];
    float a = geomlib_vec3_length(geomlib_vec3_sub(mesh->vertices[i1], mesh->vertices[i0]));
    float b = geomlib_vec3_length(geomlib_vec3_sub(mesh->vertices[i2], mesh->vertices[i1]));
    float c = geomlib_vec3_length(geomlib_vec3_sub(mesh->vertices[i0], mesh->vertices[i2]));
    float lo = a < b ? a : b; if (c < lo) lo = c;
    float hi = a > b ? a : b; if (c > hi) hi = c;
    return (lo > 1e-8f) ? hi / lo : 1.0f;
}

typedef struct { float ratio; uint32_t triangle; } shape;

static int compare_shapes(const void *pa, const void *pb)
{
    const shape *a = (const shape *)pa, *b = (const shape *)pb;
    if (a->ratio != b->ratio) return a->ratio < b->ratio ? -1 : 1;
    return a->triangle < b->triangle ? -1 : a->triangle > b->triangle;
}

/* First position from `i` on whose triangle has no chart yet. Entries point ahead. */
static uint32_t next_free(uint32_t *ahead, uint32_t i)
{
    while (ahead[i] != i) {
        ahead[i] = ahead[ahead[i]];
        i = ahead[i];
    }
    return i;
}

/* A chart takes every free triangle, connected or not, whose anisotropy is within a
 * factor of that of a member. Sorted by anisotropy, these are one interval. */
static int segment_by_distortion(const geomlib_trimesh *mesh,
                                 const geomlib_atlas_params *params,
                                 geomlib_atlas *atlas)
{
    const float limit = 1.0f + 0.5f * (params->distortion_threshold - 1.0f);
    size_t count = mesh->triangle_count, sorted = 0;
    float *ratios;
    shape *shapes;
    uint32_t *ahead, *stack, *members;
    bool *assigned;
    int rc = GEOMLIB_MESH_SUCCESS;

    if (count >= UINT32_MAX || count > SIZE_MAX / sizeof(shape) - 1)
        return GEOMLIB_MESH_ERROR_MEMORY;
    ratios = (float *)malloc(count * sizeof(float));
    shapes = (shape *)malloc(count * sizeof(shape));
    ahead = (uint32_t *)malloc((count + 1) * sizeof(uint32_t));
    stack = (uint32_t *)malloc(count * sizeof(uint32_t));
    members = (uint32_t *)malloc(count * sizeof(uint32_t));
    assigned = (bool *)calloc(count, sizeof(bool));
    if (!ratios || !shapes || !ahead || !stack || !members || !assigned)
        rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t t = 0; t < count; ++t) {
            ratios[t] = triangle_anisotropy(mesh, t);
            if (!isnan(ratios[t])) shapes[sorted++] = (shape){ratios[t], (uint32_t)t};
        }
        qsort(shapes, sorted, sizeof(*shapes), compare_shapes);
        for (size_t i = 0; i <= sorted; ++i) ahead[i] = (uint32_t)i;
    }
    for (size_t seed = 0; seed < count && rc == GEOMLIB_MESH_SUCCESS; ++seed) {
        size_t stacked = 0, member_count = 0;
        if (assigned[seed]) continue;
        stack[stacked++] = (uint32_t)seed;
        assigned[seed] = true;
        while (stacked > 0) {
            uint32_t current = stack[--stacked], i;
            size_t lo = 0, hi = sorted, first = stacked;
            float ratio = ratios[current];
            members[member_count++] = current;
            if (!(limit > 0.0f) || isnan(ratio)) break;
            while (lo < hi) {
                size_t mid = lo + (hi - lo) / 2;
                if (ratio <= shapes[mid].ratio * limit) hi = mid; else lo = mid + 1;
            }
            for (i = next_free(ahead, (uint32_t)lo);
                 i < sorted && shapes[i].ratio <= ratio * limit; i = next_free(ahead, i)) {
                uint32_t t = shapes[i].triangle;
                ahead[i] = i + 1;
                if (assigned[t]) continue;      /* a seed */
                assigned[t] = true;
                stack[stacked++] = t;
            }
            if (stacked - first > 1)
                qsort(stack + first, stacked - first, sizeof(*stack), compare_uint32);
        }
        rc = add_chart(atlas, members, member_count);
    }

    free(ratios); free(shapes); free(ahead); free(stack); free(members); free(assigned);
    if (rc != GEOMLIB_MESH_SUCCESS) clear_charts(atlas);
    return rc;
}

static int segment_as_one(const geomlib_trimesh *mesh, geomlib_atlas *atlas)
{
    size_t count = mesh->triangle_count;
    uint32_t *members = (uint32_t *)malloc(count * sizeof(uint32_t));
    int rc;
    if (!members) return GEOMLIB_MESH_ERROR_MEMORY;
    members[0] = 0;
    for (size_t i = 1; i < count; ++i) members[i] = (uint32_t)(count - i);
    rc = add_chart(atlas, members, count);
    free(members);
    if (rc != GEOMLIB_MESH_SUCCESS) clear_charts(atlas);
    return rc;
}

/* Segment mesh into charts */
int geomlib_atlas_segment_mesh(
    const geomlib_trimesh *mesh,
    const geomlib_atlas_params *params,
    geomlib_atlas *atlas
) {
    if (!mesh || !params || !atlas) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t c = 0; c < mesh->triangle_count * 3; ++c)
        if (mesh->indices[c] >= mesh->vertex_count) return GEOMLIB_MESH_ERROR_INVALID;

    clear_charts(atlas);
    if (!mesh->triangle_count) return GEOMLIB_MESH_SUCCESS;

    switch (params->segmentation) {
        case GEOMLIB_ATLAS_SEG_NORMAL_CLUSTER:
        case GEOMLIB_ATLAS_SEG_AUTO:
            return segment_by_normals(mesh, params, atlas);
        case GEOMLIB_ATLAS_SEG_PLANARITY:
            return segment_by_planarity(mesh, params, atlas);
        case GEOMLIB_ATLAS_SEG_DISTORTION:
            return segment_by_distortion(mesh, params, atlas);

        default:
            /* Fallback: single chart */
            return segment_as_one(mesh, atlas);
    }
}

/* Parameterize all charts */
int geomlib_atlas_parameterize_charts(
    const geomlib_trimesh *mesh,
    geomlib_atlas *atlas,
    geomlib_param_method method
) {
    if (!mesh || !atlas) return GEOMLIB_MESH_ERROR_INVALID;

    int result = GEOMLIB_MESH_SUCCESS;
    uint32_t *local = malloc((mesh->vertex_count + 1) * sizeof(uint32_t));
    if (!local) return GEOMLIB_MESH_ERROR_MEMORY;
    memset(local, 0xff, mesh->vertex_count * sizeof(uint32_t));
    for (size_t c = 0; c < atlas->chart_count && result == GEOMLIB_MESH_SUCCESS; c++)
        result = parameterize_chart(mesh, &atlas->charts[c], method, local);
    free(local);
    return result;
}

/* Rotate chart UVs to minimize bounding-box area (chart-local copy only). */
static void optimize_chart_rotation(geomlib_atlas_chart *chart)
{
    float best_area = FLT_MAX, best_angle = 0.0f;
    geomlib_vec2 best_min = {0,0}, best_max = {1,1};
    int step;

    if (!chart->uvs || chart->vertex_count == 0) return;
    for (step = 0; step < 12; ++step) {
        float angle = step * (float)M_PI / 12.0f;
        float cs = cosf(angle), sn = sinf(angle);
        float min_u = FLT_MAX, min_v = FLT_MAX, max_u = -FLT_MAX, max_v = -FLT_MAX;
        for (size_t i = 0; i < chart->vertex_count; ++i) {
            float u = chart->uvs[i].x - chart->uv_min.x;
            float v = chart->uvs[i].y - chart->uv_min.y;
            float ru = cs*u - sn*v;
            float rv = sn*u + cs*v;
            if (ru < min_u) min_u = ru;
            if (rv < min_v) min_v = rv;
            if (ru > max_u) max_u = ru;
            if (rv > max_v) max_v = rv;
        }
        float area = (max_u - min_u) * (max_v - min_v);
        if (area < best_area) {
            best_area = area;
            best_angle = angle;
            best_min = (geomlib_vec2){min_u, min_v};
            best_max = (geomlib_vec2){max_u, max_v};
        }
    }
    {
        float cs = cosf(best_angle), sn = sinf(best_angle);
        for (size_t i = 0; i < chart->vertex_count; ++i) {
            float u = chart->uvs[i].x - chart->uv_min.x;
            float v = chart->uvs[i].y - chart->uv_min.y;
            chart->uvs[i].x = cs*u - sn*v - best_min.x;
            chart->uvs[i].y = sn*u + cs*v - best_min.y;
        }
    }
    chart->uv_min = (geomlib_vec2){0, 0};
    chart->uv_max = (geomlib_vec2){best_max.x - best_min.x, best_max.y - best_min.y};
}

typedef struct { float x, y, w, h; } free_rect;

#define GEOMLIB_ATLAS_MAX_FREE 4096

/* Size of a chart waiting for its place; `chart` indexes atlas->charts. */
typedef struct { float w, h; size_t chart; } chart_box;

/* Tallest first, then in chart order. */
static int compare_boxes(const void *pa, const void *pb)
{
    const chart_box *a = (const chart_box *)pa, *b = (const chart_box *)pb;
    if (a->h != b->h) return a->h > b->h ? -1 : 1;
    return a->chart < b->chart ? -1 : a->chart > b->chart;
}

/* A packer places all boxes, scaled by `scale` and at least `gutter` apart, into
 * the unit square. It returns false if they do not fit. */
typedef bool (*pack_function)(const chart_box *boxes, size_t count, float scale, float gutter,
                              geomlib_vec2 *offsets, free_rect *free_rects);

static bool pack_shelf(const chart_box *boxes, size_t count, float scale, float gutter,
                       geomlib_vec2 *offsets, free_rect *free_rects)
{
    float x = 0.0f, y = 0.0f, shelf_height = 0.0f;
    (void)free_rects;
    for (size_t i = 0; i < count; ++i) {
        float w = boxes[i].w * scale, h = boxes[i].h * scale;
        if (x > 0.0f && x + w > 1.0f) {
            x = 0.0f;
            y += shelf_height + gutter;
            shelf_height = 0.0f;
        }
        if (x + w > 1.0f || y + h > 1.0f) return false;
        offsets[i] = (geomlib_vec2){x, y};
        x += w + gutter;
        if (h > shelf_height) shelf_height = h;
    }
    return true;
}

static void split_free_rect(free_rect *free_rects, size_t *count, const free_rect *used)
{
    free_rect result[GEOMLIB_ATLAS_MAX_FREE];
    size_t n = 0, i;
    for (i = 0; i < *count && n < GEOMLIB_ATLAS_MAX_FREE; ++i) {
        free_rect f = free_rects[i];
        float fx2 = f.x + f.w, fy2 = f.y + f.h;
        float ux2 = used->x + used->w, uy2 = used->y + used->h;
        if (used->x >= fx2 || ux2 <= f.x || used->y >= fy2 || uy2 <= f.y) {
            result[n++] = f;
            continue;
        }
        if (used->x > f.x && n < GEOMLIB_ATLAS_MAX_FREE)
            result[n++] = (free_rect){f.x, f.y, used->x - f.x, f.h};
        if (ux2 < fx2 && n < GEOMLIB_ATLAS_MAX_FREE)
            result[n++] = (free_rect){ux2, f.y, fx2 - ux2, f.h};
        if (used->y > f.y && n < GEOMLIB_ATLAS_MAX_FREE)
            result[n++] = (free_rect){f.x, f.y, f.w, used->y - f.y};
        if (uy2 < fy2 && n < GEOMLIB_ATLAS_MAX_FREE)
            result[n++] = (free_rect){f.x, uy2, f.w, fy2 - uy2};
    }
    memcpy(free_rects, result, n * sizeof(free_rect));
    *count = n;
}

/* The gutter is part of every box here, so the square grows by one gutter. */

/* MaxRects best-short-side-fit packing. */
static bool pack_maxrects(const chart_box *boxes, size_t count, float scale, float gutter,
                          geomlib_vec2 *offsets, free_rect *free_rects)
{
    size_t free_count = 0;
    free_rects[free_count++] = (free_rect){0, 0, 1.0f + gutter, 1.0f + gutter};
    for (size_t c = 0; c < count; ++c) {
        free_rect used = {0, 0, boxes[c].w * scale + gutter, boxes[c].h * scale + gutter};
        size_t best = free_count;
        float best_score = FLT_MAX;
        for (size_t i = 0; i < free_count; ++i) {
            float dw = free_rects[i].w - used.w, dh = free_rects[i].h - used.h;
            float short_side = dw < dh ? dw : dh;
            if (short_side >= 0.0f && short_side < best_score) { best_score = short_side; best = i; }
        }
        if (best == free_count) return false;
        used.x = free_rects[best].x;
        used.y = free_rects[best].y;
        offsets[c] = (geomlib_vec2){used.x, used.y};
        split_free_rect(free_rects, &free_count, &used);
    }
    return true;
}

/* Guillotine packing: place into the smallest fitting free rectangle, then split. */
static bool pack_guillotine(const chart_box *boxes, size_t count, float scale, float gutter,
                            geomlib_vec2 *offsets, free_rect *free_rects)
{
    size_t free_count = 0;
    free_rects[free_count++] = (free_rect){0, 0, 1.0f + gutter, 1.0f + gutter};
    for (size_t c = 0; c < count; ++c) {
        float w = boxes[c].w * scale + gutter, h = boxes[c].h * scale + gutter;
        size_t i = free_count;
        float best_area = FLT_MAX;
        free_rect f;
        for (size_t k = 0; k < free_count; ++k) {
            float area = free_rects[k].w * free_rects[k].h;
            if (free_rects[k].w >= w && free_rects[k].h >= h && area < best_area) {
                best_area = area;
                i = k;
            }
        }
        if (i == free_count) return false;
        f = free_rects[i];
        offsets[c] = (geomlib_vec2){f.x, f.y};
        /* Replace the rectangle by the two disjoint pieces that are left. */
        free_count--;
        memmove(&free_rects[i], &free_rects[i + 1], (free_count - i) * sizeof(free_rect));
        if (f.w > w && free_count < GEOMLIB_ATLAS_MAX_FREE)
            free_rects[free_count++] = (free_rect){f.x + w, f.y, f.w - w, h};
        if (f.h > h && free_count < GEOMLIB_ATLAS_MAX_FREE)
            free_rects[free_count++] = (free_rect){f.x, f.y + h, f.w, f.h - h};
    }
    return true;
}

/* Shrink the scale in small steps until everything fits. */
static bool pack_at_largest_scale(pack_function pack, const chart_box *boxes, size_t count,
                                  float *scale, float gutter, geomlib_vec2 *offsets,
                                  free_rect *free_rects, int max_steps)
{
    for (int step = 0; step < max_steps; ++step, *scale *= 0.98f)
        if (pack(boxes, count, *scale, gutter, offsets, free_rects)) return true;
    return false;
}

/* Place all charts in the unit square at one common scale, so that their relative
 * sizes stay as they are. */
static int place_charts(geomlib_atlas *atlas, const geomlib_atlas_params *params)
{
    size_t count = atlas->chart_count;
    pack_function pack = params->packing == GEOMLIB_ATLAS_PACK_MAXRECTS ? pack_maxrects :
                         params->packing == GEOMLIB_ATLAS_PACK_GUILLOTINE ? pack_guillotine :
                         pack_shelf;
    float gutter = params->gutter_width > 0.0f ? params->gutter_width : 0.0f;
    float largest = 0.0f, first, scale;
    double area = 0.0;
    chart_box *boxes;
    geomlib_vec2 *offsets;
    free_rect *free_rects;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (!count) return GEOMLIB_MESH_SUCCESS;
    boxes = (chart_box *)malloc(count * sizeof(*boxes));
    offsets = (geomlib_vec2 *)malloc(count * sizeof(*offsets));
    free_rects = (free_rect *)malloc(GEOMLIB_ATLAS_MAX_FREE * sizeof(*free_rects));
    if (!boxes || !offsets || !free_rects) goto cleanup;

    for (size_t c = 0; c < count; ++c) {
        const geomlib_atlas_chart *chart = &atlas->charts[c];
        float w = chart->uv_max.x - chart->uv_min.x, h = chart->uv_max.y - chart->uv_min.y;
        boxes[c].w = isfinite(w) && w > 0.0f ? w : 0.0f;
        boxes[c].h = isfinite(h) && h > 0.0f ? h : 0.0f;
        boxes[c].chart = c;
        if (boxes[c].w > largest) largest = boxes[c].w;
        if (boxes[c].h > largest) largest = boxes[c].h;
        area += (double)boxes[c].w * boxes[c].h;
    }
    qsort(boxes, count, sizeof(*boxes), compare_boxes);

    /* Many charts need narrower gutters: these take up to a tenth of the area. */
    if (gutter > 0.3f / sqrtf((float)count)) gutter = 0.3f / sqrtf((float)count);
    first = largest > 0.0f ? 1.0f / largest : 1.0f;
    if (area * first * first > 1.0) first = (float)(1.0 / sqrt(area));
    scale = first;
    if (!pack_at_largest_scale(pack, boxes, count, &scale, gutter, offsets, free_rects, 100)) {
        /* Shelves always fit at some scale. */
        scale = first;
        if (!pack_at_largest_scale(pack_shelf, boxes, count, &scale, gutter, offsets,
                                   free_rects, 3000)) {
            rc = GEOMLIB_MESH_ERROR_INVALID;
            goto cleanup;
        }
    }
    for (size_t i = 0; i < count; ++i) {
        geomlib_atlas_chart *chart = &atlas->charts[boxes[i].chart];
        chart->atlas_offset = offsets[i];
        chart->atlas_scale = (geomlib_vec2){scale, scale};
    }
    rc = GEOMLIB_MESH_SUCCESS;

cleanup:
    free(boxes);
    free(offsets);
    free(free_rects);
    return rc;
}

/* Scale the UVs of every chart so that its UV area equals its surface area. */
static int normalize_chart_density(const geomlib_trimesh *mesh, geomlib_atlas *atlas)
{
    uint32_t *local = (uint32_t *)malloc((mesh->vertex_count + 1) * sizeof(uint32_t));
    if (!local) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t c = 0; c < atlas->chart_count; ++c) {
        geomlib_atlas_chart *chart = &atlas->charts[c];
        double surface = 0.0, uv_area = 0.0, box_area;
        float scale;
        if (!chart->uvs) continue;
        for (size_t i = 0; i < chart->vertex_count; ++i) local[chart->vertex_map[i]] = (uint32_t)i;
        for (size_t t = 0; t < chart->triangle_count; ++t) {
            const uint32_t *v = &mesh->indices[(size_t)chart->triangles[t] * 3];
            geomlib_vec2 a = chart->uvs[local[v[0]]], b = chart->uvs[local[v[1]]],
                         d = chart->uvs[local[v[2]]];
            surface += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(
                geomlib_vec3_sub(mesh->vertices[v[1]], mesh->vertices[v[0]]),
                geomlib_vec3_sub(mesh->vertices[v[2]], mesh->vertices[v[0]])));
            uv_area += 0.5 * fabs(((double)b.x - a.x) * ((double)d.y - a.y) -
                                  ((double)b.y - a.y) * ((double)d.x - a.x));
        }
        /* UVs that almost collapsed to a line must not fill the whole atlas. */
        box_area = ((double)chart->uv_max.x - chart->uv_min.x) *
                   ((double)chart->uv_max.y - chart->uv_min.y);
        if (uv_area < 0.001 * box_area) uv_area = 0.001 * box_area;
        scale = (float)sqrt(surface / uv_area);
        if (!isfinite(scale) || !(scale > 0.0f)) continue;
        for (size_t i = 0; i < chart->vertex_count; ++i)
            chart->uvs[i] = (geomlib_vec2){chart->uvs[i].x * scale, chart->uvs[i].y * scale};
        chart->uv_min = (geomlib_vec2){chart->uv_min.x * scale, chart->uv_min.y * scale};
        chart->uv_max = (geomlib_vec2){chart->uv_max.x * scale, chart->uv_max.y * scale};
    }
    free(local);
    return GEOMLIB_MESH_SUCCESS;
}

/* Pack charts into atlas */
int geomlib_atlas_pack_charts(
    geomlib_atlas *atlas,
    const geomlib_atlas_params *params
) {
    if (!atlas || !params) return GEOMLIB_MESH_ERROR_INVALID;

    if (params->optimize_rotation) {
        for (size_t c = 0; c < atlas->chart_count; ++c)
            optimize_chart_rotation(&atlas->charts[c]);
    }
    return place_charts(atlas, params);
}

/* A vertex holds one UV, so a vertex used by several charts gets a copy for
 * every chart after the first. The triangles and the vertex map of those charts
 * then refer to the copies. On failure the mesh keeps its vertices. */
static int split_shared_vertices(geomlib_trimesh *mesh, geomlib_atlas *atlas)
{
    size_t n = mesh->vertex_count, total = n, capacity;
    uint32_t *used_by, *copy;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (!n) return GEOMLIB_MESH_SUCCESS;
    used_by = (uint32_t *)calloc(n, sizeof(uint32_t)); /* last chart + 1 */
    copy = (uint32_t *)malloc(n * sizeof(uint32_t));   /* the vertex in that chart */
    if (!used_by || !copy) goto cleanup;

    for (size_t c = 0; c < atlas->chart_count; ++c) {
        const geomlib_atlas_chart *chart = &atlas->charts[c];
        if (!chart->uvs) continue;
        for (size_t i = 0; i < chart->vertex_count; ++i) {
            if (chart->vertex_map[i] >= n) { rc = GEOMLIB_MESH_ERROR_INVALID; goto cleanup; }
            if (used_by[chart->vertex_map[i]]) total++;
            used_by[chart->vertex_map[i]] = 1;
        }
    }
    if (total == n) { rc = GEOMLIB_MESH_SUCCESS; goto cleanup; }
    if (total > UINT32_MAX || total > SIZE_MAX / sizeof(geomlib_vec3)) goto cleanup;

    /* The optional arrays may be shorter than vertex_capacity: resize them all. */
    capacity = total > mesh->vertex_capacity ? total : mesh->vertex_capacity;
    {
        geomlib_vec3 *grown = (geomlib_vec3 *)realloc(mesh->vertices, capacity * sizeof(*grown));
        if (!grown) goto cleanup;
        mesh->vertices = grown;
    }
    if (mesh->normals) {
        geomlib_vec3 *grown = (geomlib_vec3 *)realloc(mesh->normals, capacity * sizeof(*grown));
        if (!grown) goto cleanup;
        mesh->normals = grown;
    }
    if (mesh->texcoords) {
        geomlib_vec2 *grown = (geomlib_vec2 *)realloc(mesh->texcoords, capacity * sizeof(*grown));
        if (!grown) goto cleanup;
        mesh->texcoords = grown;
    }
    mesh->vertex_capacity = capacity;

    memset(used_by, 0, n * sizeof(uint32_t));
    for (size_t c = 0; c < atlas->chart_count; ++c) {
        geomlib_atlas_chart *chart = &atlas->charts[c];
        if (!chart->uvs) continue;
        for (size_t i = 0; i < chart->vertex_count; ++i) {
            uint32_t v = chart->vertex_map[i];
            copy[v] = v;
            if (used_by[v]) {
                copy[v] = (uint32_t)mesh->vertex_count++;
                mesh->vertices[copy[v]] = mesh->vertices[v];
                if (mesh->normals) mesh->normals[copy[v]] = mesh->normals[v];
                if (mesh->texcoords) mesh->texcoords[copy[v]] = mesh->texcoords[v];
                chart->vertex_map[i] = copy[v];
            }
            used_by[v] = (uint32_t)(c + 1);
        }
        for (size_t t = 0; t < chart->triangle_count; ++t) {
            uint32_t *corner;
            if (chart->triangles[t] >= mesh->triangle_count) continue;
            corner = &mesh->indices[(size_t)chart->triangles[t] * 3];
            for (int k = 0; k < 3; ++k)
                if (corner[k] < n && used_by[corner[k]] == c + 1) corner[k] = copy[corner[k]];
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;

cleanup:
    free(used_by);
    free(copy);
    return rc;
}

/* Apply atlas UVs to mesh */
int geomlib_atlas_apply_to_mesh(
    geomlib_trimesh *mesh,
    geomlib_atlas *atlas
) {
    int rc;
    if (!mesh || !atlas) return GEOMLIB_MESH_ERROR_INVALID;

    rc = split_shared_vertices(mesh, atlas);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;

    /* Allocate UV array */
    if (!mesh->texcoords) {
        size_t capacity = mesh->vertex_capacity > mesh->vertex_count ? mesh->vertex_capacity
                                                                     : mesh->vertex_count;
        mesh->texcoords = calloc(capacity, sizeof(geomlib_vec2));
        if (!mesh->texcoords) return GEOMLIB_MESH_ERROR_MEMORY;
    }

    /* Apply each chart's UVs */
    for (size_t c = 0; c < atlas->chart_count; c++) {
        const geomlib_atlas_chart *chart = &atlas->charts[c];
        /* A chart whose parameterization failed has no UVs; reading them would
         * touch uninitialized/NULL memory. */
        if (!chart->uvs) continue;

        for (size_t i = 0; i < chart->vertex_count; i++) {
            uint32_t mesh_v = chart->vertex_map[i];
            geomlib_vec2 uv = chart->uvs[i];

            /* Transform UV to atlas space */
            uv.x = (uv.x - chart->uv_min.x) * chart->atlas_scale.x + chart->atlas_offset.x;
            uv.y = (uv.y - chart->uv_min.y) * chart->atlas_scale.y + chart->atlas_offset.y;

            mesh->texcoords[mesh_v] = uv;
        }
    }

    /* Publish the whole-mesh UV array on the atlas, as the struct documents
     * ("Final UVs for entire mesh"). This field was previously never written,
     * so callers reading atlas->uvs always got NULL. */
    if (atlas->uvs) {
        free(atlas->uvs);
        atlas->uvs = NULL;
        atlas->uv_count = 0;
    }
    atlas->uvs = malloc(mesh->vertex_count * sizeof(geomlib_vec2));
    if (!atlas->uvs) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t v = 0; v < mesh->vertex_count; ++v) atlas->uvs[v] = mesh->texcoords[v];
    atlas->uv_count = mesh->vertex_count;

    return GEOMLIB_MESH_SUCCESS;
}

/* Compute atlas statistics */
void geomlib_atlas_compute_stats(
    const geomlib_trimesh *mesh,
    geomlib_atlas *atlas
) {
    if (!mesh || !atlas) return;

    /* Coverage = packed chart area / atlas bounding area, as a percentage. */
    float used_area = 0.0f, extent_x = 0.0f, extent_y = 0.0f;
    for (size_t c = 0; c < atlas->chart_count; c++) {
        const geomlib_atlas_chart *chart = &atlas->charts[c];
        float w = (chart->uv_max.x - chart->uv_min.x) * chart->atlas_scale.x;
        float h = (chart->uv_max.y - chart->uv_min.y) * chart->atlas_scale.y;
        used_area += w * h;
        float x2 = chart->atlas_offset.x + w;
        float y2 = chart->atlas_offset.y + h;
        if (x2 > extent_x) extent_x = x2;
        if (y2 > extent_y) extent_y = y2;
    }
    if (extent_x > 0.0f && extent_y > 0.0f)
        atlas->coverage = 100.0f * used_area / (extent_x * extent_y);
    else
        atlas->coverage = 0.0f;

    /* Compute stretch: normalized UV-to-3D edge-length ratios. */
    double total_3d_area = 0.0, total_uv_area = 0.0;
    for (size_t c = 0; c < atlas->chart_count; c++) {
        const geomlib_atlas_chart *chart = &atlas->charts[c];
        for (size_t t = 0; t < chart->triangle_count; t++) {
            size_t triangle = chart->triangles[t];
            if (triangle >= mesh->triangle_count) continue;
            uint32_t i0 = mesh->indices[triangle * 3], i1 = mesh->indices[triangle * 3 + 1],
                     i2 = mesh->indices[triangle * 3 + 2];
            geomlib_vec3 p0 = mesh->vertices[i0], p1 = mesh->vertices[i1],
                          p2 = mesh->vertices[i2];
            total_3d_area += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(
                geomlib_vec3_sub(p1, p0), geomlib_vec3_sub(p2, p0)));
            if (!mesh->texcoords) continue;
            geomlib_vec2 uv0 = mesh->texcoords[i0], uv1 = mesh->texcoords[i1],
                          uv2 = mesh->texcoords[i2];
            total_uv_area += 0.5 * fabs((uv1.x - uv0.x) * (uv2.y - uv0.y) -
                                        (uv1.y - uv0.y) * (uv2.x - uv0.x));
        }
    }
    double scale = 1.0;
    if (total_3d_area > 0.0 && total_uv_area > 0.0)
        scale = sqrt(total_uv_area / total_3d_area);
    double stretch_sum = 0.0;
    float max_stretch = 0.0f;
    size_t stretch_samples = 0;
    if (mesh->texcoords) {
        for (size_t c = 0; c < atlas->chart_count; c++) {
            const geomlib_atlas_chart *chart = &atlas->charts[c];
            for (size_t t = 0; t < chart->triangle_count; t++) {
                size_t triangle = chart->triangles[t];
                if (triangle >= mesh->triangle_count) continue;
                uint32_t index[3] = {mesh->indices[triangle * 3],
                                     mesh->indices[triangle * 3 + 1],
                                     mesh->indices[triangle * 3 + 2]};
                for (int j = 0; j < 3; j++) {
                    uint32_t a = index[j], b = index[(j + 1) % 3];
                    double length3d = geomlib_vec3_length(
                        geomlib_vec3_sub(mesh->vertices[b], mesh->vertices[a]));
                    double length_uv = hypot((double)mesh->texcoords[b].x - mesh->texcoords[a].x,
                                             (double)mesh->texcoords[b].y - mesh->texcoords[a].y);
                    if (!(length3d > 1e-12) || !(scale > 1e-12)) continue;
                    double ratio = length_uv / (length3d * scale);
                    stretch_sum += ratio;
                    if (ratio > max_stretch) max_stretch = (float)ratio;
                    stretch_samples++;
                }
            }
        }
    }
    if (stretch_samples) {
        atlas->avg_stretch = (float)(stretch_sum / (double)stretch_samples);
        atlas->max_stretch = max_stretch;
    } else {
        atlas->avg_stretch = 1.0f;
        atlas->max_stretch = 1.0f;
    }
}

/* Get chart for triangle */
int geomlib_atlas_get_chart_for_triangle(
    const geomlib_atlas *atlas,
    uint32_t triangle_idx
) {
    if (!atlas) return -1;

    for (size_t c = 0; c < atlas->chart_count; c++) {
        for (size_t t = 0; t < atlas->charts[c].triangle_count; t++) {
            if (atlas->charts[c].triangles[t] == triangle_idx) {
                return (int)c;
            }
        }
    }

    return -1;
}

/* Generate complete atlas */
int geomlib_generate_atlas(
    geomlib_trimesh *mesh,
    const geomlib_atlas_params *params,
    geomlib_atlas *atlas
) {
    if (!mesh || !params || !atlas) return GEOMLIB_MESH_ERROR_INVALID;

    int result;

    /* Step 1: Segment mesh into charts */
    result = geomlib_atlas_segment_mesh(mesh, params, atlas);
    if (result != GEOMLIB_MESH_SUCCESS) return result;

    /* Step 2: Parameterize each chart */
    result = geomlib_atlas_parameterize_charts(mesh, atlas, params->parameterization);
    if (result != GEOMLIB_MESH_SUCCESS) return result;

    if (params->normalize_charts) {
        result = normalize_chart_density(mesh, atlas);
        if (result != GEOMLIB_MESH_SUCCESS) return result;
    }

    /* Step 3: Pack charts into atlas */
    result = geomlib_atlas_pack_charts(atlas, params);
    if (result != GEOMLIB_MESH_SUCCESS) return result;

    /* Step 4: Apply UVs to mesh */
    result = geomlib_atlas_apply_to_mesh(mesh, atlas);
    if (result != GEOMLIB_MESH_SUCCESS) return result;

    /* Step 5: Compute statistics */
    geomlib_atlas_compute_stats(mesh, atlas);

    return GEOMLIB_MESH_SUCCESS;
}
