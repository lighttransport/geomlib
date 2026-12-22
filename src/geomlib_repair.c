/*
 * geomlib - Robust topology repair (see geomlib_repair.h)
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_repair.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib/geomlib_healing.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct { uint32_t a, b; } edge_key;

static int cmp_edge_key(const void *pa, const void *pb)
{
    const edge_key *x = (const edge_key *)pa;
    const edge_key *y = (const edge_key *)pb;
    if (x->a < y->a) return -1;
    if (x->a > y->a) return 1;
    if (x->b < y->b) return -1;
    if (x->b > y->b) return 1;
    return 0;
}

int geomlib_repair_nonmanifold_edges(geomlib_trimesh *mesh, size_t *detached_out)
{
    size_t detached = 0;
    size_t *counts;
    edge_key *keys;
    size_t t, k, pass;

    if (!mesh || !mesh->indices) return GEOMLIB_MESH_ERROR_INVALID;
    counts = (size_t *)calloc(mesh->triangle_count, sizeof(size_t));
    keys = (edge_key *)malloc(3 * mesh->triangle_count * sizeof(edge_key));
    if (!counts || !keys) {
        free(counts); free(keys);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    for (pass = 0; pass < mesh->triangle_count; ++pass) {
        size_t ne = 0;
        int found = 0;
        memset(counts, 0, mesh->triangle_count * sizeof(size_t));
        for (t = 0; t < mesh->triangle_count; ++t) {
            uint32_t v[3] = { mesh->indices[t*3], mesh->indices[t*3+1], mesh->indices[t*3+2] };
            for (k = 0; k < 3; ++k) {
                keys[ne].a = v[k] < v[(k+1)%3] ? v[k] : v[(k+1)%3];
                keys[ne].b = v[k] < v[(k+1)%3] ? v[(k+1)%3] : v[k];
                ++ne;
            }
        }
        qsort(keys, ne, sizeof(edge_key), cmp_edge_key);
        for (t = 0; t < ne;) {
            size_t j = t + 1;
            while (j < ne && cmp_edge_key(&keys[t], &keys[j]) == 0) ++j;
            if (j - t > 2) { found = 1; break; }
            t = j;
        }
        if (!found) break;

        /* keys[t] is the over-used edge. Detach the last triangle incident to
         * it by duplicating all three of its vertices. */
        {
            uint32_t a = keys[t].a, b = keys[t].b;
            size_t victim = (size_t)-1;
            for (k = 0; k < mesh->triangle_count; ++k) {
                uint32_t v0 = mesh->indices[k*3], v1 = mesh->indices[k*3+1],
                         v2 = mesh->indices[k*3+2];
                if ((v0 == a && v1 == b) || (v0 == b && v1 == a) ||
                    (v1 == a && v2 == b) || (v1 == b && v2 == a) ||
                    (v2 == a && v0 == b) || (v2 == b && v0 == a)) {
                    victim = k;
                }
            }
            if (victim == (size_t)-1) break;
            {
                uint32_t old[3] = { mesh->indices[victim*3], mesh->indices[victim*3+1],
                                    mesh->indices[victim*3+2] };
                uint32_t fresh[3];
                for (k = 0; k < 3; ++k) {
                    fresh[k] = (uint32_t)mesh->vertex_count;
                    geomlib_trimesh_add_vertex(mesh, mesh->vertices[old[k]], NULL, NULL);
                }
                for (k = 0; k < 3; ++k) mesh->indices[victim*3+k] = fresh[k];
            }
            ++detached;
        }
    }

    free(counts); free(keys);
    /* Detaching triangles can leave vertices with disconnected fans. */
    if (detached > 0) geomlib_split_nonmanifold_vertices(mesh);
    if (detached_out) *detached_out = detached;
    return GEOMLIB_MESH_SUCCESS;
}

static uint32_t hash_words(const uint64_t *w, size_t n)
{
    uint64_t h = 0x9e3779b97f4a7c15u;
    size_t i;
    for (i = 0; i < n; ++i) {
        h = (h ^ w[i]) * 0xff51afd7ed558ccdu;
        h ^= h >> 32;
    }
    return (uint32_t)h;
}

/* Hash bucket of the grid cell at offset (dx, dy, dz) from that of p. */
static uint32_t weld_bucket(geomlib_vec3 p, double cell, int dx, int dy, int dz, uint32_t mask)
{
    double c[3];
    uint64_t w[3];
    /* Adding zero turns -0 into +0. */
    c[0] = floor(p.x / cell) + dx + 0.0;
    c[1] = floor(p.y / cell) + dy + 0.0;
    c[2] = floor(p.z / cell) + dz + 0.0;
    memcpy(w, c, sizeof(w));
    return hash_words(w, 3) & mask;
}

/* Smallest power of two that is at least n (n < 2^31). */
static uint32_t table_size(size_t n)
{
    uint32_t size = 16;
    while (size < n) size *= 2;
    return size;
}

/* Map each point to the first unique vertex within eps, or make it a new one.
 * Unique vertices are more than eps apart, so a grid cell holds only a few. */
static int weld_points(const geomlib_vec3 *points, size_t count, float eps, uint32_t *map,
                       uint32_t *representative, size_t *unique)
{
    float eps2 = eps * eps;
    /* Slightly larger than eps, and where eps * eps underflows still large
     * enough for every pair whose computed distance is zero. */
    double cell = fmax(1.01 * fabs((double)eps), 1e-18);
    uint32_t mask = table_size(count) - 1, *head, *next;
    size_t i, vcount = 0;
    int grid = isfinite(eps2) != 0;

    head = (uint32_t *)malloc(((size_t)mask + 1) * sizeof(uint32_t));
    next = (uint32_t *)malloc((count ? count : 1) * sizeof(uint32_t));
    if (!head || !next) {
        free(head); free(next);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    memset(head, 0xff, ((size_t)mask + 1) * sizeof(uint32_t));
    for (i = 0; i < count; ++i) {
        geomlib_vec3 p = points[i];
        int finite = isfinite(p.x) && isfinite(p.y) && isfinite(p.z);
        uint32_t best = UINT32_MAX, j;
        int k;
        if (!grid) {
            /* eps is out of range: nearly everything merges or nothing does. */
            for (j = 0; j < vcount && best == UINT32_MAX; ++j) {
                geomlib_vec3 d = geomlib_vec3_sub(p, points[representative[j]]);
                if (geomlib_vec3_dot(d, d) <= eps2) best = j;
            }
        }
        for (k = 0; grid && finite && k < 27; ++k)
            for (j = head[weld_bucket(p, cell, k % 3 - 1, k / 3 % 3 - 1, k / 9 - 1, mask)];
                 j != UINT32_MAX; j = next[j]) {
                geomlib_vec3 d;
                if (j >= best) continue;
                d = geomlib_vec3_sub(p, points[representative[j]]);
                if (geomlib_vec3_dot(d, d) <= eps2) best = j;
            }
        if (best == UINT32_MAX) {
            best = (uint32_t)vcount;
            representative[vcount++] = (uint32_t)i;
            if (grid && finite) {
                uint32_t b = weld_bucket(p, cell, 0, 0, 0, mask);
                next[best] = head[b];
                head[b] = best;
            }
        }
        map[i] = best;
    }
    free(head); free(next);
    *unique = vcount;
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_soup_to_mesh(const geomlib_vec3 *points, size_t point_count,
                         const uint32_t *indices, size_t index_count,
                         float weld_eps, geomlib_trimesh *out)
{
    uint32_t *map, *representative;
    geomlib_trimesh mesh;
    size_t i, vcount = 0;

    if (!points || !indices || !out || (index_count % 3) != 0 ||
        point_count > INT32_MAX || index_count / 3 > INT32_MAX)
        return GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < index_count; ++i)
        if (indices[i] >= point_count) return GEOMLIB_MESH_ERROR_INVALID;
    map = (uint32_t *)malloc((point_count ? point_count : 1) * sizeof(uint32_t));
    representative = (uint32_t *)malloc((point_count ? point_count : 1) * sizeof(uint32_t));
    if (!map || !representative ||
        weld_points(points, point_count, weld_eps, map, representative, &vcount) !=
            GEOMLIB_MESH_SUCCESS) {
        free(map); free(representative);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    if (geomlib_trimesh_init(&mesh, vcount, index_count / 3) != GEOMLIB_MESH_SUCCESS) {
        free(map); free(representative);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < vcount; ++i)
        geomlib_trimesh_add_vertex(&mesh, points[representative[i]], NULL, NULL);
    {
        /* Skip duplicate faces regardless of winding (hashed sorted triple). */
        size_t face_count = index_count / 3, nfaces = 0;
        uint32_t mask = table_size(face_count) - 1;
        uint32_t *head = (uint32_t *)malloc(((size_t)mask + 1) * sizeof(uint32_t));
        uint32_t *next = (uint32_t *)malloc((face_count ? face_count : 1) * sizeof(uint32_t));
        uint32_t (*faces)[3] =
            (uint32_t (*)[3])malloc((face_count ? face_count : 1) * sizeof(*faces));
        if (!head || !next || !faces) {
            free(head); free(next); free(faces);
            geomlib_trimesh_free(&mesh);
            free(map); free(representative);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        memset(head, 0xff, ((size_t)mask + 1) * sizeof(uint32_t));
        for (i = 0; i + 2 < index_count; i += 3) {
            uint32_t a = map[indices[i]], b = map[indices[i+1]], c = map[indices[i+2]];
            uint32_t lo = a, mid = b, hi = c, tmp, j, bucket;
            uint64_t w[3];
            if (a == b || b == c || a == c) continue;
            if (lo > mid) { tmp = lo; lo = mid; mid = tmp; }
            if (mid > hi) { tmp = mid; mid = hi; hi = tmp; }
            if (lo > mid) { tmp = lo; lo = mid; mid = tmp; }
            w[0] = lo; w[1] = mid; w[2] = hi;
            bucket = hash_words(w, 3) & mask;
            for (j = head[bucket]; j != UINT32_MAX; j = next[j])
                if (faces[j][0] == lo && faces[j][1] == mid && faces[j][2] == hi) break;
            if (j != UINT32_MAX) continue;
            faces[nfaces][0] = lo; faces[nfaces][1] = mid; faces[nfaces][2] = hi;
            next[nfaces] = head[bucket];
            head[bucket] = (uint32_t)nfaces++;
            geomlib_trimesh_add_triangle(&mesh, a, b, c);
        }
        free(head); free(next); free(faces);
    }
    free(map);
    free(representative);

    geomlib_remove_duplicate_faces(&mesh);
    geomlib_orient_consistently(&mesh);
    geomlib_remove_isolated_vertices(&mesh);
    *out = mesh;
    return GEOMLIB_MESH_SUCCESS;
}
