/* Internal smoothing of the reconstructed triangle mesh, before cleanup. */
#ifndef GEOMLIB_RECONSTRUCTION_SMOOTH_H
#define GEOMLIB_RECONSTRUCTION_SMOOTH_H

#include "geomlib/geomlib_topology.h"
#include <stdlib.h>
#include <string.h>

static size_t reconstruction_next(size_t corner)
{
    return corner % 3 == 2 ? corner - 2 : corner + 1;
}

/* A movable vertex has exactly one closed, consistently oriented fan. */
static bool reconstruction_fan(const uint32_t *indices, const size_t *next, size_t first)
{
    size_t count = 0, current = first;
    for (size_t c = first; c != SIZE_MAX; c = next[c]) ++count;
    if (count < 3) return false;
    for (size_t i = 0; i < count; ++i) {
        uint32_t end = indices[reconstruction_next(reconstruction_next(current))];
        size_t match = SIZE_MAX;
        for (size_t c = first; c != SIZE_MAX; c = next[c]) {
            if (indices[reconstruction_next(c)] != end) continue;
            if (match != SIZE_MAX) return false;
            match = c;
        }
        if (match == SIZE_MAX) return false;
        current = match;
        if (current == first) return i + 1 == count;
    }
    return false;
}

static geomlib_vec3 reconstruction_area(const geomlib_vec3 *v, const uint32_t *f)
{
    return geomlib_vec3_cross(geomlib_vec3_sub(v[f[1]], v[f[0]]), geomlib_vec3_sub(v[f[2]], v[f[0]]));
}

static void reject_inversions(const geomlib_trimesh *mesh, geomlib_vec3 *proposal,
                              const geomlib_vec3 *v, const geomlib_vec3 *original)
{
    const uint32_t *indices = mesh->indices;
    size_t corners = mesh->triangle_count * 3;
    /* Rejecting one move can invalidate a neighboring triangle. Recheck
     * until every face passes with the actual simultaneous moves. */
    bool changed;
    do {
        changed = false;
        for (size_t c = 0; c < corners; c += 3) {
            const uint32_t *f = indices + c;
            geomlib_vec3 area = reconstruction_area(proposal, f);
            if (geomlib_vec3_dot(area, reconstruction_area(v, f)) > 0 &&
                geomlib_vec3_dot(area, reconstruction_area(original, f)) > 0) continue;
            for (int j = 0; j < 3; ++j) {
                uint32_t i = f[j];
                if (memcmp(&proposal[i], &v[i], sizeof(*v))) {
                    proposal[i] = v[i];
                    changed = true;
                }
            }
        }
    } while (changed);
}

static int smooth_reconstruction(geomlib_trimesh *mesh, float cell, int passes)
{
    size_t n = mesh->vertex_count;
    if (!passes || !n || !mesh->triangle_count) return GEOMLIB_MESH_SUCCESS;
    if (n > SIZE_MAX / sizeof(geomlib_vec3) || mesh->triangle_count > SIZE_MAX / 3 / sizeof(size_t))
        return GEOMLIB_MESH_ERROR_MEMORY;
    size_t corners = mesh->triangle_count * 3;
    size_t *first = (size_t *)malloc(n * sizeof(size_t));
    size_t *next = (size_t *)malloc(corners * sizeof(size_t));
    geomlib_vec3 *original = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
    geomlib_vec3 *proposal = (geomlib_vec3 *)malloc(n * sizeof(geomlib_vec3));
    geomlib_vec3 *v = mesh->vertices;
    const uint32_t *indices = mesh->indices;
    float limit = 0.5f * cell;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!first || !next || !original || !proposal) goto done;
    memcpy(original, v, n * sizeof(*v));
    for (size_t i = 0; i < n; ++i) first[i] = SIZE_MAX;
    for (size_t c = 0; c < corners; ++c) {
        next[c] = first[indices[c]];
        first[indices[c]] = c;
    }
    for (size_t i = 0; i < n; ++i)
        if (!reconstruction_fan(indices, next, first[i])) first[i] = SIZE_MAX;

    for (int pass = 0; pass < passes; ++pass) {
        /* Repeated averaging can shrink a small disconnected detail below
         * the subsequent cleanup threshold. Limit these islands to one pass. */
        if (pass == 1) {
            geomlib_component_info parts = geomlib_find_connected_components(mesh);
            if (!parts.vertex_labels || !parts.component_vertex_counts) {
                geomlib_component_info_free(&parts);
                goto done;
            }
            for (size_t i = 0; i < n; ++i) {
                uint32_t part = parts.vertex_labels[i];
                if (part < parts.component_count && parts.component_vertex_counts[part] < 64)
                    first[i] = SIZE_MAX;
            }
            geomlib_component_info_free(&parts);
        }
        for (size_t i = 0; i < n; ++i) {
            proposal[i] = v[i];
            if (first[i] == SIZE_MAX) continue;
            geomlib_vec3 sum = geomlib_vec3_create(0, 0, 0), normal = sum;
            size_t degree = 0;
            for (size_t c = first[i]; c != SIZE_MAX; c = next[c]) {
                sum = geomlib_vec3_add(sum, geomlib_vec3_sub(v[indices[reconstruction_next(c)]], v[i]));
                normal = geomlib_vec3_add(normal, reconstruction_area(v, indices + (c - c % 3)));
                ++degree;
            }
            if (!(geomlib_vec3_length_squared(normal) > 0)) continue;
            normal = geomlib_vec3_normalize(normal);
            geomlib_vec3 mean = geomlib_vec3_div(sum, (float)degree);
            /* Relax halfway in the tangent plane and a quarter along the normal. */
            geomlib_vec3 step = geomlib_vec3_sub(geomlib_vec3_mul(mean, 0.5f),
                geomlib_vec3_mul(normal, 0.25f * geomlib_vec3_dot(mean, normal)));
            geomlib_vec3 delta = geomlib_vec3_add(geomlib_vec3_sub(v[i], original[i]), step);
            float length = geomlib_vec3_length(delta);
            if (length > limit) delta = geomlib_vec3_mul(delta, limit / length);
            geomlib_vec3 candidate = geomlib_vec3_add(original[i], delta);
            if (geomlib_vec3_length(geomlib_vec3_sub(candidate, original[i])) <= limit)
                proposal[i] = candidate;
        }
        reject_inversions(mesh, proposal, v, original);
        memcpy(v, proposal, n * sizeof(*v));
    }
    /* Restore vertices where nearby sheets touched. Undoing a move can
     * affect adjacent faces, so validate the resulting geometry again. */
    for (int retry = 0; retry < 8; ++retry) {
        geomlib_self_intersection hits = geomlib_detect_self_intersections(mesh);
        bool crossed = hits.pair_count != 0;
        for (size_t k = 0; k < hits.pair_count; ++k) {
            for (int j = 0; j < 3; ++j) {
                size_t a = indices[3 * (size_t)hits.pairs[k].face0 + j];
                size_t b = indices[3 * (size_t)hits.pairs[k].face1 + j];
                v[a] = original[a];
                v[b] = original[b];
            }
        }
        geomlib_self_intersection_free(&hits);
        if (!crossed) break;
        reject_inversions(mesh, v, original, original);
        if (retry == 7) memcpy(v, original, n * sizeof(*v));
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(first);
    free(next);
    free(original);
    free(proposal);
    return rc;
}

#endif
