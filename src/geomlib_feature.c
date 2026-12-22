/*
 * geomlib - Feature Detection Implementation
 */

#include "geomlib/geomlib_feature.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

static float deg_to_rad(float deg) {
    return deg * (float)M_PI / 180.0f;
}

static float rad_to_deg(float rad) {
    return rad * 180.0f / (float)M_PI;
}

/* ============================================================================
 * Parameters
 * ============================================================================ */

geomlib_feature_params geomlib_feature_params_default(void) {
    geomlib_feature_params params;
    params.sharp_angle_threshold = 30.0f;       /* 30 degrees */
    params.detect_ridges_valleys = false;
    params.curvature_threshold = 0.1f;
    params.detect_corners = true;
    params.min_corner_edges = 3;
    params.mark_boundaries = true;
    params.min_edge_length = 0.0f;              /* No filtering */
    return params;
}

/* ============================================================================
 * Dihedral Angle Computation
 * ============================================================================ */

float geomlib_compute_dihedral_angle(
    const geomlib_trimesh *mesh,
    uint32_t v0,
    uint32_t v1,
    uint32_t face0,
    uint32_t face1
) {
    (void)v0;
    (void)v1;
    if (face1 == UINT32_MAX) {
        return 180.0f;  /* Boundary edge */
    }

    /* Compute face normals */
    geomlib_vec3 t0_v0 = mesh->vertices[mesh->indices[face0 * 3 + 0]];
    geomlib_vec3 t0_v1 = mesh->vertices[mesh->indices[face0 * 3 + 1]];
    geomlib_vec3 t0_v2 = mesh->vertices[mesh->indices[face0 * 3 + 2]];

    geomlib_vec3 e0_0 = geomlib_vec3_sub(t0_v1, t0_v0);
    geomlib_vec3 e0_1 = geomlib_vec3_sub(t0_v2, t0_v0);
    geomlib_vec3 n0 = geomlib_vec3_normalize(geomlib_vec3_cross(e0_0, e0_1));

    geomlib_vec3 t1_v0 = mesh->vertices[mesh->indices[face1 * 3 + 0]];
    geomlib_vec3 t1_v1 = mesh->vertices[mesh->indices[face1 * 3 + 1]];
    geomlib_vec3 t1_v2 = mesh->vertices[mesh->indices[face1 * 3 + 2]];

    geomlib_vec3 e1_0 = geomlib_vec3_sub(t1_v1, t1_v0);
    geomlib_vec3 e1_1 = geomlib_vec3_sub(t1_v2, t1_v0);
    geomlib_vec3 n1 = geomlib_vec3_normalize(geomlib_vec3_cross(e1_0, e1_1));

    /* Dihedral angle is 180 - angle between normals */
    float dot = geomlib_vec3_dot(n0, n1);
    dot = fmaxf(-1.0f, fminf(1.0f, dot));  /* Clamp to [-1, 1] */

    float angle_rad = acosf(dot);
    float angle_deg = rad_to_deg(angle_rad);

    /* Unfolded faces meet at 180 degrees */
    return 180.0f - angle_deg;
}

/* ============================================================================
 * Sharp Edge Detection
 * ============================================================================ */

/* Angle in degrees between the normals of two faces: 0 where the surface is
 * flat, 90 on the edge of a box. A face without area has no normal and folds
 * nothing. Assumes the faces are wound consistently. */
static float fold_angle(const geomlib_trimesh *mesh, uint32_t v0, uint32_t v1,
                        uint32_t face0, uint32_t face1) {
    uint32_t faces[2] = {face0, face1};
    for (int i = 0; i < 2; i++) {
        geomlib_vec3 a, b, c;
        geomlib_trimesh_get_triangle_vertices(mesh, faces[i], &a, &b, &c);
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a));
        if (!(geomlib_vec3_length(n) > 0.0f)) return 0.0f;
    }
    return 180.0f - geomlib_compute_dihedral_angle(mesh, v0, v1, face0, face1);
}

bool geomlib_is_edge_sharp(
    const geomlib_trimesh *mesh,
    uint32_t v0,
    uint32_t v1,
    float angle_threshold_deg
) {
    /* Find faces adjacent to edge */
    uint32_t face0 = UINT32_MAX, face1 = UINT32_MAX;
    int found = 0;

    for (size_t i = 0; i < mesh->triangle_count && found < 2; i++) {
        uint32_t i0 = mesh->indices[i * 3 + 0];
        uint32_t i1 = mesh->indices[i * 3 + 1];
        uint32_t i2 = mesh->indices[i * 3 + 2];

        /* Check if edge (v0, v1) is in this triangle */
        bool has_edge = false;
        if ((i0 == v0 && i1 == v1) || (i1 == v0 && i0 == v1) ||
            (i1 == v0 && i2 == v1) || (i2 == v0 && i1 == v1) ||
            (i2 == v0 && i0 == v1) || (i0 == v0 && i2 == v1)) {
            has_edge = true;
        }

        if (has_edge) {
            if (face0 == UINT32_MAX) {
                face0 = (uint32_t)i;
            } else {
                face1 = (uint32_t)i;
            }
            found++;
        }
    }

    if (face0 == UINT32_MAX) {
        return false;  /* Edge not found */
    }

    if (face1 == UINT32_MAX) return true;  /* Boundary edge */
    return fold_angle(mesh, v0, v1, face0, face1) >= angle_threshold_deg;
}

geomlib_feature_edge* geomlib_detect_sharp_edges(
    const geomlib_trimesh *mesh,
    float angle_threshold_deg,
    size_t *edge_count
) {
    /* Build edge map */
    geomlib_edge_mesh edges = geomlib_build_edge_mesh(mesh);

    /* Allocate space for feature edges */
    geomlib_feature_edge *feature_edges = (geomlib_feature_edge*)malloc(
        edges.edge_count * sizeof(geomlib_feature_edge));
    size_t feature_count = 0;

    /* Check each edge */
    for (size_t i = 0; i < edges.edge_count; i++) {
        uint32_t v0 = edges.edges[i].v0;
        uint32_t v1 = edges.edges[i].v1;
        uint32_t face0 = edges.edges[i].face0;
        uint32_t face1 = edges.edges[i].face1;

        /* A boundary edge has no dihedral angle. Emit it as a BOUNDARY feature
         * (never as SHARP), so callers that use this list for feature-aware
         * placement (e.g. the SDF extractor) still see boundary edges. */
        if (face1 == UINT32_MAX) {
            feature_edges[feature_count].v0 = v0;
            feature_edges[feature_count].v1 = v1;
            feature_edges[feature_count].type = GEOMLIB_FEATURE_BOUNDARY;
            feature_edges[feature_count].sharpness = 180.0f;
            feature_edges[feature_count].face0 = face0;
            feature_edges[feature_count].face1 = face1;
            feature_count++;
            continue;
        }

        float fold = fold_angle(mesh, v0, v1, face0, face1);

        if (fold >= angle_threshold_deg) {
            feature_edges[feature_count].v0 = v0;
            feature_edges[feature_count].v1 = v1;
            feature_edges[feature_count].type = GEOMLIB_FEATURE_SHARP_EDGE;
            feature_edges[feature_count].sharpness = fold;
            feature_edges[feature_count].face0 = face0;
            feature_edges[feature_count].face1 = face1;
            feature_count++;
        }
    }

    geomlib_edge_mesh_free(&edges);

    *edge_count = feature_count;
    return feature_edges;
}

/* ============================================================================
 * Boundary Feature Detection
 * ============================================================================ */

geomlib_feature_edge* geomlib_mark_boundary_features(
    const geomlib_trimesh *mesh,
    size_t *edge_count
) {
    geomlib_edge_mesh edges = geomlib_build_edge_mesh(mesh);

    /* Count boundary edges */
    size_t boundary_count = 0;
    for (size_t i = 0; i < edges.edge_count; i++) {
        if (edges.edges[i].face1 == UINT32_MAX) {
            boundary_count++;
        }
    }

    /* Allocate and fill boundary features */
    geomlib_feature_edge *boundary_edges = (geomlib_feature_edge*)malloc(
        boundary_count * sizeof(geomlib_feature_edge));

    size_t idx = 0;
    for (size_t i = 0; i < edges.edge_count; i++) {
        if (edges.edges[i].face1 == UINT32_MAX) {
            boundary_edges[idx].v0 = edges.edges[i].v0;
            boundary_edges[idx].v1 = edges.edges[i].v1;
            boundary_edges[idx].type = GEOMLIB_FEATURE_BOUNDARY;
            boundary_edges[idx].sharpness = 180.0f;
            boundary_edges[idx].face0 = edges.edges[i].face0;
            boundary_edges[idx].face1 = UINT32_MAX;
            idx++;
        }
    }

    geomlib_edge_mesh_free(&edges);

    *edge_count = boundary_count;
    return boundary_edges;
}

/* ============================================================================
 * Ridge and Valley Detection
 * ============================================================================ */

bool geomlib_is_ridge(
    const geomlib_trimesh *mesh,
    const geomlib_mesh_curvature *curvature,
    uint32_t v0,
    uint32_t v1,
    float threshold
) {
    (void)mesh;
    /* Average max principal curvature at edge endpoints */
    float k0 = curvature->curvatures[v0].principal_max;
    float k1 = curvature->curvatures[v1].principal_max;
    float avg_k = (k0 + k1) * 0.5f;

    return avg_k > threshold;
}

bool geomlib_is_valley(
    const geomlib_trimesh *mesh,
    const geomlib_mesh_curvature *curvature,
    uint32_t v0,
    uint32_t v1,
    float threshold
) {
    (void)mesh;
    /* Average min principal curvature at edge endpoints */
    float k0 = curvature->curvatures[v0].principal_min;
    float k1 = curvature->curvatures[v1].principal_min;
    float avg_k = (k0 + k1) * 0.5f;

    return avg_k < -threshold;
}

geomlib_feature_edge* geomlib_detect_ridges_valleys(
    const geomlib_trimesh *mesh,
    const geomlib_mesh_curvature *curvature,
    float threshold,
    size_t *edge_count
) {
    geomlib_edge_mesh edges = geomlib_build_edge_mesh(mesh);

    geomlib_feature_edge *feature_edges = (geomlib_feature_edge*)malloc(
        edges.edge_count * sizeof(geomlib_feature_edge));
    size_t feature_count = 0;

    for (size_t i = 0; i < edges.edge_count; i++) {
        uint32_t v0 = edges.edges[i].v0;
        uint32_t v1 = edges.edges[i].v1;

        if (geomlib_is_ridge(mesh, curvature, v0, v1, threshold)) {
            feature_edges[feature_count].v0 = v0;
            feature_edges[feature_count].v1 = v1;
            feature_edges[feature_count].type = GEOMLIB_FEATURE_RIDGE;
            feature_edges[feature_count].sharpness =
                (curvature->curvatures[v0].principal_max + curvature->curvatures[v1].principal_max) * 0.5f;
            feature_edges[feature_count].face0 = edges.edges[i].face0;
            feature_edges[feature_count].face1 = edges.edges[i].face1;
            feature_count++;
        } else if (geomlib_is_valley(mesh, curvature, v0, v1, threshold)) {
            feature_edges[feature_count].v0 = v0;
            feature_edges[feature_count].v1 = v1;
            feature_edges[feature_count].type = GEOMLIB_FEATURE_VALLEY;
            feature_edges[feature_count].sharpness =
                fabsf((curvature->curvatures[v0].principal_min + curvature->curvatures[v1].principal_min) * 0.5f);
            feature_edges[feature_count].face0 = edges.edges[i].face0;
            feature_edges[feature_count].face1 = edges.edges[i].face1;
            feature_count++;
        }
    }

    geomlib_edge_mesh_free(&edges);

    *edge_count = feature_count;
    return feature_edges;
}

/* ============================================================================
 * Corner Detection
 * ============================================================================ */

uint32_t geomlib_count_feature_edges_at_vertex(
    const geomlib_feature_edge *edges,
    size_t edge_count,
    uint32_t vertex_index
) {
    uint32_t count = 0;
    for (size_t i = 0; i < edge_count; i++) {
        if (edges[i].v0 == vertex_index || edges[i].v1 == vertex_index) {
            count++;
        }
    }
    return count;
}

void geomlib_get_feature_edges_at_vertex(
    const geomlib_feature_edge *edges,
    size_t edge_count,
    uint32_t vertex_index,
    geomlib_feature_edge **vertex_edges,
    size_t *vertex_edge_count
) {
    uint32_t count = geomlib_count_feature_edges_at_vertex(edges, edge_count, vertex_index);

    *vertex_edges = (geomlib_feature_edge*)malloc(count * sizeof(geomlib_feature_edge));
    *vertex_edge_count = count;

    size_t idx = 0;
    for (size_t i = 0; i < edge_count; i++) {
        if (edges[i].v0 == vertex_index || edges[i].v1 == vertex_index) {
            (*vertex_edges)[idx++] = edges[i];
        }
    }
}

bool geomlib_is_corner(
    const geomlib_feature_edge *feature_edges,
    size_t edge_count,
    uint32_t vertex_index,
    uint32_t min_edges
) {
    uint32_t count = geomlib_count_feature_edges_at_vertex(
        feature_edges, edge_count, vertex_index);
    return count >= min_edges;
}

geomlib_feature_vertex* geomlib_detect_corners(
    const geomlib_trimesh *mesh,
    const geomlib_feature_edge *feature_edges,
    size_t edge_count,
    uint32_t min_edges,
    size_t *corner_count
) {
    /* Find unique vertices in feature edges */
    bool *is_feature_vertex = (bool*)calloc(mesh->vertex_count, sizeof(bool));
    uint32_t *edge_counts = (uint32_t*)calloc(mesh->vertex_count, sizeof(uint32_t));

    for (size_t i = 0; i < edge_count; i++) {
        is_feature_vertex[feature_edges[i].v0] = true;
        is_feature_vertex[feature_edges[i].v1] = true;
        edge_counts[feature_edges[i].v0]++;
        edge_counts[feature_edges[i].v1]++;
    }

    /* Count corners */
    size_t count = 0;
    for (size_t i = 0; i < mesh->vertex_count; i++) {
        if (is_feature_vertex[i] && edge_counts[i] >= min_edges) {
            count++;
        }
    }

    /* Allocate and fill corners */
    geomlib_feature_vertex *corners = (geomlib_feature_vertex*)malloc(
        count * sizeof(geomlib_feature_vertex));

    size_t idx = 0;
    for (size_t i = 0; i < mesh->vertex_count; i++) {
        if (is_feature_vertex[i] && edge_counts[i] >= min_edges) {
            corners[idx].vertex_index = (uint32_t)i;
            corners[idx].type = GEOMLIB_FEATURE_CORNER;
            corners[idx].edge_count = edge_counts[i];

            /* Find max sharpness */
            float max_sharp = 0.0f;
            for (size_t j = 0; j < edge_count; j++) {
                if (feature_edges[j].v0 == i || feature_edges[j].v1 == i) {
                    if (feature_edges[j].sharpness > max_sharp) {
                        max_sharp = feature_edges[j].sharpness;
                    }
                }
            }
            corners[idx].sharpness = max_sharp;
            idx++;
        }
    }

    free(is_feature_vertex);
    free(edge_counts);

    *corner_count = count;
    return corners;
}

/* ============================================================================
 * Feature Curve Extraction
 * ============================================================================ */

int geomlib_trace_feature_curve(
    const geomlib_feature_edge *edges,
    size_t edge_count,
    uint32_t start_vertex,
    bool *visited_edges,
    uint32_t *curve,
    size_t *curve_length
) {
    size_t length = 0;
    uint32_t current = start_vertex;
    curve[length++] = current;

    bool found = true;
    while (found) {
        found = false;

        /* Find unvisited edge connected to current vertex */
        for (size_t i = 0; i < edge_count; i++) {
            if (visited_edges[i]) continue;

            uint32_t next = UINT32_MAX;
            if (edges[i].v0 == current) {
                next = edges[i].v1;
            } else if (edges[i].v1 == current) {
                next = edges[i].v0;
            }

            if (next != UINT32_MAX) {
                visited_edges[i] = true;
                curve[length++] = next;
                current = next;
                found = true;
                break;
            }
        }
    }

    *curve_length = length;
    return GEOMLIB_MESH_SUCCESS;
}

static int compare_feature_vertex(const void *a, const void *b) {
    uint32_t left = *(const uint32_t*)a, right = *(const uint32_t*)b;
    return (left > right) - (left < right);
}

static bool append_feature_curve(const geomlib_feature_edge *edges, const size_t *offsets,
                                 const size_t *incident, bool *visited, uint32_t start,
                                 size_t edge, uint32_t *path, uint32_t **curves,
                                 size_t *lengths, size_t *curve_count) {
    uint32_t vertex = start;
    size_t length = 0;
    path[length++] = vertex;
    do {
        visited[edge] = true;
        vertex = edges[edge].v0 == vertex ? edges[edge].v1 : edges[edge].v0;
        path[length++] = vertex;
        size_t at = offsets[vertex];
        if (vertex == start || offsets[vertex + 1] - at != 2) break;
        edge = visited[incident[at]] ? incident[at + 1] : incident[at];
    } while (!visited[edge]);

    uint32_t *curve = (uint32_t*)malloc(length * sizeof(uint32_t));
    if (!curve) return false;
    memcpy(curve, path, length * sizeof(uint32_t));
    curves[*curve_count] = curve;
    lengths[(*curve_count)++] = length;
    return true;
}

int geomlib_extract_feature_curves(
    const geomlib_feature_edge *edges,
    size_t edge_count,
    uint32_t ***curves,
    size_t **curve_lengths,
    size_t *curve_count
) {
    if (!curves || !curve_lengths || !curve_count) return GEOMLIB_MESH_ERROR_INVALID;
    *curves = NULL;
    *curve_lengths = NULL;
    *curve_count = 0;
    if (!edge_count) return GEOMLIB_MESH_SUCCESS;
    if (!edges || edge_count > UINT32_MAX / 2 ||
        edge_count > SIZE_MAX / sizeof(geomlib_feature_edge) ||
        edge_count > SIZE_MAX / (2 * sizeof(size_t)))
        return GEOMLIB_MESH_ERROR_INVALID;

    /* Compact IDs keep storage proportional to the graph even for sparse mesh indices. */
    geomlib_feature_edge *compact = (geomlib_feature_edge*)malloc(edge_count * sizeof(*compact));
    uint32_t *vertices = (uint32_t*)malloc(edge_count * 2 * sizeof(uint32_t));
    size_t *offsets = NULL, *cursor = NULL;
    size_t *incident = (size_t*)malloc(edge_count * 2 * sizeof(size_t));
    bool *visited = (bool*)calloc(edge_count, sizeof(bool));
    uint32_t *path = (uint32_t*)malloc((edge_count + 1) * sizeof(uint32_t));
    uint32_t **output = (uint32_t**)malloc(edge_count * sizeof(*output));
    size_t *lengths = (size_t*)malloc(edge_count * sizeof(size_t));
    size_t count = 0;
    int result = GEOMLIB_MESH_ERROR_MEMORY;
    if (!compact || !vertices || !incident || !visited || !path || !output || !lengths) goto finish;

    for (size_t i = 0; i < edge_count; i++) {
        vertices[2 * i] = edges[i].v0;
        vertices[2 * i + 1] = edges[i].v1;
    }
    qsort(vertices, edge_count * 2, sizeof(uint32_t), compare_feature_vertex);
    size_t vertex_count = 0;
    for (size_t i = 0; i < edge_count * 2; i++) {
        if (!vertex_count || vertices[vertex_count - 1] != vertices[i])
            vertices[vertex_count++] = vertices[i];
    }
    offsets = (size_t*)calloc(vertex_count + 1, sizeof(size_t));
    cursor = (size_t*)malloc(vertex_count * sizeof(size_t));
    if (!offsets || !cursor) goto finish;
    for (size_t i = 0; i < edge_count; i++) {
        const uint32_t *a = (const uint32_t*)bsearch(&edges[i].v0, vertices, vertex_count,
                                                    sizeof(uint32_t), compare_feature_vertex);
        const uint32_t *b = (const uint32_t*)bsearch(&edges[i].v1, vertices, vertex_count,
                                                    sizeof(uint32_t), compare_feature_vertex);
        compact[i].v0 = (uint32_t)(a - vertices);
        compact[i].v1 = (uint32_t)(b - vertices);
        offsets[compact[i].v0 + 1]++;
        offsets[compact[i].v1 + 1]++;
    }
    for (size_t i = 0; i < vertex_count; i++) {
        offsets[i + 1] += offsets[i];
        cursor[i] = offsets[i];
    }
    for (size_t i = 0; i < edge_count; i++) {
        incident[cursor[compact[i].v0]++] = i;
        incident[cursor[compact[i].v1]++] = i;
    }

    for (size_t v = 0; v < vertex_count; v++) {
        if (offsets[v + 1] - offsets[v] == 2) continue;
        for (size_t i = offsets[v]; i < offsets[v + 1]; i++) {
            size_t edge = incident[i];
            if (!visited[edge] && !append_feature_curve(compact, offsets, incident, visited,
                (uint32_t)v, edge, path, output, lengths, &count)) goto finish;
        }
    }
    for (size_t i = 0; i < edge_count; i++) {
        if (!visited[i] && !append_feature_curve(compact, offsets, incident, visited,
            compact[i].v0, i, path, output, lengths, &count)) goto finish;
    }

    for (size_t i = 0; i < count; i++) {
        for (size_t v = 0; v < lengths[i]; v++) output[i][v] = vertices[output[i][v]];
    }
    *curves = output;
    *curve_lengths = lengths;
    *curve_count = count;
    result = GEOMLIB_MESH_SUCCESS;

finish:
    if (result != GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < count; i++) free(output[i]);
        free(output);
        free(lengths);
    }
    free(compact);
    free(vertices);
    free(offsets);
    free(cursor);
    free(incident);
    free(visited);
    free(path);
    return result;
}

/* ============================================================================
 * Main Feature Detection
 * ============================================================================ */

static bool long_enough(const geomlib_trimesh *mesh, const geomlib_feature_edge *edge,
                        float min_length) {
    return !(min_length > 0.0f) || geomlib_vec3_length(geomlib_vec3_sub(
        mesh->vertices[edge->v0], mesh->vertices[edge->v1])) >= min_length;
}

static uint64_t feature_edge_key(const geomlib_feature_edge *edge) {
    uint32_t a = edge->v0 < edge->v1 ? edge->v0 : edge->v1;
    uint32_t b = edge->v0 < edge->v1 ? edge->v1 : edge->v0;
    return (uint64_t)a << 32 | b;
}

static int compare_edge_keys(const void *left, const void *right) {
    uint64_t a = *(const uint64_t*)left, b = *(const uint64_t*)right;
    return (a > b) - (a < b);
}

/* Add the interior ridges and valleys that are not in the list yet. Leaves the
 * list alone if memory runs out. */
static void append_ridges_valleys(const geomlib_trimesh *mesh, const geomlib_feature_params *params,
                                  geomlib_features *features) {
    geomlib_mesh_curvature curvature = geomlib_curvature_create(mesh->vertex_count);
    geomlib_feature_edge *found = NULL, *all = NULL;
    size_t count = 0, known = features->edge_count;
    uint64_t *keys = malloc((known ? known : 1) * sizeof(*keys));
    if (!keys || !curvature.curvatures ||
        geomlib_compute_curvature(mesh, &curvature) != GEOMLIB_MESH_SUCCESS) goto done;
    found = geomlib_detect_ridges_valleys(mesh, &curvature, params->curvature_threshold, &count);
    if (!found || !count) goto done;
    all = realloc(features->edges, (known + count) * sizeof(*all));
    if (!all) goto done;
    features->edges = all;
    for (size_t i = 0; i < known; i++) keys[i] = feature_edge_key(&all[i]);
    qsort(keys, known, sizeof(*keys), compare_edge_keys);
    for (size_t i = 0; i < count; i++) {
        uint64_t key = feature_edge_key(&found[i]);
        if (found[i].face1 == UINT32_MAX || !long_enough(mesh, &found[i], params->min_edge_length) ||
            (known && bsearch(&key, keys, known, sizeof(*keys), compare_edge_keys))) continue;
        all[features->edge_count++] = found[i];
    }
done:
    free(keys);
    free(found);
    geomlib_curvature_free(&curvature);
}

geomlib_features geomlib_detect_features(
    const geomlib_trimesh *mesh,
    const geomlib_feature_params *params
) {
    geomlib_features features;
    memset(&features, 0, sizeof(geomlib_features));

    /* Detect sharp edges */
    size_t sharp_count = 0;
    geomlib_feature_edge *sharp_edges = geomlib_detect_sharp_edges(
        mesh, params->sharp_angle_threshold, &sharp_count);

    /* geomlib_detect_sharp_edges() returns sharp interior edges plus boundary
     * edges typed BOUNDARY. When the caller did not ask to mark boundaries,
     * drop the BOUNDARY entries. This avoids the previous double-counting: the
     * old code merged in a second copy of every boundary edge from
     * geomlib_mark_boundary_features(). */
    size_t kept = 0;
    for (size_t i = 0; i < sharp_count; ++i) {
        if (!params->mark_boundaries &&
            sharp_edges[i].type == GEOMLIB_FEATURE_BOUNDARY) continue;
        if (!long_enough(mesh, &sharp_edges[i], params->min_edge_length)) continue;
        sharp_edges[kept++] = sharp_edges[i];
    }

    features.edges = sharp_edges;
    features.edge_count = kept;

    /* Detect corners if requested */
    if (params->detect_corners) {
        features.vertices = geomlib_detect_corners(
            mesh, features.edges, features.edge_count,
            params->min_corner_edges, &features.vertex_count);
    }

    if (params->detect_ridges_valleys) append_ridges_valleys(mesh, params, &features);

    /* Extract feature curves */
    geomlib_extract_feature_curves(
        features.edges, features.edge_count,
        &features.curves, &features.curve_lengths, &features.curve_count);

    return features;
}

void geomlib_features_free(geomlib_features *features) {
    free(features->edges);
    free(features->vertices);

    for (size_t i = 0; i < features->curve_count; i++) {
        free(features->curves[i]);
    }
    free(features->curves);
    free(features->curve_lengths);

    memset(features, 0, sizeof(geomlib_features));
}

/* ============================================================================
 * Planar Region Segmentation
 * ============================================================================ */

geomlib_regions geomlib_segment_planar_regions(
    const geomlib_trimesh *mesh,
    float angle_threshold_deg,
    float distance_threshold
) {
    geomlib_regions regions;
    memset(&regions, 0, sizeof(geomlib_regions));

    if (!mesh || !mesh->triangle_count || !mesh->vertices ||
        !isfinite(angle_threshold_deg) || !isfinite(distance_threshold) || distance_threshold < 0.0f)
        return regions;
    geomlib_face_adjacency adjacency = geomlib_build_face_adjacency(mesh);
    if (!adjacency.neighbors) return regions;

    size_t faces = mesh->triangle_count;
    regions.triangle_labels = (uint32_t*)malloc(faces * sizeof(uint32_t));
    regions.regions = (geomlib_planar_region*)calloc(faces, sizeof(geomlib_planar_region));
    geomlib_vec3 *triangle_normals = (geomlib_vec3*)malloc(faces * sizeof(geomlib_vec3));
    uint32_t *queue = (uint32_t*)malloc(faces * sizeof(uint32_t));
    if (!regions.triangle_labels || !regions.regions || !triangle_normals || !queue) goto error;

    for (size_t i = 0; i < faces; i++) {
        regions.triangle_labels[i] = UINT32_MAX;
        geomlib_vec3 a, b, c;
        geomlib_trimesh_get_triangle_vertices(mesh, i, &a, &b, &c);
        triangle_normals[i] = geomlib_vec3_normalize(
            geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a)));
    }
    float cos_threshold = cosf(deg_to_rad(angle_threshold_deg));

    /* Region growing algorithm */
    for (size_t seed = 0; seed < mesh->triangle_count; seed++) {
        if (regions.triangle_labels[seed] != UINT32_MAX) {
            continue;  /* Already assigned */
        }

        uint32_t region_id = (uint32_t)regions.region_count;
        size_t head = 0, end = 0;
        queue[end++] = (uint32_t)seed;
        regions.triangle_labels[seed] = region_id;
        geomlib_vec3 normal = triangle_normals[seed];
        geomlib_vec3 origin = mesh->vertices[mesh->indices[seed * 3]];

        while (head < end) {
            uint32_t current = queue[head++];
            for (int e = 0; e < 3; e++) {
                uint32_t neighbor = adjacency.neighbors[current * 3 + e];
                if (neighbor == UINT32_MAX || regions.triangle_labels[neighbor] != UINT32_MAX ||
                    geomlib_vec3_dot(normal, triangle_normals[neighbor]) < cos_threshold) continue;
                bool near_plane = true;
                for (int i = 0; i < 3; i++) {
                    geomlib_vec3 p = mesh->vertices[mesh->indices[neighbor * 3 + i]];
                    if (fabsf(geomlib_vec3_dot(geomlib_vec3_sub(p, origin), normal)) >
                        distance_threshold) {
                        near_plane = false;
                        break;
                    }
                }
                if (near_plane) {
                    regions.triangle_labels[neighbor] = region_id;
                    queue[end++] = neighbor;
                }
            }
        }

        geomlib_planar_region *region = &regions.regions[regions.region_count];
        region->triangles = (uint32_t*)malloc(end * sizeof(uint32_t));
        if (!region->triangles) goto error;
        memcpy(region->triangles, queue, end * sizeof(uint32_t));
        region->triangle_count = end;
        regions.region_count++;

        /* Compute plane: use average normal and centroid */
        geomlib_vec3 avg_normal = {0, 0, 0};
        geomlib_vec3 centroid = {0, 0, 0};
        float total_area = 0.0f;

        for (size_t i = 0; i < end; i++) {
            uint32_t tri_idx = queue[i];
            geomlib_vec3 v0 = mesh->vertices[mesh->indices[tri_idx * 3 + 0]];
            geomlib_vec3 v1 = mesh->vertices[mesh->indices[tri_idx * 3 + 1]];
            geomlib_vec3 v2 = mesh->vertices[mesh->indices[tri_idx * 3 + 2]];

            /* Compute triangle area */
            geomlib_vec3 e1 = geomlib_vec3_sub(v1, v0);
            geomlib_vec3 e2 = geomlib_vec3_sub(v2, v0);
            geomlib_vec3 cross = geomlib_vec3_cross(e1, e2);
            float area = geomlib_vec3_length(cross) * 0.5f;
            total_area += area;

            avg_normal = geomlib_vec3_add(avg_normal, geomlib_vec3_mul(triangle_normals[tri_idx], area));

            geomlib_vec3 tri_center = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(v0, v1), v2), 1.0f / 3.0f);
            centroid = geomlib_vec3_add(centroid, geomlib_vec3_mul(tri_center, area));
        }

        avg_normal = geomlib_vec3_normalize(avg_normal);
        centroid = total_area > 0.0f ? geomlib_vec3_mul(centroid, 1.0f / total_area) : origin;

        region->plane_normal = avg_normal;
        region->plane_origin = centroid;
        region->area = total_area;

        /* Compute planarity (measure of flatness) */
        float max_distance = 0.0f;
        for (size_t i = 0; i < end; i++) {
            uint32_t tri_idx = queue[i];
            for (int v = 0; v < 3; v++) {
                geomlib_vec3 vert = mesh->vertices[mesh->indices[tri_idx * 3 + v]];
                geomlib_vec3 diff = geomlib_vec3_sub(vert, centroid);
                float dist = fabsf(geomlib_vec3_dot(diff, avg_normal));
                if (dist > max_distance) {
                    max_distance = dist;
                }
            }
        }
        region->planarity = 1.0f / (1.0f + max_distance);

    }
    goto finish;

error:
    geomlib_regions_free(&regions);
    regions = (geomlib_regions){0};
finish:
    free(queue);
    free(triangle_normals);
    geomlib_face_adjacency_free(&adjacency);
    return regions;
}

void geomlib_regions_free(geomlib_regions *regions) {
    for (size_t i = 0; i < regions->region_count; i++) {
        free(regions->regions[i].triangles);
    }
    free(regions->regions);
    free(regions->triangle_labels);
    memset(regions, 0, sizeof(geomlib_regions));
}

/* ============================================================================
 * Feature Statistics
 * ============================================================================ */

geomlib_feature_stats geomlib_compute_feature_stats(
    const geomlib_features *features
) {
    geomlib_feature_stats stats;
    memset(&stats, 0, sizeof(geomlib_feature_stats));

    for (size_t i = 0; i < features->vertex_count; i++) {
        if (features->vertices[i].type == GEOMLIB_FEATURE_CORNER) stats.corner_count++;
    }

    float sum_sharpness = 0.0f;
    stats.max_sharpness = -FLT_MAX;
    stats.min_sharpness = FLT_MAX;

    for (size_t i = 0; i < features->edge_count; i++) {
        switch (features->edges[i].type) {
            case GEOMLIB_FEATURE_SHARP_EDGE:
                stats.sharp_edge_count++;
                break;
            case GEOMLIB_FEATURE_RIDGE:
                stats.ridge_count++;
                break;
            case GEOMLIB_FEATURE_VALLEY:
                stats.valley_count++;
                break;
            case GEOMLIB_FEATURE_BOUNDARY:
                stats.boundary_edge_count++;
                break;
            default:
                break;
        }

        sum_sharpness += features->edges[i].sharpness;
        if (features->edges[i].sharpness > stats.max_sharpness) {
            stats.max_sharpness = features->edges[i].sharpness;
        }
        if (features->edges[i].sharpness < stats.min_sharpness) {
            stats.min_sharpness = features->edges[i].sharpness;
        }
    }

    if (features->edge_count > 0) {
        stats.avg_sharpness = sum_sharpness / (float)features->edge_count;
    }

    return stats;
}
