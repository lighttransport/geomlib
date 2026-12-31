/*
 * geomlib - Internal whole-mesh split / collapse / flip sweeps, used by the
 * quad pairing pipeline's pre-remesh, by ACVD and by anisotropic remeshing.
 *
 * Not part of the public API. Unlike geomlib_refine_edges() and
 * geomlib_coarsen_edges(), which perform one operation per pass, every sweep
 * here applies an independent set of operations over the whole mesh.
 */

#ifndef GEOMLIB_PREMESH_H
#define GEOMLIB_PREMESH_H

#include "geomlib/geomlib_mesh.h"
#include "geomlib/geomlib_metric.h"

typedef struct geomlib_premesh_params {
    float target_edge_length;
    int iterations;          /* split / collapse / flip rounds */
    int preserve_boundary;   /* boundary vertices never move or disappear */
    float straight_cos;      /* minimum cosine for removing a crease vertex */
    float feature_angle;     /* crease dihedral in degrees; <= 0 disables */
    size_t max_triangles;    /* fail with ERROR_MEMORY instead of exceeding */
} geomlib_premesh_params;

/* Remesh in place toward edges in [4/5, 4/3] * target. Vertex normals and
 * texture coordinates are dropped. On failure the mesh stays valid to free,
 * but its contents are unspecified. */
int geomlib_premesh_isotropic(geomlib_trimesh *mesh,
                              const geomlib_premesh_params *params);

/* What the input surface says at a point of it. */
typedef struct geomlib_premesh_site {
    geomlib_metric3 metric;
    geomlib_vec3 normal;      /* zero where it is not defined, as on a sharp edge */
} geomlib_premesh_site;

/* Metric in which edges are measured, and the surface to stay on. The arrays
 * come from malloc; the remesher grows them and the caller frees them. */
typedef struct geomlib_premesh_field {
    geomlib_premesh_site *site;  /* one per vertex */
    uint8_t *sharp;              /* one per corner: is the edge to the next one sharp? */
    /* Move p to the closest point of the input surface and describe that point. */
    void (*project)(const void *ctx, geomlib_vec3 *p, geomlib_premesh_site *site);
    const void *ctx;
} geomlib_premesh_field;

/* Remesh in place toward edges of metric length 1 by rounds of splitting (above
 * 1.33), collapsing (below 0.8), flipping and smoothing. The length of an edge
 * is the mean over the metrics of its ends. Sharp edges and boundaries keep
 * their shape: vertices move along straight parts only. Topology is kept. Input
 * rules and failures are those of geomlib_premesh_split(). */
int geomlib_premesh_metric(geomlib_trimesh *mesh, geomlib_premesh_field *field,
                           int iterations, size_t max_triangles);

/* The three functions below need every face to have three distinct, in-range
 * vertices, and expect no normals or texture coordinates. */

/* Split edges longer than max_len; original vertices keep their indices.
 * Fails with ERROR_MEMORY rather than exceeding max_tris. */
int geomlib_premesh_split(geomlib_trimesh *mesh, float max_len, size_t max_tris);

/* Collapse edges whose ends have the same label, as far as the link condition
 * allows, so topology is always kept. Vertices do not move; root[v] receives
 * the surviving vertex that v was merged into (itself if it survives). */
int geomlib_premesh_contract(geomlib_trimesh *mesh, const uint32_t *label,
                             uint32_t *root);

/* Optional pre-collapse limit on the mean squared difference between
 * unit normals of adjacent faces. Measured on the original surface. */
typedef struct geomlib_proxy_filter {
    double limit, mean;
} geomlib_proxy_filter;

/* Coarsen an oriented closed genus-zero mesh in place. Same input rules
 * as contract, with no isolated vertices. Reject pinches and missed targets.
 * Optional sharp receives a three-bit mask per original triangle, one bit
 * for each directed edge above the feature angle (one side only). */
int geomlib_premesh_proxy(geomlib_trimesh *mesh, size_t target, float len, float feature_angle,
                           uint8_t *sharp, geomlib_proxy_filter *filter);

/* Flip interior edges while that increases the smallest angle. Edges with a
 * dihedral above feature_angle degrees are kept; <= 0 flips any edge. */
int geomlib_premesh_flip(geomlib_trimesh *mesh, float feature_angle);

#endif /* GEOMLIB_PREMESH_H */
