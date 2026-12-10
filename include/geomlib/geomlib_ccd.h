/**
 * @file geomlib_ccd.h
 * @brief Continuous collision detection (time of impact) for linearly moving
 *        triangles, triangle meshes and rigid convex shapes.
 *
 * Primitive tests (vertex-face, edge-edge) take the vertex positions at t=0
 * and t=1; each vertex moves linearly in between. The query asks for the
 * earliest t in [0,1] at which the primitives come within `thickness`.
 *
 * Root finding is conservative by construction:
 *  - The coplanarity condition det(x1-x0, x2-x0, x3-x0)(t) = 0 is a cubic in t.
 *    For zero thickness its Bernstein form on [0,1] is subdivided to isolate
 *    the root intervals; only intervals whose coefficients are all strictly of
 *    one sign (beyond a floating-point error bound) are excluded.
 *  - Inside those intervals the proximity function F(t,u,v) (vertex minus
 *    face point / edge point minus edge point) is multilinear in (t,u,v), so
 *    its exact range over a box is spanned by the 8 corner values. Boxes whose
 *    range misses the cube [-thickness, thickness]^3 (inflated by an error
 *    bound) are discarded; the rest are subdivided in order of their lower t.
 *    A box is accepted once its time span is <= time_tolerance and either a
 *    (u, v) point at its end time lies within the cube of half-size
 *    thickness + distance_tolerance (a contact certificate), or its (u, v)
 *    extent is below distance_tolerance. The reported time is the box's lower
 *    t, so it is never later than the true time of impact, and at most about
 *    `time_tolerance` earlier than a time where the primitives are within the
 *    cube (L-inf distance; up to sqrt(3) x thickness in Euclidean terms).
 *
 * Mesh-mesh CCD runs a sort-and-sweep broad phase over swept triangle AABBs
 * and all VF/EE pairs of overlapping triangle pairs.
 *
 * Conservative advancement (Mirtich 1996; Zhang, Redon, Lee, Kim 2006) for two
 * convex geomlib_gjk shapes uses the GJK distance and the motion bound
 * |(vA - vB)·n| + |wA| rA + |wB| rB.
 *
 * Return convention: 1 = impact found (toi set), 0 = no impact in [0,1],
 * negative = error.
 */
#ifndef GEOMLIB_CCD_H
#define GEOMLIB_CCD_H

#include <stddef.h>
#include <stdint.h>

#include "geomlib_gjk.h"
#include "geomlib_linalg.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_CCD_NO_HIT 0
#define GEOMLIB_CCD_HIT 1
#define GEOMLIB_CCD_ERROR_INVALID (-1)
#define GEOMLIB_CCD_ERROR_MEMORY (-2)

typedef struct geomlib_ccd_options {
    double thickness;          /* minimum separation, >= 0 (default 0) */
    double time_tolerance;     /* default 1e-6 */
    double distance_tolerance; /* spatial resolution, default 1e-6 */
    long max_iterations;       /* box / CA step budget per query (default 1e6).
                                  When exhausted the earliest unresolved time
                                  is reported as a hit (conservative). */
} geomlib_ccd_options;

void geomlib_ccd_options_default(geomlib_ccd_options *opt);

/** Isolate the roots in [0,1] of the coplanarity cubic of four linearly
 *  moving points (x0[i] at t=0, x1[i] at t=1). Writes sorted disjoint
 *  intervals; returns the count (if more than `max_intervals` would be
 *  produced, the last one is extended to cover the rest). An (almost)
 *  identically zero cubic yields [0,1]. */
int geomlib_ccd_coplanarity_intervals(const geomlib_vec3d x0[4], const geomlib_vec3d x1[4],
                                      double time_tolerance, double (*intervals)[2], int max_intervals);

/** Vertex-face TOI. x0/x1 = {p, a, b, c} at t=0 / t=1. */
int geomlib_ccd_vertex_face(const geomlib_vec3d x0[4], const geomlib_vec3d x1[4],
                            const geomlib_ccd_options *opt, double *toi);

/** Edge-edge TOI. x0/x1 = {a0, a1, b0, b1} at t=0 / t=1. */
int geomlib_ccd_edge_edge(const geomlib_vec3d x0[4], const geomlib_vec3d x1[4],
                          const geomlib_ccd_options *opt, double *toi);

typedef enum geomlib_ccd_hit_type {
    GEOMLIB_CCD_VF_A_ON_B = 0, /* vertex of A vs triangle of B */
    GEOMLIB_CCD_VF_B_ON_A = 1, /* vertex of B vs triangle of A */
    GEOMLIB_CCD_EE = 2
} geomlib_ccd_hit_type;

typedef struct geomlib_ccd_mesh_hit {
    double toi;
    geomlib_ccd_hit_type type;
    uint32_t tri_a, tri_b; /* triangle indices */
    uint32_t a[2];         /* A vertex (a[0]) or A edge (a[0], a[1]) */
    uint32_t b[2];         /* B vertex (b[0]) or B edge (b[0], b[1]) */
} geomlib_ccd_mesh_hit;

/** Mesh A vs mesh B. Vertex arrays at t=0 and t=1 share the triangle index
 *  arrays (3 uint32 per triangle). `hit` may be NULL. */
int geomlib_ccd_mesh_mesh(const geomlib_vec3d *a_t0, const geomlib_vec3d *a_t1, size_t a_vertex_count,
                          const uint32_t *a_tris, size_t a_tri_count,
                          const geomlib_vec3d *b_t0, const geomlib_vec3d *b_t1, size_t b_vertex_count,
                          const uint32_t *b_tris, size_t b_tri_count,
                          const geomlib_ccd_options *opt, geomlib_ccd_mesh_hit *hit);

/** Constant rigid velocity over t in [0,1]: the shape origin (pose position)
 *  moves by `linear`, and the shape rotates about its origin by the rotation
 *  vector `angular` (world frame, radians over the full step). */
typedef struct geomlib_ccd_motion {
    geomlib_vec3d linear;
    geomlib_vec3d angular;
} geomlib_ccd_motion;

/** Pose of `s` advanced by `m` to time t. */
void geomlib_ccd_shape_at(const geomlib_gjk_shape *s, const geomlib_ccd_motion *m, double t,
                          geomlib_gjk_shape *out);

/** Conservative advancement between two convex shapes (poses at t=0). Uses
 *  shape.bound_radius as the rotation bound. On a hit, `toi` is the first time
 *  the distance is <= thickness + distance_tolerance, and `contact` (optional)
 *  holds the GJK result there. An initially overlapping pair returns toi=0. */
int geomlib_ccd_conservative_advancement(const geomlib_gjk_shape *a, const geomlib_ccd_motion *ma,
                                         const geomlib_gjk_shape *b, const geomlib_ccd_motion *mb,
                                         const geomlib_ccd_options *opt, double *toi,
                                         geomlib_gjk_result *contact);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_CCD_H */
