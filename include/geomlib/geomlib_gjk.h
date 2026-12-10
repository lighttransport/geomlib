/**
 * @file geomlib_gjk.h
 * @brief GJK distance, EPA penetration depth and box contact manifolds.
 *
 * Convex shapes are described by a support function s(d) = argmax_{x∈S} d·x
 * in the shape's local frame, a rigid pose (rotation + translation) and an
 * optional inflation radius (margin). The shape is the Minkowski sum of the
 * posed "core" and a ball of that radius, so spheres are inflated points and
 * capsules are inflated segments; their distances and depths are exact.
 *
 * - GJK (Gilbert, Johnson, Keerthi 1988) computes the distance between the
 *   cores; the sub-distance step is Johnson's subset enumeration solved in
 *   barycentric form (all 15 faces of a tetrahedron), in double precision.
 * - EPA (van den Bergen 2001) expands a polytope inside the core Minkowski
 *   difference when the cores overlap; depth = core depth + both radii.
 * - geomlib_gjk_box_manifold clips the incident face against the reference
 *   face (Sutherland–Hodgman) to give up to 4 contact points.
 *
 * Conventions: `normal` is a unit vector pointing from A towards B. For a
 * separated pair, point_b = point_a + distance * normal. For an overlapping
 * pair, translating B by depth * normal makes the shapes touch.
 */
#ifndef GEOMLIB_GJK_H
#define GEOMLIB_GJK_H

#include <stddef.h>

#include "geomlib_linalg.h"
#include "geomlib_quaternion.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_GJK_SUCCESS 0
#define GEOMLIB_GJK_ERROR_INVALID (-1)
/** Iteration cap reached; the result is the best estimate found. */
#define GEOMLIB_GJK_ERROR_NO_CONVERGENCE (-2)

/** Local-frame support function: return argmax over the core of dot(dir, x).
 *  `dir` need not be normalized and may be zero. */
typedef geomlib_vec3d (*geomlib_gjk_support_fn)(const void *user, geomlib_vec3d dir);

typedef enum geomlib_gjk_shape_type {
    GEOMLIB_GJK_SHAPE_CUSTOM = 0,
    GEOMLIB_GJK_SHAPE_POINTS,  /* convex hull of a point cloud */
    GEOMLIB_GJK_SHAPE_SPHERE,  /* point core + radius */
    GEOMLIB_GJK_SHAPE_CAPSULE, /* segment core + radius */
    GEOMLIB_GJK_SHAPE_BOX      /* centred box with half extents */
} geomlib_gjk_shape_type;

typedef struct geomlib_gjk_shape {
    geomlib_gjk_shape_type type;
    geomlib_gjk_support_fn support; /* used for CUSTOM */
    const void *user;               /* user data for CUSTOM */
    const geomlib_vec3d *points;    /* POINTS (not owned) */
    size_t point_count;
    geomlib_vec3d p0, p1;           /* CAPSULE segment / BOX half extents (p0) */
    double radius;                  /* inflation radius (>= 0) */
    double rot[9];                  /* row-major rotation, local -> world */
    geomlib_vec3d pos;              /* translation, local -> world */
    double bound_radius;            /* max |x| over the local shape incl. radius
                                       (used by CCD; set by the init helpers,
                                       set it yourself for CUSTOM shapes) */
} geomlib_gjk_shape;

typedef struct geomlib_gjk_result {
    double distance;        /* >= 0; 0 when overlapping */
    double depth;           /* >= 0; penetration depth when overlapping */
    double signed_distance; /* distance, or -depth */
    geomlib_vec3d point_a;  /* witness on A (world) */
    geomlib_vec3d point_b;  /* witness on B (world) */
    geomlib_vec3d normal;   /* unit, A -> B */
    int intersecting;       /* 1 if signed_distance <= 0 */
    int iterations;
} geomlib_gjk_result;

typedef struct geomlib_gjk_contact {
    geomlib_vec3d point;    /* midway between the surfaces */
    geomlib_vec3d normal;   /* A -> B */
    double depth;           /* > 0 penetrating, < 0 separated within tolerance */
} geomlib_gjk_contact;

/* ---- shape construction (identity pose) ---- */
void geomlib_gjk_shape_custom(geomlib_gjk_shape *s, geomlib_gjk_support_fn fn, const void *user,
                              double radius, double bound_radius);
void geomlib_gjk_shape_points(geomlib_gjk_shape *s, const geomlib_vec3d *points, size_t count);
void geomlib_gjk_shape_sphere(geomlib_gjk_shape *s, double radius);
/** Capsule: segment p0-p1 (local) inflated by radius. */
void geomlib_gjk_shape_capsule(geomlib_gjk_shape *s, geomlib_vec3d p0, geomlib_vec3d p1, double radius);
void geomlib_gjk_shape_box(geomlib_gjk_shape *s, geomlib_vec3d half_extents);

/* ---- pose ---- */
void geomlib_gjk_shape_set_pose(geomlib_gjk_shape *s, geomlib_quat q, geomlib_vec3d pos);
/** rot: row-major 3x3, local -> world. */
void geomlib_gjk_shape_set_pose_matrix(geomlib_gjk_shape *s, const double rot[9], geomlib_vec3d pos);

/** World-space support point of the full (inflated) shape. */
geomlib_vec3d geomlib_gjk_support(const geomlib_gjk_shape *s, geomlib_vec3d dir);

/* ---- queries ---- */
/** Distance and witnesses. On overlap sets intersecting=1 and distance=0
 *  without computing the depth (depth is the margin overlap only when the
 *  cores are separated). */
int geomlib_gjk_distance(const geomlib_gjk_shape *a, const geomlib_gjk_shape *b,
                         geomlib_gjk_result *out);
/** GJK + EPA: also fills depth/normal/witnesses for overlapping shapes. */
int geomlib_gjk_penetration(const geomlib_gjk_shape *a, const geomlib_gjk_shape *b,
                            geomlib_gjk_result *out);
/** Boolean overlap test. */
int geomlib_gjk_intersect(const geomlib_gjk_shape *a, const geomlib_gjk_shape *b);

/** Box-box contact manifold (both shapes must be BOX). Up to 4 points; pairs
 *  separated by more than `tolerance` give 0 points. Returns the count (>= 0)
 *  or a negative error code. */
int geomlib_gjk_box_manifold(const geomlib_gjk_shape *a, const geomlib_gjk_shape *b,
                             double tolerance, geomlib_gjk_contact out[4]);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_GJK_H */
