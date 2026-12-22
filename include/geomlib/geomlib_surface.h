/*
 * geomlib - A portable geometry processing library
 * MIT License - Copyright (c) 2025 Light Transport Entertainment, Inc.
 *
 * Surface Reconstruction from Point Clouds
 * Fast algorithms optimized for realtime use and Gaussian splats
 *
 * References:
 * - "A Simple, Fast, and Effective Polygon Reduction Algorithm" (1998)
 * - "The Ball-Pivoting Algorithm for Surface Reconstruction" (1999)
 * - "Poisson Surface Reconstruction" (2006)
 * - "Fast and Robust Surface Reconstruction from Range Data" (2002)
 */

#ifndef GEOMLIB_SURFACE_H
#define GEOMLIB_SURFACE_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include "geomlib_linalg.h"
#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * Point Cloud Data Structure
 * ============================================================================ */

/**
 * Point cloud structure
 *
 * Stores unorganized 3D points with optional normals and attributes.
 * Used as input for surface reconstruction algorithms.
 */
typedef struct geomlib_pointcloud {
    geomlib_vec3 *points;        /* Point positions */
    geomlib_vec3 *normals;       /* Point normals (optional, can be NULL) */
    float *confidences;          /* Point confidence/weight (optional, can be NULL) */
    size_t point_count;          /* Number of points */
    size_t point_capacity;       /* Allocated capacity */
} geomlib_pointcloud;

/* ============================================================================
 * Point Cloud Management
 * ============================================================================ */

/**
 * Initialize point cloud
 *
 * @param pc                Point cloud to initialize
 * @param initial_capacity  Initial capacity for points
 * @return                  GEOMLIB_MESH_SUCCESS on success
 */
int geomlib_pointcloud_init(geomlib_pointcloud *pc, size_t initial_capacity);

/**
 * Free point cloud resources
 *
 * @param pc    Point cloud to free
 */
void geomlib_pointcloud_free(geomlib_pointcloud *pc);

/**
 * Add point to point cloud
 *
 * @param pc            Point cloud
 * @param position      Point position
 * @param normal        Point normal (can be NULL)
 * @param confidence    Point confidence/weight (0-1, use 1.0 for uniform)
 * @return              Index of added point
 */
size_t geomlib_pointcloud_add_point(
    geomlib_pointcloud *pc,
    geomlib_vec3 position,
    geomlib_vec3 *normal,
    float confidence
);

/**
 * Estimate normals from k-nearest neighbors
 *
 * Uses PCA to estimate normal direction from local neighborhood.
 * Orients normals consistently within each connected neighbor component using
 * a minimum spanning forest. Collinear neighborhoods have zero normals.
 *
 * @param pc    Point cloud
 * @param k     Number of neighbors to use (at least 2, typically 10-30)
 * @return      GEOMLIB_MESH_SUCCESS on success
 */
int geomlib_pointcloud_estimate_normals(geomlib_pointcloud *pc, int k);

/**
 * Downsample point cloud using voxel grid
 *
 * Reduces point count by averaging points in voxels anchored at the cloud's
 * minimum corner. Normals are averaged and normalized, and confidence is averaged.
 *
 * @param pc            Input point cloud
 * @param voxel_size    Size of voxel cells
 * @param output        Empty output for the owned downsampled point cloud
 * @return              GEOMLIB_MESH_SUCCESS on success
 */
int geomlib_pointcloud_downsample(
    const geomlib_pointcloud *pc,
    float voxel_size,
    geomlib_pointcloud *output
);

/* ============================================================================
 * Surface Reconstruction Algorithms
 * ============================================================================ */

/**
 * Surface reconstruction method
 */
typedef enum geomlib_surface_method {
    GEOMLIB_SURFACE_GREEDY_PROJECTION,  /* Localized Delaunay triangulation of the points */
    GEOMLIB_SURFACE_BALL_PIVOTING,      /* Ball rolling over an advancing front */
    GEOMLIB_SURFACE_MARCHING_CUBES,     /* Oriented-point implicit field, SDF extraction */
    GEOMLIB_SURFACE_ALPHA_SHAPE         /* Boundary of a union of Delaunay tetrahedra */
} geomlib_surface_method;

/**
 * Surface reconstruction parameters
 */
typedef struct geomlib_surface_params {
    geomlib_surface_method method;  /* Reconstruction method */

    /* Common parameters */
    float search_radius;            /* Neighborhood search radius */
    int max_neighbors;              /* Nearest neighbors used per point (0 = no limit) */

    /* Greedy projection parameters */
    float max_edge_length;          /* Maximum allowed edge length (0 = automatic) */
    float max_surface_angle;        /* Maximum angle between a triangle and its mean vertex
                                       normal (degrees); not applied when closing holes */

    /* Ball pivoting parameters */
    float ball_radius;              /* Radius of ball for pivoting (0 = automatic) */

    /* Marching cubes parameters */
    float voxel_size;               /* Size of voxel grid cells */
    float iso_value;                /* Iso-surface value (typically 0.0) */

    /* Alpha shape parameters */
    float alpha;                    /* Alpha parameter for alpha shapes (0 = automatic) */
} geomlib_surface_params;

/**
 * Create default surface reconstruction parameters
 *
 * @param method    Reconstruction method
 * @return          Default parameters for method
 */
geomlib_surface_params geomlib_surface_params_default(geomlib_surface_method method);

/**
 * Reconstruct surface from point cloud
 *
 * All methods produce indexed triangle meshes. Greedy projection triangulates
 * every neighborhood in its tangent plane (Delaunay) and merges the results into
 * one consistently oriented manifold, closing holes of up to 24 edges where
 * max_edge_length allows. Vertices keep the order of the input points; repeated
 * and isolated points stay unused. Supplied normals must be consistently
 * oriented; without normals each connected part is turned outward. Non-finite
 * points are rejected. Ball pivoting
 * rolls a ball over the points and keeps the triangles it rests on, with the same
 * guarantees; the automatic radius uses several balls, small to large, and
 * closes small holes, while a given radius does neither. Marching cubes builds an
 * oriented-point implicit field and extracts its zero level set. Alpha
 * shape emits the closed boundary of a union of Delaunay tetrahedra: those with
 * circumradius below a given alpha, or by default all that a small ball cannot
 * reach from outside without passing between the points, which also suits
 * samples of a surface alone. All methods return GEOMLIB_MESH_ERROR_DEGENERATE
 * when the points give no surface. All but alpha shape use provided normals when present, and
 * otherwise estimate normals and turn each connected part outward.
 *
 * @param pc        Input point cloud
 * @param params    Reconstruction parameters
 * @param output    Output triangle mesh
 * @return          GEOMLIB_MESH_SUCCESS on success, error code otherwise
 */
int geomlib_reconstruct_surface(
    const geomlib_pointcloud *pc,
    const geomlib_surface_params *params,
    geomlib_trimesh *output
);

/**
 * Quick surface reconstruction with automatic parameters
 *
 * Analyzes point cloud and chooses optimal parameters automatically.
 * Best for quick previews and prototyping. A nonzero target_faces selects
 * marching cubes and sets its voxel size from the requested count; zero uses
 * the point-count heuristic.
 *
 * @param pc            Input point cloud
 * @param target_faces  Target number of faces (0 = automatic)
 * @param output        Output triangle mesh
 * @return              GEOMLIB_MESH_SUCCESS on success
 */
int geomlib_reconstruct_surface_auto(
    const geomlib_pointcloud *pc,
    size_t target_faces,
    geomlib_trimesh *output
);

/* ============================================================================
 * Gaussian Splat Conversion
 * ============================================================================ */

/**
 * Convert Gaussian splats to point cloud
 *
 * Extracts point positions from Gaussian splat data.
 * Centers and scales are used to generate representative points.
 *
 * @param positions     Gaussian centers (xyz)
 * @param count         Number of Gaussians
 * @param output        Output point cloud
 * @return              GEOMLIB_MESH_SUCCESS on success
 */
int geomlib_gaussians_to_pointcloud(
    const float *positions,
    size_t count,
    geomlib_pointcloud *output
);

/**
 * Sample surface points from Gaussian splats
 *
 * Generates additional points by sampling from Gaussian distributions.
 * Useful for denser reconstruction.
 *
 * @param positions     Gaussian centers (xyz)
 * @param scales        Gaussian scales (3 per Gaussian, can be NULL for uniform)
 * @param rotations     Gaussian rotations (4 quaternion components, can be NULL)
 * @param count         Number of Gaussians
 * @param samples_per   Number of samples per Gaussian
 * @param output        Output point cloud
 * @return              GEOMLIB_MESH_SUCCESS on success
 */
int geomlib_gaussians_sample_points(
    const float *positions,
    const float *scales,
    const float *rotations,
    size_t count,
    int samples_per,
    geomlib_pointcloud *output
);

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

/**
 * Compute point cloud bounding box
 *
 * @param pc        Point cloud
 * @return          Bounding box
 */
geomlib_aabb geomlib_pointcloud_bounds(const geomlib_pointcloud *pc);

/**
 * Get point cloud statistics
 *
 * The spacing is the mean nearest neighbor distance of up to 100 points spread
 * evenly over the array, so repeated calls agree.
 *
 * @param pc                Point cloud
 * @param avg_spacing_out   Output: average point spacing
 * @param density_out       Output: point density (points per unit volume)
 */
void geomlib_pointcloud_get_stats(
    const geomlib_pointcloud *pc,
    float *avg_spacing_out,
    float *density_out
);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_SURFACE_H */
