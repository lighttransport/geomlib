/*
 * geomlib - Shared internals of the quad meshing sources
 * (geomlib_quadremesh.c, geomlib_quadmesh.c, geomlib_quadfield*.c).
 *
 * Not part of the public API.
 */

#ifndef GEOMLIB_QUAD_INTERNAL_H
#define GEOMLIB_QUAD_INTERNAL_H

#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_cross_field.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_parameterization.h"
#include "geomlib/geomlib_quadremesh.h"
#include "geomlib/geomlib_sparse.h"

#include <math.h>
#include <stddef.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define QM_INVALID UINT32_MAX

typedef struct qm_corner {
    uint32_t a, b;    /* undirected endpoints, a <= b */
    uint32_t face;
} qm_corner;

typedef struct qm_edge {
    uint32_t v0, v1;
    uint32_t f0, f1;  /* adjacent faces; f1 == QM_INVALID at the boundary,
                        f0 == QM_INVALID for non-manifold edges */
} qm_edge;

typedef struct qm_edgeset {
    qm_edge *edges;
    size_t count;
    size_t boundary_edges;
    size_t nonmanifold_edges;
} qm_edgeset;

/* Conservative upper bound on the peak working set per input triangle,
 * measured with massif on the sphere fixtures (input copy + edge set +
 * candidates + cost map + matching graph + BVH + output). */
#define QM_BYTES_PER_TRIANGLE 512

/* Hash map from 64-bit keys to 32-bit values. */
typedef struct fq_map {
    uint64_t *keys;
    uint8_t *used;
    uint32_t *val;  /* payload */
    size_t cap, count;
} fq_map;

/* Seam correspondence for P3: for each original seam edge find the two
 * boundary half-edges in the cut mesh (left/right side). */
typedef struct fq_seam_pair {
    uint32_t a0, b0; /* cut-mesh vertices on side 0 (directed as orig a->b) */
    uint32_t a1, b1; /* cut-mesh vertices on side 1 */
    uint32_t orig_a, orig_b;
    int32_t k;       /* period jump: side1 frame = R90^k * transported side0 */
} fq_seam_pair;

static inline float qm_clampf(float x, float lo, float hi)
{
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

static inline float qm_angle_deg(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    geomlib_vec3 v1 = geomlib_vec3_sub(a, b);
    geomlib_vec3 v2 = geomlib_vec3_sub(c, b);
    float l1 = geomlib_vec3_length(v1);
    float l2 = geomlib_vec3_length(v2);
    float d;
    if (!(l1 > 1e-12f) || !(l2 > 1e-12f)) return 0.0f;
    d = geomlib_vec3_dot(v1, v2) / (l1 * l2);
    d = qm_clampf(d, -1.0f, 1.0f);
    return acosf(d) * (float)(180.0 / M_PI);
}

static inline void fq_rot_vec(int k, double *dx, double *dy) {
    double tx, ty;
    switch (k & 3) {
        case 0: break;
        case 1: tx = -*dy; ty = *dx; *dx = tx; *dy = ty; break;
        case 2: *dx = -*dx; *dy = -*dy; break;
        default: tx = *dy; ty = -*dx; *dx = tx; *dy = ty; break;
    }
}

/* Opposite half-edge of every triangle corner, UINT32_MAX on the boundary. Fails
 * where more than two triangles share an edge or two disagree on its direction. */
int geomlib_fq_half_edges(const geomlib_trimesh *m, uint32_t *opp);

/* Boundary loops, with the surface on the left, and their corners. */
typedef struct fq_boundary {
    size_t nloop, nb;
    uint32_t *vert;  /* nb boundary vertices, loop after loop */
    size_t *start;   /* first entry of each loop in vert, nloop + 1 values */
    int32_t *loop;   /* loop of every mesh vertex, or -1 */
    int32_t *corner; /* quarter turns the boundary takes at every mesh vertex */
    uint8_t *bend;   /* 1 where it turns too little for a corner, but visibly */
    double quad;     /* wanted size of the quads */
    int64_t turns;   /* sum of the corners */
    int shift;       /* whether to straighten the sides in the map and to shift their
                      * vertices to meet all bends */
} fq_boundary;

/* How the corners of the boundary are chosen. */
typedef enum fq_corners {
    FQ_CORNERS_JOINT,   /* quarter turns that fit the turns along the whole loop */
    FQ_CORNERS_EACH,    /* every angle rounded alone */
    FQ_CORNERS_SHARP,   /* only sharp ones, without steps of up to one quad */
    FQ_CORNERS_SHARPER  /* the same, without steps of up to two quads */
} fq_corners;

/* Fails where the boundary touches itself. */
int geomlib_fq_boundary_build(const geomlib_trimesh *m, double quad, fq_corners mode, fq_boundary *b);
void geomlib_fq_boundary_free(fq_boundary *b);

/* Copy of m where no interior edge joins two boundary vertices. */
int geomlib_fq_split_bridges(const geomlib_trimesh *m, geomlib_trimesh *out);

/* Edges that cut an open surface to a disk through all cones. The paths meet the
 * boundary only at their ends. */
int geomlib_fq_open_cut(const geomlib_trimesh *m, const fq_boundary *b, const int32_t *cones,
                        uint32_t **seams, size_t *nseams);

/* Where the boundary vertices of a quad mesh lie on the boundary of the input. */
typedef struct fq_rim {
    const geomlib_trimesh *m;
    const fq_boundary *b;
    size_t *at;     /* boundary edge of every quad mesh vertex, or SIZE_MAX */
    uint8_t *fixed; /* 1 for the corners */
} fq_rim;

/* With `snap` the nearest boundary vertex of q moves to each bend. With 2 the vertices
 * of a side are first given to its bends in order, so that no bend is left over. */
int geomlib_fq_rim_init(fq_rim *r, const geomlib_trimesh *m, const fq_boundary *b, int snap, geomlib_quadmesh *q);
void geomlib_fq_rim_free(fq_rim *r);
size_t geomlib_fq_rim_next(const fq_boundary *b, size_t k);
double geomlib_fq_rim_segment(const fq_rim *r, size_t k, geomlib_vec3 x, geomlib_vec3 *out);
void geomlib_fq_rim_project(fq_rim *r, size_t v, geomlib_vec3 *x);

int geomlib_qm_pair(const geomlib_trimesh *input, const geomlib_quadremesh_params *params,
                    float rim_cos, const geomlib_accel *source, geomlib_quadmesh *output);
int geomlib_qm_copy_trimesh(const geomlib_trimesh *in, geomlib_trimesh *out);

/* Fit score uses only shape metrics while connectivity stays fixed. */
void geomlib_qm_fit_stats(const geomlib_quadmesh *q, geomlib_quadmesh_stats *st);

/* Shape of a triangle, 0 when it is flat. */
float geomlib_qm_tri_shape(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c);

/* Sort by (a, b, face). */
void geomlib_qm_sort_corners(qm_corner *c, size_t n);

void geomlib_qm_edgeset_free(qm_edgeset *set);

/* Build unique undirected edges with their incident faces. Edges with more
 * than two incident faces keep f0/f1 invalid and are excluded from pairing. */
int geomlib_qm_build_edges(const geomlib_trimesh *m, qm_edgeset *out);

void geomlib_qm_project_vertex(geomlib_vec3 *v, const geomlib_accel *acc);

/* Share dispatch policy across independent surface projection passes. */
#define QM_MAX_WORKERS 4
static inline void qm_project_batch(size_t count, geomlib_parallel_fn project, void *batch)
{
    if (count >= 65536) {
        unsigned n = geomlib_parallel_hardware_threads();
        geomlib_parallel_for(count, 1024, n > QM_MAX_WORKERS ? QM_MAX_WORKERS : n, project, batch);
    } else
        project(0, count, 0, batch);
}

/* Laplacian relaxation followed by best-fit-plane projection of quads. */
void geomlib_qm_relax(geomlib_quadmesh *qm, const uint8_t *locked,
                     int laplacian_iters, int planarize_iters,
                     const geomlib_accel *acc);

void geomlib_fq_map_free(fq_map *m);

int geomlib_fq_map_init(fq_map *m, size_t want);

/* Slot holding key, inserting it if absent; *created reports an insert.
 * Returns SIZE_MAX on allocation failure. */
size_t geomlib_fq_map_slot(fq_map *m, uint64_t key, int *created);

size_t geomlib_fq_map_find(const fq_map *m, uint64_t key);

/* Solve the mean-zero cotangent system L x = b directly by pinning the last
 * vertex. Fails when L is not positive definite on the reduced space. */
int geomlib_fq_vs_solve_direct(const geomlib_trimesh *m, const double *wi,
                              const double *wj, const double *wk,
                              const double *b, double *x);

int geomlib_fq_build_seam_pairs(const geomlib_trimesh *cut,
                               const uint32_t *orig_v,
                               const uint32_t *seam_edges,
                               size_t seam_count,
                               fq_seam_pair **out_pairs,
                               size_t *out_n);

/* Exact pullback of the doubled integer grid (U = 2*u) onto the cut mesh.
 * Returns GEOMLIB_MESH_SUCCESS and new vertex/quad arrays only when the
 * complex is manifold, consistently oriented, has no bad faces and has the expected
 * Euler characteristic and number of boundary loops (0 for a closed surface). */
int geomlib_fq_pb_extract(const geomlib_trimesh *cut,
                         const double *u, const double *v,
                         const fq_seam_pair *pairs, size_t np,
                         long long expected_chi, size_t expected_loops,
                         geomlib_vec3 **out_verts, size_t *out_nverts,
                         uint32_t **out_quads, size_t *out_nquads);

/* An integer map of the cut disk in units of one quad. A cut vertex lies at
 * R^rot y + off, where y is its unknown, or at off when it has none. */
typedef struct fq_lattice_map {
    double *uv, *off;    /* 2 per cut vertex */
    double cost, excess; /* rank, and energy above that of a conformal map */
    double area;         /* number of quads */
    size_t folds;
    int tried;           /* an attempt has unfolded it */
} fq_lattice_map;

typedef struct fq_lattice {
    fq_lattice_map *maps; /* best first */
    size_t count, dim, nvar;
    double conformal;     /* 1 when the cones admit a conformal map */
    int *var, *rot;       /* per cut vertex; var is -1 for fixed vertices */
    int *dof;             /* per part of each unknown; -1 where it stays 0 */
    uint8_t *rim;         /* per cut vertex: 1 on the boundary of the input, 2 at its corners */
    double *fixed;
    struct fq_map_stream *stream;
} fq_lattice;

void geomlib_fq_materialize(fq_lattice *lat, size_t index, const geomlib_trimesh *cut);

/* Sorted triangle adjacency with diagonal slots. Optional var maps cut
 * vertices to free variables. Negative or out-of-range IDs are fixed.
 * Call geomlib_spmat_free even on failure. Only look up existing edges. */
int geomlib_fq_pattern(const geomlib_trimesh *m, size_t n, const int *var, geomlib_spmat *a);
size_t geomlib_fq_slot(const geomlib_spmat *a, size_t i, size_t j);

/* Move the given cones, all of the same sign, to where a flat metric with quarter
 * turns around every loop needs the least change of size. The caller owns
 * the optional potential returned for reuse in the closed lattice solve. */
int geomlib_fq_place_cones(const geomlib_trimesh *m, int32_t *cones, size_t ncone, double **potential);

/* The same for an open surface, for as many cones inside as the corners of the boundary
 * ask for. `cones` gets the corners as well. */
int geomlib_fq_open_cones(const geomlib_trimesh *m, const fq_boundary *bd, int32_t *cones, size_t *ncone);

/* Weights (3 per triangle) and curvature (per vertex) of the connection that
 * places the cones and defines the turns across the cut. */
int geomlib_fq_connection_weights(const geomlib_trimesh *m, double *w, double *curvature);

/* Direction of the edge from corner a to corner b in the frame of triangle t. */
double geomlib_fq_edge_angle(const geomlib_trimesh *m, size_t t, int a, int b);

int geomlib_fq_triangle_frame(const geomlib_trimesh *m, size_t t, double fr[4], double *area);
void geomlib_fq_field_angles(const geomlib_trimesh *cut, const uint32_t *orig,
                             const geomlib_vec3 *directions, float *alpha);
size_t geomlib_fq_count_folds(const geomlib_trimesh *cut, const double *uv);

/* Best integer maps with about `want` quads. `alpha` holds the field angle of
 * every triangle. Sets the turn k of all pairs. Fails when the cut has no nodes
 * or misses a cone. For an open surface `cones` holds the corners too, and `alpha`
 * is not used; `even` then prefers sides with as many quads as they are long,
 * and `floor_sides` asks for at least that many on long sides. */
int geomlib_fq_lattice_maps(const geomlib_trimesh *work, const geomlib_trimesh *cut,
                            const uint32_t *orig, const int32_t *cones, fq_seam_pair *pairs, size_t np,
                            const fq_boundary *bd, const float *alpha, double want, int even, int floor_sides,
                            size_t max_maps, const double *potential, fq_lattice *out);
void geomlib_fq_lattice_free(fq_lattice *lat);

/* Points inside the cut mesh that the map wraps more than once. All triangles around
 * them can be positive, but the grid has no quads there. */
int geomlib_fq_wrapped(const geomlib_trimesh *cut, const double *uv, size_t *count);

/* Remove the folds of an integer map without changing its transitions. */
int geomlib_fq_unfold(const geomlib_trimesh *cut, size_t nvar, const int *var, const int *rot,
                      const int *dof, const double *off, double *uv, size_t *folds);

/* Resolve repeated coincident triangles before component extraction. */
int geomlib_fq_repair_stacks(geomlib_trimesh *mesh);

/* Quads of one connected part with a boundary. A part that is not an oriented manifold
 * gets the result of the pairing method. */
int geomlib_fq_open_part(const geomlib_trimesh *part, double quad,
                         const geomlib_quadremesh_params *p, geomlib_quadmesh *out);

double geomlib_fq_face_distance2(const geomlib_quadmesh *q, size_t i, geomlib_vec3 p);

/* Input vertices for the proxy ridge fit, one-based or zero for none. */
int geomlib_fq_ridge_targets(const geomlib_trimesh *src, const geomlib_quadmesh *out,
                             double size, uint32_t *targets);

/* Check source vertices, triangle centroids and crease samples. */
int geomlib_fq_covers_source(const geomlib_trimesh *src, const geomlib_quadmesh *out,
                             const uint8_t *sharp, double size);

/* Maximum mean squared normal change for automatic proxy selection.
 * Zero keeps the full-resolution solve. */
double geomlib_fq_proxy_limit(size_t triangles, double want);

/* Validates a complete input or an individual component before coarsening. */
int geomlib_fq_try_proxy(const geomlib_trimesh *part, const geomlib_quadremesh_params *p,
                         geomlib_quadmesh *out);

/* Quads of one connected, closed and oriented part. */
int geomlib_fq_closed_part(const geomlib_trimesh *part, double quad,
                           const geomlib_quadremesh_params *p, geomlib_quadmesh *out);

#endif /* GEOMLIB_QUAD_INTERNAL_H */
