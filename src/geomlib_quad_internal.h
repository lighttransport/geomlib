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
#include "geomlib/geomlib_parameterization.h"
#include "geomlib/geomlib_quadremesh.h"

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

typedef struct fq_map {
    uint64_t *keys;
    uint8_t *used;
    uint32_t *val;  /* optional payloads (wide maps only) */
    uint32_t *tri;
    float *score;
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

int geomlib_qm_copy_trimesh(const geomlib_trimesh *in, geomlib_trimesh *out);

/* Sort by (a, b, face). */
void geomlib_qm_sort_corners(qm_corner *c, size_t n);

void geomlib_qm_edgeset_free(qm_edgeset *set);

/* Build unique undirected edges with their incident faces. Edges with more
 * than two incident faces keep f0/f1 invalid and are excluded from pairing. */
int geomlib_qm_build_edges(const geomlib_trimesh *m, qm_edgeset *out);

void geomlib_qm_project_vertex(geomlib_vec3 *v, const geomlib_accel *acc);

/* Laplacian relaxation followed by best-fit-plane projection of quads. */
void geomlib_qm_relax(geomlib_quadmesh *qm, const uint8_t *locked,
                     int laplacian_iters, int planarize_iters,
                     const geomlib_accel *acc);

void geomlib_fq_map_free(fq_map *m);

int geomlib_fq_map_init(fq_map *m, size_t want, int wide);

/* Slot holding key, inserting it if absent; *created reports an insert.
 * Returns SIZE_MAX on allocation failure. */
size_t geomlib_fq_map_slot(fq_map *m, uint64_t key, int *created);

size_t geomlib_fq_map_find(const fq_map *m, uint64_t key);

/* Combed absolute field angle per triangle: propagate a consistent 90-degree
 * rotation across the mesh by breadth-first search, transporting the field
 * direction across each shared edge. beta[f] is the field angle in face f's
 * frame plus the chosen multiple of 90 degrees. */
int geomlib_fq_comb_field(const geomlib_trimesh *m, const qm_edgeset *es,
                         const float *alpha, float *beta);

/* Extend the seam set with branch cuts from singular vertices to the existing
 * seam, so the field is trivialized on the cut mesh. The quarter index sums to
 * 4 * chi over the mesh (Poincare-Hopf). */
int geomlib_fq_branch_cuts(const geomlib_trimesh *m,
                          const geomlib_orientation_field *field,
                          uint32_t **seams_io, size_t *ns_io);

/* Solve the mean-zero cotangent system L x = b directly by pinning the last
 * vertex. Fails when L is not positive definite on the reduced space. */
int geomlib_fq_vs_solve_direct(const geomlib_trimesh *m, const double *wi,
                              const double *wj, const double *wk,
                              const double *b, double *x);

int geomlib_fq_discrete_conformal_metric(const geomlib_trimesh *work,
                                        const int32_t *cones, int direct,
                                        double **u_out);

/* Develop the scaled flat metric on the cut disk by triangle placement along
 * the dual spanning tree.  Returns UV positions per cut vertex. */
int geomlib_fq_develop_metric_uv(const geomlib_trimesh *work,
                                const geomlib_trimesh *cut,
                                const uint32_t *orig,
                                const double *u,
                                double **uvx_out, double **uvy_out);

/* Split seam-tip vertices so the cut boundary is a simple walk. A tip (seam
 * degree 1) pinches the disk: its corner fan is one sector but the boundary
 * visits it twice. Each tip fan is cut in half, assigning the second half to a
 * duplicate vertex at the same position; the seam edge then has distinct
 * endpoints on its two sides. orig (cut vertex -> input vertex) is extended
 * accordingly. */
int geomlib_fq_unpinch(geomlib_trimesh *m, const uint32_t *seams, size_t ns,
                      uint32_t **orig_io);

int geomlib_fq_build_seam_pairs(const geomlib_trimesh *cut,
                               const uint32_t *orig_v,
                               const uint32_t *seam_edges,
                               size_t seam_count,
                               fq_seam_pair **out_pairs,
                               size_t *out_n);

/* Exact pullback of the doubled integer grid (U = 2*u) onto the cut mesh.
 * Returns GEOMLIB_MESH_SUCCESS and new vertex/quad arrays only when the
 * complex is closed, manifold, consistently oriented and has no bad faces. */
int geomlib_fq_pb_extract(const geomlib_trimesh *cut,
                         const double *u, const double *v,
                         const fq_seam_pair *pairs, size_t np,
                         long long expected_chi,
                         geomlib_vec3 **out_verts, size_t *out_nverts,
                         uint32_t **out_quads, size_t *out_nquads);

/* Experimental continuation from the fold-free metric development to a
 * hard-transition map by increasing a quadratic seam penalty while a log
 * barrier keeps every cut-mesh triangle positive. Only called behind
 * FQ_CONT_PEN; prototype for fixed-cone P4 research. */
int geomlib_fq_p4_penalty_continue(const geomlib_trimesh *cut,
                                  const geomlib_uv_coords *lscm,
                                  const fq_seam_pair *pairs, size_t np,
                                  const double *ttx, const double *tty,
                                  const int32_t *metric_cones,
                                  const uint32_t *orig, size_t norig,
                                  double **out_wx, double **out_wy);

/* An integer map of the cut disk in units of one quad. A cut vertex lies at
 * R^rot y + off, where y is its unknown, or at off when it has none. */
typedef struct fq_lattice_map {
    double *uv, *off;    /* 2 per cut vertex */
    double cost, excess; /* rank, and energy above that of a conformal map */
    double area;         /* number of quads */
    size_t folds;
} fq_lattice_map;

typedef struct fq_lattice {
    fq_lattice_map *maps; /* best first */
    size_t count, dim, nvar;
    double conformal;     /* 1 when the cones admit a conformal map */
    int *var, *rot;       /* per cut vertex; var is -1 for fixed vertices */
    double *fixed;
} fq_lattice;

/* Move the given cones, all of the same sign, to where a flat metric with quarter
 * turns around every loop needs the least change of size. */
int geomlib_fq_place_cones(const geomlib_trimesh *m, int32_t *cones, size_t ncone);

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
 * or misses a cone. */
int geomlib_fq_lattice_maps(const geomlib_trimesh *work, const geomlib_trimesh *cut,
                            const uint32_t *orig, const int32_t *cones, fq_seam_pair *pairs, size_t np,
                            const float *alpha, double want, size_t max_maps, fq_lattice *out);
void geomlib_fq_lattice_free(fq_lattice *lat);

/* Remove the folds of an integer map without changing its transitions. */
int geomlib_fq_unfold(const geomlib_trimesh *cut, size_t nvar, const int *var, const int *rot,
                      const double *off, double *uv, size_t *folds);

/* Fit squares to the quads on the surface and keep the best state found. */
int geomlib_fq_fit_best(geomlib_quadmesh *q, const geomlib_accel *acc);

/* Quads of one connected, closed and oriented part. */
int geomlib_fq_closed_part(const geomlib_trimesh *part, double quad,
                           const geomlib_quadremesh_params *p, geomlib_quadmesh *out);

#endif /* GEOMLIB_QUAD_INTERNAL_H */
