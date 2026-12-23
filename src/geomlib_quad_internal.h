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

typedef struct { int m; double x, y; } fq_xform;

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

/* Extend the cut graph so every picked field-cone vertex lies on a seam
 * with seam degree >= 2.  A negative cone (valence > 4, total UV angle
 * > 360 degrees) needs at least two cut copies; attaching the cone through a
 * shortest path to the current seam graph and adding one dangling slit to a
 * fresh neighbour gives two boundary copies while keeping the cut graph a
 * tree extension (still a disk). */
int geomlib_fq_connect_cones_to_seams(const geomlib_trimesh *m,
                                     const int32_t *cones,
                                     uint32_t **seams_io, size_t *ns_io);

/* P5 factors its field and metric systems instead of running CG. The
 * FQ_CONT_PEN experiment keeps CG: its recoveries were measured on those
 * iterates and flip under rounding-level input changes. */
int geomlib_fq_use_direct(const geomlib_quadremesh_params *p);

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

void geomlib_fq_xf_apply(fq_xform f, double px, double py, double *ox, double *oy);

fq_xform geomlib_fq_xf_inv(fq_xform f);

void geomlib_fq_rot_matrix(int m, double *a, double *b, double *c, double *d);

int geomlib_fq_dsu_find(int *parent, fq_xform *topar, int x, fq_xform *out);

void geomlib_fq_dsu_build(const fq_seam_pair *pairs, size_t np, const int *sidx,
                         const double *ptx, const double *pty,
                         int *parent, fq_xform *topar, size_t nsvert,
                         uint8_t *is_tree);

void geomlib_fq_dsu_constraint_xforms(const fq_seam_pair *pairs, const int *sidx, size_t ii, int e,
                                     const double *ptx, const double *pty,
                                     int *parent, fq_xform *topar,
                                     fq_xform *fxo, fq_xform *fyo, fq_xform *reqo,
                                     int *rxo, int *ryo);

double geomlib_fq_seam_residual(const geomlib_uv_coords *uv, const fq_seam_pair *pairs, size_t np);

size_t geomlib_fq_uv_flip_count(const geomlib_uv_coords *uv, const geomlib_trimesh *cut);

int geomlib_fq_p4_choose_transitions(const geomlib_trimesh *cut,
                                    const geomlib_uv_coords *lscm,
                                    const fq_seam_pair *pairs, size_t np,
                                    const int *sidx, const uint32_t *sverts,
                                    size_t nsvert,
                                    double *ptx, double *pty,
                                    double **alt_tx_out, double **alt_ty_out,
                                    int *n_alt_out);

int geomlib_fq_p4_torus_translations(const geomlib_trimesh *cut, const geomlib_trimesh *work,
                                    const uint32_t *orig, const float *beta, double quad,
                                    geomlib_uv_coords *lscm,
                                    const fq_seam_pair *pairs, size_t np,
                                    const int *sidx, size_t nsvert,
                                    double *ptx, double *pty,
                                    double **alt_tx, double **alt_ty, int *n_alt);

int geomlib_fq_p4_init_candidate(const geomlib_trimesh *cut,
                                const geomlib_uv_coords *lscm,
                                const geomlib_trimesh *work,
                                const int32_t *cones,
                                const uint32_t *orig,
                                const fq_seam_pair *pairs, size_t np,
                                const int *sidx, const uint32_t *sverts,
                                size_t nsvert, int pin0, int pin1,
                                const double *ptx, const double *pty,
                                int *parent, fq_xform *topar,
                                fq_xform *storoot, int *sroot,
                                int *rcnt, double *repx, double *repy,
                                uint8_t *rpin, uint8_t *cone_rep,
                                uint8_t *pin_kind,
                                double *wx, double *wy);

int geomlib_fq_p4_reduced_solve(const geomlib_trimesh *cut, size_t nsvert,
                               const int *sidx, const uint32_t *sverts,
                               const int *sroot, const fq_xform *storoot,
                               const uint8_t *rpin, const uint8_t *pin_kind,
                               const uint32_t *orig, size_t norig,
                               double *repx, double *repy,
                               double *wx, double *wy,
                               const int32_t *metric_cones, int *winding_mismatch);

/* Deterministic seam rotations from the topology.  chi > 0 carries 4*chi
 * quarter-index cones on seam vertices; chi <= 0 uses zero seam holonomy and
 * lets interior branch points carry the negative index. */
int geomlib_fq_seam_k_topology(const geomlib_trimesh *work,
                              const int32_t *cones,
                              fq_seam_pair *pairs, size_t np);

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

#endif /* GEOMLIB_QUAD_INTERNAL_H */
