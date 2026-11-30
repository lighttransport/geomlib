/*
 * geomlib - Tangent-space frames for triangle meshes
 *
 * UV-aligned per-vertex and per-face-corner tangent frames for normal
 * mapping. Provides two algorithms:
 *
 *   - geomlib_tangent_compute_streaming(): SWTA, a single-pass,
 *     O(vertex_count) auxiliary-memory algorithm for pre-split meshes.
 *     Emits per-vertex tangent (+handedness) and flags seam vertices.
 *   - geomlib_mikktspace_compute(): a Mikkelsen-compatible, per-corner,
 *     order-independent algorithm that welds vertices, averages by corner
 *     angle, and handles mirrored UVs and degenerate faces.
 *
 * Tangent output is a vec4 whose xyz is a unit tangent and whose w is the
 * handedness sign (+1/-1); the bitangent is B = w * cross(N, T). Meshes must
 * carry per-vertex normals and texture coordinates. Because geomlib stores a
 * single UV per vertex, UV seams must be pre-split into distinct vertices.
 */

#ifndef GEOMLIB_TANGENT_H
#define GEOMLIB_TANGENT_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Per-vertex diagnostic flags (streaming algorithm, per-vertex mode). */
#define GEOMLIB_TANGENT_FLAG_DEGENERATE 0x1u /* no valid non-degenerate incident face */
#define GEOMLIB_TANGENT_FLAG_SEAM       0x2u /* conflicting UV orientation at vertex  */
#define GEOMLIB_TANGENT_FLAG_ZERO_UV    0x4u /* all incident UV areas are zero       */

typedef struct {
    geomlib_vec4 *tangents;   /* xyz = unit tangent, w = handedness sign (+/-1)  */
    geomlib_vec3 *bitangents; /* optional unit bitangent B = w*cross(N,T), or NULL */
    uint8_t      *flags;      /* per-vertex or per-corner flags, or NULL         */
    size_t        count;      /* vertex_count or 3 * triangle_count              */
    bool          per_corner; /* true when count is a per-corner array           */
} geomlib_tangent_field;

typedef struct {
    bool compute_bitangent;       /* also fill bitangents (default false)        */
    bool per_corner;              /* streaming: emit 3*T corners (default false) */
    bool compute_missing_normals; /* temp normals when mesh->normals == NULL     */
    bool per_vertex;              /* MikkTSpace: collapse to one frame per vertex,
                                   * with SEAM/DEGENERATE flags (default false)  */
} geomlib_tangent_options;

/*
 * Fast bounded-error arccosine (radians) for |x| <= 1.
 *
 * Evaluates acos(x) ≈ sqrt(1-|x|) * P(|x|) with a degree-6 polynomial P and
 * reflects negative arguments via pi - r. Inputs outside [-1, 1] are clamped
 * (including +/-inf). The result is finite and in [0, pi] for every
 * non-NaN input; a NaN input propagates as NaN by design (it is a caller
 * error, and the internal angle weighting never feeds it one).
 * The float32 error stays below 1e-6 on dense grids (certificates up to one
 * million points are machine checked in
 * formal/GeomLibFormal/TangentApprox.lean; the test scans 200 001 points).
 * Used for angle weighting where the libm acosf call is unnecessary.
 */
float geomlib_tangent_acos(float x);

geomlib_tangent_options geomlib_tangent_options_default(void);

/* Allocate an output field. `count` is vertex_count or 3*triangle_count. */
geomlib_tangent_field geomlib_tangent_field_create(size_t count, bool per_corner);
void geomlib_tangent_field_free(geomlib_tangent_field *f);

/*
 * Streaming Weighted Tangent Accumulation (SWTA).
 *
 * One pass over triangles accumulates angle-weighted UV derivatives per vertex
 * using two vec3 accumulators and one orientation byte per vertex, then
 * orthogonalizes against the vertex normal (Gram-Schmidt). No per-triangle or
 * per-corner scratch memory is allocated.
 *
 * Requires mesh->texcoords; normals are computed into a temporary buffer when
 * mesh->normals is NULL and compute_missing_normals is set. When a vertex is
 * incident to triangles of both UV orientations (a mirrored UV seam) the
 * result is undefined for that vertex; GEOMLIB_TANGENT_FLAG_SEAM is set so the
 * caller can split it (or call geomlib_tangent_split_seams first). Flags are
 * produced in both per-vertex and per-corner mode; in per-corner mode each
 * corner carries its source vertex's flags.
 */
int geomlib_tangent_compute_streaming(const geomlib_trimesh *mesh,
                                      const geomlib_tangent_options *opts,
                                      geomlib_tangent_field *out);

/*
 * Mikkelsen-compatible tangent spaces (per-corner, unindexed output).
 *
 * Welds vertices that are bit-identical in position, normal and UV, computes
 * raw per-face tangents from UV gradients, averages them per
 * (welded vertex, UV orientation) group weighted by corner angle, then
 * orthonormalizes against the vertex normal. Every face corner receives one
 * vec4. Degenerate faces inherit a neighbouring frame. Results are independent
 * of face and vertex order.
 *
 * `opts->per_corner` is ignored; output is per-corner by default, matching the
 * standard. Set `opts->per_vertex` to collapse the result to one frame per
 * source vertex (vertex_count entries) with SEAM/DEGENERATE/ZERO_UV flags, for
 * callers that want an indexed per-vertex buffer; a seam vertex takes the frame
 * of its larger (corner-angle weighted) orientation group, so the collapse is
 * independent of face order. In the default per-corner mode `out->flags` is
 * also filled, one byte per face corner, with the same flag bits SWTA reports
 * (SEAM when the corner's welded vertex is touched by both UV orientations;
 * DEGENERATE/ZERO_UV when the corner's face has zero UV or position area).
 */
int geomlib_mikktspace_compute(const geomlib_trimesh *mesh,
                               const geomlib_tangent_options *opts,
                               geomlib_tangent_field *out);

/*
 * Split UV seams so every vertex carries a single, consistent UV orientation.
 *
 * geomlib stores one UV per vertex, so a vertex shared by triangles whose UVs
 * wind in opposite directions (a mirrored chart touching an unmirrored one, or
 * a UV wrap) cannot have a well-defined tangent. SWTA reports these as
 * GEOMLIB_TANGENT_FLAG_SEAM; this helper resolves them by duplicating the
 * offending vertices once per UV orientation, so the output mesh is pre-split
 * and SWTA runs without ambiguity.
 *
 * The duplicates carry bit-identical position/normal/UV (that is what makes the
 * mesh unambiguous for SWTA, which keys seam state per source index). Note that
 * MikkTSpace welds by that same attribute tuple, so it welds the copies back
 * together and continues to report the seam -- which is correct for it: it
 * handles seams internally and does not need the split. Use this helper when
 * driving SWTA; MikkTSpace does not require it.
 *
 * `mesh` is not modified. `out` must be uninitialized or freshly freed; it is
 * initialized here and the caller frees it with geomlib_trimesh_free(). The
 * split preserves positions, normals and UVs, the triangle count and the
 * surface itself; only vertex indices are renumbered. Vertices not on a seam
 * are carried over unchanged.
 *
 * Returns the number of vertex splits performed (>= 0), matching
 * geomlib_split_nonmanifold_vertices, or a negative GEOMLIB_MESH_* error code.
 */
int geomlib_tangent_split_seams(const geomlib_trimesh *mesh, geomlib_trimesh *out);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_TANGENT_H */
