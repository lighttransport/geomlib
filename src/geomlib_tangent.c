/*
 * geomlib - Tangent-space frames (see geomlib_tangent.h)
 *
 * Clean-room implementations derived from published descriptions:
 *  - Lengyel, "Computing Tangent Space Basis Vectors for an Arbitrary Mesh",
 *    Terathon 2001 (UV-gradient accumulation, Gram-Schmidt, handedness).
 *  - Mikkelsen, "Simulation of Wrinkled Surfaces Revisited", MSc thesis 2008,
 *    and the MikktSpace interface standard (welding, angle weighting,
 *    orientation-preserving grouping, degenerate inheritance).
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_tangent.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define TANGENT_LEN2_EPS 1e-20f
#define TANGENT_WELD_EMPTY 0xFFFFFFFFu

enum {
    TANGENT_ST_POS = 1u,
    TANGENT_ST_NEG = 2u,
    TANGENT_ST_VALID = 4u,
    TANGENT_ST_SEEN = 8u
};

typedef struct {
    geomlib_vec3 sdir; /* dP/du */
    geomlib_vec3 tdir; /* dP/dv */
    float det;         /* signed UV area */
    int valid;         /* non-zero UV area and non-zero position area */
} tangent_deriv;

/* ------------------------------------------------------------------------- */
/* Small vector helpers                                                      */
/* ------------------------------------------------------------------------- */

static float tangent_clampf(float x, float lo, float hi)
{
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

static geomlib_vec3 tangent_normalize_or(geomlib_vec3 v, geomlib_vec3 fallback)
{
    float l2 = geomlib_vec3_dot(v, v);
    float inv;
    if (!(l2 > TANGENT_LEN2_EPS)) return fallback;
    inv = 1.0f / sqrtf(l2);
    return geomlib_vec3_mul(v, inv);
}

static geomlib_vec3 tangent_fallback(geomlib_vec3 n)
{
    geomlib_vec3 ref;
    geomlib_vec3 t;
    if (fabsf(n.x) < 0.9f) ref = geomlib_vec3_create(1.0f, 0.0f, 0.0f);
    else ref = geomlib_vec3_create(0.0f, 1.0f, 0.0f);
    t = geomlib_vec3_sub(ref, geomlib_vec3_mul(n, geomlib_vec3_dot(ref, n)));
    return tangent_normalize_or(t, geomlib_vec3_create(1.0f, 0.0f, 0.0f));
}

/*
 * Fast arccosine: degree-6 minimax-style polynomial times sqrt(1-|x|).
 * Coefficients are the float32 values pinned in TangentApprox.lean
 * (hex literals keep the C and Lean constants bit-identical).
 */
float geomlib_tangent_acos(float x)
{
    const float c6 = 0x1.271762p-9f;
    const float c5 = -0x1.68da98p-7f;
    const float c4 = 0x1.b642d4p-6f;
    const float c3 = -0x1.8f267ap-5f;
    const float c2 = 0x1.6b77d6p-4f;
    const float c1 = -0x1.b777a8p-3f;
    const float c0 = 0x1.921fb2p+0f;
    float ax = fabsf(x);
    float p;
    float r;
    if (ax > 1.0f) ax = 1.0f;
    p = c6;
    p = p * ax + c5;
    p = p * ax + c4;
    p = p * ax + c3;
    p = p * ax + c2;
    p = p * ax + c1;
    p = p * ax + c0;
    r = p * sqrtf(1.0f - ax);
    return x < 0.0f ? 0x1.921fb6p+1f - r : r;
}

static float tangent_corner_angle(geomlib_vec3 p, geomlib_vec3 a, geomlib_vec3 b)
{
    geomlib_vec3 e1 = geomlib_vec3_sub(a, p);
    geomlib_vec3 e2 = geomlib_vec3_sub(b, p);
    float l1 = sqrtf(geomlib_vec3_dot(e1, e1));
    float l2 = sqrtf(geomlib_vec3_dot(e2, e2));
    float c;
    if (!(l1 > 1e-20f) || !(l2 > 1e-20f)) return 0.0f;
    c = geomlib_vec3_dot(e1, e2) / (l1 * l2);
    return geomlib_tangent_acos(tangent_clampf(c, -1.0f, 1.0f));
}

/* ------------------------------------------------------------------------- */
/* UV-gradient derivatives                                                   */
/* ------------------------------------------------------------------------- */

static tangent_deriv tangent_tri_deriv(const geomlib_trimesh *mesh, size_t tri)
{
    tangent_deriv d;
    size_t base = tri * 3;
    uint32_t i0 = mesh->indices[base + 0];
    uint32_t i1 = mesh->indices[base + 1];
    uint32_t i2 = mesh->indices[base + 2];
    geomlib_vec3 p0 = mesh->vertices[i0];
    geomlib_vec3 p1 = mesh->vertices[i1];
    geomlib_vec3 p2 = mesh->vertices[i2];
    geomlib_vec2 uv0 = mesh->texcoords[i0];
    geomlib_vec2 uv1 = mesh->texcoords[i1];
    geomlib_vec2 uv2 = mesh->texcoords[i2];
    geomlib_vec3 dp1 = geomlib_vec3_sub(p1, p0);
    geomlib_vec3 dp2 = geomlib_vec3_sub(p2, p0);
    float s1 = uv1.x - uv0.x;
    float t1 = uv1.y - uv0.y;
    float s2 = uv2.x - uv0.x;
    float t2 = uv2.y - uv0.y;
    float det = s1 * t2 - s2 * t1;
    geomlib_vec3 area_vec = geomlib_vec3_cross(dp1, dp2);
    float area2 = geomlib_vec3_dot(area_vec, area_vec);

    d.sdir = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    d.tdir = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    d.det = det;
    d.valid = 0;

    if (det != 0.0f && area2 > 0.0f) {
        float inv = 1.0f / det;
        geomlib_vec3 sdir = geomlib_vec3_sub(geomlib_vec3_mul(dp1, t2),
                                             geomlib_vec3_mul(dp2, t1));
        geomlib_vec3 tdir = geomlib_vec3_sub(geomlib_vec3_mul(dp2, s1),
                                             geomlib_vec3_mul(dp1, s2));
        d.sdir = geomlib_vec3_mul(sdir, inv);
        d.tdir = geomlib_vec3_mul(tdir, inv);
        d.valid = 1;
    }
    return d;
}

/*
 * Orthonormalize the accumulated u-derivative against n, derive the handedness
 * from the accumulated v-derivative, and return the framed basis. When the
 * accumulation is degenerate a deterministic fallback frame is used.
 */
static void tangent_finalize(geomlib_vec3 acc_s, geomlib_vec3 acc_t,
                             geomlib_vec3 n_in, int default_sign,
                             geomlib_vec3 *out_t, float *out_w,
                             geomlib_vec3 *out_b)
{
    geomlib_vec3 n = tangent_normalize_or(n_in, geomlib_vec3_create(0.0f, 0.0f, 1.0f));
    geomlib_vec3 t = geomlib_vec3_sub(acc_s,
                                      geomlib_vec3_mul(n, geomlib_vec3_dot(n, acc_s)));
    geomlib_vec3 c;
    float at2;
    float w;

    t = tangent_normalize_or(t, tangent_fallback(n));
    t = geomlib_vec3_sub(t, geomlib_vec3_mul(n, geomlib_vec3_dot(n, t)));
    t = tangent_normalize_or(t, tangent_fallback(n));

    c = geomlib_vec3_cross(n, t);
    at2 = geomlib_vec3_dot(acc_t, acc_t);
    if (at2 <= TANGENT_LEN2_EPS) {
        w = (float)default_sign;
    } else {
        w = geomlib_vec3_dot(c, acc_t) < 0.0f ? -1.0f : 1.0f;
    }

    *out_t = t;
    *out_w = w;
    *out_b = geomlib_vec3_mul(c, w);
}

/* ------------------------------------------------------------------------- */
/* Input validation and temporary normals                                    */
/* ------------------------------------------------------------------------- */

static int tangent_validate(const geomlib_trimesh *mesh)
{
    size_t i;
    if (!mesh || !mesh->vertices || !mesh->indices || !mesh->texcoords) {
        return GEOMLIB_MESH_ERROR_INVALID;
    }
    if (mesh->vertex_count == 0 || mesh->triangle_count == 0) {
        return GEOMLIB_MESH_ERROR_INVALID;
    }
    for (i = 0; i < mesh->triangle_count * 3; ++i) {
        if (mesh->indices[i] >= mesh->vertex_count) {
            return GEOMLIB_MESH_ERROR_INVALID;
        }
    }
    return GEOMLIB_MESH_SUCCESS;
}

static geomlib_vec3 *tangent_normals_temp(const geomlib_trimesh *mesh)
{
    size_t V = mesh->vertex_count;
    size_t t;
    geomlib_vec3 *n = (geomlib_vec3 *)calloc(V ? V : 1, sizeof(geomlib_vec3));
    if (!n) return NULL;
    for (t = 0; t < mesh->triangle_count; ++t) {
        const uint32_t *idx = &mesh->indices[t * 3];
        geomlib_vec3 p0 = mesh->vertices[idx[0]];
        geomlib_vec3 p1 = mesh->vertices[idx[1]];
        geomlib_vec3 p2 = mesh->vertices[idx[2]];
        geomlib_vec3 fn = geomlib_vec3_cross(geomlib_vec3_sub(p1, p0),
                                             geomlib_vec3_sub(p2, p0));
        n[idx[0]] = geomlib_vec3_add(n[idx[0]], fn);
        n[idx[1]] = geomlib_vec3_add(n[idx[1]], fn);
        n[idx[2]] = geomlib_vec3_add(n[idx[2]], fn);
    }
    for (t = 0; t < V; ++t) {
        n[t] = tangent_normalize_or(n[t], geomlib_vec3_create(0.0f, 0.0f, 1.0f));
    }
    return n;
}

static const geomlib_vec3 *tangent_resolve_normals(const geomlib_trimesh *mesh,
                                                   bool allow_temp,
                                                   geomlib_vec3 **temp_out)
{
    *temp_out = NULL;
    if (mesh->normals) return mesh->normals;
    if (!allow_temp) return NULL;
    *temp_out = tangent_normals_temp(mesh);
    return *temp_out;
}

/* ------------------------------------------------------------------------- */
/* Output field                                                              */
/* ------------------------------------------------------------------------- */

geomlib_tangent_options geomlib_tangent_options_default(void)
{
    geomlib_tangent_options o;
    o.compute_bitangent = false;
    o.per_corner = false;
    o.compute_missing_normals = true;
    o.per_vertex = false;
    return o;
}

geomlib_tangent_field geomlib_tangent_field_create(size_t count, bool per_corner)
{
    geomlib_tangent_field f;
    size_t n = count ? count : 1;
    f.tangents = (geomlib_vec4 *)calloc(n, sizeof(geomlib_vec4));
    f.bitangents = NULL;
    /* Flags are allocated by the compute routine when the algorithm reports
     * them (SWTA in either mode); created NULL here so a caller that never runs
     * a flag-producing algorithm sees an explicit NULL, not a zeroed array. */
    f.flags = NULL;
    f.count = count;
    f.per_corner = per_corner;
    if (!f.tangents) geomlib_tangent_field_free(&f);
    return f;
}

void geomlib_tangent_field_free(geomlib_tangent_field *f)
{
    if (!f) return;
    free(f->tangents);
    free(f->bitangents);
    free(f->flags);
    f->tangents = NULL;
    f->bitangents = NULL;
    f->flags = NULL;
    f->count = 0;
    f->per_corner = false;
}

static int tangent_ensure_field(geomlib_tangent_field *out, size_t expected,
                                bool per_corner, bool need_bitangent,
                                bool want_flags)
{
    if (!out->tangents || out->count != expected || out->per_corner != per_corner) {
        geomlib_tangent_field_free(out);
        *out = geomlib_tangent_field_create(expected, per_corner);
    }
    if (!out->tangents) return GEOMLIB_MESH_ERROR_MEMORY;
    if (want_flags) {
        if (!out->flags) {
            out->flags = (uint8_t *)calloc(expected ? expected : 1, sizeof(uint8_t));
            if (!out->flags) return GEOMLIB_MESH_ERROR_MEMORY;
        }
    } else if (out->flags) {
        /* This algorithm does not report flags; drop any left by a previous
         * run on the same field so the pointer stays consistent with the
         * documented contract. */
        free(out->flags);
        out->flags = NULL;
    }
    if (need_bitangent) {
        if (!out->bitangents) {
            out->bitangents = (geomlib_vec3 *)calloc(expected ? expected : 1,
                                                     sizeof(geomlib_vec3));
            if (!out->bitangents) return GEOMLIB_MESH_ERROR_MEMORY;
        }
    } else if (out->bitangents) {
        /* The caller reused a field from an earlier compute_bitangent run but
         * no longer wants bitangents. Free and clear rather than leaving the
         * previous mesh's data behind a non-NULL pointer. */
        free(out->bitangents);
        out->bitangents = NULL;
    }
    out->count = expected;
    out->per_corner = per_corner;
    return GEOMLIB_MESH_SUCCESS;
}

/* ------------------------------------------------------------------------- */
/* Streaming Weighted Tangent Accumulation (SWTA)                            */
/* ------------------------------------------------------------------------- */

/* Per-vertex diagnostic flags from the SWTA accumulation state. Shared by the
 * per-vertex and per-corner emitters so both report identical flags. */
static uint8_t tangent_swta_flags(uint8_t st)
{
    uint8_t flags = 0;
    if (!(st & TANGENT_ST_VALID)) flags |= GEOMLIB_TANGENT_FLAG_DEGENERATE;
    if ((st & TANGENT_ST_POS) && (st & TANGENT_ST_NEG))
        flags |= GEOMLIB_TANGENT_FLAG_SEAM;
    if ((st & TANGENT_ST_SEEN) && !(st & TANGENT_ST_VALID))
        flags |= GEOMLIB_TANGENT_FLAG_ZERO_UV;
    return flags;
}

int geomlib_tangent_compute_streaming(const geomlib_trimesh *mesh,
                                      const geomlib_tangent_options *opts,
                                      geomlib_tangent_field *out)
{
    geomlib_tangent_options local;
    const geomlib_vec3 *normals;
    geomlib_vec3 *temp_normals = NULL;
    geomlib_vec3 *acc_s = NULL;
    geomlib_vec3 *acc_t = NULL;
    uint8_t *state = NULL;
    geomlib_vec3 *ft = NULL;
    geomlib_vec3 *fb = NULL;
    float *fw = NULL;
    size_t V;
    size_t T;
    size_t expected;
    size_t tri;
    size_t v;
    bool per_corner;
    int rc;

    if (!out) return GEOMLIB_MESH_ERROR_INVALID;
    rc = tangent_validate(mesh);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;

    local = geomlib_tangent_options_default();
    if (!opts) opts = &local;

    V = mesh->vertex_count;
    T = mesh->triangle_count;
    per_corner = opts->per_corner;
    expected = per_corner ? T * 3 : V;

    normals = tangent_resolve_normals(mesh, opts->compute_missing_normals,
                                      &temp_normals);
    if (!normals) return GEOMLIB_MESH_ERROR_INVALID;

    acc_s = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    acc_t = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    state = (uint8_t *)calloc(V, sizeof(uint8_t));
    if (!acc_s || !acc_t || !state) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }

    for (tri = 0; tri < T; ++tri) {
        tangent_deriv d = tangent_tri_deriv(mesh, tri);
        const uint32_t *idx = &mesh->indices[tri * 3];
        int sigma = d.det > 0.0f ? 1 : (d.det < 0.0f ? -1 : 0);
        if (d.valid) {
            /* Accumulate unit face directions so UV slivers cannot dominate. */
            geomlib_vec3 su = tangent_normalize_or(d.sdir,
                                                   geomlib_vec3_create(0.0f, 0.0f, 0.0f));
            geomlib_vec3 tu = tangent_normalize_or(d.tdir,
                                                   geomlib_vec3_create(0.0f, 0.0f, 0.0f));
            int k;
            for (k = 0; k < 3; ++k) {
                uint32_t iv = idx[k];
                uint32_t ia = idx[(k + 1) % 3];
                uint32_t ib = idx[(k + 2) % 3];
                float ang = tangent_corner_angle(mesh->vertices[iv],
                                                 mesh->vertices[ia],
                                                 mesh->vertices[ib]);
                acc_s[iv] = geomlib_vec3_add(acc_s[iv],
                                             geomlib_vec3_mul(su, ang));
                acc_t[iv] = geomlib_vec3_add(acc_t[iv],
                                             geomlib_vec3_mul(tu, ang));
                state[iv] |= (uint8_t)(TANGENT_ST_VALID | TANGENT_ST_SEEN);
                if (sigma > 0) state[iv] |= TANGENT_ST_POS;
                else if (sigma < 0) state[iv] |= TANGENT_ST_NEG;
            }
        } else {
            state[idx[0]] |= TANGENT_ST_SEEN;
            state[idx[1]] |= TANGENT_ST_SEEN;
            state[idx[2]] |= TANGENT_ST_SEEN;
        }
    }

    rc = tangent_ensure_field(out, expected, per_corner,
                              opts->compute_bitangent, true);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;

    if (!per_corner) {
        for (v = 0; v < V; ++v) {
            geomlib_vec3 t3;
            geomlib_vec3 b3;
            float w;
            tangent_finalize(acc_s[v], acc_t[v], normals[v], 1, &t3, &w, &b3);
            out->tangents[v] = geomlib_vec4_create(t3.x, t3.y, t3.z, w);
            if (out->bitangents) out->bitangents[v] = b3;
            out->flags[v] = tangent_swta_flags(state[v]);
        }
    } else {
        ft = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
        fw = (float *)calloc(V, sizeof(float));
        if (opts->compute_bitangent) fb = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
        if (!ft || !fw || (opts->compute_bitangent && !fb)) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto cleanup;
        }
        for (v = 0; v < V; ++v) {
            geomlib_vec3 scratch_b;
            tangent_finalize(acc_s[v], acc_t[v], normals[v], 1,
                             &ft[v], &fw[v], fb ? &fb[v] : &scratch_b);
        }
        /* Corner flags mirror the source vertex's diagnostic state, so a caller
         * using per-corner output can still find seams without a second
         * per-vertex pass. */
        for (tri = 0; tri < T; ++tri) {
            const uint32_t *idx = &mesh->indices[tri * 3];
            int k;
            for (k = 0; k < 3; ++k) {
                uint32_t iv = idx[k];
                size_t c = tri * 3 + (size_t)k;
                out->tangents[c] = geomlib_vec4_create(ft[iv].x, ft[iv].y,
                                                       ft[iv].z, fw[iv]);
                if (out->bitangents && fb) out->bitangents[c] = fb[iv];
                out->flags[c] = tangent_swta_flags(state[iv]);
            }
        }
    }

    rc = GEOMLIB_MESH_SUCCESS;

cleanup:
    free(acc_s);
    free(acc_t);
    free(state);
    free(ft);
    free(fw);
    free(fb);
    free(temp_normals);
    return rc;
}

/* ------------------------------------------------------------------------- */
/* Mikkelsen-compatible per-corner tangent spaces                            */
/* ------------------------------------------------------------------------- */

static uint32_t tangent_float_bits(float f)
{
    uint32_t u;
    if (f == 0.0f) f = 0.0f; /* normalise -0.0 to +0.0 */
    memcpy(&u, &f, sizeof(u));
    return u;
}

static uint32_t tangent_vertex_hash(const geomlib_trimesh *mesh,
                                    const geomlib_vec3 *normals, uint32_t i)
{
    uint32_t h = 2166136261u;
    uint32_t vals[8];
    int k;
    vals[0] = tangent_float_bits(mesh->vertices[i].x);
    vals[1] = tangent_float_bits(mesh->vertices[i].y);
    vals[2] = tangent_float_bits(mesh->vertices[i].z);
    vals[3] = tangent_float_bits(normals[i].x);
    vals[4] = tangent_float_bits(normals[i].y);
    vals[5] = tangent_float_bits(normals[i].z);
    vals[6] = tangent_float_bits(mesh->texcoords[i].x);
    vals[7] = tangent_float_bits(mesh->texcoords[i].y);
    for (k = 0; k < 8; ++k) {
        h ^= vals[k];
        h *= 16777619u;
    }
    return h;
}

static int tangent_vertex_equal(const geomlib_trimesh *mesh,
                                const geomlib_vec3 *normals,
                                uint32_t i, uint32_t j)
{
    return tangent_float_bits(mesh->vertices[i].x) == tangent_float_bits(mesh->vertices[j].x) &&
           tangent_float_bits(mesh->vertices[i].y) == tangent_float_bits(mesh->vertices[j].y) &&
           tangent_float_bits(mesh->vertices[i].z) == tangent_float_bits(mesh->vertices[j].z) &&
           tangent_float_bits(normals[i].x) == tangent_float_bits(normals[j].x) &&
           tangent_float_bits(normals[i].y) == tangent_float_bits(normals[j].y) &&
           tangent_float_bits(normals[i].z) == tangent_float_bits(normals[j].z) &&
           tangent_float_bits(mesh->texcoords[i].x) == tangent_float_bits(mesh->texcoords[j].x) &&
           tangent_float_bits(mesh->texcoords[i].y) == tangent_float_bits(mesh->texcoords[j].y);
}

static int tangent_build_weld(const geomlib_trimesh *mesh,
                              const geomlib_vec3 *normals,
                              uint32_t *weld)
{
    size_t V = mesh->vertex_count;
    size_t cap = 16;
    uint32_t *table;
    uint32_t mask;
    size_t i;

    while (cap < V * 2) cap <<= 1;
    table = (uint32_t *)malloc(cap * sizeof(uint32_t));
    if (!table) return GEOMLIB_MESH_ERROR_MEMORY;
    memset(table, 0xFF, cap * sizeof(uint32_t));
    mask = (uint32_t)(cap - 1);

    for (i = 0; i < V; ++i) {
        uint32_t h = tangent_vertex_hash(mesh, normals, (uint32_t)i);
        size_t slot = (size_t)(h & mask);
        for (;;) {
            uint32_t rep = table[slot];
            if (rep == TANGENT_WELD_EMPTY) {
                table[slot] = (uint32_t)i;
                weld[i] = (uint32_t)i;
                break;
            }
            if (tangent_vertex_equal(mesh, normals, (uint32_t)i, rep)) {
                weld[i] = rep;
                break;
            }
            slot = (slot + 1) & mask;
        }
    }
    free(table);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_mikktspace_compute(const geomlib_trimesh *mesh,
                               const geomlib_tangent_options *opts,
                               geomlib_tangent_field *out)
{
    geomlib_tangent_options local;
    const geomlib_vec3 *normals;
    geomlib_vec3 *temp_normals = NULL;
    uint32_t *weld = NULL;
    int8_t *face_sign = NULL;
    geomlib_vec3 *acc_sp = NULL;
    geomlib_vec3 *acc_tp = NULL;
    geomlib_vec3 *acc_sn = NULL;
    geomlib_vec3 *acc_tn = NULL;
    float *wgt_p = NULL;
    float *wgt_n = NULL;
    uint8_t *has_pos = NULL;
    uint8_t *has_neg = NULL;
    geomlib_vec3 *frame_p = NULL;
    geomlib_vec3 *frame_n = NULL;
    float *w_p = NULL;
    float *w_n = NULL;
    size_t V;
    size_t T;
    size_t i;
    size_t tri;
    int rc;

    if (!out) return GEOMLIB_MESH_ERROR_INVALID;
    rc = tangent_validate(mesh);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;

    local = geomlib_tangent_options_default();
    if (!opts) opts = &local;

    V = mesh->vertex_count;
    T = mesh->triangle_count;

    normals = tangent_resolve_normals(mesh, opts->compute_missing_normals,
                                      &temp_normals);
    if (!normals) return GEOMLIB_MESH_ERROR_INVALID;

    weld = (uint32_t *)malloc(V * sizeof(uint32_t));
    face_sign = (int8_t *)malloc(T * sizeof(int8_t));
    acc_sp = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    acc_tp = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    acc_sn = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    acc_tn = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    wgt_p = (float *)calloc(V, sizeof(float));
    wgt_n = (float *)calloc(V, sizeof(float));
    has_pos = (uint8_t *)calloc(V, sizeof(uint8_t));
    has_neg = (uint8_t *)calloc(V, sizeof(uint8_t));
    frame_p = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    frame_n = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    w_p = (float *)calloc(V, sizeof(float));
    w_n = (float *)calloc(V, sizeof(float));
    if (!weld || !face_sign || !acc_sp || !acc_tp || !acc_sn || !acc_tn ||
        !wgt_p || !wgt_n ||
        !has_pos || !has_neg || !frame_p || !frame_n || !w_p || !w_n) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }

    rc = tangent_build_weld(mesh, normals, weld);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;

    /* Accumulate raw face tangents per (welded vertex, orientation) group. */
    for (tri = 0; tri < T; ++tri) {
        tangent_deriv d = tangent_tri_deriv(mesh, tri);
        const uint32_t *idx = &mesh->indices[tri * 3];
        int sigma = d.det > 0.0f ? 1 : (d.det < 0.0f ? -1 : 0);
        int k;
        face_sign[tri] = (int8_t)(d.valid ? sigma : 0);
        if (!d.valid) continue;
        {
            /* The standard averages unit face tangents, not raw derivative
             * magnitudes, so sliver triangles do not dominate. */
            geomlib_vec3 su = tangent_normalize_or(d.sdir,
                                                   geomlib_vec3_create(0.0f, 0.0f, 0.0f));
            geomlib_vec3 tu = tangent_normalize_or(d.tdir,
                                                   geomlib_vec3_create(0.0f, 0.0f, 0.0f));
            for (k = 0; k < 3; ++k) {
                uint32_t iv = idx[k];
                uint32_t ia = idx[(k + 1) % 3];
                uint32_t ib = idx[(k + 2) % 3];
                uint32_t rep = weld[iv];
                float ang = tangent_corner_angle(mesh->vertices[iv],
                                                 mesh->vertices[ia],
                                                 mesh->vertices[ib]);
                if (sigma > 0) {
                    acc_sp[rep] = geomlib_vec3_add(acc_sp[rep],
                                                   geomlib_vec3_mul(su, ang));
                    acc_tp[rep] = geomlib_vec3_add(acc_tp[rep],
                                                   geomlib_vec3_mul(tu, ang));
                    wgt_p[rep] += ang;
                    has_pos[rep] = 1;
                } else if (sigma < 0) {
                    acc_sn[rep] = geomlib_vec3_add(acc_sn[rep],
                                                   geomlib_vec3_mul(su, ang));
                    acc_tn[rep] = geomlib_vec3_add(acc_tn[rep],
                                                   geomlib_vec3_mul(tu, ang));
                    wgt_n[rep] += ang;
                    has_neg[rep] = 1;
                }
            }
        }
    }

    /* Finalise one orthonormal frame per group. */
    for (i = 0; i < V; ++i) {
        geomlib_vec3 scratch_b;
        if (has_pos[i]) {
            tangent_finalize(acc_sp[i], acc_tp[i], normals[i], 1,
                             &frame_p[i], &w_p[i], &scratch_b);
        }
        if (has_neg[i]) {
            tangent_finalize(acc_sn[i], acc_tn[i], normals[i], -1,
                             &frame_n[i], &w_n[i], &scratch_b);
        }
    }

    if (opts->per_vertex) {
        /* Collapse the per-corner result to one frame per *source* vertex. A
         * source vertex may belong to several (weld, orientation) groups when
         * it sits on a mirror seam; in that case we mark it SEAM and pick the
         * group with the larger accumulated corner-angle weight. Choosing by
         * weight (not by first-seen corner) keeps the collapse independent of
         * face order, matching the documented contract; ties fall back to the
         * positive-orientation group, also order-independent. */
        uint8_t *vstate = (uint8_t *)calloc(V, sizeof(uint8_t));
        geomlib_vec3 *vt = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
        float *vw = (float *)calloc(V, sizeof(float));
        if (!vstate || !vt || !vw) {
            free(vstate); free(vt); free(vw);
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto cleanup;
        }
        rc = tangent_ensure_field(out, V, false, opts->compute_bitangent, true);
        if (rc != GEOMLIB_MESH_SUCCESS) {
            free(vstate); free(vt); free(vw);
            goto cleanup;
        }

        /* Per source vertex, record which orientation groups touch it and
         * whether any non-degenerate face did (the same state SWTA reports). A
         * degenerate face (face_sign 0) contributes neither orientation, only
         * the SEEN bit, so it cannot manufacture a spurious SEAM. The frame
         * itself is chosen below from the group weights, not here. */
        for (tri = 0; tri < T; ++tri) {
            const uint32_t *idx = &mesh->indices[tri * 3];
            int8_t fs = face_sign[tri];
            int k;
            for (k = 0; k < 3; ++k) {
                uint32_t iv = idx[k];
                uint32_t rep = weld[iv];
                if (fs < 0) {
                    vstate[iv] |= TANGENT_ST_NEG;
                    if (has_neg[rep]) vstate[iv] |= TANGENT_ST_VALID;
                } else if (fs > 0) {
                    vstate[iv] |= TANGENT_ST_POS;
                    if (has_pos[rep]) vstate[iv] |= TANGENT_ST_VALID;
                }
                vstate[iv] |= TANGENT_ST_SEEN;
            }
        }

        /* Choose each vertex's frame from its orientation groups. When the
         * source vertex touches both orientations (a mirror seam) pick the
         * welded group with the larger accumulated corner-angle weight; ties go
         * to the positive orientation. Both rules depend only on the geometry,
         * not on face iteration order, so the result is order-independent. */
        for (i = 0; i < V; ++i) {
            uint32_t rep = weld[i];
            int pos_seen = (vstate[i] & TANGENT_ST_POS) != 0;
            int neg_seen = (vstate[i] & TANGENT_ST_NEG) != 0;
            int pick_neg;
            if (pos_seen && neg_seen) {
                pick_neg = wgt_n[rep] > wgt_p[rep];
            } else {
                pick_neg = neg_seen;
            }
            if (pick_neg && has_neg[rep]) {
                vt[i] = frame_n[rep];
                vw[i] = w_n[rep];
            } else if (has_pos[rep]) {
                vt[i] = frame_p[rep];
                vw[i] = w_p[rep];
            } else if (has_neg[rep]) {
                vt[i] = frame_n[rep];
                vw[i] = w_n[rep];
            }
        }

        for (i = 0; i < V; ++i) {
            uint8_t flags = 0;
            if (!(vstate[i] & TANGENT_ST_VALID)) {
                /* No non-degenerate incident face: fall back deterministically. */
                geomlib_vec3 nv = tangent_normalize_or(
                    normals[i], geomlib_vec3_create(0.0f, 0.0f, 1.0f));
                vt[i] = tangent_fallback(nv);
                vw[i] = 1.0f;
                flags |= GEOMLIB_TANGENT_FLAG_DEGENERATE;
                if (vstate[i] & TANGENT_ST_SEEN)
                    flags |= GEOMLIB_TANGENT_FLAG_ZERO_UV;
            }
            if ((vstate[i] & TANGENT_ST_POS) && (vstate[i] & TANGENT_ST_NEG))
                flags |= GEOMLIB_TANGENT_FLAG_SEAM;

            out->tangents[i] = geomlib_vec4_create(vt[i].x, vt[i].y, vt[i].z, vw[i]);
            out->flags[i] = flags;
            if (out->bitangents) {
                geomlib_vec3 nv = tangent_normalize_or(
                    normals[i], geomlib_vec3_create(0.0f, 0.0f, 1.0f));
                out->bitangents[i] = geomlib_vec3_mul(geomlib_vec3_cross(nv, vt[i]), vw[i]);
            }
        }

        free(vstate); free(vt); free(vw);
        rc = GEOMLIB_MESH_SUCCESS;
        goto cleanup;
    }

    rc = tangent_ensure_field(out, T * 3, true, opts->compute_bitangent, true);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    for (tri = 0; tri < T; ++tri) {
        const uint32_t *idx = &mesh->indices[tri * 3];
        int8_t fs = face_sign[tri];
        int k;
        for (k = 0; k < 3; ++k) {
            uint32_t iv = idx[k];
            uint32_t rep = weld[iv];
            geomlib_vec3 t3;
            float w;
            uint8_t flags = 0;
            size_t c = tri * 3 + (size_t)k;

            if (fs > 0) {
                t3 = frame_p[rep];
                w = w_p[rep];
            } else if (fs < 0) {
                t3 = frame_n[rep];
                w = w_n[rep];
            } else if (has_pos[rep]) {
                t3 = frame_p[rep];
                w = w_p[rep];
            } else if (has_neg[rep]) {
                t3 = frame_n[rep];
                w = w_n[rep];
            } else {
                geomlib_vec3 nv = tangent_normalize_or(
                    normals[iv], geomlib_vec3_create(0.0f, 0.0f, 1.0f));
                t3 = tangent_fallback(nv);
                w = 1.0f;
            }
            /* Per-corner diagnostics (same bits SWTA reports). A degenerate face
             * (fs 0) has zero UV/position area; a corner whose welded vertex is
             * touched by both UV orientations sits on a mirror seam. */
            if (fs == 0)
                flags |= GEOMLIB_TANGENT_FLAG_DEGENERATE | GEOMLIB_TANGENT_FLAG_ZERO_UV;
            if (has_pos[rep] && has_neg[rep])
                flags |= GEOMLIB_TANGENT_FLAG_SEAM;
            out->flags[c] = flags;
            out->tangents[c] = geomlib_vec4_create(t3.x, t3.y, t3.z, w);
            if (out->bitangents) {
                geomlib_vec3 nv = tangent_normalize_or(
                    normals[iv], geomlib_vec3_create(0.0f, 0.0f, 1.0f));
                out->bitangents[c] = geomlib_vec3_mul(geomlib_vec3_cross(nv, t3), w);
            }
        }
    }

    rc = GEOMLIB_MESH_SUCCESS;

cleanup:
    free(weld);
    free(face_sign);
    free(acc_sp);
    free(acc_tp);
    free(acc_sn);
    free(acc_tn);
    free(wgt_p);
    free(wgt_n);
    free(has_pos);
    free(has_neg);
    free(frame_p);
    free(frame_n);
    free(w_p);
    free(w_n);
    free(temp_normals);
    return rc;
}

/* ------------------------------------------------------------------------- */
/* UV seam splitting                                                         */
/* ------------------------------------------------------------------------- */

int geomlib_tangent_split_seams(const geomlib_trimesh *mesh, geomlib_trimesh *out)
{
    size_t V;
    size_t T;
    size_t i;
    size_t tri;
    int8_t *face_sign = NULL;
    uint8_t *has_pos = NULL;
    uint8_t *has_neg = NULL;
    /* Per source vertex: the index of its positive- and negative-orientation
     * copy in the output. A vertex on a seam gets two distinct copies; every
     * other vertex has a single copy that both slots alias. Note that index 0
     * is a valid output index, so validity is tracked by has_pos/has_neg (the
     * seam test), never by testing a copy index against zero. */
    uint32_t *copy_pos = NULL;
    uint32_t *copy_neg = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;
    int splits = 0;

    if (!out) return -GEOMLIB_MESH_ERROR_INVALID;
    rc = tangent_validate(mesh);
    if (rc != GEOMLIB_MESH_SUCCESS) return -rc;

    V = mesh->vertex_count;
    T = mesh->triangle_count;

    face_sign = (int8_t *)malloc(T * sizeof(int8_t));
    has_pos = (uint8_t *)calloc(V, sizeof(uint8_t));
    has_neg = (uint8_t *)calloc(V, sizeof(uint8_t));
    copy_pos = (uint32_t *)calloc(V, sizeof(uint32_t));
    copy_neg = (uint32_t *)calloc(V, sizeof(uint32_t));
    if (!face_sign || !has_pos || !has_neg || !copy_pos || !copy_neg) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }

    /* First pass: classify every face's UV orientation and note, per vertex,
     * which orientations touch it. */
    for (tri = 0; tri < T; ++tri) {
        tangent_deriv d = tangent_tri_deriv(mesh, tri);
        int sigma = d.det > 0.0f ? 1 : (d.det < 0.0f ? -1 : 0);
        int k;
        face_sign[tri] = (int8_t)sigma;
        for (k = 0; k < 3; ++k) {
            uint32_t iv = mesh->indices[tri * 3 + (size_t)k];
            if (sigma > 0) has_pos[iv] = 1;
            else if (sigma < 0) has_neg[iv] = 1;
        }
    }

    rc = geomlib_trimesh_init(out, V, T);
    if (rc != GEOMLIB_MESH_SUCCESS) {
        out->vertices = NULL; /* leave a state free() tolerates */
        out->indices = NULL;
        goto cleanup;
    }

    /* Emit the copies. A non-seam vertex is copied once and both orientation
     * slots alias that copy; a seam vertex gets one copy per orientation. */
    for (i = 0; i < V; ++i) {
        geomlib_vec3 n;
        geomlib_vec2 uv;
        int has_n = mesh->normals != NULL;
        bool seam = has_pos[i] && has_neg[i];

        if (has_n) n = mesh->normals[i];
        uv = mesh->texcoords[i];

        if (!seam) {
            uint32_t v = (uint32_t)out->vertex_count;
            rc = geomlib_trimesh_add_vertex(out, mesh->vertices[i],
                                            has_n ? &n : NULL, &uv);
            if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
            copy_pos[i] = v;
            copy_neg[i] = v;
            continue;
        }

        if (has_pos[i]) {
            copy_pos[i] = (uint32_t)out->vertex_count;
            rc = geomlib_trimesh_add_vertex(out, mesh->vertices[i],
                                            has_n ? &n : NULL, &uv);
            if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
        }
        if (has_neg[i]) {
            copy_neg[i] = (uint32_t)out->vertex_count;
            rc = geomlib_trimesh_add_vertex(out, mesh->vertices[i],
                                            has_n ? &n : NULL, &uv);
            if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
            splits++;
        }
    }

    /* Second pass: renumber each corner to the copy matching its face's
     * orientation. Faces with zero UV area (sigma 0), and vertices that only
     * appear in one orientation, fall back to whichever copy exists. */
    for (tri = 0; tri < T; ++tri) {
        uint32_t remapped[3];
        int sigma = face_sign[tri];
        int k;
        for (k = 0; k < 3; ++k) {
            uint32_t iv = mesh->indices[tri * 3 + (size_t)k];
            bool seam = has_pos[iv] && has_neg[iv];
            if (!seam) remapped[k] = copy_pos[iv];
            else if (sigma < 0 && has_neg[iv]) remapped[k] = copy_neg[iv];
            else remapped[k] = copy_pos[iv];
        }
        rc = geomlib_trimesh_add_triangle(out, remapped[0], remapped[1], remapped[2]);
        if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    }

    rc = splits;

cleanup:
    if (rc < 0) geomlib_trimesh_free(out);
    free(face_sign);
    free(has_pos);
    free(has_neg);
    free(copy_pos);
    free(copy_neg);
    return rc;
}
