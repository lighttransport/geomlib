/* Swept volume via min-over-poses of the posed mesh SDF.
 * See docs/contracts/swept_volume.md. */
#include "geomlib/geomlib_swept_volume.h"
#include "geomlib/geomlib_parallel.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#if defined(GEOMLIB_HAVE_TINYVDB)
#include "tinyvdb_sparse.h"
#endif

geomlib_swept_volume_params geomlib_swept_volume_params_default(void) {
    geomlib_swept_volume_params p;
    memset(&p, 0, sizeof(p));
    p.voxel_size = 0.05f;
    p.padding = 2.0f;
    p.max_step = 0.5f;
    p.max_poses = 0;
    p.num_threads = 0;
    return p;
}

/* Rigid pose as rotation quaternion (w,x,y,z) + translation. */
typedef struct rpose {
    double q[4];
    double t[3];
} rpose;

static void mat_to_quat(const float *m, double q[4]) {
    /* R(r,c) = m[c*4 + r]; Shepperd's method. */
    double r00 = m[0], r11 = m[5], r22 = m[10];
    double tr = r00 + r11 + r22;
    if (tr > 0.0) {
        double s = sqrt(tr + 1.0) * 2.0;
        q[0] = 0.25 * s;
        q[1] = (m[6] - m[9]) / s;
        q[2] = (m[8] - m[2]) / s;
        q[3] = (m[1] - m[4]) / s;
    } else if (r00 > r11 && r00 > r22) {
        double s = sqrt(1.0 + r00 - r11 - r22) * 2.0;
        q[0] = (m[6] - m[9]) / s;
        q[1] = 0.25 * s;
        q[2] = (m[4] + m[1]) / s;
        q[3] = (m[8] + m[2]) / s;
    } else if (r11 > r22) {
        double s = sqrt(1.0 + r11 - r00 - r22) * 2.0;
        q[0] = (m[8] - m[2]) / s;
        q[1] = (m[4] + m[1]) / s;
        q[2] = 0.25 * s;
        q[3] = (m[9] + m[6]) / s;
    } else {
        double s = sqrt(1.0 + r22 - r00 - r11) * 2.0;
        q[0] = (m[1] - m[4]) / s;
        q[1] = (m[8] + m[2]) / s;
        q[2] = (m[9] + m[6]) / s;
        q[3] = 0.25 * s;
    }
    double l = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    for (int i = 0; i < 4; i++) q[i] /= l;
}

static void quat_to_rot(const double q[4], double R[9]) { /* row-major R[r*3+c] */
    double w = q[0], x = q[1], y = q[2], z = q[3];
    R[0] = 1 - 2 * (y * y + z * z); R[1] = 2 * (x * y - w * z);     R[2] = 2 * (x * z + w * y);
    R[3] = 2 * (x * y + w * z);     R[4] = 1 - 2 * (x * x + z * z); R[5] = 2 * (y * z - w * x);
    R[6] = 2 * (x * z - w * y);     R[7] = 2 * (y * z + w * x);     R[8] = 1 - 2 * (x * x + y * y);
}

static void slerp(const double a[4], const double b_in[4], double s, double out[4]) {
    double b[4] = {b_in[0], b_in[1], b_in[2], b_in[3]};
    double d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
    if (d < 0) { d = -d; for (int i = 0; i < 4; i++) b[i] = -b[i]; }
    double wa, wb;
    if (d > 0.9999995) { wa = 1 - s; wb = s; }
    else {
        double th = acos(d), sn = sin(th);
        wa = sin((1 - s) * th) / sn;
        wb = sin(s * th) / sn;
    }
    double l = 0;
    for (int i = 0; i < 4; i++) { out[i] = wa * a[i] + wb * b[i]; l += out[i] * out[i]; }
    l = sqrt(l);
    for (int i = 0; i < 4; i++) out[i] /= l;
}

static double quat_angle(const double a[4], const double b[4]) {
    double d = fabs(a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]);
    if (d > 1) d = 1;
    return 2.0 * acos(d);
}

/* Evaluated pose: world-to-local rotation (row-major R^T) and world sphere center. */
typedef struct epose {
    float R[9]; /* local-to-world rotation, row-major */
    float t[3];
    float center[3];
} epose;

typedef struct eval_ctx {
    const geomlib_sdf *local;
    geomlib_aabb mesh_box;
    float radius;
    const epose *poses;
    size_t pose_count;
    geomlib_sdf *out;
} eval_ctx;

static float box_distance(const geomlib_aabb *b, float x, float y, float z) {
    float dx = fmaxf(fmaxf(b->min.x - x, x - b->max.x), 0.0f);
    float dy = fmaxf(fmaxf(b->min.y - y, y - b->max.y), 0.0f);
    float dz = fmaxf(fmaxf(b->min.z - z, z - b->max.z), 0.0f);
    return sqrtf(dx * dx + dy * dy + dz * dz);
}

static void eval_rows(size_t begin, size_t end, unsigned tid, void *user) {
    (void)tid;
    eval_ctx *c = (eval_ctx *)user;
    geomlib_sdf *o = c->out;
    const uint32_t nx = o->resolution[0], ny = o->resolution[1];
    const float vs = o->voxel_size;
    size_t start = 0; /* pose to try first: the last minimizer (coherence) */
    for (size_t row = begin; row < end; row++) {
        size_t y = row % ny, z = row / ny;
        for (uint32_t x = 0; x < nx; x++) {
            float p[3] = {o->origin.x + ((float)x + 0.5f) * vs, o->origin.y + ((float)y + 0.5f) * vs,
                          o->origin.z + ((float)z + 0.5f) * vs};
            float best = FLT_MAX;
            for (size_t kk = 0; kk < c->pose_count; kk++) {
                size_t k = (start + kk) % c->pose_count;
                const epose *e = &c->poses[k];
                float dx = p[0] - e->center[0], dy = p[1] - e->center[1], dz = p[2] - e->center[2];
                float lb = sqrtf(dx * dx + dy * dy + dz * dz) - c->radius;
                if (lb >= best) continue;
                float qx = p[0] - e->t[0], qy = p[1] - e->t[1], qz = p[2] - e->t[2];
                geomlib_vec3 l = {e->R[0] * qx + e->R[3] * qy + e->R[6] * qz,
                                  e->R[1] * qx + e->R[4] * qy + e->R[7] * qz,
                                  e->R[2] * qx + e->R[5] * qy + e->R[8] * qz};
                float d = geomlib_sdf_query_distance(c->local, l);
                if (!(d < FLT_MAX) || !isfinite(d)) {
                    d = box_distance(&c->mesh_box, l.x, l.y, l.z);
                    if (d <= 0.0f) d = vs; /* cannot happen with padded local grid */
                }
                if (d < best) { best = d; start = k; }
            }
            o->values[((size_t)z * ny + y) * nx + x] = best;
        }
    }
}

int geomlib_swept_volume_sdf(const geomlib_trimesh *mesh, const geomlib_mat4 *poses, size_t pose_count,
                             const geomlib_swept_volume_params *params, geomlib_sdf *out,
                             size_t *evaluated) {
    if (!out) return GEOMLIB_SWEPT_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (evaluated) *evaluated = 0;
    geomlib_swept_volume_params p = params ? *params : geomlib_swept_volume_params_default();
    if (!mesh || !mesh->vertex_count || !mesh->triangle_count || !poses || !pose_count ||
        !(p.voxel_size > 0.0f) || !isfinite(p.voxel_size) || !(p.padding >= 0.0f) ||
        !(p.max_step > 0.0f))
        return GEOMLIB_SWEPT_ERROR_INVALID;
    size_t max_poses = p.max_poses ? p.max_poses : 1000000;
    const float vs = p.voxel_size;

    /* Local bounding box and sphere. */
    geomlib_aabb box = {mesh->vertices[0], mesh->vertices[0]};
    for (size_t i = 1; i < mesh->vertex_count; i++) {
        geomlib_vec3 v = mesh->vertices[i];
        box.min.x = fminf(box.min.x, v.x); box.max.x = fmaxf(box.max.x, v.x);
        box.min.y = fminf(box.min.y, v.y); box.max.y = fmaxf(box.max.y, v.y);
        box.min.z = fminf(box.min.z, v.z); box.max.z = fmaxf(box.max.z, v.z);
    }
    double cen[3] = {0.5 * ((double)box.min.x + box.max.x), 0.5 * ((double)box.min.y + box.max.y),
                     0.5 * ((double)box.min.z + box.max.z)};
    double rad = 0.0;
    for (size_t i = 0; i < mesh->vertex_count; i++) {
        double dx = mesh->vertices[i].x - cen[0], dy = mesh->vertices[i].y - cen[1],
               dz = mesh->vertices[i].z - cen[2];
        double d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d > rad) rad = d;
    }
    double reach = sqrt(cen[0] * cen[0] + cen[1] * cen[1] + cen[2] * cen[2]) + rad;

    /* Adaptive pose subdivision. */
    rpose *rp = (rpose *)malloc(pose_count * sizeof(rpose));
    if (!rp) return GEOMLIB_SWEPT_ERROR_MEMORY;
    for (size_t k = 0; k < pose_count; k++) {
        for (int i = 0; i < 16; i++)
            if (!isfinite(poses[k].m[i])) { free(rp); return GEOMLIB_SWEPT_ERROR_INVALID; }
        mat_to_quat(poses[k].m, rp[k].q);
        rp[k].t[0] = poses[k].m[12]; rp[k].t[1] = poses[k].m[13]; rp[k].t[2] = poses[k].m[14];
    }
    double step = (double)p.max_step * vs;
    size_t total = 1;
    for (size_t k = 0; k + 1 < pose_count; k++) {
        double dt = sqrt(pow(rp[k + 1].t[0] - rp[k].t[0], 2) + pow(rp[k + 1].t[1] - rp[k].t[1], 2) +
                         pow(rp[k + 1].t[2] - rp[k].t[2], 2));
        double motion = dt + quat_angle(rp[k].q, rp[k + 1].q) * reach;
        double n = ceil(motion / step);
        if (n < 1) n = 1;
        if (n > (double)max_poses || (double)total + n > (double)max_poses) {
            free(rp);
            return GEOMLIB_SWEPT_ERROR_INVALID;
        }
        total += (size_t)n;
    }
    epose *ep = (epose *)malloc(total * sizeof(epose));
    if (!ep) { free(rp); return GEOMLIB_SWEPT_ERROR_MEMORY; }
    size_t ne = 0;
    for (size_t k = 0; k < pose_count; k++) {
        size_t n = 1;
        if (k + 1 < pose_count) {
            double dt = sqrt(pow(rp[k + 1].t[0] - rp[k].t[0], 2) + pow(rp[k + 1].t[1] - rp[k].t[1], 2) +
                             pow(rp[k + 1].t[2] - rp[k].t[2], 2));
            double motion = dt + quat_angle(rp[k].q, rp[k + 1].q) * reach;
            double nn = ceil(motion / step);
            n = nn < 1 ? 1 : (size_t)nn;
        }
        for (size_t s = 0; s < n; s++) {
            double q[4], t[3], R[9];
            double f = (double)s / (double)n;
            if (s == 0) { memcpy(q, rp[k].q, sizeof(q)); memcpy(t, rp[k].t, sizeof(t)); }
            else {
                slerp(rp[k].q, rp[k + 1].q, f, q);
                for (int a = 0; a < 3; a++) t[a] = rp[k].t[a] + f * (rp[k + 1].t[a] - rp[k].t[a]);
            }
            quat_to_rot(q, R);
            epose *e = &ep[ne++];
            for (int i = 0; i < 9; i++) e->R[i] = (float)R[i];
            for (int a = 0; a < 3; a++) {
                e->t[a] = (float)t[a];
                e->center[a] = (float)(R[a * 3] * cen[0] + R[a * 3 + 1] * cen[1] + R[a * 3 + 2] * cen[2] + t[a]);
            }
        }
    }
    free(rp);

    /* World bounds: posed local box corners. */
    float lo[3] = {FLT_MAX, FLT_MAX, FLT_MAX}, hi[3] = {-FLT_MAX, -FLT_MAX, -FLT_MAX};
    for (size_t k = 0; k < ne; k++)
        for (int c = 0; c < 8; c++) {
            float v[3] = {(c & 1) ? box.max.x : box.min.x, (c & 2) ? box.max.y : box.min.y,
                          (c & 4) ? box.max.z : box.min.z};
            for (int a = 0; a < 3; a++) {
                float w = ep[k].R[a * 3] * v[0] + ep[k].R[a * 3 + 1] * v[1] + ep[k].R[a * 3 + 2] * v[2] +
                          ep[k].t[a];
                lo[a] = fminf(lo[a], w);
                hi[a] = fmaxf(hi[a], w);
            }
        }
    uint32_t res[3];
    double cells = 1.0;
    float pad = (p.padding + 1.0f) * vs;
    for (int a = 0; a < 3; a++) {
        lo[a] -= pad;
        hi[a] += pad;
        double r = ceil(((double)hi[a] - lo[a]) / vs);
        if (r < 2) r = 2;
        cells *= r;
        res[a] = (uint32_t)r;
    }
    if (cells > 5e8) { free(ep); return GEOMLIB_SWEPT_ERROR_MEMORY; }

    /* Local SDF of the mesh with a margin so near-band queries stay inside. */
    geomlib_sdf_params sp = geomlib_sdf_params_default();
    sp.voxel_size = vs;
    sp.padding = p.padding + 3.0f;
    sp.compute_sign = true;
    sp.use_bvh = true;
    /* Exact distances in a narrow band, eikonal fast sweeping elsewhere: the
     * isosurface only depends on the band, and this avoids an exact query
     * per voxel of the padded local grid. */
    sp.algorithm = GEOMLIB_SDF_ALGORITHM_FAST_SWEEPING;
    geomlib_sdf local = geomlib_mesh_to_sdf(mesh, &sp);
    if (!local.values && !local.band) { free(ep); return GEOMLIB_SWEPT_ERROR_MEMORY; }

    size_t n = (size_t)cells;
    float *vals = (float *)malloc(n * sizeof(float));
    if (!vals) { geomlib_sdf_free(&local); free(ep); return GEOMLIB_SWEPT_ERROR_MEMORY; }
    out->values = vals;
    out->origin.x = lo[0]; out->origin.y = lo[1]; out->origin.z = lo[2];
    out->voxel_size = vs;
    out->resolution[0] = res[0]; out->resolution[1] = res[1]; out->resolution[2] = res[2];
    out->extent.x = res[0] * vs; out->extent.y = res[1] * vs; out->extent.z = res[2] * vs;
    out->total_voxels = n;
    out->stored_voxels = n;
    out->bounds.min = out->origin;
    out->bounds.max.x = lo[0] + out->extent.x;
    out->bounds.max.y = lo[1] + out->extent.y;
    out->bounds.max.z = lo[2] + out->extent.z;

    eval_ctx ctx = {&local, box, (float)rad, ep, ne, out};
    geomlib_parallel_for((size_t)res[1] * res[2], 1, p.num_threads, eval_rows, &ctx);
    geomlib_sdf_free(&local);
    free(ep);
    if (evaluated) *evaluated = ne;
    return GEOMLIB_SWEPT_SUCCESS;
}

int geomlib_swept_volume_mesh(const geomlib_trimesh *mesh, const geomlib_mat4 *poses, size_t pose_count,
                              const geomlib_swept_volume_params *params, geomlib_trimesh *out) {
    if (!out) return GEOMLIB_SWEPT_ERROR_INVALID;
    geomlib_sdf sdf;
    int r = geomlib_swept_volume_sdf(mesh, poses, pose_count, params, &sdf, NULL);
    if (r != GEOMLIB_SWEPT_SUCCESS) return r;
    r = geomlib_sdf_extract_surface(&sdf, out);
    geomlib_sdf_free(&sdf);
    if (r == GEOMLIB_MESH_SUCCESS) return GEOMLIB_SWEPT_SUCCESS;
    return r == GEOMLIB_MESH_ERROR_MEMORY ? GEOMLIB_SWEPT_ERROR_MEMORY : GEOMLIB_SWEPT_ERROR_INVALID;
}

int geomlib_swept_volume_to_vdb_sparse(const geomlib_sdf *sdf, float band, void *grid_out) {
#if defined(GEOMLIB_HAVE_TINYVDB)
    if (!sdf || !sdf->values || !grid_out || !(band > 0.0f)) return GEOMLIB_SWEPT_ERROR_INVALID;
    tvdb_sparse_grid *sg = (tvdb_sparse_grid *)grid_out;
    size_t n = 0;
    for (size_t i = 0; i < sdf->total_voxels; i++) n += fabsf(sdf->values[i]) <= band;
    if (!tvdb_sparse_grid_reserve(sg, sg->count + n)) return GEOMLIB_SWEPT_ERROR_MEMORY;
    const uint32_t nx = sdf->resolution[0], ny = sdf->resolution[1], nz = sdf->resolution[2];
    for (uint32_t z = 0; z < nz; z++)
        for (uint32_t y = 0; y < ny; y++)
            for (uint32_t x = 0; x < nx; x++) {
                float v = sdf->values[((size_t)z * ny + y) * nx + x];
                if (!(fabsf(v) <= band)) continue;
                sg->coords[sg->count].x = (int)x;
                sg->coords[sg->count].y = (int)y;
                sg->coords[sg->count].z = (int)z;
                sg->values[sg->count] = v;
                sg->count++;
            }
    sg->voxel_size = sdf->voxel_size;
    sg->ox = sdf->origin.x;
    sg->oy = sdf->origin.y;
    sg->oz = sdf->origin.z;
    return GEOMLIB_SWEPT_SUCCESS;
#else
    (void)sdf;
    (void)band;
    (void)grid_out;
    return GEOMLIB_SWEPT_ERROR_UNAVAILABLE;
#endif
}
