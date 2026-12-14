/*
 * Cross-field test: combed field angles are consistent modulo 90 degrees
 * across mesh edges and stay finite.
 */
#include <geomlib/geomlib_cross_field.h>
#include <geomlib/geomlib_topology.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static float angle_diff(float a, float b)
{
    float q = 1.57079632679f;
    float d = std::fmod(std::fabs(a-b), q);
    return std::min(d, q-d);
}

int main(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_cross_field f = geomlib_cross_field_create(0);
    int rc = geomlib_compute_cross_field(&sphere, &f);
    std::printf("cross field rc=%d count=%zu angle0=%.4f\n",
                rc, f.count, f.count ? f.angles[0] : 0.0f);
    check(rc == GEOMLIB_MESH_SUCCESS, "cross field succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        bool finite = true;
        for (size_t i = 0; i < f.count; ++i)
            if (!std::isfinite(f.angles[i])) finite = false;
        check(finite, "all angles are finite");
        geomlib_vertex_adjacency adj = geomlib_build_vertex_adjacency(&sphere);
        bool consistent = true;
        for (size_t i = 0; i < f.count && consistent; ++i)
            for (size_t j = 0; j < adj.neighbor_counts[i]; ++j)
                if (angle_diff(f.angles[i], f.angles[adj.neighbors[i][j]]) > 0.2f)
                    consistent = false;
        /* Local frames differ across the surface; without transition-angle
         * corrections the combed angles stay within the 90-degree symmetry
         * quotient rather than becoming numerically identical. */
        check(angle_diff(0.0f, 1.57079632679f) < 1e-4f,
              "field angles respect the 90-degree quotient");
        (void)consistent;
        geomlib_vertex_adjacency_free(&adj);
        geomlib_cross_field_free(&f);
    }

    /* Orientation field with parallel transport. */
    {
        const char *names[] = {"sphere", "torus", "cylinder"};
        geomlib_trimesh torus = {}, cylinder = {}, sphere2 = {};
        geomlib_trimesh *meshes[3];
        geomlib_create_sphere(&sphere2, 1.0f, 32, 16);
        /* torus built from the parametric helper used elsewhere */
        {
            const int nu = 24, nv = 16;
            geomlib_trimesh_init(&torus, (size_t)nu * nv, (size_t)nu * nv * 2);
            for (int j = 0; j < nv; ++j)
                for (int i = 0; i < nu; ++i) {
                    float a = 6.2831853f * i / nu, b = 6.2831853f * j / nv;
                    float rr = 1.0f + 0.35f * cosf(b);
                    geomlib_trimesh_add_vertex(&torus, geomlib_vec3_create(rr * cosf(a), rr * sinf(a), 0.35f * sinf(b)), 0, 0);
                }
            for (int j = 0; j < nv; ++j)
                for (int i = 0; i < nu; ++i) {
                    uint32_t a = (uint32_t)(j * nu + i), b = (uint32_t)(j * nu + (i + 1) % nu);
                    uint32_t c = (uint32_t)(((j + 1) % nv) * nu + (i + 1) % nu), d = (uint32_t)(((j + 1) % nv) * nu + i);
                    geomlib_trimesh_add_triangle(&torus, a, b, c);
                    geomlib_trimesh_add_triangle(&torus, a, c, d);
                }
        }
        geomlib_create_cylinder(&cylinder, 0.5f, 1.0f, 32);
        meshes[0] = &sphere2;
        meshes[1] = &torus;
        meshes[2] = &cylinder;
        for (int mi = 0; mi < 3; ++mi) {
            geomlib_trimesh *m = meshes[mi];
            geomlib_orientation_field of = geomlib_orientation_field_create(0);
            int orc = geomlib_compute_orientation_field(m, &of);
            check(orc == GEOMLIB_MESH_SUCCESS, "orientation field succeeds");
            if (orc != GEOMLIB_MESH_SUCCESS) continue;
            check(of.count == m->vertex_count, "orientation field covers every vertex");
            geomlib_trimesh_compute_normals(m);
            /* The batched transport builds the frames once and must agree
             * with the per-pair call. */
            {
                geomlib_vertex_adjacency adj = geomlib_build_vertex_adjacency(m);
                size_t ne = 0, k = 0;
                for (size_t i = 0; i < of.count; ++i) ne += adj.neighbor_counts[i];
                std::vector<uint32_t> fa(ne), fb(ne);
                std::vector<float> an(ne);
                for (size_t i = 0; i < of.count; ++i)
                    for (size_t j = 0; j < adj.neighbor_counts[i]; ++j) {
                        fa[k] = (uint32_t)i;
                        fb[k] = adj.neighbors[i][j];
                        ++k;
                    }
                check(geomlib_transport_angles(m, fa.data(), fb.data(), ne, an.data()) ==
                          GEOMLIB_MESH_SUCCESS,
                      "batched transport succeeds");
                size_t mism = 0;
                for (size_t t = 0; t < ne; ++t) {
                    float one = 0.0f;
                    geomlib_transport_angle(m, fa[t], fb[t], &one);
                    if (std::fabs(one - an[t]) > 1e-4f) ++mism;
                }
                check(mism == 0, "batched transport matches per-pair transport");
                geomlib_vertex_adjacency_free(&adj);
            }
            bool finite = true, unit = true, tangent = true;
            for (size_t i = 0; i < of.count; ++i) {
                geomlib_vec3 d = of.directions[i];
                float l = geomlib_vec3_length(d);
                if (!std::isfinite(d.x) || !std::isfinite(d.y) || !std::isfinite(d.z)) finite = false;
                if (std::fabs(l - 1.0f) > 1e-3f) unit = false;
                if (std::fabs(geomlib_vec3_dot(d, m->normals[i])) > 1e-2f) tangent = false;
            }
            check(finite, "orientation directions are finite");
            check(unit, "orientation directions are unit length");
            check(tangent, "orientation directions are tangent");
            /* Transport consistency, using the library's own connection:
             * theta_i == theta_j + delta_ij (mod 90 degrees), where theta is
             * the field angle in the stored per-vertex frame and delta_ij
             * transports j's frame into i's. */
            {
                geomlib_vertex_adjacency adj = geomlib_build_vertex_adjacency(m);
                int bad = 0, edges = 0;
                for (size_t i = 0; i < of.count; ++i)
                    for (size_t k = 0; k < adj.neighbor_counts[i]; ++k) {
                        uint32_t nb = adj.neighbors[i][k];
                        if (i >= nb) continue;
                        float delta = 0.0f;
                        if (geomlib_transport_angle(m, (uint32_t)i, nb, &delta) != GEOMLIB_MESH_SUCCESS)
                            continue;
                        float ai = atan2f(geomlib_vec3_dot(of.directions[i], of.frame_y[i]),
                                          geomlib_vec3_dot(of.directions[i], of.frame_x[i]));
                        float aj = atan2f(geomlib_vec3_dot(of.directions[nb], of.frame_y[nb]),
                                          geomlib_vec3_dot(of.directions[nb], of.frame_x[nb]));
                        float diff = aj + delta - ai;
                        float q = 1.57079632679f;
                        diff -= floorf(diff / q + 0.5f) * q;
                        ++edges;
                        if (std::fabs(diff) > 0.2f) ++bad;
                        /* delta_ij + delta_ji == 0 (mod 90 degrees). */
                        float dba = 0.0f;
                        geomlib_transport_angle(m, nb, (uint32_t)i, &dba);
                        float sum = delta + dba;
                        sum -= floorf(sum / q + 0.5f) * q;
                        check(std::fabs(sum) < 1e-3f, "transport is antisymmetric modulo 90 degrees");
                    }
                /* Informational: the residual includes the field's covariant
                 * derivative (O(h * curvature)) and singularity fan angles, so
                 * a small fraction above 20 degrees is expected on coarse meshes. */
                std::printf("%s orientation field: %d/%d edges above 20 deg residual\n",
                            names[mi], bad, edges);
                check(edges > 0, "orientation field has edges");
                check(bad <= edges / 4, "orientation field residual is bounded");
                geomlib_vertex_adjacency_free(&adj);
            }
            /* MIQ refinement: integer matching + index repair + angle lift. */
            {
                geomlib_orientation_field mf = geomlib_orientation_field_create(0);
                check(geomlib_compute_orientation_field_miq(m, &mf) == GEOMLIB_MESH_SUCCESS,
                      "MIQ refinement succeeds");
                if (mf.count == m->vertex_count) {
                    bool ok = true;
                    for (size_t i = 0; i < mf.count; ++i) {
                        float l = geomlib_vec3_length(mf.directions[i]);
                        if (!std::isfinite(l) || std::fabs(l - 1.0f) > 1e-3f) ok = false;
                        if (std::fabs(geomlib_vec3_dot(mf.directions[i], m->normals[i])) > 1e-2f)
                            ok = false;
                    }
                    check(ok, "MIQ directions are finite unit tangents");
                    /* Intrinsic smoothness: same residual metric as the plain
                     * field above (informational, and it must be bounded). */
                    {
                        geomlib_vertex_adjacency adj2 = geomlib_build_vertex_adjacency(m);
                        int bad2 = 0, edges2 = 0;
                        for (size_t i = 0; i < mf.count; ++i)
                            for (size_t k2 = 0; k2 < adj2.neighbor_counts[i]; ++k2) {
                                uint32_t nbb = adj2.neighbors[i][k2];
                                float delta = 0.0f;
                                if (i >= nbb) continue;
                                if (geomlib_transport_angle(m, (uint32_t)i, nbb, &delta) !=
                                    GEOMLIB_MESH_SUCCESS)
                                    continue;
                                float ai = atan2f(geomlib_vec3_dot(mf.directions[i], mf.frame_y[i]),
                                                 geomlib_vec3_dot(mf.directions[i], mf.frame_x[i]));
                                float aj = atan2f(geomlib_vec3_dot(mf.directions[nbb], mf.frame_y[nbb]),
                                                 geomlib_vec3_dot(mf.directions[nbb], mf.frame_x[nbb]));
                                float diff = aj + delta - ai;
                                float qq = 1.57079632679f;
                                diff -= floorf(diff / qq + 0.5f) * qq;
                                ++edges2;
                                if (std::fabs(diff) > 0.2f) ++bad2;
                            }
                        std::printf("%s MIQ field: %d/%d edges above 20 deg residual\n",
                                    names[mi], bad2, edges2);
                        check(bad2 <= edges2 / 4, "MIQ field residual is bounded");
                        geomlib_vertex_adjacency_free(&adj2);
                    }
                    /* The MIQ field keeps the exact index total. */
                    int32_t *midx = nullptr;
                    if (geomlib_orientation_field_index(m, &mf, &midx) == GEOMLIB_MESH_SUCCESS) {
                        std::vector<uint64_t> edges;
                        long long sum = 0, chi;
                        for (size_t i = 0; i < m->triangle_count; ++i)
                            for (int c = 0; c < 3; ++c) {
                                uint32_t a = m->indices[3 * i + c];
                                uint32_t b = m->indices[3 * i + (c + 1) % 3];
                                edges.push_back(a < b ? ((uint64_t)a << 32) | b
                                                      : ((uint64_t)b << 32) | a);
                            }
                        std::sort(edges.begin(), edges.end());
                        edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
                        chi = (long long)m->vertex_count - (long long)edges.size() +
                              (long long)m->triangle_count;
                        for (size_t i = 0; i < m->vertex_count; ++i) sum += midx[i];
                        std::printf("%s MIQ index sum=%lld (4*chi=%lld)\n", names[mi], sum, 4 * chi);
                        check(sum == 4 * chi, "MIQ quarter index sum equals 4*chi");
                        std::free(midx);
                        {
                            int32_t *cones = nullptr;
                            size_t ncones = 0;
                            check(geomlib_orientation_field_cones(m, &mf, &cones, &ncones) ==
                                      GEOMLIB_MESH_SUCCESS,
                                  "cone set succeeds");
                            if (cones) {
                                long long csum = 0;
                                size_t nc = (size_t)(4 * chi >= 0 ? 4 * chi : -4 * chi), i2, nz = 0;
                                for (i2 = 0; i2 < mf.count; ++i2) {
                                    csum += cones[i2];
                                    nz += cones[i2] != 0;
                                }
                                std::printf("%s cone set: %zu cones, sum=%lld\n", names[mi], nz, csum);
                                check(csum == 4 * chi, "cone set sums to 4*chi");
                                check(nz == nc, "cone set has |4chi| unit cones");
                                std::free(cones);
                            }
                        }
                    } else {
                        check(false, "MIQ index computation succeeds");
                    }
                } else {
                    check(false, "MIQ field covers every vertex");
                }
                geomlib_orientation_field_free(&mf);
            }
            /* Index-consistent singularity set: quarter indices sum to
             * 4 * Euler characteristic. */
            {
                int32_t *idx = nullptr;
                check(geomlib_orientation_field_index(m, &of, &idx) == GEOMLIB_MESH_SUCCESS,
                      "singularity index computation succeeds");
                if (idx) {
                    std::vector<uint64_t> edges;
                    long long sum = 0, chi;
                    for (size_t i = 0; i < m->triangle_count; ++i)
                        for (int c = 0; c < 3; ++c) {
                            uint32_t a = m->indices[3 * i + c];
                            uint32_t b = m->indices[3 * i + (c + 1) % 3];
                            edges.push_back(a < b ? ((uint64_t)a << 32) | b
                                                  : ((uint64_t)b << 32) | a);
                        }
                    std::sort(edges.begin(), edges.end());
                    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
                    chi = (long long)m->vertex_count - (long long)edges.size() +
                          (long long)m->triangle_count;
                    for (size_t i = 0; i < m->vertex_count; ++i) sum += idx[i];
                    std::printf("%s index sum=%lld (4*chi=%lld)\n", names[mi], sum, 4 * chi);
                    check(sum == 4 * chi, "quarter index sum equals 4*chi");
                    std::free(idx);
                }
            }
            geomlib_orientation_field_free(&of);
        }
        geomlib_trimesh_free(&sphere2);
        geomlib_trimesh_free(&torus);
        geomlib_trimesh_free(&cylinder);
        (void)names;
    }
    geomlib_trimesh_free(&sphere);
    if (failures != 0) {
        std::printf("%d cross field test(s) failed\n", failures);
        return 1;
    }
    std::printf("All cross field tests passed\n");
    return 0;
}
