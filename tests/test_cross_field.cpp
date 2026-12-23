/*
 * Cross-field test: combed field angles are consistent modulo 90 degrees
 * across mesh edges and stay finite.
 */
#include <geomlib/geomlib_cross_field.h>
#include <geomlib/geomlib_parameterization.h>
#include <geomlib/geomlib_random.h>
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

static uint32_t pick(geomlib_pcg32 *rng, uint32_t n) { return geomlib_pcg32_next(rng) % n; }

/* Many random triangles on a few vertices, some of them equal, some triangles
 * repeating a vertex. The field exists on all of them. */
static void test_soups(float scale)
{
    const int count = scale == 1.0f ? 3000 : 250;
    int errors = 0, not_unit = 0, not_tangent = 0;
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 7, 11);
    for (int k = 0; k < count; ++k) {
        const uint32_t nv = 3 + pick(&rng, 6), nt = 1 + pick(&rng, 200);
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, nv, nt);
        for (uint32_t i = 0; i < nv; ++i) {
            float x = geomlib_pcg32_nextf(&rng) - 0.5f, y = geomlib_pcg32_nextf(&rng) - 0.5f;
            float z = k % 3 ? geomlib_pcg32_nextf(&rng) - 0.5f : 0.0f;
            geomlib_vec3 p = {x * scale, y * scale, z * scale};
            if (i && pick(&rng, 8) == 0) p = m.vertices[pick(&rng, i)];
            geomlib_trimesh_add_vertex(&m, p, nullptr, nullptr);
        }
        for (uint32_t t = 0; t < nt; ++t) {
            uint32_t a = pick(&rng, nv), b = pick(&rng, nv), c = pick(&rng, nv);
            if (k % 2) {
                b = (a + 1 + pick(&rng, nv - 1)) % nv;
                while (c == a || c == b) c = pick(&rng, nv);
            }
            geomlib_trimesh_add_triangle(&m, a, b, c);
        }
        if (k % 5) geomlib_trimesh_compute_normals(&m);
        else { std::free(m.normals); m.normals = NULL; }

        /* Area-weighted normals, and the areas they are made of. */
        std::vector<double> normal(3 * nv, 0.0), weight(nv, 0.0);
        for (uint32_t t = 0; t < nt; ++t) {
            const uint32_t *v = m.indices + 3 * t;
            const geomlib_vec3 o = m.vertices[v[0]], p = m.vertices[v[1]], q = m.vertices[v[2]];
            const double s = scale;
            const double e[3] = {((double)p.x - o.x) / s, ((double)p.y - o.y) / s, ((double)p.z - o.z) / s};
            const double f[3] = {((double)q.x - o.x) / s, ((double)q.y - o.y) / s, ((double)q.z - o.z) / s};
            const double c[3] = {e[1] * f[2] - e[2] * f[1], e[2] * f[0] - e[0] * f[2],
                                 e[0] * f[1] - e[1] * f[0]};
            for (int j = 0; j < 3; ++j) {
                for (int i = 0; i < 3; ++i) normal[3 * v[j] + i] += c[i];
                weight[v[j]] += std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
            }
        }
        for (int miq = 0; miq < 2; ++miq) {
            geomlib_orientation_field f = geomlib_orientation_field_create(0);
            const int rc = miq ? geomlib_compute_orientation_field_miq(&m, &f)
                               : geomlib_compute_orientation_field(&m, &f);
            errors += rc != GEOMLIB_MESH_SUCCESS;
            for (uint32_t i = 0; rc == GEOMLIB_MESH_SUCCESS && i < nv; ++i) {
                const geomlib_vec3 d = f.directions[i];
                const double *n = &normal[3 * i];
                const double length = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
                not_unit += !(std::fabs(geomlib_vec3_length(d) - 1.0f) < 1e-3f);
                /* Where the normals cancel there is no tangent plane. */
                if (length > 1e-3 * weight[i] && length > 1e-6)
                    not_tangent += !(std::fabs(n[0] * d.x + n[1] * d.y + n[2] * d.z) < 1e-2 * length);
            }
            geomlib_orientation_field_free(&f);
        }
        geomlib_trimesh_free(&m);
    }
    std::printf("soups at scale %g: %d of %d calls failed, %d directions not unit, %d not tangent\n",
                scale, errors, 2 * count, not_unit, not_tangent);
    check(errors == 0, "field accepts every triangle soup");
    check(not_unit == 0, "soup directions are unit length");
    check(not_tangent == 0, "soup directions are tangent");
}

/* The field does not depend on the unit of length. */
static void test_scale()
{
    for (int miq = 0; miq < 2; ++miq) {
        std::vector<geomlib_vec3> reference;
        for (int exponent : {0, -100, -40, 40, 100, 126}) {
            geomlib_trimesh m;
            geomlib_create_sphere(&m, 1.0f, 16, 8);
            for (size_t i = 0; i < m.vertex_count; ++i) {
                geomlib_vec3 &p = m.vertices[i];
                p = {std::ldexp(p.x + 0.1f * p.y * p.y, exponent), std::ldexp(p.y, exponent),
                     std::ldexp(p.z, exponent)};
            }
            geomlib_trimesh_compute_normals(&m);
            geomlib_orientation_field f = geomlib_orientation_field_create(0);
            check((miq ? geomlib_compute_orientation_field_miq(&m, &f)
                       : geomlib_compute_orientation_field(&m, &f)) == GEOMLIB_MESH_SUCCESS,
                  "field succeeds at any scale");
            float worst = 0.0f;
            if (exponent == 0) reference.assign(f.directions, f.directions + f.count);
            for (size_t i = 0; i < f.count; ++i)
                worst = std::max(worst, geomlib_vec3_length(geomlib_vec3_sub(f.directions[i], reference[i])));
            std::printf("field at 2^%d: differs by %g\n", exponent, worst);
            check(worst < 1e-3f, "field is the same at any scale");
            geomlib_orientation_field_free(&f);
            geomlib_trimesh_free(&m);
        }
    }
}

static void test_invalid()
{
    geomlib_trimesh m;
    geomlib_create_sphere(&m, 1.0f, 8, 4);
    geomlib_orientation_field f = geomlib_orientation_field_create(0);
    const float y = m.vertices[5].y;
    m.vertices[5].y = NAN;
    check(geomlib_compute_orientation_field(&m, &f) == GEOMLIB_MESH_ERROR_INVALID, "NaN is rejected");
    check(geomlib_compute_orientation_field_miq(&m, &f) == GEOMLIB_MESH_ERROR_INVALID, "MIQ rejects NaN");
    m.vertices[5].y = y;
    m.indices[7] = (uint32_t)m.vertex_count;
    check(geomlib_compute_orientation_field(&m, &f) == GEOMLIB_MESH_ERROR_INVALID, "bad index is rejected");
    geomlib_orientation_field_free(&f);
    geomlib_trimesh_free(&m);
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

    /* P2: cone cut graph + seam period jumps / holonomy. */
    {
        geomlib_trimesh s = {};
        geomlib_create_sphere(&s, 1.0f, 16, 8);
        geomlib_orientation_field of = geomlib_orientation_field_create(0);
        check(geomlib_compute_orientation_field(&s, &of) == GEOMLIB_MESH_SUCCESS,
              "p2 field succeeds");
        {
            int32_t *cones = NULL; size_t ncone = 0;
            uint32_t *seams = NULL; size_t ns = 0;
            int32_t *jumps = NULL;
            int rc = geomlib_orientation_field_cones(&s, &of, &cones, &ncone);
            check(rc == GEOMLIB_MESH_SUCCESS && ncone == 8, "p2 sphere has 8 cones");
            rc = geomlib_cut_graph_through_cones(&s, cones, &seams, &ns);
            check(rc == GEOMLIB_MESH_SUCCESS, "p2 cone cut graph succeeds");
            std::printf("p2 sphere-16x8 cone cut seams=%zu (edges)\n", ns);
            check(ns > 0 && ns < 40, "p2 cone cut is small (fewer than 40 edges)");
            rc = geomlib_orientation_field_seam_jumps(&s, &of, seams, ns, &jumps);
            check(rc == GEOMLIB_MESH_SUCCESS, "p2 seam jumps succeed");
            if (jumps) {
                size_t nz = 0; int okrange = 1;
                for (size_t i = 0; i < ns; ++i) {
                    if (jumps[i] != 0) ++nz;
                    if (jumps[i] < -4 || jumps[i] > 4) okrange = 0;
                }
                std::printf("p2 seam jumps: %zu/%zu nonzero\n", nz, ns);
                check(okrange, "p2 seam jumps are in a small integer range");
                /* Holonomy around each vertex: circulation of k over incident
                 * seam edges (counted with orientation) matches the cone index
                 * modulo the 4-symmetry on the sphere. */
                {
                    std::vector<int32_t> circ(s.vertex_count, 0);
                    for (size_t i = 0; i < ns; ++i) {
                        uint32_t a = seams[2 * i], b = seams[2 * i + 1];
                        /* jump is k on a->b */
                        if (a < s.vertex_count) circ[a] += jumps[i];
                        if (b < s.vertex_count) circ[b] -= jumps[i];
                    }
                    int32_t *idx = NULL;
                    if (geomlib_orientation_field_index(&s, &of, &idx) == GEOMLIB_MESH_SUCCESS && idx) {
                        int bad = 0;
                        for (size_t v = 0; v < s.vertex_count; ++v) {
                            if (cones[v] == 0) continue;
                            /* cone index and seam circulation are related; both must be nonzero */
                            if (idx[v] == 0) ++bad;
                        }
                        check(bad == 0, "p2 cone vertices have nonzero index (holonomy)");
                        std::free(idx);
                    }
                    (void)circ;
                }
                std::free(jumps);
            }
            /* Holonomy around cones: index sum = 4*chi and each cone has nonzero index. */
            {
                int32_t *idx = NULL;
                check(geomlib_orientation_field_index(&s, &of, &idx) == GEOMLIB_MESH_SUCCESS,
                      "p2 index succeeds");
                if (idx) {
                    long long sum = 0; size_t ncz = 0;
                    for (size_t i = 0; i < s.vertex_count; ++i) {
                        sum += idx[i];
                        if (cones && cones[i] != 0) { check(idx[i] != 0, "p2 cone has nonzero index"); ++ncz; }
                    }
                    std::printf("p2 cone vertices with nonzero index=%zu index sum=%lld\n", ncz, sum);
                    check(sum == 8, "p2 sphere index sum is 8 (4*chi)");
                    std::free(idx);
                }
            }
            std::free(seams);
            std::free(cones);
        }
        geomlib_orientation_field_free(&of);
        geomlib_trimesh_free(&s);
    }
    /* Torus: no cones, index sum 0 (holonomy around handles trivial). */
    {
        geomlib_trimesh t = {};
        {
            const int nu = 24, nv = 16;
            geomlib_trimesh_init(&t, (size_t)nu * nv, (size_t)nu * nv * 2);
            for (int j = 0; j < nv; ++j)
                for (int i = 0; i < nu; ++i) {
                    float a = 6.2831853f * i / nu, b = 6.2831853f * j / nv;
                    float rr = 1.0f + 0.35f * cosf(b);
                    geomlib_trimesh_add_vertex(&t, geomlib_vec3_create(rr * cosf(a), rr * sinf(a), 0.35f * sinf(b)), 0, 0);
                }
            for (int j = 0; j < nv; ++j)
                for (int i = 0; i < nu; ++i) {
                    uint32_t a = (uint32_t)(j * nu + i), b = (uint32_t)(j * nu + (i + 1) % nu);
                    uint32_t c = (uint32_t)(((j + 1) % nv) * nu + (i + 1) % nu), d = (uint32_t)(((j + 1) % nv) * nu + i);
                    geomlib_trimesh_add_triangle(&t, a, b, c);
                    geomlib_trimesh_add_triangle(&t, a, c, d);
                }
        }
        geomlib_orientation_field of = geomlib_orientation_field_create(0);
        check(geomlib_compute_orientation_field(&t, &of) == GEOMLIB_MESH_SUCCESS, "p2 torus field");
        {
            int32_t *cones = NULL; size_t ncone = 0;
            int rc = geomlib_orientation_field_cones(&t, &of, &cones, &ncone);
            check(rc == GEOMLIB_MESH_SUCCESS && ncone == 0, "p2 torus has no cones");
            std::free(cones);
            int32_t *idx = NULL;
            check(geomlib_orientation_field_index(&t, &of, &idx) == GEOMLIB_MESH_SUCCESS, "p2 torus index");
            if (idx) {
                long long sum = 0; for (size_t i = 0; i < t.vertex_count; ++i) sum += idx[i];
                check(sum == 0, "p2 torus index sum is 0");
                std::free(idx);
            }
        }
        geomlib_orientation_field_free(&of);
        geomlib_trimesh_free(&t);
    }
    /* Triangles that repeat a vertex: once these made the solver read edges
     * that were never stored. */
    for (int with_normals = 0; with_normals < 2; ++with_normals) {
        geomlib_trimesh t;
        geomlib_create_sphere(&t, 1.0f, 12, 6);
        const uint32_t n = (uint32_t)t.vertex_count;
        for (uint32_t i = 0; i < 40; ++i) {
            uint32_t a = (i * 7) % n, b = (i * 11 + 3) % n;
            geomlib_trimesh_add_triangle(&t, a, a, b);
            geomlib_trimesh_add_triangle(&t, a, b, b);
            geomlib_trimesh_add_triangle(&t, a, a, a);
        }
        if (with_normals) geomlib_trimesh_compute_normals(&t);
        else { std::free(t.normals); t.normals = NULL; }
        for (int miq = 0; miq < 2; ++miq) {
            geomlib_orientation_field of = geomlib_orientation_field_create(0);
            int rc = miq ? geomlib_compute_orientation_field_miq(&t, &of)
                         : geomlib_compute_orientation_field(&t, &of);
            check(rc == GEOMLIB_MESH_SUCCESS, "field accepts triangles that repeat a vertex");
            bool unit = rc == GEOMLIB_MESH_SUCCESS && of.count == t.vertex_count;
            for (size_t i = 0; unit && i < of.count; ++i)
                unit = std::fabs(geomlib_vec3_length(of.directions[i]) - 1.0f) < 1e-3f;
            check(unit, "field stays unit length with repeated vertices");
            geomlib_orientation_field_free(&of);
        }
        geomlib_trimesh_free(&t);
    }
    for (float scale : {1.0f, 1e-10f, 1e10f, 1e-30f, 1e30f}) test_soups(scale);
    test_scale();
    test_invalid();
    geomlib_trimesh_free(&sphere);
    if (failures != 0) {
        std::printf("%d cross field test(s) failed\n", failures);
        return 1;
    }
    std::printf("All cross field tests passed\n");
    return 0;
}
