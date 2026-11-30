/*
 * Final coverage batch: atlas pipeline, CFD helpers, fluid RMS divergence,
 * feature predicates, hole classification/smoothing, vertex-cache simulation,
 * spatial hash, Monte Carlo surface sampling, UV normalization, fill_holes.
 */
#include <geomlib/geomlib_atlas.h>
#include <geomlib/geomlib_cfd.h>
#include <geomlib/geomlib_feature.h>
#include <geomlib/geomlib_fluid.h>
#include <geomlib/geomlib_healing.h>
#include <geomlib/geomlib_holefill.h>
#include <geomlib/geomlib_montecarlo.h>
#include <geomlib/geomlib_optimize.h>
#include <geomlib/geomlib_parameterization.h>
#include <geomlib/geomlib_curvature.h>
#include <geomlib/geomlib_mesh.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}
static bool near(double a, double b, double e) { return std::fabs(a - b) <= e; }

int main(void)
{
    /* --- CFD helpers --- */
    {
        float area; geomlib_vec3 n;
        geomlib_face_area_normal(geomlib_vec3{0,0,0}, geomlib_vec3{1,0,0},
                                 geomlib_vec3{0,1,0}, &area, &n);
        check(near(area, 0.5, 1e-5) && near(n.z, 1.0, 1e-4),
              "face_area_normal of a right triangle: area 0.5, +z normal");

        check(near(std::fabs(geomlib_point_plane_distance(geomlib_vec3{0,0,5},
                                                          geomlib_vec3{0,0,0},
                                                          geomlib_vec3{0,0,1})), 5.0, 1e-4),
              "point-plane distance = 5");

        check(near(geomlib_interpolate_face_value(0, 10, 0.5f, GEOMLIB_INTERP_LINEAR), 5.0, 1e-4),
              "linear interpolation midpoint = 5");

        /* 3D non-coplanar neighbors so the 3x3 system is nonsingular. */
        geomlib_vec3 nbrs[6] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
        float vals[6] = {1,-1,0,0,0,0}; /* f = x */
        geomlib_vec3 g = geomlib_gradient_least_squares(geomlib_vec3{0,0,0}, nbrs, vals, 6);
        check(near(g.x, 1.0, 1e-3), "least-squares gradient recovers df/dx = 1");
    }

    /* --- Fluid RMS divergence: created field is divergence-free --- */
    {
        geomlib_fluid f = geomlib_fluid_create(8, 8, 8, 0.1f);
        float rms = geomlib_fluid_rms_divergence(&f);
        std::printf("fluid rms divergence (zero field) = %.3e\n", rms);
        check(near(rms, 0.0, 1e-6), "zero velocity field has zero RMS divergence");
        geomlib_fluid_free(&f);
    }

    /* --- Feature predicates on a folded mesh --- */
    {
        geomlib_trimesh m;
        geomlib_trimesh_init(&m, 4, 2);
        geomlib_vec3 v[4] = {{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
        for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, v[i], NULL, NULL);
        geomlib_trimesh_add_triangle(&m, 0, 1, 2);
        geomlib_trimesh_add_triangle(&m, 0, 3, 1);

        /* Sharp-edge list filtered to interior sharp edges. */
        geomlib_feature_params np = geomlib_feature_params_default();
        np.mark_boundaries = false;
        np.detect_corners = false;
        np.detect_ridges_valleys = false;
        geomlib_features feats = geomlib_detect_features(&m, &np);
        check(geomlib_is_corner(feats.edges, feats.edge_count, 0, 1),
              "is_corner: vertex 0 meets the sharp edge");
        check(!geomlib_is_corner(feats.edges, feats.edge_count, 2, 1),
              "is_corner: vertex 2 is not a corner");
        geomlib_features_free(&feats);

        geomlib_trimesh_compute_normals(&m);
        geomlib_mesh_curvature cv = geomlib_curvature_create(m.vertex_count);
        geomlib_compute_curvature(&m, &cv);
        /* On a convex (sphere-like) surface both principal curvatures are
         * positive, so is_ridge (avg principal_max > t) is true and
         * is_valley (avg principal_min < -t) is false for a positive t. */
        bool r = geomlib_is_ridge(&m, &cv, 0, 1, 0.5f);
        bool val = geomlib_is_valley(&m, &cv, 0, 1, 0.5f);
        check(!(r && val), "an edge is not both ridge and valley");
        geomlib_curvature_free(&cv);
        geomlib_trimesh_free(&m);

        /* Deterministic ridge/valley semantics on a closed convex sphere. */
        geomlib_trimesh sph;
        if (geomlib_create_sphere(&sph, 1.0f, 32, 16) == GEOMLIB_MESH_SUCCESS) {
            geomlib_trimesh_compute_normals(&sph);
            geomlib_mesh_curvature scv = geomlib_curvature_create(sph.vertex_count);
            geomlib_compute_curvature(&sph, &scv);
            uint32_t a = sph.indices[0], b = sph.indices[1];
            float kmax = 0.5f * (scv.curvatures[a].principal_max + scv.curvatures[b].principal_max);
            float kmin = 0.5f * (scv.curvatures[a].principal_min + scv.curvatures[b].principal_min);
            std::printf("sphere edge curvature: kmax=%.3f kmin=%.3f\n", kmax, kmin);
            check(geomlib_is_ridge(&sph, &scv, a, b, 0.5f),
                  "convex surface edge is a ridge at threshold 0.5");
            check(!geomlib_is_valley(&sph, &scv, a, b, 0.5f),
                  "convex surface edge is not a valley at threshold 0.5");
            check(!geomlib_is_ridge(&sph, &scv, a, b, 10.0f),
                  "ridge is false when threshold exceeds curvature");
            check(!geomlib_is_valley(&sph, &scv, a, b, 10.0f),
                  "valley is false when threshold exceeds curvature");
            geomlib_curvature_free(&scv);
            geomlib_trimesh_free(&sph);
        }
    }

    /* --- Vertex cache simulation and spatial hash --- */
    {
        uint32_t idx[6] = {0,1,2, 2,3,0};
        uint32_t misses = geomlib_simulate_vertex_cache(idx, 6, 4);
        std::printf("simulate_vertex_cache misses=%u (expect 4)\n", misses);
        check(misses == 4, "cache simulation counts 4 unique vertices");

        geomlib_vec3 verts[4] = {{0,0,0},{1,0,0},{0,1,0},{1,1,0}};
        geomlib_spatial_hash sh = geomlib_spatial_hash_create(verts, 4, 0.5f);
        check(sh.grid_size > 0 && sh.cell_size > 0.0f, "spatial_hash_create builds a grid");
        geomlib_spatial_hash_free(&sh);

        geomlib_optimize_params op = geomlib_optimize_params_default();
        check(op.cache_size == 16 && op.vcache_algorithm == GEOMLIB_VCACHE_FORSYTH && op.weld_tolerance > 0.0f,
              "optimize_params_default has the documented defaults");
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 12, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_optimize_result res = geomlib_optimize_mesh(&s, &op);
            check(res.vertices_after <= res.vertices_before,
                  "optimize_mesh does not add vertices");
            geomlib_trimesh_free(&s);
        }
    }

    /* --- Atlas full pipeline produces per-vertex UVs on the mesh --- */
    {
        geomlib_trimesh p;
        if (geomlib_create_plane(&p, 2.0f, 2.0f, 4) == GEOMLIB_MESH_SUCCESS) {
            geomlib_atlas_params ap = geomlib_atlas_params_default();
            geomlib_atlas atlas = geomlib_atlas_create(16);
            check(atlas.chart_count == 0, "atlas_create is empty");
            check(geomlib_atlas_segment_mesh(&p, &ap, &atlas) == GEOMLIB_MESH_SUCCESS &&
                  atlas.chart_count >= 1, "atlas_segment_mesh produces charts");
            check(geomlib_atlas_get_chart_for_triangle(&atlas, 0) == 0,
                  "chart_for_triangle maps triangle 0 to chart 0 on a single-chart plane");
            check(geomlib_atlas_parameterize_charts(&p, &atlas, GEOMLIB_PARAM_HARMONIC) ==
                  GEOMLIB_MESH_SUCCESS, "atlas_parameterize_charts succeeds");
            check(geomlib_atlas_pack_charts(&atlas, &ap) == GEOMLIB_MESH_SUCCESS,
                  "atlas_pack_charts succeeds");
            check(geomlib_atlas_apply_to_mesh(&p, &atlas) == GEOMLIB_MESH_SUCCESS,
                  "atlas_apply_to_mesh succeeds");
            size_t nonzero = 0;
            if (p.texcoords)
                for (size_t i = 0; i < p.vertex_count; ++i)
                    if (p.texcoords[i].x != 0.0f || p.texcoords[i].y != 0.0f) nonzero++;
            std::printf("atlas texcoords nonzero=%zu/%zu\n", nonzero, p.vertex_count);
            check(nonzero > 0, "atlas pipeline writes non-zero UVs to the mesh");
            check(atlas.uv_count == p.vertex_count && atlas.uvs != NULL,
                  "atlas_apply_to_mesh publishes the whole-mesh UV array");

            geomlib_atlas atlas2 = geomlib_atlas_create(16);
            check(geomlib_generate_atlas(&p, &ap, &atlas2) == GEOMLIB_MESH_SUCCESS,
                  "generate_atlas (end-to-end) succeeds");
            geomlib_atlas_free(&atlas2);
            geomlib_atlas_free(&atlas);
            geomlib_trimesh_free(&p);
        }
    }

    /* --- fill_holes (healing) on a plate's inner hole --- */
    {
        geomlib_trimesh plate;
        geomlib_trimesh_init(&plate, 8, 8);
        geomlib_vec3 outer[4] = {{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0}};
        geomlib_vec3 inner[4] = {{-0.5f,-0.5f,0},{0.5f,-0.5f,0},{0.5f,0.5f,0},{-0.5f,0.5f,0}};
        for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&plate, outer[i], NULL, NULL);
        for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&plate, inner[i], NULL, NULL);
        for (int i = 0; i < 4; ++i) {
            uint32_t o0=i,o1=(i+1)%4,i0=4+i,i1=4+(i+1)%4;
            geomlib_trimesh_add_triangle(&plate, o0,o1,i0);
            geomlib_trimesh_add_triangle(&plate, o1,i1,i0);
        }
        size_t t0 = plate.triangle_count;
        int filled = geomlib_fill_holes(&plate, 100);
        std::printf("fill_holes returned=%d T %zu->%zu\n", filled, t0, plate.triangle_count);
        check(filled >= 1, "fill_holes reports holes filled");
        check(plate.triangle_count > t0, "fill_holes added triangles");
        geomlib_trimesh_free(&plate);
    }

    /* --- Monte Carlo surface sampling returns a point with a normal --- */
    {
        geomlib_trimesh s;
        if (geomlib_create_sphere(&s, 1.0f, 16, 8) == GEOMLIB_MESH_SUCCESS) {
            geomlib_mesh_sample_distribution dist;
            std::memset(&dist, 0, sizeof(dist));
            check(geomlib_mesh_build_sample_distribution(&s, &dist) == GEOMLIB_MESH_SUCCESS,
                  "build_sample_distribution succeeds");
            geomlib_pcg32 rng;
            geomlib_pcg32_init(&rng, 1, 2);
            geomlib_vec3 normal;
            size_t tri = UINT32_MAX;
            geomlib_vec3 p = geomlib_sample_mesh_surface_with_normal(&s, &dist, &rng, &normal, &tri);
            std::printf("sample surface: |p|=%.3f |n|=%.3f tri=%zu\n",
                        geomlib_vec3_length(p), geomlib_vec3_length(normal), tri);
            check(tri < s.triangle_count, "surface sample returns a valid triangle index");
            check(geomlib_vec3_length(normal) > 0.5f, "surface sample returns a unit normal");
            geomlib_mesh_free_sample_distribution(&dist);
            geomlib_trimesh_free(&s);
        }
    }

    /* --- normalize_uvs maps to [0,1] --- */
    {
        geomlib_trimesh p;
        if (geomlib_create_plane(&p, 2.0f, 2.0f, 4) == GEOMLIB_MESH_SUCCESS) {
            geomlib_uv_coords uv = geomlib_uv_coords_create(p.vertex_count, p.triangle_count);
            for (size_t i = 0; i < uv.vertex_count; ++i) {
                uv.uvs[i].x = (float)i * 3.0f;
                uv.uvs[i].y = (float)i * -2.0f;
            }
            geomlib_normalize_uvs(&uv);
            float mnx = 1e9f, mxx = -1e9f, mny = 1e9f, mxy = -1e9f;
            for (size_t i = 0; i < uv.vertex_count; ++i) {
                if (uv.uvs[i].x < mnx) mnx = uv.uvs[i].x;
                if (uv.uvs[i].x > mxx) mxx = uv.uvs[i].x;
                if (uv.uvs[i].y < mny) mny = uv.uvs[i].y;
                if (uv.uvs[i].y > mxy) mxy = uv.uvs[i].y;
            }
            std::printf("normalize_uvs: x[%.3f,%.3f] y[%.3f,%.3f]\n", mnx, mxx, mny, mxy);
            check(mnx >= -1e-4f && mxx <= 1.0f + 1e-4f, "normalized u in [0,1]");
            check(mny >= -1e-4f && mxy <= 1.0f + 1e-4f, "normalized v in [0,1]");
            geomlib_uv_coords_free(&uv);
            geomlib_trimesh_free(&p);
        }
    }

    if (failures != 0) {
        std::printf("%d final coverage test(s) failed\n", failures);
        return 1;
    }
    std::printf("All final coverage tests passed\n");
    return 0;
}
