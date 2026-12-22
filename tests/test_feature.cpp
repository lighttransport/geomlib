/*
 * Feature detection (geomlib_feature.h).
 *
 * Ground truth is geometric: two triangles meeting at 90 degrees share one
 * edge whose dihedral is 90; an open mesh's outer edges are boundary edges with
 * no dihedral. Detection must classify these correctly and must not emit the
 * same edge twice.
 */
#include <geomlib/geomlib_feature.h>
#include <geomlib/geomlib_optimize.h>
#include <geomlib/geomlib_curvature.h>
#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_healing.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <utility>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

/* Two triangles sharing edge (0,1) at a 90-degree dihedral. */
static geomlib_trimesh make_fold(void)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 4, 2);
    geomlib_vec3 v[4] = {{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, v[i], NULL, NULL);
    geomlib_trimesh_add_triangle(&m, 0, 1, 2);
    geomlib_trimesh_add_triangle(&m, 0, 3, 1);
    return m;
}

int main(void)
{
    geomlib_feature_params pr = geomlib_feature_params_default();
    check(pr.sharp_angle_threshold > 0.0f, "default sharp threshold is set");

    /* --- Dihedral and sharpness on the folded mesh --- */
    {
        geomlib_trimesh m = make_fold();
        float ang = geomlib_compute_dihedral_angle(&m, 0, 1, 0, 1);
        check(std::fabs(ang - 90.0f) < 1.0f, "dihedral of the 90-degree fold = 90");
        check(geomlib_is_edge_sharp(&m, 0, 1, 30.0f), "fold edge is sharp at 30");
        check(!geomlib_is_edge_sharp(&m, 0, 1, 120.0f), "fold edge is not sharp at 120");

        size_t ne = 0;
        geomlib_feature_edge *se = geomlib_detect_sharp_edges(&m, 30.0f, &ne);
        std::printf("sharp edges total=%zu\n", ne);
        /* detect_sharp_edges returns the one sharp fold edge plus the four
         * boundary edges (typed BOUNDARY), so its list is the candidate feature
         * set from which detect_features() filters. */
        size_t sharp = 0, boundary = 0;
        for (size_t i = 0; i < ne; ++i) {
            if (se[i].type == GEOMLIB_FEATURE_SHARP_EDGE) sharp++;
            else if (se[i].type == GEOMLIB_FEATURE_BOUNDARY) boundary++;
        }
        check(sharp == 1, "exactly one sharp interior edge (the fold)");
        check(boundary == 4, "four boundary edges reported as BOUNDARY");
        for (size_t i = 0; i < ne; ++i) {
            if (se[i].type == GEOMLIB_FEATURE_SHARP_EDGE) {
                check(std::fabs(se[i].sharpness - 90.0f) < 1.0f, "sharpness ~ 90");
                check(se[i].face1 != UINT32_MAX, "sharp edge has two adjacent faces");
            }
        }
        std::free(se);
        geomlib_trimesh_free(&m);
    }

    /* --- Smooth surfaces have no sharp edges; a box has exactly twelve --- */
    {
        geomlib_trimesh shapes[3];
        geomlib_create_plane(&shapes[0], 1.0f, 1.0f, 6);
        geomlib_create_sphere(&shapes[1], 1.0f, 48, 24);
        geomlib_create_box(&shapes[2], 1.0f, 2.0f, 3.0f);
        const size_t expected[3] = {0, 0, 12};
        for (int s = 0; s < 3; ++s) {
            geomlib_weld_result weld = geomlib_weld_vertices(&shapes[s], 1e-5f);
            geomlib_apply_weld_result(&shapes[s], &weld);
            geomlib_weld_result_free(&weld);
            size_t ne = 0, sharp = 0, disagree = 0;
            geomlib_feature_edge *se = geomlib_detect_sharp_edges(&shapes[s], 30.0f, &ne);
            for (size_t i = 0; i < ne; ++i) {
                if (se[i].type == GEOMLIB_FEATURE_SHARP_EDGE) sharp++;
                if (!geomlib_is_edge_sharp(&shapes[s], se[i].v0, se[i].v1, 30.0f)) disagree++;
            }
            std::printf("shape %d: sharp=%zu\n", s, sharp);
            check(sharp == expected[s], "sharp edges of plane, sphere and box are 0, 0 and 12");
            check(disagree == 0, "is_edge_sharp agrees with detect_sharp_edges");
            std::free(se);
            geomlib_trimesh_free(&shapes[s]);
        }
    }

    /* --- detect_features does not duplicate boundary edges --- */
    {
        geomlib_trimesh m = make_fold();
        geomlib_features f = geomlib_detect_features(&m, &pr);
        /* 1 sharp + 4 boundary edges = 5; before the fix this was 9 (each of the
         * 4 boundaries appeared twice). */
        std::printf("detect_features: edges=%zu vertices=%zu curves=%zu\n",
                    f.edge_count, f.vertex_count, f.curve_count);
        check(f.edge_count == 5, "features = 1 sharp + 4 boundary (no duplicates)");

        std::map<std::pair<uint32_t,uint32_t>,int> seen;
        bool dup = false;
        for (size_t i = 0; i < f.edge_count; ++i) {
            uint32_t a = f.edges[i].v0, b = f.edges[i].v1;
            if (a > b) std::swap(a, b);
            if (seen[std::make_pair(a,b)]++) dup = true;
        }
        check(!dup, "no undirected edge appears twice");

        geomlib_feature_stats st = geomlib_compute_feature_stats(&f);
        std::printf("stats: sharp=%zu boundary=%zu corner=%zu\n",
                    st.sharp_edge_count, st.boundary_edge_count, st.corner_count);
        check(st.sharp_edge_count == 1, "stats count 1 sharp edge");
        check(st.boundary_edge_count == 4, "stats count 4 boundary edges");
        /* Only the two ends of the fold edge meet enough features to be corners. */
        check(st.corner_count <= f.vertex_count, "corner count never exceeds vertex count");
        geomlib_features_free(&f);
        geomlib_trimesh_free(&m);
    }

    /* --- Corner detection and per-vertex queries --- */
    {
        geomlib_trimesh m = make_fold();
        /* Use detect_features with boundaries off so the list holds only the one
         * sharp interior edge. */
        geomlib_feature_params np = geomlib_feature_params_default();
        np.mark_boundaries = false;
        np.detect_corners = false;
        np.detect_ridges_valleys = false;
        geomlib_features f = geomlib_detect_features(&m, &np);
        size_t ne = f.edge_count;
        geomlib_feature_edge *se = f.edges;
        check(ne == 1, "sharp-only feature list has one edge");
        check(geomlib_count_feature_edges_at_vertex(se, ne, 0) == 1,
              "vertex 0 touches the one sharp edge");
        check(geomlib_count_feature_edges_at_vertex(se, ne, 2) == 0,
              "vertex 2 touches no sharp edge");

        size_t cc = 0;
        geomlib_feature_vertex *corners = geomlib_detect_corners(&m, se, ne, 1, &cc);
        std::printf("corners (min_edges=1)=%zu\n", cc);
        check(cc == 2, "both endpoints of the sharp edge are corners");
        for (size_t i = 0; i < cc; ++i)
            check(corners[i].type == GEOMLIB_FEATURE_CORNER, "corner typed CORNER");
        std::free(corners);

        geomlib_feature_edge *ve = NULL;
        size_t vc = 0;
        geomlib_get_feature_edges_at_vertex(se, ne, 0, &ve, &vc);
        check(vc == 1, "get_feature_edges_at_vertex returns 1 edge at vertex 0");
        std::free(ve);
        geomlib_features_free(&f);
        geomlib_trimesh_free(&m);
    }

    /* --- Boundary feature marking --- */
    {
        geomlib_trimesh m = make_fold();
        size_t nb = 0;
        geomlib_feature_edge *be = geomlib_mark_boundary_features(&m, &nb);
        std::printf("boundary features=%zu\n", nb);
        check(nb == 4, "open fold has 4 boundary edges");
        for (size_t i = 0; i < nb; ++i)
            check(be[i].type == GEOMLIB_FEATURE_BOUNDARY && be[i].face1 == UINT32_MAX,
                  "boundary feature typed BOUNDARY with one face");
        std::free(be);
        geomlib_trimesh_free(&m);
    }

    /* --- Feature curve extraction and tracing --- */
    {
        geomlib_trimesh m = make_fold();
        size_t ne = 0;
        geomlib_feature_edge *se = geomlib_detect_sharp_edges(&m, 30.0f, &ne);
        uint32_t **curves = NULL;
        size_t *lens = NULL;
        size_t nc = 0;
        int rc = geomlib_extract_feature_curves(se, ne, &curves, &lens, &nc);
        std::printf("extract_feature_curves rc=%d curves=%zu\n", rc, nc);
        check(rc == GEOMLIB_MESH_SUCCESS, "extract_feature_curves succeeds");
        check(nc >= 1, "one feature curve from one sharp edge");
        if (curves) {
            for (size_t i = 0; i < nc; ++i) std::free(curves[i]);
            std::free(curves);
        }
        std::free(lens);

        bool *visited = (bool *)std::calloc(ne ? ne : 1, sizeof(bool));
        uint32_t *curve = (uint32_t *)std::calloc(ne + 2, sizeof(uint32_t));
        size_t clen = 0;
        int trc = geomlib_trace_feature_curve(se, ne, 0, visited, curve, &clen);
        check(trc == GEOMLIB_MESH_SUCCESS, "trace_feature_curve succeeds");
        check(clen >= 2, "traced curve has at least the two edge endpoints");
        std::free(visited);
        std::free(curve);
        std::free(se);
        geomlib_trimesh_free(&m);
    }

    /* --- Ridge/valley detection (only needs to run and be sane) --- */
    {
        geomlib_trimesh m = make_fold();
        geomlib_trimesh_compute_normals(&m);
        geomlib_mesh_curvature cv = geomlib_curvature_create(m.vertex_count);
        geomlib_compute_curvature(&m, &cv);
        size_t re = 0;
        geomlib_feature_edge *r = geomlib_detect_ridges_valleys(&m, &cv, 0.5f, &re);
        std::printf("ridge/valley edges=%zu\n", re);
        /* Just ensure the call returns consistent counts; exact classification on
         * a 2-triangle mesh is not meaningful. */
        check(re <= 5, "ridge/valley count is bounded by the edge count");
        std::free(r);
        geomlib_curvature_free(&cv);
        geomlib_trimesh_free(&m);
    }

    /* --- Planar region segmentation: a flat plane is one region --- */
    {
        geomlib_trimesh p;
        if (geomlib_create_plane(&p, 2.0f, 2.0f, 4) == GEOMLIB_MESH_SUCCESS) {
            geomlib_regions reg = geomlib_segment_planar_regions(&p, 5.0f, 0.01f);
            std::printf("plane planar regions=%zu\n", reg.region_count);
            check(reg.region_count == 1, "flat plane is a single planar region");
            geomlib_regions_free(&reg);
            geomlib_trimesh_free(&p);
        }
    }

    /* --- Ridges and short edges in geomlib_detect_features --- */
    {
        geomlib_trimesh ball;
        geomlib_create_sphere(&ball, 1.0f, 32, 16);
        geomlib_remove_duplicate_vertices(&ball, 1e-6f);
        geomlib_remove_degenerate_triangles(&ball, 1e-12f);
        geomlib_feature_params p = geomlib_feature_params_default();
        geomlib_features f = geomlib_detect_features(&ball, &p);
        check(f.edge_count == 0, "ridges are off by default");
        geomlib_features_free(&f);
        p.detect_ridges_valleys = true;
        p.curvature_threshold = 0.5f;
        f = geomlib_detect_features(&ball, &p);
        size_t ridges = 0;
        for (size_t i = 0; i < f.edge_count; ++i) ridges += f.edges[i].type == GEOMLIB_FEATURE_RIDGE;
        std::printf("unit sphere: %zu ridges of %zu edges\n", ridges, ball.triangle_count * 3 / 2);
        check(ridges == f.edge_count && ridges * 10 > ball.triangle_count * 3 / 2 * 9,
              "a unit sphere is curved more than 0.5 nearly everywhere");
        geomlib_features_free(&f);
        p.curvature_threshold = 20.0f;
        f = geomlib_detect_features(&ball, &p);
        check(f.edge_count == 0, "curvature_threshold is applied");
        geomlib_features_free(&f);
        geomlib_trimesh_free(&ball);

        geomlib_trimesh box;
        geomlib_create_box(&box, 4.0f, 1.0f, 1.0f);
        geomlib_remove_duplicate_vertices(&box, 1e-6f);
        p = geomlib_feature_params_default();
        p.detect_ridges_valleys = true;
        f = geomlib_detect_features(&box, &p);
        std::map<std::pair<uint32_t, uint32_t>, int> seen;
        size_t sharp = 0;
        bool once = true;
        for (size_t i = 0; i < f.edge_count; ++i) {
            uint32_t a = f.edges[i].v0, b = f.edges[i].v1;
            if (a > b) std::swap(a, b);
            once = once && ++seen[std::make_pair(a, b)] == 1;
            sharp += f.edges[i].type == GEOMLIB_FEATURE_SHARP_EDGE;
        }
        check(sharp == 12 && once, "ridges do not repeat sharp edges");
        geomlib_features_free(&f);
        p.detect_ridges_valleys = false;
        p.min_edge_length = 2.0f;
        f = geomlib_detect_features(&box, &p);
        check(f.edge_count == 4, "min_edge_length keeps only the long edges");
        geomlib_features_free(&f);
        geomlib_trimesh_free(&box);
    }

    if (failures != 0) {
        std::printf("%d feature test(s) failed\n", failures);
        return 1;
    }
    std::printf("All feature tests passed\n");
    return 0;
}
