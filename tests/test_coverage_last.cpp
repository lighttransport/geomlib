/*
 * Final six: CFD particle systems, streamline tracing, and hole classification /
 * interior smoothing.
 *
 * The streamline test exercises the zero-initialized-streamline path, which used
 * to segfault (capacity 0 never grew the buffer).
 */
#include <geomlib/geomlib_cfd.h>
#include <geomlib/geomlib_holefill.h>
#include <geomlib/geomlib_topology.h>
#include <geomlib/geomlib_mesh.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}
static bool near(double a, double b, double e) { return std::fabs(a - b) <= e; }

static geomlib_trimesh make_plate(void)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 8, 8);
    geomlib_vec3 outer[4] = {{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0}};
    geomlib_vec3 inner[4] = {{-0.5f,-0.5f,0},{0.5f,-0.5f,0},{0.5f,0.5f,0},{-0.5f,0.5f,0}};
    for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, outer[i], NULL, NULL);
    for (int i = 0; i < 4; ++i) geomlib_trimesh_add_vertex(&m, inner[i], NULL, NULL);
    for (int i = 0; i < 4; ++i) {
        uint32_t o0=i,o1=(i+1)%4,i0=4+i,i1=4+(i+1)%4;
        geomlib_trimesh_add_triangle(&m, o0,o1,i0);
        geomlib_trimesh_add_triangle(&m, o1,i1,i0);
    }
    return m;
}

int main(void)
{
    /* --- Particle system create/free and advection --- */
    {
        geomlib_particle_system ps = geomlib_particle_system_create(100);
        check(ps.particle_capacity >= 100 && ps.particle_count == 0,
              "particle_system_create allocates capacity");
        geomlib_particle_system_free(&ps);

        geomlib_trimesh sph;
        geomlib_create_sphere(&sph, 1.0f, 8, 6);
        std::vector<geomlib_vec3> field(sph.vertex_count, geomlib_vec3{1,0,0});
        geomlib_vector_field vf;
        vf.values = field.data();
        vf.count = sph.vertex_count;

        geomlib_particle_system ps2 = geomlib_particle_system_create(4);
        ps2.particles[0].position = {0,0,0};
        ps2.particles[0].velocity = {1,0,0};
        ps2.particles[0].active = true;
        ps2.particle_count = 1;
        geomlib_aabb bounds = {{-100,-100,-100},{100,100,100}};
        int rc = geomlib_advect_particles(&ps2, &sph, &vf, 0.5f, &bounds);
        std::printf("advect rc=%d pos=(%.3f,%.3f,%.3f)\n", rc,
                    ps2.particles[0].position.x, ps2.particles[0].position.y,
                    ps2.particles[0].position.z);
        check(rc == 0, "advect_particles succeeds");
        check(ps2.particles[0].position.x > 0.0f, "particle advects along +x");
        geomlib_particle_system_free(&ps2);

        /* --- Streamline from a zero-initialized struct (used to segfault) --- */
        geomlib_streamline sl;
        sl.points = NULL;
        sl.point_count = 0;
        sl.point_capacity = 0;
        geomlib_streamline_params sp;
        sp.method = GEOMLIB_INTEGRATE_EULER;
        sp.step_size = 0.01f;
        sp.max_steps = 10;
        sp.max_length = 1.0f;
        sp.bounds = bounds;
        geomlib_vec3 seed = {0.5f, 0, 0};
        int trc = geomlib_trace_streamline(&sph, &vf, seed, &sp, &sl);
        std::printf("trace_streamline rc=%d points=%zu\n", trc, sl.point_count);
        check(trc == 0, "trace_streamline succeeds on a zero-initialized struct");
        check(sl.point_count > 1, "streamline has multiple points");
        check(sl.points[sl.point_count-1].x > sl.points[0].x, "streamline advances along +x");
        std::free(sl.points);

        /* --- generate_streamlines over an array --- */
        geomlib_vec3 seeds[1] = {{0.5f, 0, 0}};
        geomlib_streamline out[1];
        out[0].points = NULL; out[0].point_count = 0; out[0].point_capacity = 0;
        int grc = geomlib_generate_streamlines(&sph, &vf, seeds, 1, &sp, out);
        std::printf("generate_streamlines rc=%d points=%zu\n", grc, out[0].point_count);
        check(grc == 0 && out[0].point_count > 1, "generate_streamlines produces a streamline");
        std::free(out[0].points);
        geomlib_trimesh_free(&sph);
    }

    /* --- Hole classification and interior smoothing --- */
    {
        geomlib_trimesh plate = make_plate();
        geomlib_boundary_loops loops = geomlib_extract_boundary_loops(&plate);
        check(loops.loop_count == 2, "plate has two boundary loops");
        if (loops.loop_count > 0) {
            geomlib_hole h = geomlib_classify_hole(&plate, &loops.loops[0]);
            std::printf("classify_hole: vcount=%zu area=%.3f planar=%d\n",
                        h.vertex_count, h.area_estimate, (int)h.is_planar);
            check(h.vertex_count == 4, "classified loop has 4 vertices");
            geomlib_hole_free(&h);
            check(near(h.area_estimate, 1.0, 0.05) || near(h.area_estimate, 4.0, 0.05),
                  "classified loop area is 1 or 4 (inner/outer square)");
        }
        geomlib_boundary_loops_free(&loops);

        geomlib_holes holes = geomlib_detect_holes(&plate);
        check(holes.hole_count == 2, "detect_holes finds two loops");
        if (holes.hole_count > 0) {
            geomlib_fill_params fp = geomlib_fill_params_default(GEOMLIB_FILL_ADVANCING_FRONT);
            size_t v0 = plate.vertex_count;
            size_t t0 = plate.triangle_count;
            int rc = geomlib_fill_advancing_front(&plate, &holes.holes[0], &fp);
            check(rc == 0 && plate.triangle_count > t0, "advancing-front fill adds triangles");
            std::vector<uint32_t> interior;
            for (uint32_t v = (uint32_t)v0; v < plate.vertex_count; ++v) interior.push_back(v);
            if (!interior.empty()) {
                int src = geomlib_smooth_hole_interior(&plate, &holes.holes[0],
                                                       interior.data(), interior.size(), 3);
                std::printf("smooth_hole_interior rc=%d (interior %zu)\n", src, interior.size());
                check(src == 0, "smooth_hole_interior succeeds");
            }
        }
        geomlib_holes_free(&holes);
        geomlib_trimesh_free(&plate);
    }

    if (failures != 0) {
        std::printf("%d final-six test(s) failed\n", failures);
        return 1;
    }
    std::printf("All final-six tests passed\n");
    return 0;
}
