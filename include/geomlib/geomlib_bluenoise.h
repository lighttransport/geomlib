/*
 * geomlib - Blue-noise surface sampling
 *
 * Poisson-disk sampling of triangle meshes by dart throwing: random points,
 * uniform over the surface, are rejected if they are too close to an accepted
 * sample. Further darts then go only to the parts that no sample covers.
 */

#ifndef GEOMLIB_BLUENOISE_H
#define GEOMLIB_BLUENOISE_H

#include "geomlib_mesh.h"
#include "geomlib_random.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    geomlib_vec3 *points;
    geomlib_vec3 *normals;
    uint32_t *triangle_ids;
    size_t count;
} geomlib_sample_set;

geomlib_sample_set geomlib_sample_set_create(size_t capacity);
void geomlib_sample_set_free(geomlib_sample_set *set);

/* The most samples one call returns; about 120 MB. */
#define GEOMLIB_BLUE_NOISE_MAX_SAMPLES ((size_t)1 << 22)

/*
 * Generate blue-noise samples on a triangle mesh. `min_distance` is the
 * minimum world-space separation; `rng` may be NULL (deterministic seed).
 * Returns the number of samples generated.
 *
 * The samples cover the surface: every point of it has one within
 * 1.02 * min_distance. Their number depends on the surface and not on its
 * triangles: about 0.7 * area / min_distance^2 where the surface is large compared
 * with min_distance. If GEOMLIB_BLUE_NOISE_MAX_SAMPLES are not enough, exactly that
 * many are returned: separated, but with gaps between them.
 *
 * `out` is overwritten; free it with geomlib_sample_set_free. The result is 0,
 * with an empty `out`, for invalid arguments, without memory, and if the area of
 * the mesh is zero or not finite.
 */
size_t geomlib_blue_noise_surface(const geomlib_trimesh *mesh,
                                  float min_distance,
                                  geomlib_pcg32 *rng,
                                  geomlib_sample_set *out);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_BLUENOISE_H */
