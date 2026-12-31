# Contract: texture baking

**Status:** implemented.

## Sources (papers only)

- Cignoni, Montani, Rocchini, Scopigno, "A general method for preserving attribute values
  on simplified meshes", IEEE Visualization 1998.
- Cohen, Olano, Manocha, "Appearance-Preserving Simplification", SIGGRAPH 1998 (normal maps).
- Mikkelsen, "Simulation of Wrinkled Surfaces Revisited", 2008 ([mikktspace.md](mikktspace.md)).
- Zhukov et al., 1998, for ambient occlusion ([ambient_occlusion.md](ambient_occlusion.md)).

## Specification

Input: a target mesh with normals and UVs, and a source mesh. Output: float maps for one
page, row 0 at v = 0, texel (i, j) centered at ((i + 0.5) / width, (j + 0.5) / height).

- **Samples.** `supersample`^2 per texel. A texel that a chart touches without covering a
  sample takes the closest point of a triangle that touches it, so charts have no gaps at
  their borders. Where UVs overlap, the triangle with the lowest index wins.
- **Projection.** From the target point along its interpolated normal, both ways, up to
  `cage_distance`. The nearest hit whose face looks the same way (positive dot product) wins;
  others are passed. Without a hit the closest point of the source is used if it is within
  the distance and faces the same way. Otherwise the sample is a miss: it keeps the position and
  normal of the target, and takes attributes from the closest point. The closest point also
  covers the rare ray that slips between two triangles (seen without LightRT: 1 in 183,048).
- **Tangent normals.** The source normal n in the frame of the renderer: interpolated,
  unnormalized MikkTSpace tangent T and normal N, B = sign * cross(N, T). The stored vector x
  solves x.T + y.B + z.N = n, then is normalized. A shader that uses the same frame gets n
  back. Values are -1 to 1.
- **Occlusion.** Cosine-weighted rays from the source point, 1 = open.
- **Averages.** A texel is the mean of its samples; normals are normalized again.
- **Padding.** Empty texels next to filled ones take the mean of those, ring by ring.

Target normals must be set before the atlas is made: the atlas copies vertices at seams,
and normals computed after that would show the seams.

## API / constraints

`geomlib_bake(target, source, params, out)`, `geomlib_bake_free`. Results do not depend on
the number of threads. Maps are raw floats: encoding is up to the caller. The MikkTSpace
frame is compatible with the standard, see its contract. C11, wasm32 safe.

## Acceptance

`tests/test_bake.cpp`: a plane onto itself gives (0, 0, 1); a coarse sphere gets the normals
of a fine one back within 1.5 degrees on average, also with mirrored UVs; a color ramp has no
step at seams; charts have no empty texels; padding has the asked width; thin walls do not
take hits from their other side; runs with 1 and 4 threads agree bit for bit.

## Lean target

Not yet formalized.
