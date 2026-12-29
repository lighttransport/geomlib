# Geomlib WebAssembly Demo

This directory contains the WebAssembly build and Three.js demo for geomlib.

## Building

```bash
# Configure and build WebAssembly module
cd web
mkdir build && cd build
emcmake cmake ..
emmake make

# This will generate geomlib.js and geomlib.wasm in demo/public/
```

New foundational bindings are available: `loadMeshFromString(text, format)`
and `saveMeshToString(mesh, format)` for in-memory OBJ/OFF/PLY/STL I/O (no
filesystem needed), plus `predOrient2d`, `predOrient3d`, `predInCircle` and
`predInSphere` for exact geometric predicates.

The module is built with `-sENVIRONMENT=web,node`, so the same artifact can be
exercised headlessly:

```bash
node smoke.mjs
```

The smoke test checks a plane's boundary loop, SDF generation and a closed
surface rebuilding a welded box, heat-method geodesics, Taubin smoothing,
Butterfly and Loop subdivision, point-cloud reconstruction, and box
tetrahedralization.

## Running the Demo

```bash
cd demo
bun install    # First time only
bun run dev    # Start development server

# Main demo: http://localhost:3000/
# Tangent comparison: http://localhost:3000/tangent.html
# 2D Monte Carlo PDE solver: http://localhost:3000/mcgp2d.html
```

## 2D Monte Carlo PDE Solver

`web/demo/mcgp2d.html` solves −Δu = f in a domain you draw, using walk on
circles (`geomlib_mcgp2d`). It needs no mesh and no grid.

**Drawing the domain**
- Click to place the vertices of a closed loop.
- A loop drawn inside another loop becomes a hole.
- Loops are oriented automatically, so Neumann normals point out of the
  domain.

**Edges**
- Click an edge to edit it.
- A **Dirichlet** edge fixes the value of u.
- A **Neumann** edge prescribes the outward flux. Zero flux makes an
  insulated wall, where isolines meet the wall at right angles.

**Display**
- Every frame adds 4 walks to a chunk of pixels. The colour map shows the
  running mean, and the std. error view shows the remaining noise.
- Isolines are drawn by marching squares on a lightly smoothed copy of the
  field. They appear once each pixel has 64 walks.
- Gradient arrows (−∇u) come from `geomlib_mcgp2d_solve_gradient`.

**Speed.** The WebAssembly build is single-threaded. It runs about 210k
walks/s on the Dirichlet-only plate and about 46k walks/s with insulated
edges, which also cast rays. A 128 × 128 view therefore gains roughly
2–20 walks per pixel each second.

**Bindings**
- `mcgp2dSolveMixed({vertices, dirichlet, neumann, values, flux, source,
  points, walks, seed, gradient})` takes per-vertex Dirichlet values
  (linear along each segment) and per-segment flux. The C++ side never
  calls back into JS.
- `mcgp2dInside(vertices, segments, points)` returns the winding-number
  mask.

## Tangent Space Comparison

`web/demo/tangent.html` is a standalone tool for comparing tangent-frame
algorithms on your own meshes. It uses the tangent bindings added alongside the
Wave 4 implementation (`createMeshFromArrays`, `computeTangentFrames`).

### Algorithms compared

- **geomlib SWTA** (`geomlib_tangent_compute_streaming`) — per-vertex frames,
  expanded to face corners; reports seam/degenerate/zero-UV flags.
- **geomlib MikkTSpace** (`geomlib_mikktspace_compute`) — per-corner,
  Mikkelsen-compatible.
- **three.js `computeTangents()`** — the classic Lengyel per-vertex baseline.
- **Reference MikkTSpace** — three's bundled `mikktspace.module.js`, run with
  `negateSign = false` so its handedness matches geomlib's `B = w·cross(N,T)`.

All four are compared per face corner, so every algorithm lands in the same
`tri*3 + k` slot.

### What it shows

- **Diff heatmap** — per-corner angle between A's and B's tangents, with a
  tunable 0–90° range. Handedness flips are drawn in magenta so they never read
  as "max angle".
- **Tangent RGB** — the tangent direction encoded as color; handedness dims it.
- **Shaded** — normal-map, anisotropy, matcap and UV-checker materials, which
  only reveal tangent error through materials that actually use the TBN.
  Side-by-side layout compares A and B directly.
- **Glyphs** — A cyan / B magenta tangent vectors at sampled corners.
- **Stress rotation** — rotates B's tangents about the normal by a known angle
  and feeds it into both the diff and the shading, so you can calibrate how much
  error each shading mode reveals (20° in, 20° reported).

### Sanity checks to run first

- geomlib MikkTSpace vs Reference MikkTSpace → mean difference below ~1° (this
  is the correctness check; the two are specification-compatible, not
  bit-identical).
- The same algorithm on both sides → exactly 0°.

### Built-in demo meshes

Five deliberately awkward cases are available from the **Demo mesh** dropdown,
each chosen to stress a different part of tangent generation:

| Mesh | Why it is hard |
|---|---|
| **Tessellated sphere** | Convergent UV poles (every triangle collapses to one UV point) and a duplicated seam column — the textbook singular case. |
| **Icosphere** | No UV layout exists for this topology, so UVs are synthesized by parameterization; near-uniform triangles make any difference purely algorithmic. |
| **Cylinder with caps** | Fan-triangulated caps meet the side wall at a UV discontinuity, so tangents along the rim are genuinely ambiguous. |
| **Mirrored-UV plane** | Two UV charts mirror across a shared edge; handedness must flip between them, which naive averaging gets wrong (shows as a magenta seam). |
| **Twisted UV frame** | The UV u axis rotates across a curved surface, so the faces around each vertex disagree about the tangent direction — the case where angle-weighted normalized accumulation (geomlib) and raw magnitude-weighted accumulation (three.js) actually diverge (~1.4° mean, up to 180° at seam corners). |

The first four agree closely across algorithms by design (they are correctness
controls); the mirrored and twisted meshes are the ones that separate them.

### Mesh input

Drop or browse OBJ, glTF/GLB, PLY, STL or FBX. Files are flattened to one
merged, indexed geometry. Meshes without UVs need parameterization first; the
tool offers geomlib harmonic/Tutte or LSCM and explains that synthesized UVs
add their own distortion. glTF's V-axis convention is flipped relative to
OBJ/FBX, so the "Flip UV V axis" toggle defaults on for `.gltf`/`.glb`. Triangle
soups (STL) have no shared vertices, so their synthesized UV charts are
degenerate — the statistics panel calls this out rather than hiding it.

**Split UV seams** (`geomlib_tangent_split_seams`) addresses the case where a
vertex is shared by faces that disagree about UV orientation. It duplicates each
such vertex once per orientation, so the mesh becomes pre-split and SWTA has an
unambiguous frame everywhere; the seam statistic drops to 0 and the two
algorithms stop disagreeing at those vertices. On the mirrored-UV demo mesh it
splits 41 vertices and takes the mean diff from 2.23° to 0.002°.

## Features

### Mesh Generation
- **Sphere**: Generate UV sphere with configurable segments
- **Box**: Create box mesh
- **Cylinder**: Generate cylindrical mesh
- **Plane**: Create subdivided plane

### Point Cloud & Surface Reconstruction
- **Random Point Cloud**: Generate 500 random points in spherical distribution
- **Generate Gaussian Splats**: Simulate Gaussian splats and sample points
- **Load File (PLY/SPZ)**: Load point clouds from files
  - **PLY Format**: ASCII, binary, and compressed PLY files
  - **SPZ/Splat Format**: Gaussian splat files (compressed or uncompressed)
- **Reconstruct (Greedy)**: Tangent-plane one-ring fan triangulation with normal checks
- **Reconstruct (Marching)**: Oriented-point implicit field extracted with marching cubes
- **Reconstruct (Auto)**: Automatic algorithm selection based on point count

### Collision Proxy Generation
- **Convex Hull**: Compute convex hull of mesh
- **Simplified**: Create simplified collision mesh (50 triangles)
- **OBB**: Generate Oriented Bounding Box using PCA
- **AABB**: Generate Axis-Aligned Bounding Box

### Mesh Operations
- **Simplify 50%**: Reduce mesh complexity by 50% using quadric error metrics
- **Build BVH**: Construct Bounding Volume Hierarchy for ray tracing
- **Cast Random Rays**: Visualize ray tracing with random rays (green = hit, red = miss)
- **Rebuild from SDF**: Extract the zero level set from a generated distance field
- **Quad Remesh (Field-Aligned)**: Replace the mesh with quads that follow its shape; the
  wireframe then shows the quads

### Visualization Options
- **Wireframe**: Toggle wireframe overlay on meshes
- **Color Components**: Color each connected component of the source mesh
- **Show Boundary Loops**: Draw closed mesh boundaries in gold
- **Show Proxy**: Display collision proxy mesh (orange)
- **Show BVH**: Visualize BVH structure with colored bounding boxes
  - **BVH Depth Slider**: Control how many levels of the BVH tree to display
  - Color-coded by depth: Red (root) → Orange → Yellow → Green → Cyan → Blue → Purple → Magenta
  - Leaf nodes are more opaque than interior nodes

### Statistics
- Mesh statistics include vertex, triangle, and edge counts, surface area, median edge length, and minimum angle. Closed meshes also show volume.
- BVH statistics (max depth, leaf count, average leaf size)

## BVH Visualization

The BVH visualization shows the spatial partitioning structure used for efficient ray tracing:

1. Click **Build BVH** to construct the hierarchy
2. Enable **Show BVH** checkbox
3. Adjust the **BVH Depth** slider to control visualization detail
   - Lower values show only top levels (coarser partitioning)
   - Higher values show deeper levels (finer partitioning)
4. Colors indicate tree depth from root (red) to leaves (varying colors)
5. Leaf nodes appear more opaque than interior nodes

This helps understand how the BVH spatially partitions the mesh for efficient ray-mesh intersection tests.

## File Loading

The demo supports loading point clouds and Gaussian splats from external files:

### Supported Formats

**PLY (Polygon File Format)**
- ASCII PLY (`.ply`)
- Binary PLY (little-endian, `.ply`)
- Compressed PLY (gzip compressed, `.ply`)

**Gaussian Splat Formats**
- SPZ (compressed splat format, `.spz`)
- Splat (uncompressed, `.splat`)

### Usage

1. Click **"Load File (PLY/SPZ)"** file input
2. Select a `.ply`, `.spz`, or `.splat` file
3. Point cloud will be loaded and visualized
4. Use reconstruction buttons to generate surface mesh

### File Format Details

**PLY Files** should contain vertex elements with at least:
- `property float x/y/z` - vertex positions
- Optional: `property float nx/ny/nz` - normals
- Optional: `property uchar red/green/blue` - colors

**SPZ/Splat Files** contain Gaussian splat data:
- Position (3 floats)
- Scale (3 floats)
- Rotation (4 floats, quaternion)
- Color (3 floats, SH or RGB)
- Opacity (1 float)

When loaded, Gaussian splats are automatically sampled to create a point cloud for surface reconstruction.

## Project Structure

```
web/
├── CMakeLists.txt       # Emscripten build configuration
├── binding.cc           # Embind JavaScript bindings
├── build/               # Build output directory
│   ├── geomlib.js
│   └── geomlib.wasm
└── demo/
    ├── package.json     # Bun/Vite project
    ├── vite.config.js   # Vite configuration
    ├── index.html       # Demo UI
    ├── style.css        # Styling
    ├── main.js          # Three.js integration
    ├── fileLoaders.js   # PLY/SPZ file parsers
    └── public/          # Static assets (wasm files)
```

## API Usage

```javascript
// The web server serves demo/public/ at its root.
import createGeomlibModule from '/geomlib.js';

const geomlib = await createGeomlibModule();

// Create mesh
const mesh = geomlib.createSphere(1.0, 32, 16);

// Get mesh data for Three.js
const vertices = mesh.getVertices();  // JavaScript array
const indices = mesh.getIndices();    // JavaScript array
const normals = mesh.getNormals();    // JavaScript array

// Generate collision proxy
const proxy = geomlib.generateCollisionProxy(mesh, 0, 0); // Convex hull

// Build BVH
const bvh = geomlib.buildBVH(mesh);

// Get BVH stats
const stats = bvh.getStats();
console.log('Max depth:', stats.maxDepth);

// Get BVH bounding boxes for visualization
const boxes = bvh.getBoundingBoxes(3); // Up to depth 3
boxes.forEach(box => {
  console.log(`Depth ${box.depth}: [${box.minX}, ${box.minY}, ${box.minZ}] to [${box.maxX}, ${box.maxY}, ${box.maxZ}]`);
});

// Trace ray
const hit = bvh.traceRay(0, 0, 5, 0, 0, -1);
if (hit.hit) {
  console.log('Hit at:', hit.x, hit.y, hit.z);
}
```

Build a mesh from indexed JS buffers and compute per-corner tangent frames.
Both algorithms return `3 * triangle_count` corners so the output lines up with
`BufferGeometry.toNonIndexed()` and can be assigned straight to a three.js
`tangent` attribute (xyz = unit tangent, w = handedness, `B = w·cross(N,T)`).

```javascript
// positions/normals/uvs are flat Float32Arrays; indices is Uint32Array.
const tangentMesh = geomlib.createMeshFromArrays(
  positions, normals, uvs, indices);

// algorithm: 0 = SWTA (per-vertex, expanded to corners, with flags),
//            1 = Mikkelsen-compatible per-corner.
const swta = geomlib.computeTangentFrames(tangentMesh, 0);
const mikk = geomlib.computeTangentFrames(tangentMesh, 1);

console.log(swta.count, mikk.count);          // 3 * triangle_count
console.log(swta.flags instanceof Uint8Array); // seam/degenerate/zero-UV per corner
geometry.setAttribute('tangent', new THREE.BufferAttribute(mikk.tangents, 4));

tangentMesh.delete(); // free owned Embind objects as usual
```

Turn a triangle mesh into quads that follow a smooth direction field and the
boundary. The second argument is the quad size; 0 uses the mean input edge
length. A negative or non-finite size gives `success: false`.

```javascript
const quads = geomlib.quadrangulateField(mesh, 0);
if (quads.success) {
  console.log(quads.quads, quads.minScaledJacobian);
  quads.positions;   // Float32Array, x, y, z per vertex
  quads.quadIndices; // Uint32Array, 4 per quad
}
```

Generate a signed distance field from a closed mesh and extract a new mesh at
the desired iso-value. Keep the source mesh and its BVH alive while making
queries against that BVH.

```javascript
const sdf = geomlib.generateSDFResolution(mesh, 24);
if (sdf) {
  try {
    const rebuilt = sdf.extractSurface(0);
    if (rebuilt) {
      try {
        console.log(rebuilt.getTriangleCount());
      } finally {
        rebuilt.delete();
      }
    }
  } finally {
    sdf.delete();
  }
}
bvh.delete();
proxy.delete();
mesh.delete();
```

Call `.delete()` on owned Embind objects when finished. Topology and statistics
results are plain JavaScript objects and arrays.
