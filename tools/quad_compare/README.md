# Quad remeshing comparison harness

This directory measures geomlib's triangle-to-quad conversion against
permissively licensed and copyleft baselines **without linking any of them into
`libgeomlib`**. External tools run as separate processes and their OBJ output is
measured with the same metric code.

## Build

```sh
cmake -S tools/quad_compare -B tools/quad_compare/build
cmake --build tools/quad_compare/build -j
```

## Measure geomlib

```sh
tools/quad_compare/build/quad_compare \
  --method geomlib --input mesh.obj --output out/mesh_quads.obj
```

JSON is printed by default. `--csv` prints one CSV row and `--csv-header`
prints the header. Options mirror `geomlib_quadremesh_params`:

| Flag | Meaning |
|---|---|
| `--target-edge-length L` | isotropic pre-remesh before pairing |
| `--pre-remesh-passes N` | split/collapse/flip budget |
| `--all-quad` | conforming linear split, output is 100% quads |
| `--greedy` | greedy matching only |
| `--no-project` | disable projection onto the input surface |
| `--smoothing N` | relaxation iterations |

## Measure an external result

Any tool that writes a polygon OBJ can be measured:

```sh
quad_compare --method metrics --input quadriflow_result.obj \
             --reference original.obj
```

The metric code supports triangles, quads, and fans for `n > 4` faces. Faces
with more than four corners are fan-triangulated for statistics and their
quad-only metrics are consequently reported as triangles.

## Batch comparison

```sh
EXTERNAL_RUNNERS=$'quadriflow|quadriflow -i {in} -o {out} -f 2000' \
  tools/quad_compare/run_quad_compare.sh fixtures/sphere.obj
```

`{in}` and `{out}` are substituted per input. Each runner's OBJ is measured
against the original mesh. Results are appended to `out/metrics.csv`.

## Semantics of each baseline

| Baseline | Output | Comparison class |
|---|---|---|
| QuadriFlow | direct quad mesh | direct quad remesher |
| libigl `copyleft/comiso` MIQ (v2.4) | direct quad mesh | direct quad remesher (GPL) |
| CGAL `isotropic_remeshing` / `surface_Delaunay_remeshing` | triangle mesh | triangle remesh, then geomlib pairing |
| Geogram `remesh_smooth` (CVT) | triangle mesh | triangle remesh, then geomlib pairing |
| geomlib | mixed quads/triangles or all-quad | direct pairing |

CGAL and Geogram are **not** open-source triangle-to-quad remeshers. To compare
their pipeline fairly, run the triangle remesher first, then use the resulting
OBJ as `--input` to `quad_compare --method geomlib`.

## License isolation

QuadriFlow is BSD-3-Clause/MIT-style. CGAL is GPLv3+ and libigl's MIQ/CoMISo
path is GPL; Geogram is BSD-3-Clause. The copyleft tools are never compiled into
`libgeomlib`, the WASM build, or installed targets. They are optional
submodules initialized on demand:

```sh
git submodule update --init third_party/cgal
git submodule update --init third_party/libigl
git submodule update --init third_party/geogram
git submodule update --init third_party/quadriflow
```

Build each baseline in its own tree and expose the resulting binary through
`EXTERNAL_RUNNERS`; no baseline source is read or copied into geomlib.
