# Third-party comparison libraries

These repositories are **optional** git submodules used only by
`tools/quad_compare/`. They are never linked into `libgeomlib`, the WASM build,
or installed targets, and their source is never read or copied into geomlib.

| Path | Upstream | Pin | License | Role |
|---|---|---|---|---|
| `third_party/quadriflow` | `hjwdzh/QuadriFlow` | `4d969201fda3015d818f8b32ec5a4c6758cdd856` (v1.0) | MIT/BSD-3-style | direct quad remesher baseline |
| `third_party/libigl` | `libigl/libigl` | `66b3ef2253e765d0ce0db74cec91bd706e5ba176` (v2.4.0) | MPL-2 core; GPL for `copyleft/comiso` | MIQ direct quad remesher baseline (GPL path) |
| `third_party/cgal` | `CGAL/cgal` | `28811b671a12b5caa9e3688569dadbc6b3728fe6` (v6.2.1) | GPLv3+ (core packages), LGPL for some | triangle remeshing and preprocessing |
| `third_party/geogram` | `BrunoLevy/geogram` | `4a80bf36d5c0662931c95c69b787868d5c419138` (v1.10.2) | BSD-3-Clause | CVT triangle remeshing front-end |

`libigl` is pinned to v2.4.0 because newer releases removed
`igl::copyleft::comiso::miq`, the only in-tree MIQ quadrangulator. CGAL has no
open-source triangle-to-quad remesher: its polygon mesh processing package
provides triangle remeshing. Geogram's `remesh_smooth` is a CVT triangle
remesher. Therefore CGAL and Geogram results are compared as
**triangle-remesh → geomlib pairing** pipelines, not as direct quad baselines.

## Initialization

Submodules are uninitialized by default:

```sh
git submodule update --init third_party/quadriflow
git submodule update --init third_party/libigl
git submodule update --init third_party/cgal
git submodule update --init third_party/geogram
```

Build each baseline in its own tree and expose the executable to
`tools/quad_compare/run_quad_compare.sh` through `EXTERNAL_RUNNERS`:

```sh
EXTERNAL_RUNNERS=$'quadriflow|quadriflow -i {in} -o {out} -f 2000' \
  tools/quad_compare/run_quad_compare.sh mesh.obj
```

## License policy

- `libgeomlib` remains dependency-free C11; no third-party headers are
  included by the core or the WASM build.
- GPL components (CGAL, libigl/CoMISo) are compiled only in separate
  comparison executables/trees and are never distributed as part of the geomlib
  library.
- The clean-room rule in `docs/contracts/README.md` applies: implementation
  uses published papers and public API documentation only. These repositories
  are black boxes for numerical comparison.
