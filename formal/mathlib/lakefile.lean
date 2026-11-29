import Lake
open Lake DSL

package GeomLibMathlib where
  leanVersion := "v4.36.0"

require mathlib from git
  "https://github.com/leanprover-community/mathlib4.git" @ "v4.36.0"

@[default_target]
lean_lib GeomLibMathlib where
  roots := #[`GlobalAcos, `ArcsinEnclosure, `ArctanEnclosure, `GlobalAcosSharp,
    `GlobalAcosBound]
