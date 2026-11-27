# Mathlib workspace — global arccosine bounds

This directory is a **separate, optional** Lean development that depends on
Mathlib. It is deliberately outside the mathlib-free checked core
(`formal/GeomLibFormal/`) and is **not** run by `formal/check.sh`.

`GlobalAcos.lean` provides the first milestone of the global error-bound plan
(see `../GLOBAL_ACOS.md`):

- `CI` — sound centered-interval arithmetic (`mem_add`, `mem_mul`);
- `CI.horner` / `CI.horner_sound` — sound interval evaluation of a polynomial;
- the exact float32 arccosine polynomial factor `P` (`c0..c6`, `coeffs`, `P`);
- `P_pos`, `P_lt_two` — **global** positivity and `< 2` of `P` on `[0, 1]`;
- `g_bounds` — **global** range of `sqrt (1 - x) * P x` on `[0, 1]`.

These are proved for the whole interval, not sampled.

## Building

The package pins Lean 4.36 and Mathlib v4.36 (matching `../lakefile.lean`):

```
cd formal/mathlib
lake exe cache get      # fetch precompiled Mathlib (large download)
lake build
```

Building Mathlib from source is very long; prefer the cache.

### Local validation note

On the machine where this was authored, a prebuilt Mathlib **v4.35.0** was
available and the file was type-checked through that environment:

```
cd <a-project-with-built-mathlib>
lake env lean /path/to/geomlib/formal/mathlib/GlobalAcos.lean
```

The file uses only API that is stable across v4.35/v4.36 (`Real.arccos`,
`abs_mul`, `mul_le_mul`, `Real.sqrt_le_iff`, …). Building the pinned v4.36
workspace above is the authoritative check.

## Remaining step

Comparing against `Real.arccos` globally needs certified rational enclosures of
`Real.arccos` on a partition of `[0, 1]`. The plan uses
`Real.arccos_le_arccos` (monotonicity), the reflection `Real.arccos_neg`, and a
special-angle partition (arccos exactly `0, π/6, π/4, π/3, π/2` at
`1, √3/2, √2/2, 1/2, 0`) with concavity-based chord/tangent refinement. The
interval machinery here is the verified foundation for that step.
