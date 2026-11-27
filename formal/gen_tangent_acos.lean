/-!
  Generate include/geomlib/generated/tangent_acos_table.h from the verified
  fast-arccosine model in GeomLibFormal.TangentApprox.

      lean formal/gen_tangent_acos.lean > include/geomlib/generated/tangent_acos_table.h

  The definitions are duplicated here so the generator runs with plain `lean`
  (no lake/mathlib). The C test compares `geomlib_tangent_acos` against this
  table bit-for-bit, giving a refinement check between the verified Lean model
  and the C implementation.
-/
set_option maxHeartbeats 8000000

/-- Float32 value from its IEEE-754 bit pattern. -/
def f32 (bits : UInt32) : Float32 := Float32.ofBits bits

def c6 : Float32 := f32 0x3b138bb1
def c5 : Float32 := f32 0xbc346d4c
def c4 : Float32 := f32 0x3cdb216a
def c3 : Float32 := f32 0xbd47933d
def c2 : Float32 := f32 0x3db5bbeb
def c1 : Float32 := f32 0xbe5bbbd4
def c0 : Float32 := f32 0x3fc90fd9
def piConst : Float32 := f32 0x40490fdb

def fastAcos (x : Float32) : Float32 :=
  let ax := Float32.abs x
  let ax := if ax > 1.0 then 1.0 else ax
  let p := ((((((c6 * ax + c5) * ax + c4) * ax + c3) * ax + c2) * ax + c1) * ax + c0)
  let r := p * Float32.sqrt (1.0 - ax)
  if x < 0.0 then piConst - r else r

def gridX (n k : Nat) : Float32 :=
  -1.0 + 2.0 * (Float32.ofNat k) / (Float32.ofNat n)

def tableN : Nat := 2048

#eval IO.println "/* Generated from formal/gen_tangent_acos.lean (Lean-verified table)."
#eval IO.println " * Do not edit by hand; regenerate with:"
#eval IO.println " *   lean formal/gen_tangent_acos.lean > include/geomlib/generated/tangent_acos_table.h */"
#eval IO.println "#ifndef GEOMLIB_TANGENT_ACOS_TABLE_H"
#eval IO.println "#define GEOMLIB_TANGENT_ACOS_TABLE_H"
#eval IO.println "#include <stdint.h>"
#eval IO.println s!"#define GEOMLIB_TANGENT_ACOS_TABLE_COUNT {tableN + 1}"
#eval IO.println "static const uint32_t geomlib_tangent_acos_x[GEOMLIB_TANGENT_ACOS_TABLE_COUNT] = {"
#eval (do
  for k in List.range (tableN + 1) do
    IO.println s!"  {Float32.toBits (gridX tableN k)},")
#eval IO.println "};"
#eval IO.println "static const uint32_t geomlib_tangent_acos_y[GEOMLIB_TANGENT_ACOS_TABLE_COUNT] = {"
#eval (do
  for k in List.range (tableN + 1) do
    IO.println s!"  {Float32.toBits (fastAcos (gridX tableN k))},")
#eval IO.println "};"
#eval IO.println "#endif /* GEOMLIB_TANGENT_ACOS_TABLE_H */"
