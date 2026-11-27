/-!
  GeomLibFormal — bounded-error arccosine approximation.

  Core-Lean only (no mathlib dependency). The C helper
  `geomlib_tangent_acos` evaluates

      acos(x) ≈ sqrt(1-|x|) * P(|x|),        |x| <= 1,

  with a degree-6 polynomial P fitted to `acos(x)/sqrt(1-x)`, and reflects
  negative arguments via `pi - r`. The float32 coefficients are pinned by their
  IEEE-754 bit patterns, so the Lean model and the C constants are identical.

  The error bound, endpoint, clamping and sampled monotonicity are machine
  checked with `decide +native`, which evaluates the same float32 operations
  as the C implementation. This is a dense finite-grid certificate (the C test
  additionally scans two million points and reports the empirical maximum).
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.TangentApprox

/-- Float32 value from its IEEE-754 bit pattern. -/
def f32 (bits : UInt32) : Float32 := Float32.ofBits bits

/-- Degree-6 Horner coefficients, bit-exact to the C hex literals. -/
def c6 : Float32 := f32 0x3b138bb1  --  2.251368249e-03
def c5 : Float32 := f32 0xbc346d4c  -- -1.101238653e-02
def c4 : Float32 := f32 0x3cdb216a  --  2.674933150e-02
def c3 : Float32 := f32 0xbd47933d  -- -4.872440174e-02
def c2 : Float32 := f32 0x3db5bbeb  --  8.873733133e-02
def c1 : Float32 := f32 0xbe5bbbd4  -- -2.145836949e-01
def c0 : Float32 := f32 0x3fc90fd9  --  1.570796132e+00

/-- float32 pi, matching `0x1.921fb6p+1f` in C. -/
def piConst : Float32 := f32 0x40490fdb

/-- Bounded-error arccosine, mirroring `geomlib_tangent_acos`. -/
def fastAcos (x : Float32) : Float32 :=
  let ax := Float32.abs x
  let ax := if ax > 1.0 then 1.0 else ax
  let p := ((((((c6 * ax + c5) * ax + c4) * ax + c3) * ax + c2) * ax + c1) * ax + c0)
  let r := p * Float32.sqrt (1.0 - ax)
  if x < 0.0 then piConst - r else r

/-- Grid point `k` of `n` on `[-1, 1]`. -/
def gridX (n k : Nat) : Float32 :=
  -1.0 + 2.0 * (Float32.ofNat k) / (Float32.ofNat n)

/-- Absolute error at grid point `k`. -/
def errAt (n k : Nat) : Float32 :=
  Float32.abs (fastAcos (gridX n k) - Float32.acos (gridX n k))

/-- `boundOk n eps` holds when every grid point of an `n`-interval scan is
    within `eps` of `Float32.acos`. -/
def boundOk (n : Nat) (eps : Float32) : Bool :=
  (List.range (n + 1)).all (fun k => decide (errAt n k <= eps))

/-- `monoOk n` holds when the approximation is non-increasing on the grid. -/
def monoOk (n : Nat) : Bool :=
  (List.range n).all (fun k =>
    decide (fastAcos (gridX n (k + 1)) <= fastAcos (gridX n k)))

/-- Dense float32 grid certificate: over 20 001 points the approximation stays
    within `1e-6` of `Float32.acos`. -/
theorem fastAcos_error_20001 : boundOk 20000 1.0e-6 = true := by
  decide +native

/-- Sampled monotonicity on the same grid. -/
theorem fastAcos_monotone_20000 : monoOk 20000 = true := by
  decide +native

/-- Exact right endpoint: `acos(1) = 0`. -/
theorem fastAcos_one : fastAcos 1.0 = 0.0 := by
  decide +native

/-- Out-of-range arguments clamp to the valid domain. -/
theorem fastAcos_clamp_high : fastAcos 2.0 = fastAcos 1.0 := by
  decide +native

theorem fastAcos_clamp_low : fastAcos (-2.0) = piConst := by
  decide +native

/-- The approximation agrees with `acos(0) = pi/2` to within the bound. -/
theorem fastAcos_zero :
    Float32.abs (fastAcos 0.0 - piConst / 2.0) <= 1.0e-6 := by
  decide +native

/-- A denser 100 001-point certificate of the same bound. -/
theorem fastAcos_error_100001 : boundOk 100000 1.0e-6 = true := by
  decide +native

/-- A million-point certificate of the same bound. -/
theorem fastAcos_error_1000001 : boundOk 1000000 1.0e-6 = true := by
  decide +native

/-- `rangeOk n` holds when the approximation stays in `[0, pi]` on the grid. -/
def rangeOk (n : Nat) : Bool :=
  (List.range (n + 1)).all (fun k =>
    let y := fastAcos (gridX n k)
    decide (0.0 <= y ∧ y <= piConst))

/-- The approximation stays inside `[0, pi]` (finite, correctly signed). -/
theorem fastAcos_range_20000 : rangeOk 20000 = true := by
  decide +native

/-- `symOk n` holds when `f(x) + f(-x) ≈ pi` on the grid. -/
def symOk (n : Nat) : Bool :=
  (List.range (n + 1)).all (fun k =>
    let x := gridX n k
    decide (Float32.abs (fastAcos x + fastAcos (-x) - piConst) <= 1.0e-6))

/-- The reflection identity `acos(-x) = pi - acos(x)` holds within the bound. -/
theorem fastAcos_symmetric_20000 : symOk 20000 = true := by
  decide +native

end GeomLibFormal.TangentApprox
