import Mathlib.Basic.Real.Basic
import Mathlib.Data.Nat.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace BorsukDouble

lemma opposite_support (c z : ℝ) (hlo : 1 / 2 ≤ c) (hhi : c ≤ 2 / 3)
    (hz : 0 ≤ z) (h : (1 + (3 * c - 4 * c ^ 3)) / 2 ≤ z ^ 2) :
    19 / 20 ≤ z := by
  have hv : 0 ≤ 4 * c ^ 2 + (8 / 3) * c - 11 / 9 :=
    by nlinarith [sq_nonneg (c - 1 / 2)]
  have hp := mul_nonneg (sub_nonneg.mpr hhi) hv
  have ht : (19 / 20 : ℝ) ^ 2 < z ^ 2 := by nlinarith
  by_contra! hn
  exact (not_lt_of_ge (sq_le_sq₀ hz (by norm_num) |>.mpr hn.le)) ht

lemma coefficient_upper (k m D a e L : ℝ) (ha : 0 ≤ a) (hm : 0 ≤ m)
    (hkm : m < k) (hL : L ≤ a + e) (hD : k * e + m * a ≤ D) :
    e ≤ D / k ∧ e ≤ (D - m * L) / (k - m) := by
  refine ⟨(le_div_iff₀ (hm.trans_lt hkm)).2 ?_,
    (le_div_iff₀ (sub_pos.mpr hkm)).2 ?_⟩
  · nlinarith [mul_nonneg hm ha]
  · nlinarith [mul_le_mul_of_nonneg_left hL hm]

lemma wall_from_envelope
    (s t r h j c a e b d g dist : ℝ)
    (horiz : -(c * a * e) ≤ h) (vert : -(b * d) ≤ j)
    (energy : a ^ 2 + b ^ 2 ≤ r)
    (norm_bound : s ≤ r)
    (distance : dist = s + t - 2 * h - 2 * j)
    (g_pos : 0 < g) (square_bound : 4 * r * (c ^ 2 * e ^ 2 + d ^ 2) < g ^ 2) :
    dist < r + t + g := by
  have hs : (c * a * e + b * d) ^ 2 ≤ (a ^ 2 + b ^ 2) * (c ^ 2 * e ^ 2 + d ^ 2) := by
    nlinarith [sq_nonneg (a * d - b * c * e)]
  have ht := hs.trans (mul_le_mul_of_nonneg_right energy
    (add_nonneg (mul_nonneg (sq_nonneg c) (sq_nonneg e)) (sq_nonneg d)))
  by_contra! he
  have hle : g ≤ 2 * (c * a * e + b * d) := by linarith
  have hsq := (sq_le_sq₀ g_pos.le (g_pos.le.trans hle)).2 hle
  nlinarith

private def rlo : ℚ := 1521 / 5000
private def rhi : ℚ := 1 / 3
private def k : ℚ := 19 / 20
private def shallowSq : ℚ := 1 / 16
private def targetSq : ℚ := 199 / 200

private def rootLo (q : ℚ) : ℚ :=
  (Nat.sqrt (q.num.toNat * 100000000 / q.den) : ℚ) / 10000

private def box (i j : ℕ) : Bool :=
  let l := rlo + (rhi - rlo) * (i : ℚ) / 8
  let h := rlo + (rhi - rlo) * ((i + 1 : ℕ) : ℚ) / 8
  let c := 1 / (2 * l) - 1
  let m := 1 - 2 * c ^ 2
  let lo := (j : ℚ) / 144
  let hi := min h (((j + 1 : ℕ) : ℚ) / 144)
  let d := (1 - lo) / (2 * l) - 1 / 2
  let u := rootLo (max 0 ((lo - shallowSq) / h))
  let e := min 1 (min (d / k) ((d - m * u) / (k - m)))
  let g := targetSq - h - hi
  decide (0 ≤ m ∧ m < k ∧ 1 / 2 ≤ c ∧
    (hi < lo ∨ (0 ≤ e ∧ 0 < g ∧ 4 * h * (c ^ 2 * h * e ^ 2 + shallowSq) < g ^ 2)))

set_option maxHeartbeats 0 in
theorem exterior_boxes : ((List.range 8).all fun i => (List.range 48).all (box i)) = true := by
  native_decide

lemma gap_left (L g t s : ℝ) (ht : t ≤ g / 2)
    (hs₀ : -L ≤ s) (hs₁ : s ≤ t - 3 * L / 2) :
    -L ≤ s ∧ s ≤ g / 2 - 3 * L / 2 := by constructor <;> linarith

lemma gap_right (L g t s : ℝ) (ht : g / 2 ≤ t)
    (hs₀ : t + L / 2 ≤ s) (hs₁ : s ≤ g) :
    g / 2 + L / 2 ≤ s ∧ s ≤ g := by constructor <;> linarith

lemma one_fibre_charge (L g : ℝ) (h : g < 3 * L) :
    2 * ((g - L) / 2) < 2 * L := by linarith

lemma crossed_square (u v u' v' : ℝ) :
    (u - v') ^ 2 + (u' - v) ^ 2 - (u - v) ^ 2 - (u' - v') ^ 2 =
      2 * (u - u') * (v - v') := by ring

lemma crossed_transverse (b d b' d' : ℝ) :
    b * d' + b' * d - b * d - b' * d' =
      ((b - d) - (b' - d')) ^ 2 / 4 - ((b + d) - (b' + d')) ^ 2 / 4 := by
  ring

lemma orbit_phase_bound (phase x s z : ℝ)
    (hcross : phase / 16 ≤ x ^ 2 / 2 + (s ^ 2 - z ^ 2) / 4)
    (hsize : |s| ≤ (8 / 3) * x + |z| / 3) : phase ≤ 65 * x ^ 2 := by
  have hsq := (sq_le_sq₀ (abs_nonneg s) ((abs_nonneg s).trans hsize)).2 hsize
  have hyoung : ((8 / 3) * x + |z| / 3) ^ 2 ≤ (128 / 9) * x ^ 2 + (2 / 9) * z ^ 2 := by
    have hn := sq_nonneg ((8 / 3) * x - |z| / 3)
    nlinarith only [hn, sq_abs z]
  nlinarith only [hcross, hsq.trans hyoung, sq_abs s, sq_nonneg x, sq_nonneg z]

#print axioms gap_left
#print axioms gap_right
#print axioms one_fibre_charge
#print axioms crossed_square
#print axioms crossed_transverse
#print axioms orbit_phase_bound
#print axioms opposite_support
#print axioms coefficient_upper
#print axioms wall_from_envelope
#print axioms exterior_boxes

end BorsukDouble
