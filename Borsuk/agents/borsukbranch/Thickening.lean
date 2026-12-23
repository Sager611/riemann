import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Abel
import Mathlib.Tactic.NormNum

set_option autoImplicit false

open Set

namespace Open5Thickening

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

private theorem saturated {a b : E} {A B : ℝ} (hA : 0 ≤ A) (hB : 0 ≤ B)
    (ha : ‖a‖ ≤ A) (hb : ‖b‖ ≤ B) (hab : ‖a + b‖ = A + B) :
    B • a = A • b := by
  have hsum := norm_add_le a b
  have ea : ‖a‖ = A := by linarith
  have eb : ‖b‖ = B := by linarith
  have hi := norm_add_sq_real a b
  rw [hab, ea, eb] at hi
  have ei : inner ℝ a b = A * B := by linarith [show (A + B)^2 = A^2 + 2*(A*B) + B^2 by ring]
  have hh : ‖B • a - A • b‖ ^ 2 = 0 := by
    rw [norm_sub_sq_real, norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs,
      abs_of_nonneg hB, abs_of_nonneg hA, ea, eb, real_inner_smul_left, real_inner_smul_right, ei]
    ring
  exact sub_eq_zero.mp (norm_eq_zero.mp (sq_eq_zero_iff.mp hh))

private theorem edge_direction {x y u v : E} {e : ℝ} (he : 0 ≤ e)
    (hd : ‖x - y‖ ≤ 1) (hu : ‖u‖ ≤ e) (hv : ‖v‖ ≤ e)
    (h : ‖(x + u) - (y + v)‖ = 1 + 2 * e) :
    e • ((x + u) - (y + v)) = (1 + 2 * e) • u := by
  have hrew : (x + u) - (y + v) = u + (x - y - v) := by abel
  rw [hrew] at h ⊢
  have hh : ‖x - y - v‖ ≤ 1 + e := (norm_sub_le _ _).trans (add_le_add hd hv)
  have hs := saturated he (by linarith : 0 ≤ 1 + e) hu hh (by rw [h]; ring)
  rw [smul_add, ← hs, ← add_smul]
  congr 1
  ring

def Thick (K : Set E) (e : ℝ) : Set E :=
  {p | ∃ x ∈ K, ∃ u : E, ‖u‖ ≤ e ∧ p = x + u}

def Normalized (K : Set E) (e : ℝ) : Set E :=
  (fun x : E => (1 + 2 * e)⁻¹ • x) '' Thick K e

theorem unique_partner_thick {K : Set E} {e : ℝ} (he : 0 < e)
    (hd : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) {p q r : E}
    (hp : p ∈ Thick K e) (hq : q ∈ Thick K e) (hr : r ∈ Thick K e)
    (h1 : dist p q = 1 + 2 * e) (h2 : dist p r = 1 + 2 * e) : q = r := by
  obtain ⟨x, hx, u, hu, rfl⟩ := hp
  obtain ⟨y, hy, v, hv, rfl⟩ := hq
  obtain ⟨z, hz, w, hw, rfl⟩ := hr
  simp only [dist_eq_norm] at h1 h2 hd
  have hq := edge_direction he.le (hd x hx y hy) hu hv h1
  have hr := edge_direction he.le (hd x hx z hz) hu hw h2
  have hh := smul_right_injective E (ne_of_gt he) (hq.trans hr.symm)
  exact (sub_right_inj.mp hh)

theorem unique_partner_normalized {K : Set E} {e : ℝ} (he : 0 < e)
    (hd : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1) {p q r : E}
    (hp : p ∈ Normalized K e) (hq : q ∈ Normalized K e) (hr : r ∈ Normalized K e)
    (h1 : dist p q = 1) (h2 : dist p r = 1) : q = r := by
  obtain ⟨p, hp, rfl⟩ := hp
  obtain ⟨q, hq, rfl⟩ := hq
  obtain ⟨r, hr, rfl⟩ := hr
  have hpos : 0 < 1 + 2 * e := by linarith
  simp only [dist_smul₀, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hpos), ← div_eq_inv_mul] at h1 h2
  have hqdist := (div_eq_iff (ne_of_gt hpos)).mp h1
  have hrdist := (div_eq_iff (ne_of_gt hpos)).mp h2
  rw [one_mul] at hqdist hrdist
  rw [unique_partner_thick he hd hp hq hr hqdist hrdist]

/-- All choices of offset-only masks have a whole translated copy in some colour. -/
theorem offset_only_lower_bound {x y u : E} {e T : ℝ} (he : 0 ≤ e) (hxy : dist x y = 1)
    (h : dist ((1 + 2 * e)⁻¹ • (x + u)) ((1 + 2 * e)⁻¹ • (y + u)) ≤ T) :
    (1 + 2 * e)⁻¹ ≤ T := by
  have hpos : 0 < 1 + 2 * e := by linarith
  simpa only [dist_smul₀, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hpos),
    dist_add_right, hxy, mul_one] using h

#print axioms Open5Thickening.unique_partner_normalized
#print axioms Open5Thickening.offset_only_lower_bound

end Open5Thickening

namespace Open5Thickening

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Squared defect controls deviation from the fixed offset direction. -/
theorem near_direction {a u : E} {A e : ℝ} (hA : 0 ≤ A) (he : 0 ≤ e)
    (ha : ‖a‖ ≤ A) (hu : ‖u‖ ≤ e) :
    ‖e • a - A • u‖ ^ 2 ≤ A * e * ((A + e) ^ 2 - ‖a + u‖ ^ 2) := by
  have hid : ‖e • a - A • u‖ ^ 2 =
      (A + e) * (e * ‖a‖ ^ 2 + A * ‖u‖ ^ 2) - A * e * ‖a + u‖ ^ 2 := by
    rw [norm_sub_sq_real, norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs,
      abs_of_nonneg he, abs_of_nonneg hA, real_inner_smul_left, real_inner_smul_right,
      norm_add_sq_real]
    ring
  have h1 : ‖a‖ ^ 2 ≤ A ^ 2 := pow_le_pow_left₀ (norm_nonneg _) ha _
  have h2 : ‖u‖ ^ 2 ≤ e ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hu _
  have hh : (A + e) * (e * ‖a‖ ^ 2 + A * ‖u‖ ^ 2) ≤ (A + e) * (e * A ^ 2 + A * e ^ 2) :=
    mul_le_mul_of_nonneg_left (add_le_add (mul_le_mul_of_nonneg_left h1 he)
      (mul_le_mul_of_nonneg_left h2 hA)) (add_nonneg hA he)
  rw [hid]
  calc
    _ ≤ (A + e) * (e * A ^ 2 + A * e ^ 2) - A * e * ‖a + u‖ ^ 2 := sub_le_sub_right hh _
    _ = _ := by ring

#print axioms Open5Thickening.near_direction

end Open5Thickening
