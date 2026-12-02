import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Algebra.BigOperators.Fin

/-! # Contact-weight lemma (agent crux3, lemmas.md L12)

Four points q i on the sphere of radius R with pairwise distances at most 1 and convex weights w with
sum of w i • q i = 0 satisfy (1 - w k)^2 * (R^2 - 1/3) ≤ (w k)^2 * R^2 for every k. Hence for R^2 > 1/3 every weight is
positive (contact_weight_pos): above r = 1/3 a four-contact configuration has no degenerate (weight-zero) contact; solving the
inequality gives w k ≥ s/(1+s), s = sqrt(1 - 1/(3R^2)). -/

namespace CruxWeight

open scoped RealInnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

lemma inner_lb_of_dist (b c : V) (R : ℝ) (hb : ‖b‖ = R) (hc : ‖c‖ = R) (hbc : ‖b - c‖ ≤ 1) :
    R ^ 2 - 1 / 2 ≤ ⟪b, c⟫ := by
  have h := norm_sub_sq_real b c
  have h1 : ‖b - c‖ ^ 2 ≤ 1 := by nlinarith [norm_nonneg (b - c)]
  rw [hb, hc] at h
  linarith

theorem weight_lb_aux (a b c d : V) (wa wb wc wd R : ℝ)
    (ha : ‖a‖ = R) (hb : ‖b‖ = R) (hc : ‖c‖ = R) (hd : ‖d‖ = R)
    (hbc : ‖b - c‖ ≤ 1) (hbd : ‖b - d‖ ≤ 1) (hcd : ‖c - d‖ ≤ 1)
    (hwb : 0 ≤ wb) (hwc : 0 ≤ wc) (hwd : 0 ≤ wd)
    (hs : wa + wb + wc + wd = 1)
    (h0 : wa • a + wb • b + wc • c + wd • d = 0) :
    (1 - wa) ^ 2 * (R ^ 2 - 1 / 3) ≤ wa ^ 2 * R ^ 2 := by
  have ibc := inner_lb_of_dist b c R hb hc hbc
  have ibd := inner_lb_of_dist b d R hb hd hbd
  have icd := inner_lb_of_dist c d R hc hd hcd
  have key : wa • a = -(wb • b + wc • c + wd • d) := by
    rw [eq_neg_iff_add_eq_zero, ← h0]
    abel
  have hn : ‖wa • a‖ ^ 2 = ‖wb • b + wc • c + wd • d‖ ^ 2 := by
    rw [key, norm_neg]
  have lhs : ‖wa • a‖ ^ 2 = wa ^ 2 * R ^ 2 := by
    rw [norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, ha]
  have rhs : ‖wb • b + wc • c + wd • d‖ ^ 2 =
      wb ^ 2 * R ^ 2 + wc ^ 2 * R ^ 2 + wd ^ 2 * R ^ 2
        + 2 * (wb * wc) * ⟪b, c⟫ + 2 * (wb * wd) * ⟪b, d⟫ + 2 * (wc * wd) * ⟪c, d⟫ := by
    have nb : ‖wb • b‖ ^ 2 = wb ^ 2 * R ^ 2 := by rw [norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, hb]
    have nc : ‖wc • c‖ ^ 2 = wc ^ 2 * R ^ 2 := by rw [norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, hc]
    have nd : ‖wd • d‖ ^ 2 = wd ^ 2 * R ^ 2 := by rw [norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, hd]
    rw [norm_add_sq_real, norm_add_sq_real, inner_add_left]
    simp only [real_inner_smul_left, real_inner_smul_right]
    rw [nb, nc, nd]
    ring
  have e : wa ^ 2 * R ^ 2 = wb ^ 2 * R ^ 2 + wc ^ 2 * R ^ 2 + wd ^ 2 * R ^ 2
        + 2 * (wb * wc) * ⟪b, c⟫ + 2 * (wb * wd) * ⟪b, d⟫ + 2 * (wc * wd) * ⟪c, d⟫ := by
    rw [← lhs, ← rhs, hn]
  have hsum : 1 - wa = wb + wc + wd := by linarith
  rw [hsum, e]
  have p1 := mul_le_mul_of_nonneg_left ibc (mul_nonneg hwb hwc)
  have p2 := mul_le_mul_of_nonneg_left ibd (mul_nonneg hwb hwd)
  have p3 := mul_le_mul_of_nonneg_left icd (mul_nonneg hwc hwd)
  nlinarith [sq_nonneg (wb - wc), sq_nonneg (wb - wd), sq_nonneg (wc - wd)]

/-- L12 for four contacts: (1 - w k)^2 (R^2 - 1/3) ≤ (w k)^2 R^2. -/
theorem contact_weight_lb (q : Fin 4 → V) (w : Fin 4 → ℝ) (R : ℝ)
    (hq : ∀ i, ‖q i‖ = R) (hdist : ∀ i j, ‖q i - q j‖ ≤ 1) (hw : ∀ i, 0 ≤ w i)
    (hs : ∑ i, w i = 1) (h0 : ∑ i, w i • q i = 0) (k : Fin 4) :
    (1 - w k) ^ 2 * (R ^ 2 - 1 / 3) ≤ w k ^ 2 * R ^ 2 := by
  rw [Fin.sum_univ_four] at hs h0
  fin_cases k
  · exact weight_lb_aux (q 0) (q 1) (q 2) (q 3) (w 0) (w 1) (w 2) (w 3) R (hq 0) (hq 1) (hq 2) (hq 3)
      (hdist 1 2) (hdist 1 3) (hdist 2 3) (hw 1) (hw 2) (hw 3) (by linarith) h0
  · exact weight_lb_aux (q 1) (q 0) (q 2) (q 3) (w 1) (w 0) (w 2) (w 3) R (hq 1) (hq 0) (hq 2) (hq 3)
      (hdist 0 2) (hdist 0 3) (hdist 2 3) (hw 0) (hw 2) (hw 3) (by linarith) (by rw [← h0]; abel)
  · exact weight_lb_aux (q 2) (q 0) (q 1) (q 3) (w 2) (w 0) (w 1) (w 3) R (hq 2) (hq 0) (hq 1) (hq 3)
      (hdist 0 1) (hdist 0 3) (hdist 1 3) (hw 0) (hw 1) (hw 3) (by linarith) (by rw [← h0]; abel)
  · exact weight_lb_aux (q 3) (q 0) (q 1) (q 2) (w 3) (w 0) (w 1) (w 2) R (hq 3) (hq 0) (hq 1) (hq 2)
      (hdist 0 1) (hdist 0 2) (hdist 1 2) (hw 0) (hw 1) (hw 2) (by linarith) (by rw [← h0]; abel)

/-- Above r = 1/3 no contact weight vanishes (no degenerations of the four-contact row). -/
theorem contact_weight_pos (q : Fin 4 → V) (w : Fin 4 → ℝ) (R : ℝ)
    (hq : ∀ i, ‖q i‖ = R) (hdist : ∀ i j, ‖q i - q j‖ ≤ 1) (hw : ∀ i, 0 ≤ w i)
    (hs : ∑ i, w i = 1) (h0 : ∑ i, w i • q i = 0) (hR : 1 / 3 < R ^ 2) (k : Fin 4) : 0 < w k := by
  have h := contact_weight_lb q w R hq hdist hw hs h0 k
  rcases (hw k).lt_or_eq with hpos | hz
  · exact hpos
  · rw [← hz] at h
    nlinarith

end CruxWeight

#print axioms CruxWeight.contact_weight_lb
#print axioms CruxWeight.contact_weight_pos
