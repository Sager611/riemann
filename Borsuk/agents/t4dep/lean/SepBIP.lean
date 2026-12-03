import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Algebra.BigOperators.Fin

/-! # Lemma BIP₀ of rule SEP (agent t4dep, Borsuk/agents/t4dep/o5/SEP.md)

Obtuse generators have an acute polar cone: if the vectors p i (i ∈ F) are pairwise non-acute, e is a unit vector orthogonal
to all of them, and x = Σ c i • p i + sx • e, y = Σ d i • p i + sy • e with sx, sy ≥ 0 and ⟪x, p i⟫ ≤ 0, ⟪y, p i⟫ ≤ 0 for all
i ∈ F, then ⟪x, y⟫ ≥ 0. Consequence (BIP₀): two points of the ball ‖·‖² ≤ r that are near-diametral (squared distance ≥ T² > 2r)
to every contact of F and lie on the same closed side of span(p_F) are at squared distance ≤ 2r < T². -/

namespace SepBIP

open scoped RealInnerProductSpace
open Finset

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

lemma pos_neg_split (c : ℝ) : c = max c 0 - max (-c) 0 := by
  rcases le_total c 0 with h | h
  · rw [max_eq_right h, max_eq_left (by linarith)]; ring
  · rw [max_eq_left h, max_eq_right (by linarith)]; ring

lemma pos_mul_neg (c : ℝ) : max c 0 * max (-c) 0 = 0 := by
  rcases le_total c 0 with h | h
  · rw [max_eq_right h]; ring
  · rw [max_eq_right (by linarith : -c ≤ 0)]; ring

/-- If w = Σ c i • p i has ⟪w, p i⟫ ≤ 0 for all i and the p i are pairwise non-acute, the positive part vanishes:
w = - Σ max (-c i) 0 • p i. -/
lemma pos_part_zero {ι : Type*} [DecidableEq ι] (F : Finset ι) (p : ι → V) (c : ι → ℝ)
    (hobt : ∀ i ∈ F, ∀ j ∈ F, i ≠ j → ⟪p i, p j⟫ ≤ 0)
    (hw : ∀ i ∈ F, ⟪∑ k ∈ F, c k • p k, p i⟫ ≤ 0) :
    ∑ k ∈ F, c k • p k = -(∑ k ∈ F, max (-c k) 0 • p k) := by
  set w := ∑ k ∈ F, c k • p k with hwdef
  set wp := ∑ k ∈ F, max (c k) 0 • p k with hwp
  set wn := ∑ k ∈ F, max (-c k) 0 • p k with hwn
  have hsplit : w = wp - wn := by
    rw [hwdef, hwp, hwn, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro k _
    rw [← sub_smul, ← pos_neg_split]
  have h1 : ⟪wp, w⟫ ≤ 0 := by
    rw [hwp, sum_inner]
    apply Finset.sum_nonpos
    intro i hi
    rw [real_inner_smul_left, real_inner_comm]
    exact mul_nonpos_of_nonneg_of_nonpos (le_max_right _ _) (hw i hi)
  have h2 : ⟪wp, wn⟫ ≤ 0 := by
    rw [hwp, hwn, sum_inner]
    apply Finset.sum_nonpos
    intro i hi
    rw [inner_sum]
    apply Finset.sum_nonpos
    intro j hj
    rw [real_inner_smul_left, real_inner_smul_right]
    by_cases hij : i = j
    · subst hij
      rw [← mul_assoc, pos_mul_neg, zero_mul]
    · have := hobt i hi j hj hij
      have a1 : 0 ≤ max (c i) 0 := le_max_right _ _
      have a2 : 0 ≤ max (-c j) 0 := le_max_right _ _
      nlinarith [mul_nonneg a1 a2]
  have h3 : ⟪wp, wp⟫ ≤ 0 := by
    have e : wp = w + wn := by rw [hsplit]; abel
    calc ⟪wp, wp⟫ = ⟪wp, w + wn⟫ := by rw [← e]
      _ = ⟪wp, w⟫ + ⟪wp, wn⟫ := inner_add_right _ _ _
      _ ≤ 0 := by linarith
  have h4 : wp = 0 := real_inner_self_nonpos.mp h3
  rw [hsplit, h4, zero_sub]

/-- Acute polar cone of obtuse generators. -/
theorem inner_nonneg_of_obtuse {ι : Type*} [DecidableEq ι] (F : Finset ι) (p : ι → V) (c d : ι → ℝ)
    (e x y : V) (sx sy : ℝ)
    (hobt : ∀ i ∈ F, ∀ j ∈ F, i ≠ j → ⟪p i, p j⟫ ≤ 0)
    (he : ∀ i ∈ F, ⟪e, p i⟫ = 0) (hee : ⟪e, e⟫ = 1) (hsx : 0 ≤ sx) (hsy : 0 ≤ sy)
    (hx : x = ∑ k ∈ F, c k • p k + sx • e) (hy : y = ∑ k ∈ F, d k • p k + sy • e)
    (hxp : ∀ i ∈ F, ⟪x, p i⟫ ≤ 0) (hyp : ∀ i ∈ F, ⟪y, p i⟫ ≤ 0) : 0 ≤ ⟪x, y⟫ := by
  obtain ⟨wx, hwx⟩ : ∃ w, w = ∑ k ∈ F, c k • p k := ⟨_, rfl⟩
  obtain ⟨wy, hwy⟩ : ∃ w, w = ∑ k ∈ F, d k • p k := ⟨_, rfl⟩
  rw [← hwx] at hx
  rw [← hwy] at hy
  have ew : ∀ (a : ι → ℝ), ⟪∑ k ∈ F, a k • p k, e⟫ = 0 := by
    intro a
    rw [sum_inner]
    apply Finset.sum_eq_zero
    intro k hk
    rw [real_inner_smul_left, real_inner_comm, he k hk, mul_zero]
  have ewx : ⟪wx, e⟫ = 0 := by rw [hwx]; exact ew c
  have ewy : ⟪wy, e⟫ = 0 := by rw [hwy]; exact ew d
  have hwxp : ∀ i ∈ F, ⟪∑ k ∈ F, c k • p k, p i⟫ ≤ 0 := by
    intro i hi
    have h := hxp i hi
    rw [hx, inner_add_left, real_inner_smul_left, he i hi, mul_zero, add_zero, hwx] at h
    exact h
  have hwyp : ∀ i ∈ F, ⟪y, p i⟫ = ⟪wy, p i⟫ := by
    intro i hi
    rw [hy, inner_add_left, real_inner_smul_left, he i hi, mul_zero, add_zero]
  have hneg : wx = -(∑ k ∈ F, max (-c k) 0 • p k) := by
    rw [hwx]; exact pos_part_zero F p c hobt hwxp
  have hww : 0 ≤ ⟪wx, wy⟫ := by
    rw [hneg, inner_neg_left, sum_inner, ← Finset.sum_neg_distrib]
    apply Finset.sum_nonneg
    intro i hi
    rw [real_inner_smul_left, real_inner_comm, ← hwyp i hi]
    have a := hyp i hi
    have b : 0 ≤ max (-c i) 0 := le_max_right _ _
    nlinarith
  have hxy : ⟪x, y⟫ = ⟪wx, wy⟫ + sx * sy := by
    rw [hx, hy, inner_add_left, inner_add_right, inner_add_right, real_inner_smul_right, real_inner_smul_left,
      real_inner_smul_left, real_inner_smul_right, ewx, real_inner_comm wy e, ewy, hee]
    ring
  rw [hxy]
  nlinarith [mul_nonneg hsx hsy]

/-- BIP₀: same-side points of a type region of pairwise non-acute contacts are at squared distance ≤ 2r < T². -/
theorem BIP0 {ι : Type*} [DecidableEq ι] (F : Finset ι) (p : ι → V) (c d : ι → ℝ) (e x y : V) (sx sy r T : ℝ)
    (hobt : ∀ i ∈ F, ∀ j ∈ F, i ≠ j → ⟪p i, p j⟫ ≤ 0) (hp : ∀ i ∈ F, ‖p i‖ ^ 2 = r)
    (he : ∀ i ∈ F, ⟪e, p i⟫ = 0) (hee : ⟪e, e⟫ = 1) (hsx : 0 ≤ sx) (hsy : 0 ≤ sy)
    (hx : x = ∑ k ∈ F, c k • p k + sx • e) (hy : y = ∑ k ∈ F, d k • p k + sy • e)
    (hxr : ‖x‖ ^ 2 ≤ r) (hyr : ‖y‖ ^ 2 ≤ r) (hT : 2 * r < T ^ 2)
    (hfx : ∀ i ∈ F, T ^ 2 ≤ ‖x - p i‖ ^ 2) (hfy : ∀ i ∈ F, T ^ 2 ≤ ‖y - p i‖ ^ 2) :
    ‖x - y‖ ^ 2 ≤ 2 * r := by
  have hxp : ∀ i ∈ F, ⟪x, p i⟫ ≤ 0 := by
    intro i hi
    have h := norm_sub_sq_real x (p i)
    rw [hp i hi] at h
    have := hfx i hi
    nlinarith
  have hyp : ∀ i ∈ F, ⟪y, p i⟫ ≤ 0 := by
    intro i hi
    have h := norm_sub_sq_real y (p i)
    rw [hp i hi] at h
    have := hfy i hi
    nlinarith
  have h0 := inner_nonneg_of_obtuse F p c d e x y sx sy hobt he hee hsx hsy hx hy hxp hyp
  have h := norm_sub_sq_real x y
  nlinarith

end SepBIP

#print axioms SepBIP.BIP0
