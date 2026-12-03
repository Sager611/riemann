import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Algebra.BigOperators.Fin

/-! # Lemmas W′, W2′ and S0 of rule SEP (agent t4dep, Borsuk/agents/t4dep/o5/SEP.md)

Contacts p b on the sphere ‖p b‖² = r, nonnegative weights lam, threshold T. For a finite set F of contacts put
Λ = Σ_{b∈F} lam b and q = Σ_{b∈F} lam b • p b.
* W′: a point x with ‖x‖² ≤ r and ‖x - p b‖² ≥ T² for all b ∈ F satisfies Λ (T² - 2r) ≤ 2 √r ‖q‖.
* W2′: two such points with ‖x - y‖² ≥ T² force Λ (T² - 2r) ≤ √(4r - T²) ‖q‖.
* S0: if Σ lam b • p b = 0 over all contacts, Σ lam b = 1 and 2r < T², every x with ‖x‖² ≤ r has a contact at squared
  distance < T² (SEP lists are never empty). -/

namespace SepW

open scoped RealInnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

lemma two_inner_le_of_far (x p : V) (r T : ℝ) (hp : ‖p‖ ^ 2 = r) (hfar : T ^ 2 ≤ ‖x - p‖ ^ 2) :
    2 * ⟪x, p⟫ ≤ ‖x‖ ^ 2 + r - T ^ 2 := by
  have h := norm_sub_sq_real x p
  rw [hp] at h
  linarith

lemma two_inner_sum_le {ι : Type*} (F : Finset ι) (p : ι → V) (lam : ι → ℝ) (x : V) (r T : ℝ)
    (hp : ∀ b ∈ F, ‖p b‖ ^ 2 = r) (hlam : ∀ b ∈ F, 0 ≤ lam b) (hfar : ∀ b ∈ F, T ^ 2 ≤ ‖x - p b‖ ^ 2) :
    2 * ⟪x, ∑ b ∈ F, lam b • p b⟫ ≤ (∑ b ∈ F, lam b) * (‖x‖ ^ 2 + r - T ^ 2) := by
  rw [inner_sum, Finset.mul_sum, Finset.sum_mul]
  apply Finset.sum_le_sum
  intro b hb
  rw [real_inner_smul_right]
  have h := two_inner_le_of_far x (p b) r T (hp b hb) (hfar b hb)
  have hl := hlam b hb
  nlinarith

omit [InnerProductSpace ℝ V] in
lemma norm_le_sqrt_of_sq_le (x : V) (r : ℝ) (hx : ‖x‖ ^ 2 ≤ r) : ‖x‖ ≤ Real.sqrt r := by
  calc ‖x‖ = Real.sqrt (‖x‖ ^ 2) := (Real.sqrt_sq (norm_nonneg x)).symm
    _ ≤ Real.sqrt r := Real.sqrt_le_sqrt hx

/-- Lemma W′. -/
theorem W' {ι : Type*} (F : Finset ι) (p : ι → V) (lam : ι → ℝ) (x : V) (r T : ℝ)
    (hp : ∀ b ∈ F, ‖p b‖ ^ 2 = r) (hlam : ∀ b ∈ F, 0 ≤ lam b)
    (hx : ‖x‖ ^ 2 ≤ r) (hfar : ∀ b ∈ F, T ^ 2 ≤ ‖x - p b‖ ^ 2) :
    (∑ b ∈ F, lam b) * (T ^ 2 - 2 * r) ≤ 2 * Real.sqrt r * ‖∑ b ∈ F, lam b • p b‖ := by
  have hsum := two_inner_sum_le F p lam x r T hp hlam hfar
  set q := ∑ b ∈ F, lam b • p b with hqdef
  set L := ∑ b ∈ F, lam b with hLdef
  have hcs : -(‖x‖ * ‖q‖) ≤ ⟪x, q⟫ := by
    have h1 := abs_real_inner_le_norm x q
    have h2 := neg_abs_le ⟪x, q⟫
    linarith
  have hxn := norm_le_sqrt_of_sq_le x r hx
  have hL : 0 ≤ L := Finset.sum_nonneg hlam
  have hqn := norm_nonneg q
  have h1 : L * (T ^ 2 - 2 * r) ≤ L * (T ^ 2 - r - ‖x‖ ^ 2) := by
    apply mul_le_mul_of_nonneg_left _ hL
    linarith
  have h2 : ‖x‖ * ‖q‖ ≤ Real.sqrt r * ‖q‖ := mul_le_mul_of_nonneg_right hxn hqn
  nlinarith

/-- Lemma W2′ (with x + y in place of the midpoint). -/
theorem W2' {ι : Type*} (F : Finset ι) (p : ι → V) (lam : ι → ℝ) (x y : V) (r T : ℝ)
    (hp : ∀ b ∈ F, ‖p b‖ ^ 2 = r) (hlam : ∀ b ∈ F, 0 ≤ lam b)
    (hx : ‖x‖ ^ 2 ≤ r) (hy : ‖y‖ ^ 2 ≤ r)
    (hfx : ∀ b ∈ F, T ^ 2 ≤ ‖x - p b‖ ^ 2) (hfy : ∀ b ∈ F, T ^ 2 ≤ ‖y - p b‖ ^ 2)
    (hxy : T ^ 2 ≤ ‖x - y‖ ^ 2) :
    (∑ b ∈ F, lam b) * (T ^ 2 - 2 * r) ≤ Real.sqrt (4 * r - T ^ 2) * ‖∑ b ∈ F, lam b • p b‖ := by
  have sx := two_inner_sum_le F p lam x r T hp hlam hfx
  have sy := two_inner_sum_le F p lam y r T hp hlam hfy
  set q := ∑ b ∈ F, lam b • p b with hqdef
  set L := ∑ b ∈ F, lam b with hLdef
  have hadd : ⟪x + y, q⟫ = ⟪x, q⟫ + ⟪y, q⟫ := inner_add_left x y q
  have hcs : -(‖x + y‖ * ‖q‖) ≤ ⟪x + y, q⟫ := by
    have h1 := abs_real_inner_le_norm (x + y) q
    have h2 := neg_abs_le ⟪x + y, q⟫
    linarith
  have hpar : ‖x + y‖ ^ 2 ≤ 4 * r - T ^ 2 := by
    have e1 := norm_add_sq_real x y
    have e2 := norm_sub_sq_real x y
    linarith
  have hxyn : ‖x + y‖ ≤ Real.sqrt (4 * r - T ^ 2) := norm_le_sqrt_of_sq_le (x + y) _ hpar
  have hL : 0 ≤ L := Finset.sum_nonneg hlam
  have hqn := norm_nonneg q
  have h1 : L * (2 * T ^ 2 - 4 * r) ≤ L * (2 * T ^ 2 - 2 * r - ‖x‖ ^ 2 - ‖y‖ ^ 2) := by
    apply mul_le_mul_of_nonneg_left _ hL
    linarith
  have h2 : ‖x + y‖ * ‖q‖ ≤ Real.sqrt (4 * r - T ^ 2) * ‖q‖ := mul_le_mul_of_nonneg_right hxyn hqn
  nlinarith

/-- S0: SEP lists are never empty. -/
theorem S0 {ι : Type*} [Fintype ι] (p : ι → V) (lam : ι → ℝ) (x : V) (r T : ℝ)
    (hp : ∀ b, ‖p b‖ ^ 2 = r) (hlam : ∀ b, 0 ≤ lam b) (hs : ∑ b, lam b = 1) (h0 : ∑ b, lam b • p b = 0)
    (hx : ‖x‖ ^ 2 ≤ r) (hT : 2 * r < T ^ 2) : ∃ a, ‖x - p a‖ ^ 2 < T ^ 2 := by
  by_contra hcon
  simp only [not_exists, not_lt] at hcon
  have h := W' Finset.univ p lam x r T (fun b _ => hp b) (fun b _ => hlam b) hx (fun b _ => hcon b)
  rw [hs, h0, norm_zero, mul_zero] at h
  linarith

end SepW

#print axioms SepW.W'
#print axioms SepW.W2'
#print axioms SepW.S0
