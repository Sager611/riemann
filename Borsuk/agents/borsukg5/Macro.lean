import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Fintype.Order
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

set_option autoImplicit false

open Set
open scoped InnerProductSpace BigOperators

namespace G5Macro

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

noncomputable def unit (a : E) : E := ‖a‖⁻¹ • a

private theorem norm_unit {a : E} (ha : 0 < ‖a‖) : ‖unit a‖ = 1 := by
  rw [unit, norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr ha),
    inv_mul_cancel₀ (ne_of_gt ha)]

private theorem unit_neg (a : E) : unit (-a) = -unit a := by
  simp only [unit, norm_neg, smul_neg]

private theorem norm_smul_unit {a : E} (ha : 0 < ‖a‖) : ‖a‖ • unit a = a := by
  rw [unit, smul_smul, mul_inv_cancel₀ (ne_of_gt ha), one_smul]

/-- Normalizing two chords loses at most the reciprocal of their common lower length. -/
theorem unit_dist_bound {a b : E} {T : ℝ} (hT : 0 < T)
    (ha : T ≤ ‖a‖) (hb : T ≤ ‖b‖) :
    T * ‖unit a - unit b‖ ≤ ‖a - b‖ := by
  have ha' := hT.trans_le ha
  have hb' := hT.trans_le hb
  have hid : ‖a - b‖ ^ 2 =
      (‖a‖ - ‖b‖) ^ 2 + (‖a‖ * ‖b‖) * ‖unit a - unit b‖ ^ 2 := by
    calc
      _ = ‖‖a‖ • unit a - ‖b‖ • unit b‖ ^ 2 := by
        rw [norm_smul_unit ha', norm_smul_unit hb']
      _ = _ := by
        rw [norm_sub_sq_real, norm_smul, norm_smul, norm_unit ha', norm_unit hb',
          Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (norm_nonneg a),
          abs_of_nonneg (norm_nonneg b), real_inner_smul_left, real_inner_smul_right,
          norm_sub_sq_real (unit a) (unit b), norm_unit ha', norm_unit hb']
        ring
  have hp : T ^ 2 ≤ ‖a‖ * ‖b‖ := by
    simpa only [pow_two] using mul_le_mul ha hb hT.le (norm_nonneg a)
  apply (sq_le_sq₀ (mul_nonneg hT.le (norm_nonneg _)) (norm_nonneg _)).mp
  rw [mul_pow, hid]
  linarith [mul_le_mul_of_nonneg_right hp (sq_nonneg ‖unit a - unit b‖),
    sq_nonneg (‖a‖ - ‖b‖)]

def Thick (A : Set E) (T δ : ℝ) : Set E :=
  {x | x ∈ A ∧ ∃ y ∈ A, ∃ z ∈ A, T < dist x y ∧ T < dist x z ∧ δ ≤ dist y z}

/-- Positive balance and the tight-frame identity of a regular 4-simplex imply its margin. -/
theorem simplex_score_margin (s : Fin 5 → ℝ)
    (hs : ∑ i, s i = 0) (hq : ∑ i, s i ^ 2 = 5 / 4) :
    ∃ i, 1 / 4 ≤ s i := by
  obtain ⟨i, hi⟩ := Finite.exists_max s
  have hl (j : Fin 5) : -4 * s i ≤ s j := by
    have hd := Finset.sum_erase_add (s := Finset.univ) s (Finset.mem_univ j)
    rw [hs] at hd
    have hsum : (∑ k ∈ Finset.univ.erase j, s k) ≤ 4 * s i := by
      calc
        _ ≤ ∑ _k ∈ Finset.univ.erase j, s i := Finset.sum_le_sum fun k _ => hi k
        _ = _ := by simp [Finset.card_erase_of_mem]
    linarith
  have hm : 0 ≤ s i := by linarith [hl i]
  have hpoint (j : Fin 5) : s j ^ 2 ≤ 4 * s i ^ 2 - 3 * s i * s j := by
    nlinarith [mul_nonneg (sub_nonneg.mpr (hi j)) (show 0 ≤ s j + 4 * s i by
      linarith [hl j])]
  have ht := Finset.sum_le_sum (s := Finset.univ) (fun j _ => hpoint j)
  simp only [Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_const,
    Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Nat.cast_ofNat, hs, hq, mul_zero,
    sub_zero] at ht
  refine ⟨i, ?_⟩
  by_contra! hi'
  have hk := (sq_lt_sq₀ hm (by norm_num : (0 : ℝ) ≤ 1 / 4)).mpr hi'
  nlinarith

/-- Recolour the entire thin part by arbitrary far chords, with no prescribed labels there. -/
theorem extend_frame {A H : Set E} {T δ β η : ℝ}
    (hT : 0 < T) (hη : 0 ≤ η)
    (hmargin : η + δ / T < β) (hH : Thick A T δ ⊆ H)
    (a : Fin 5 → E) (hnorm : ∀ i, ‖a i‖ ≤ 1)
    (hcover : ∀ v : E, ‖v‖ = 1 → ∃ i, β ≤ ⟪a i, v⟫_ℝ)
    (g : E → Fin 5)
    (hcore : ∀ x ∈ A ∩ H, ∀ y ∈ A ∩ H, g x = g y → dist x y ≤ T)
    (hface : ∀ x ∈ A ∩ H, ∀ y ∈ A \ H, T < dist x y →
      ⟪a (g x), unit (y - x)⟫_ℝ ≤ η) :
    ∃ f : E → Fin 5, ∀ x ∈ A, ∀ y ∈ A, f x = f y → dist x y ≤ T := by
  classical
  let P (x : E) := ∃ z ∈ A, T < dist x z
  let pick (x : E) := if h : P x then h.choose else x
  let v (x : E) := unit (x - pick x)
  have hnear (x : E) (hx : x ∈ A \ H) (y : E) (hy : y ∈ A) (hxy : T < dist x y) :
      ‖v x‖ = 1 ∧ ‖v x - unit (x - y)‖ ≤ δ / T := by
    have hp : P x := ⟨y, hy, hxy⟩
    have hchosen : pick x ∈ A ∧ T < dist x (pick x) := by
      simpa only [pick, dite_eq_left hp] using hp.choose_spec
    have hd : dist (pick x) y < δ := by
      by_contra! hbad
      exact hx.2 (hH ⟨hx.1, pick x, hchosen.1, y, hy, hchosen.2, hxy, hbad⟩)
    have hax : T < ‖x - pick x‖ := by simpa only [dist_eq_norm] using hchosen.2
    have hay : T < ‖x - y‖ := by simpa only [dist_eq_norm] using hxy
    have hbound := unit_dist_bound hT hax.le hay.le
    have hid : (x - pick x) - (x - y) = y - pick x := by abel
    rw [hid, ← dist_eq_norm y, dist_comm] at hbound
    exact ⟨norm_unit (hT.trans hax), (le_div_iff₀ hT).mpr
      (by simpa only [v, mul_comm] using hbound.trans hd.le)⟩
  have hmax (x : E) := Finite.exists_max (fun i : Fin 5 => ⟪a i, v x⟫_ℝ)
  choose k hk using hmax
  have hscore (x : E) (hx : ‖v x‖ = 1) : β ≤ ⟪a (k x), v x⟫_ℝ := by
    obtain ⟨i, hi⟩ := hcover _ hx
    exact hi.trans (hk x i)
  have hmixed (x : E) (hx : x ∈ A ∩ H) (y : E) (hy : y ∈ A \ H)
      (hd : T < dist x y) : g x ≠ k y := by
    obtain ⟨hny, hclose⟩ := hnear y hy x hx.1 (by rwa [dist_comm])
    have hb := le_abs_self ⟪a (g x), v y - unit (y - x)⟫_ℝ
    have hc := abs_real_inner_le_norm (a (g x)) (v y - unit (y - x))
    have hp : ‖a (g x)‖ * ‖v y - unit (y - x)‖ ≤ δ / T := by
      simpa only [one_mul] using
        mul_le_mul (hnorm _) hclose (norm_nonneg _) (by norm_num : (0 : ℝ) ≤ 1)
    rw [inner_sub_right] at hb hc
    intro he
    have hg := hscore y hny
    rw [← he] at hg
    linarith [hface x hx y hy hd]
  refine ⟨fun x => if x ∈ H then g x else k x, ?_⟩
  intro x hx y hy he
  by_contra! hd
  by_cases hxh : x ∈ H <;> by_cases hyh : y ∈ H
  · simp only [ite_eq_left hxh, ite_eq_left hyh] at he
    exact (not_le_of_gt hd) (hcore x ⟨hx, hxh⟩ y ⟨hy, hyh⟩ he)
  · simp only [ite_eq_left hxh, ite_eq_right hyh] at he
    exact hmixed x ⟨hx, hxh⟩ y ⟨hy, hyh⟩ hd he
  · simp only [ite_eq_right hxh, ite_eq_left hyh] at he
    exact hmixed y ⟨hy, hyh⟩ x ⟨hx, hxh⟩ (by rwa [dist_comm]) he.symm
  · simp only [ite_eq_right hxh, ite_eq_right hyh] at he
    obtain ⟨hux, hnx⟩ := hnear x ⟨hx, hxh⟩ y hy hd
    obtain ⟨huy, hny⟩ := hnear y ⟨hy, hyh⟩ x hx (by rwa [dist_comm])
    have hcancel : (v x - unit (x - y)) + (v y - unit (y - x)) = v x + v y := by
      rw [show y - x = -(x - y) by abel, unit_neg]
      abel
    have hsum : ‖v x + v y‖ ≤ 2 * (δ / T) := by
      rw [← hcancel]
      linarith [norm_add_le (v x - unit (x - y)) (v y - unit (y - x))]
    have hp : ⟪a (k x), v x + v y⟫_ℝ ≤ 2 * (δ / T) := by
      calc
        _ ≤ |⟪a (k x), v x + v y⟫_ℝ| := le_abs_self _
        _ ≤ ‖a (k x)‖ * ‖v x + v y‖ := abs_real_inner_le_norm _ _
        _ ≤ _ := by simpa only [one_mul] using
          mul_le_mul (hnorm _) hsum (norm_nonneg _) (by norm_num : (0 : ℝ) ≤ 1)
    rw [inner_add_right] at hp
    have hy' := hscore y huy
    rw [← he] at hy'
    linarith [hscore x hux]

/-- A small ball containing one macro colour forces all its outgoing chords away from the centre. -/
theorem centre_facing {x y z : E} {R σ T : ℝ} (hx : ‖x - z‖ ≤ σ) (hy : ‖y‖ ≤ R)
    (hm : R + σ < T) (hxy : T < dist x y) :
    ⟪unit z, unit (y - x)⟫_ℝ ≤ 0 := by
  have hn : ‖(y - x) + z‖ < ‖y - x‖ := by
    rw [show (y - x) + z = y - (x - z) by abel, ← dist_eq_norm y x, dist_comm y x]
    linarith [norm_sub_le y (x - z)]
  have hp := (sq_lt_sq₀ (norm_nonneg _) (norm_nonneg _)).mpr hn
  rw [norm_add_sq_real, real_inner_comm z (y - x)] at hp
  have hh : ⟪z, y - x⟫_ℝ ≤ 0 := by linarith [sq_nonneg ‖z‖]
  rw [unit, unit, real_inner_smul_left, real_inner_smul_right]
  exact mul_nonpos_of_nonneg_of_nonpos (by positivity)
    (mul_nonpos_of_nonneg_of_nonpos (by positivity) hh)

theorem numerical_margin {T : ℝ} (hT : 49 / 50 ≤ T) :
    (1 : ℝ) / 25 + (1 / 5) / T < 1 / 4 := by
  have ht : 0 < T := by linarith
  have hb : (1 / 5 : ℝ) / T ≤ 10 / 49 :=
    (div_le_iff₀ ht).mpr (by linarith)
  linarith


/-- Once the macro sites have small oriented balls, the same five labels cover all sites. -/
theorem extend_enclosed {A H : Set E} {T δ β R σ : ℝ}
    (hT : 0 < T) (hmargin : δ / T < β) (hH : Thick A T δ ⊆ H)
    (hR : ∀ y ∈ A, ‖y‖ ≤ R) (hsmall : R + σ < T) (hsize : 2 * σ ≤ T)
    (z : Fin 5 → E)
    (hnorm : ∀ i, ‖unit (z i)‖ ≤ 1)
    (hcover : ∀ v : E, ‖v‖ = 1 → ∃ i, β ≤ ⟪unit (z i), v⟫_ℝ)
    (g : E → Fin 5) (hc : ∀ x ∈ A ∩ H, ‖x - z (g x)‖ ≤ σ) :
    ∃ f : E → Fin 5, ∀ x ∈ A, ∀ y ∈ A, f x = f y → dist x y ≤ T := by
  refine extend_frame hT (η := 0) le_rfl (by simpa) hH (unit ∘ z) hnorm hcover g ?_ ?_
  · intro x hx y hy he
    have hpair := dist_triangle x (z (g x)) y
    rw [dist_comm (z (g x)) y, dist_eq_norm x (z (g x)), dist_eq_norm y (z (g x))] at hpair
    linarith [hc x hx, show ‖y - z (g x)‖ ≤ σ by rw [he]; exact hc y hy]
  · intro x hx y hy he
    exact centre_facing (hc x hx) (hR y hy.1) hsmall he

/-- Scalar contradiction from two opposite packet means and separated witnesses. -/
theorem two_packet_arithmetic {a b V W h : ℝ}
    (hV : (1 : ℝ) / 1000000 ≤ V) (hW : (1 : ℝ) / 1000000 ≤ W)
    (ha : h ^ 2 ≤ a ^ 2 + V) (hb : h ^ 2 ≤ b ^ 2 + W)
    (ha' : a ^ 2 + V ≤ 1) (hb' : b ^ 2 + W ≤ 1)
    (hhl : (1 : ℝ) - 1 / 50000000000000 ≤ h)
    (hcross : V + W + (a + b - 1) ^ 2 ≤ 1) : False := by
  have hma : (1 : ℝ) / 2000000 ≤ 1 - a := by nlinarith [sq_nonneg (1 - a)]
  have hmb : (1 : ℝ) / 2000000 ≤ 1 - b := by nlinarith [sq_nonneg (1 - b)]
  have hp := mul_le_mul hma hmb (by norm_num : (0 : ℝ) ≤ 1 / 2000000)
    ((by norm_num : (0 : ℝ) ≤ 1 / 2000000).trans hma)
  have hsq : (1 : ℝ) - 1 / 25000000000000 ≤ h ^ 2 := by
    nlinarith [sq_nonneg (h - 1)]
  have hsum : (h ^ 2 - a ^ 2) + (h ^ 2 - b ^ 2) + (a + b - 1) ^ 2 ≤ 1 := by
    linarith
  nlinarith

end G5Macro

#print axioms G5Macro.simplex_score_margin
#print axioms G5Macro.unit_dist_bound
#print axioms G5Macro.extend_frame
#print axioms G5Macro.centre_facing
#print axioms G5Macro.numerical_margin
#print axioms G5Macro.extend_enclosed
#print axioms G5Macro.two_packet_arithmetic
