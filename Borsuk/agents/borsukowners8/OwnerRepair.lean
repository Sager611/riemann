import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

set_option autoImplicit false
set_option warningAsError true

open scoped InnerProductSpace

namespace D7Owners

theorem single_cut_large (q : ℝ) (hq : 1 / 2 < q) :
    1 / 2 < q - (q - 1 / 2) ^ 2 / q := by
  have hp : 0 < q := by linarith
  have hb : (q - 1 / 2) ^ 2 < (q - 1 / 2) * q := by nlinarith
  linarith [(div_lt_iff₀ hp).mpr hb]

theorem double_cut_large (q : ℝ) (hq : 1 / 2 < q) :
    1 / 2 < (3 * q - 1) / (4 * q - 1) := by
  apply (lt_div_iff₀ (show 0 < 4 * q - 1 by linarith)).mpr
  linarith

theorem double_cut {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (q : ℝ) (hq : 1 / 2 < q) (b c x : E)
    (hb : ⟪b, b⟫_ℝ = q) (hc : ⟪c, c⟫_ℝ = q) (hx : ⟪x, x⟫_ℝ = q)
    (hbc : ⟪b, c⟫_ℝ = q - 1 / 2)
    (hxb : ⟪x, b⟫_ℝ = q - 1 / 2) (hxc : ⟪x, c⟫_ℝ = q - 1 / 2) :
    let y := x - ((2 * q - 1) / (4 * q - 1)) • (b + c)
    ⟪y, b⟫_ℝ = 0 ∧ ⟪y, c⟫_ℝ = 0 ∧ ⟪y, y⟫_ℝ = (3 * q - 1) / (4 * q - 1) := by
  let s := (2 * q - 1) / (4 * q - 1)
  have hn : 4 * q - 1 ≠ 0 := ne_of_gt (by linarith)
  have hs : s * (4 * q - 1) = 2 * q - 1 := div_mul_cancel₀ _ hn
  have hcb : ⟪c, b⟫_ℝ = q - 1 / 2 := (real_inner_comm b c).trans hbc
  have hsum : ⟪b + c, b + c⟫_ℝ = 4 * q - 1 := by
    simp only [inner_add_left, inner_add_right, hb, hc, hbc, hcb]
    ring
  have hcross : ⟪x, b + c⟫_ℝ = 2 * q - 1 := by
    rw [inner_add_right, hxb, hxc]
    ring
  have hcross' : ⟪b + c, x⟫_ℝ = 2 * q - 1 := (real_inner_comm x (b + c)).trans hcross
  change ⟪x - s • (b + c), b⟫_ℝ = 0 ∧ ⟪x - s • (b + c), c⟫_ℝ = 0 ∧
    ⟪x - s • (b + c), x - s • (b + c)⟫_ℝ = _
  refine ⟨?_, ?_, ?_⟩
  · rw [inner_sub_left, real_inner_smul_left, inner_add_left, hxb, hb, hcb]
    linarith
  · rw [inner_sub_left, real_inner_smul_left, inner_add_left, hxc, hbc, hc]
    linarith
  · simp only [inner_sub_left, inner_sub_right, real_inner_smul_left,
      real_inner_smul_right, hx, hcross, hcross', hsum, hs]
    apply (eq_div_iff hn).mpr
    calc
      _ = q * (4 * q - 1) - (s * (4 * q - 1)) * (2 * q - 1) := by ring
      _ = 3 * q - 1 := by rw [hs]; ring

private theorem circle_strip (a x y : ℝ) (ha : 1 / 2 < a)
    (hr : x ^ 2 + y ^ 2 = a ^ 2 + 1 / 4)
    (hm : a * x - y / 2 ≥ a ^ 2 - 1 / 4) (hp : a * x + y / 2 ≥ a ^ 2 - 1 / 4) :
    a ≤ x ∧ -(1 / 2) ≤ y ∧ y ≤ 1 / 2 := by
  have hA : 0 < a := by linarith
  have hax : 0 < a * x := by nlinarith [mul_pos (sub_pos.mpr ha) (show 0 < a + 1 / 2 by linarith)]
  have hx : 0 < x := by
    by_contra! h
    exact (not_lt_of_ge (mul_nonpos_of_nonneg_of_nonpos hA.le h)) hax
  have hl : a ≤ x := by
    by_contra! h
    have hab := mul_lt_mul_of_pos_left h hA
    have h₁ : 0 < 1 / 2 + y := by nlinarith
    have h₂ : 0 < 1 / 2 - y := by nlinarith
    nlinarith [mul_pos h₁ h₂, mul_pos (sub_pos.mpr h) (add_pos hA hx)]
  have hy : y ^ 2 ≤ 1 / 4 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hl) (add_nonneg hx.le hA.le)]
  refine ⟨hl, ?_, ?_⟩
  · by_contra! h
    nlinarith [mul_pos (show 0 < -y - 1 / 2 by linarith) (show 0 < -y + 1 / 2 by linarith)]
  · by_contra! h
    nlinarith [mul_pos (show 0 < y - 1 / 2 by linarith) (show 0 < y + 1 / 2 by linarith)]

/-- On a large circle with fixed unit endpoints (a, ±1/2), any unit pair uses them. -/
theorem circle_edge (a x y z t : ℝ) (ha : 1 / 2 < a)
    (hu : x ^ 2 + y ^ 2 = a ^ 2 + 1 / 4) (hv : z ^ 2 + t ^ 2 = a ^ 2 + 1 / 4)
    (hux : a * x - y / 2 ≥ a ^ 2 - 1 / 4) (huy : a * x + y / 2 ≥ a ^ 2 - 1 / 4)
    (hvx : a * z - t / 2 ≥ a ^ 2 - 1 / 4) (hvy : a * z + t / 2 ≥ a ^ 2 - 1 / 4)
    (he : x * z + y * t = a ^ 2 - 1 / 4) :
    x = a ∧ z = a ∧ (y = 1 / 2 ∨ y = -(1 / 2)) ∧ t = -y := by
  obtain ⟨hx, hyl, hyu⟩ := circle_strip a x y ha hu hux huy
  obtain ⟨hz, htl, htu⟩ := circle_strip a z t ha hv hvx hvy
  have hA : 0 < a := by linarith
  have hyt : -(1 / 4) ≤ y * t := by
    by_cases h : 0 ≤ y
    · nlinarith [mul_nonneg h (show 0 ≤ t + 1 / 2 by linarith)]
    · nlinarith [mul_nonneg (show 0 ≤ -y by linarith) (show 0 ≤ 1 / 2 - t by linarith)]
  have hx' : x = a := by
    by_contra h
    have hlt : a < x := lt_of_le_of_ne hx (Ne.symm h)
    have hgt := mul_lt_mul_of_pos_right hlt (hA.trans_le hz)
    nlinarith [mul_le_mul_of_nonneg_left hz hA.le]
  have hz' : z = a := by
    rw [hx'] at he
    by_contra h
    have hlt : a < z := lt_of_le_of_ne hz (Ne.symm h)
    nlinarith [mul_lt_mul_of_pos_left hlt hA]
  rw [hx'] at hu
  have hycases : y = 1 / 2 ∨ y = -(1 / 2) := by
    rcases mul_eq_zero.mp (show (y - 1 / 2) * (y + 1 / 2) = 0 by nlinarith) with h | h
    · exact Or.inl (by linarith)
    · exact Or.inr (by linarith)
  refine ⟨hx', hz', hycases, ?_⟩
  rw [hx', hz'] at he
  rcases hycases with hy | hy <;> rw [hy] at he ⊢ <;> linarith

/-- Move a short owner class into the third background colour at a short pivot. -/
theorem pivot_loan {V : Type*} (e : V → V → Prop) (s loan : Set V) (u : V)
    (sym : ∀ {x y}, e x y → e y x) (loop : ¬ e u u)
    (hi : ∀ x ∈ loan, ∀ y ∈ loan, ¬ e x y) (hu : ∀ x ∈ loan, ¬ e x u)
    (f : V → Fin 2)
    (hf : ∀ x ∈ s, ∀ y ∈ s, x ≠ u → y ≠ u → e x y → f x ≠ f y) :
    ∃ g : V → Option (Fin 2), ∀ x ∈ s ∪ loan, ∀ y ∈ s ∪ loan, e x y → g x ≠ g y := by
  classical
  refine ⟨fun x => if x = u ∨ x ∈ loan then none else some (f x), ?_⟩
  intro x hx y hy he
  by_cases px : x = u ∨ x ∈ loan <;> by_cases py : y = u ∨ y ∈ loan
  · exfalso
    rcases px with rfl | hx' <;> rcases py with rfl | hy'
    · exact loop he
    · exact hu y hy' (sym he)
    · exact hu x hx' he
    · exact hi x hx' y hy' he
  · simp [px, py]
  · simp [px, py]
  · rcases not_or.mp px with ⟨hxu, hxl⟩
    rcases not_or.mp py with ⟨hyu, hyl⟩
    simpa [px, py] using hf x (hx.resolve_right hxl) y (hy.resolve_right hyl) hxu hyu he

end D7Owners

#print axioms D7Owners.single_cut_large
#print axioms D7Owners.double_cut_large
#print axioms D7Owners.double_cut
#print axioms D7Owners.circle_edge
#print axioms D7Owners.pivot_loan
