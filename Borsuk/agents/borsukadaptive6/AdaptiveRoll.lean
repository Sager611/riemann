import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

set_option autoImplicit false

namespace Borsuk.AdaptiveRoll

theorem deletion_budget :
    (162 : ℝ) * (2 * 512) / 2 ^ 23 = 81 / 4096 := by
  norm_num

theorem window_excess : (1 : ℝ) / 50 - 81 / 4096 = 23 / 102400 := by
  norm_num

theorem local_bad_length {good bad : ℝ}
    (hs : good + bad = 1 / 50) (hg : good ≤ 81 / 4096) :
    23 / 102400 ≤ bad := by
  linarith

theorem speed_bound {s : ℝ} (hs : s ^ 2 = 2 / 3) : s < 49 / 60 := by
  by_contra hn
  have h : 49 / 60 ≤ s := le_of_not_gt hn
  have hp : 0 ≤ s + 49 / 60 := by linarith
  have hm := mul_nonneg (sub_nonneg.mpr h) hp
  nlinarith

theorem pin_margin {ρ r s : ℝ}
    (hρ : ρ ≤ 1 / 2 ^ 52) (hr : r ≤ 1 / 10000) (hs : s ≤ 49 / 60) :
    13 / 40 + r + s / 100 < 1 / 3 - 56 * ρ := by
  have hε : 56 * ρ < 1 / 15000 := by norm_num at hρ ⊢; linarith
  linarith

theorem pin_rejected {ρ r s c f : ℝ}
    (hρ : ρ ≤ 1 / 2 ^ 52) (hr : r ≤ 1 / 10000) (hs : s ^ 2 = 2 / 3)
    (hc : c ≤ 13 / 40) (hf : f ≤ c + r + s / 100) : f < 1 / 3 - 56 * ρ := by
  linarith [pin_margin hρ hr (speed_bound hs).le]

theorem closed_margin_control :
    (13 : ℝ) / 40 + 1 / 10000 + (49 / 60) / 100 < 1 / 3 - 56 / 2 ^ 52 := by
  norm_num

def Hard (e defect bx by_ : ℝ) : Prop :=
  defect > e ∨ |bx| > e ∨ |by_| > e

theorem soft_at_ties {e : ℝ} (he : 0 ≤ e) : ¬ Hard e e e (-e) := by
  simp [Hard, abs_of_nonneg he]

theorem hard_after_crossing {e h : ℝ} (he : 0 ≤ e) (hh : 0 < h) :
    Hard e e (e + h) (-e) := by
  have hp : 0 ≤ e + h := by linarith
  exact Or.inr (Or.inl (by rw [abs_of_nonneg hp]; linarith))

def Satisfies {L : Type*} (trueOf : L → Prop) (arc : L → L → Prop)
    (pin : L → Prop) : Prop :=
  (∀ a b, arc a b → trueOf a → trueOf b) ∧ (∀ a, pin a → trueOf a)

theorem one_assignment_in_tube {L T : Type*} {trueOf : L → Prop}
    {A : L → L → Prop} {P : L → Prop} {arc : T → L → L → Prop}
    {pin : T → L → Prop} (hp : Satisfies trueOf A P)
    (ha : ∀ t a b, arc t a b → A a b) (hq : ∀ t a, pin t a → P a) :
    ∀ t, Satisfies trueOf (arc t) (pin t) :=
  fun t => ⟨fun a b h => hp.1 a b (ha t a b h), fun a h => hp.2 a (hq t a h)⟩

inductive Reach {L : Type*} (arc : L → L → Prop) : L → L → Prop
  | refl (x : L) : Reach arc x x
  | step {x y z : L} : arc x y → Reach arc y z → Reach arc x z

theorem reach_mono {L : Type*} {A B : L → L → Prop}
    (h : ∀ a b, A a b → B a b) {x y : L} (p : Reach A x y) : Reach B x y := by
  induction p with
  | refl a => exact Reach.refl a
  | step hxy _ ih => exact Reach.step (h _ _ hxy) ih

theorem pooled_path_control :
    (∃ i : Bool, i = false) ∧ (∃ i : Bool, i = true) ∧
      ¬ (∃ i : Bool, i = false ∧ i = true) := by
  refine ⟨⟨false, rfl⟩, ⟨true, rfl⟩, ?_⟩
  rintro ⟨i, hi, hj⟩
  cases i <;> simp_all

theorem triangle_potential_unsat : ¬ (∃ a b c : Bool, a ≠ b ∧ b ≠ c ∧ c ≠ a) := by
  rintro ⟨a, b, c, h⟩
  cases a <;> cases b <;> cases c <;> simp_all

theorem triangle_after_d_deletion :
    ∃ a b c : Bool, a ≠ b ∧ b ≠ c ∧ (a = false ∨ c = false) :=
  ⟨false, true, false, by decide⟩

theorem triangle_coordinates {c : ℝ} (hc : c ^ 2 = 1 / 3) :
    c ^ 2 = 1 / 3 ∧ (-c / 2) ^ 2 + (1 / 2) ^ 2 = 1 / 3 ∧
      (-c / 2) ^ 2 + (-1 / 2) ^ 2 = 1 / 3 ∧
      (c + c / 2) ^ 2 + (1 / 2) ^ 2 = 1 ∧
      (c + c / 2) ^ 2 + (-1 / 2) ^ 2 = 1 ∧
      (1 / 2 - -1 / 2 : ℝ) ^ 2 = 1 ∧
      (1 / 3 + 3 / 8 : ℝ) = 17 / 24 := by
  exact ⟨hc, by nlinarith, by nlinarith, by nlinarith, by nlinarith, by norm_num,
    by norm_num⟩

#print axioms deletion_budget
#print axioms window_excess
#print axioms local_bad_length
#print axioms speed_bound
#print axioms pin_margin
#print axioms pin_rejected
#print axioms closed_margin_control
#print axioms soft_at_ties
#print axioms hard_after_crossing
#print axioms one_assignment_in_tube
#print axioms reach_mono
#print axioms pooled_path_control
#print axioms triangle_potential_unsat
#print axioms triangle_after_d_deletion
#print axioms triangle_coordinates

end Borsuk.AdaptiveRoll
