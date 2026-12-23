import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.LinearAlgebra.AffineSpace.FiniteDimensional
import Mathlib.Topology.MetricSpace.Closeds
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

set_option autoImplicit false

open Set TopologicalSpace
open scoped BigOperators

namespace Open5Extension

abbrev E := EuclideanSpace ℝ (Fin 4)
abbrev Ball := ↥(Metric.closedBall (0 : E) 1)

def Colour {X : Type*} [MetricSpace X] (K : Set X) (T : ℝ) : Prop :=
  ∃ c : X → Fin 5, ∀ x ∈ K, ∀ y ∈ K, c x = c y → dist x y ≤ T

def Branch {X : Type*} [MetricSpace X] (K : Set X) : Set X :=
  {x | x ∈ K ∧ ∃ y ∈ K, ∃ z ∈ K, dist x y = 1 ∧ dist x z = 1 ∧ y ≠ z}

/-- Exactly the extension hypothesis of guarded_iff_uniform; not an axiom. -/
def Extend {X : Type*} [MetricSpace X] (C : Set (NonemptyCompacts X)) : Prop :=
  ∀ K ∈ closure C, (∃ S < (1 : ℝ), Colour (closure (Branch (K : Set X))) S) →
    ∃ T < (1 : ℝ), Colour (K : Set X) T

def IsMinBall (K : Set E) (c : E) (R : ℝ) : Prop :=
  K ⊆ Metric.closedBall c R ∧ ∀ c' R', K ⊆ Metric.closedBall c' R' → R ≤ R'

def ContactRep (K : Set E) (c : E) (R : ℝ) (m : ℕ) : Prop :=
  ∃ (p : Fin m → E) (w : Fin m → ℝ), AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧
    (∀ a, dist (p a) c = R) ∧ (∀ a, 0 < w a) ∧ ∑ a, w a = 1 ∧ ∑ a, w a • p a = c

def carrier (K : NonemptyCompacts Ball) : Set E := Subtype.val '' (K : Set Ball)

/-- Origin-centred finite family in the unshortened P6 Open5(3/8) row. -/
def Family : Set (NonemptyCompacts Ball) := {K |
  (carrier K).Finite ∧ Metric.diam (carrier K) = 1 ∧
  ∃ R : ℝ, IsMinBall (carrier K) 0 R ∧ 3/10 ≤ R^2 ∧ R^2 < 3/8 ∧
    ContactRep (carrier K) 0 R 5 ∧ ¬ ContactRep (carrier K) 0 R 3 ∧
    ¬ ContactRep (carrier K) 0 R 4}

/-- The paper theorem above supplies this proposition, including all actual limits. -/
def P6Extension : Prop := Extend Family

section Geometry

variable {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F]

/-- In a diameter-one set the endpoint map on ordered unit directions is 1-Lipschitz. -/
theorem endpoint_dist_le {x y x' y' : F}
    (hu : dist x y = 1) (hv : dist x' y' = 1)
    (hcross₁ : dist x y' ≤ 1) (hcross₂ : dist x' y ≤ 1) :
    dist x x' ≤ dist (x - y) (x' - y') := by
  simp only [dist_eq_norm] at hu hv hcross₁ hcross₂ ⊢
  let w := x - x'
  let u := x - y
  let v := x' - y'
  change ‖w‖ ≤ ‖u - v‖
  change ‖u‖ = 1 at hu
  change ‖v‖ = 1 at hv
  have he₁ : w + v = x - y' := by dsimp [w, v]; abel
  have he₂ : u - w = x' - y := by dsimp [u, w]; abel
  have h₁ : ‖w + v‖ ^ 2 ≤ 1 := by
    rw [he₁]
    simpa using pow_le_pow_left₀ (norm_nonneg _) hcross₁ 2
  have h₂ : ‖u - w‖ ^ 2 ≤ 1 := by
    rw [he₂]
    simpa using pow_le_pow_left₀ (norm_nonneg _) hcross₂ 2
  rw [norm_add_sq_real, hv, real_inner_comm v w] at h₁
  rw [norm_sub_sq_real, hu] at h₂
  have h : ‖w‖ ^ 2 ≤ inner ℝ (u - v) w := by
    rw [inner_sub_left]
    linarith
  by_contra! hbad
  have hp := mul_pos (lt_of_le_of_lt (norm_nonneg (u - v)) hbad) (sub_pos.mpr hbad)
  nlinarith [h.trans (real_inner_le_norm (u - v) w)]

theorem ordered_endpoint_unique {x y x' y' : F}
    (hu : dist x y = 1) (hv : dist x' y' = 1)
    (hcross₁ : dist x y' ≤ 1) (hcross₂ : dist x' y ≤ 1)
    (h : x - y = x' - y') : x = x' := by
  have hh := endpoint_dist_le hu hv hcross₁ hcross₂
  rw [h, dist_self] at hh
  exact dist_eq_zero.mp (le_antisymm hh dist_nonneg)

end Geometry

def MaxLabel (a : Fin 5 → ℝ) (i : Fin 5) : Prop := ∀ j, a j ≤ a i

/-- A positive label survives every partner; all max ties are identical. -/
theorem maxLabel_sub_iff {a b : Fin 5 → ℝ} {i : Fin 5}
    (hb : ∀ j, 0 ≤ b j) (ha : ∃ j, 0 < a j) (hsep : ∀ j, 0 < a j → b j = 0) :
    MaxLabel (fun j => a j - b j) i ↔ MaxLabel a i := by
  obtain ⟨k, hk⟩ := ha
  have hk' := hsep k hk
  constructor
  · intro hm
    have hh := hm k
    change a k - b k ≤ a i - b i at hh
    have hi : 0 < a i := by linarith [hb i]
    intro j
    by_cases hj : 0 < a j
    · have h := hm j
      change a j - b j ≤ a i - b i at h
      simpa only [hsep j hj, hsep i hi, sub_zero] using h
    · exact (le_of_not_gt hj).trans hi.le
  · intro hm j
    have hi : 0 < a i := hk.trans_le (hm k)
    change a j - b j ≤ a i - b i
    rw [hsep i hi, sub_zero]
    linarith [hm j, hb j]

/-- An odd nonzero mean-zero score cannot share a max label across an edge. -/
theorem no_double_max {a : Fin 5 → ℝ} {i : Fin 5} (hs : ∑ j, a j = 0) (hn : a ≠ 0) :
    ¬ (MaxLabel a i ∧ MaxLabel (fun j => -a j) i) := by
  rintro ⟨h₁, h₂⟩
  have h (j : Fin 5) : a j = a i := le_antisymm (h₁ j) (by linarith [h₂ j])
  have he : (∑ j : Fin 5, a j) = 5 * a i := calc
    _ = ∑ _j : Fin 5, a i := Finset.sum_congr rfl fun j _ => h j
    _ = _ := by simp
  have hz : a i = 0 := by linarith
  exact hn (funext fun j => (h j).trans hz)

#print axioms Open5Extension.P6Extension
#print axioms Open5Extension.endpoint_dist_le
#print axioms Open5Extension.ordered_endpoint_unique
#print axioms Open5Extension.maxLabel_sub_iff
#print axioms Open5Extension.no_double_max

end Open5Extension
