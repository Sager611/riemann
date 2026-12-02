import Mathlib.Analysis.InnerProductSpace.PiL2

/-!
# D13 (agent sph): statements only (proofs: Borsuk/agents/sph/notes/edgeplane.md, pen and paper, refereed)

Finite sets X of unit vectors in R^4 with all inner products at least t (t = cos θ, θ the diametral angle);
the diameter graph joins the pairs with inner product exactly t.
-/

open scoped InnerProductSpace RealInnerProductSpace

namespace SphD13

/-- R^4 with the Euclidean inner product. -/
abbrev E4 := EuclideanSpace ℝ (Fin 4)

/-- The pairs of X at inner product exactly t can be properly coloured with 5 colours. -/
def FiveColourable (X : Finset E4) (t : ℝ) : Prop :=
  ∃ c : E4 → Fin 5, ∀ x ∈ X, ∀ y ∈ X, ⟪x, y⟫_ℝ = t → c x ≠ c y

/-- Admissible configurations: unit vectors with all inner products at least t. -/
def Admissible (X : Finset E4) (t : ℝ) : Prop :=
  (∀ x ∈ X, ‖x‖ = 1) ∧ ∀ x ∈ X, ∀ y ∈ X, t ≤ ⟪x, y⟫_ℝ

/-- Theorem B'' (notes/edgeplane.md): diametral angle in (90°, arccos (-1/√6)). -/
theorem thmB2 (X : Finset E4) (t : ℝ) (hX : Admissible X t)
    (ht1 : -1 / Real.sqrt 6 < t) (ht2 : t < 0) : FiveColourable X t := by
  sorry

/-- Theorem V (ssd reduction): if some unit vector has inner product > t with every point of X
(equivalently conv X does not contain the ball of radius |t|), the graph is 5-colourable; any θ ∈ (90°, 180°). -/
theorem thmV (X : Finset E4) (t : ℝ) (hX : Admissible X t) (ht1 : -1 < t) (ht2 : t < 0)
    (hu : ∃ u : E4, ‖u‖ = 1 ∧ ∀ x ∈ X, t < ⟪u, x⟫_ℝ) : FiveColourable X t := by
  sorry

/-- Borsuk form of Theorem B'': a finite set on a sphere of radius R (centre 0) whose diameter D satisfies
2R² < D² < 2R²(1 + 1/√6) (diametral angle in (90°, arccos(-1/√6))) splits into 5 parts of smaller diameter. -/
theorem borsuk_sph (S : Set E4) (hS : S.Finite) (R : ℝ) (hR : 0 < R) (hSR : ∀ x ∈ S, ‖x‖ = R)
    (hD1 : 2 * R ^ 2 < Metric.diam S ^ 2) (hD2 : Metric.diam S ^ 2 < 2 * R ^ 2 * (1 + 1 / Real.sqrt 6)) :
    ∃ A : Fin 5 → Set E4, S ⊆ ⋃ k, A k ∧ ∀ k, Metric.diam (A k ∩ S) < Metric.diam S := by
  sorry

end SphD13
