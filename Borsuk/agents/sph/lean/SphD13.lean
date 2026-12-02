import Mathlib.Analysis.InnerProductSpace.PiL2

/-!
# D13 (agent sph): statements only (proofs: Borsuk/agents/sph/notes/edgeplane.md, pen and paper plus exact
LP certificates checked by code/lp_verify.py; every result refereed by a fresh reviewer)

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

/-- Number of diametral partners of y in Y (points at inner product exactly t). -/
noncomputable def deg (Y : Finset E4) (t : ℝ) (y : E4) : ℕ :=
  (Y.filter (fun z => ⟪y, z⟫_ℝ = t)).card

/-- Theorem B'' (notes/edgeplane.md): diametral angle in (90°, arccos (-1/√6)). -/
theorem thmB2 (X : Finset E4) (t : ℝ) (hX : Admissible X t)
    (ht1 : -1 / Real.sqrt 6 < t) (ht2 : t < 0) : FiveColourable X t := by
  sorry

/-- Theorem B''' (notes/edgeplane.md): diametral angle in (90°, arccos (-0.4323)] ≈ (90°, 115.6136°]. -/
theorem thmB3 (X : Finset E4) (t : ℝ) (hX : Admissible X t)
    (ht1 : -4323 / 10000 ≤ t) (ht2 : t < 0) : FiveColourable X t := by
  sorry

/-- Theorem B'''' (uses the published Folkman number F_v(2,2,2,2,2;4) = 16): diametral angle ≤ arccos (-0.445). -/
theorem thmB4 (X : Finset E4) (t : ℝ) (hX : Admissible X t)
    (ht1 : -445 / 1000 ≤ t) (ht2 : t < 0) : FiveColourable X t := by
  sorry

/-- Theorem B5 (Lemma 7' refined close-point bound; uses F_v(2,2,2,2,2;4) = 16): diametral angle ≤ arccos (-0.4579)
≈ 117.2517°. -/
theorem thmB5 (X : Finset E4) (t : ℝ) (hX : Admissible X t)
    (ht1 : -4579 / 10000 ≤ t) (ht2 : t < 0) : FiveColourable X t := by
  sorry

/-- Theorem V (ssd reduction): if some unit vector has inner product > t with every point of X
(equivalently conv X does not contain the ball of radius |t|), the graph is 5-colourable; any θ ∈ (90°, 180°). -/
theorem thmV (X : Finset E4) (t : ℝ) (hX : Admissible X t) (ht1 : -1 < t) (ht2 : t < 0)
    (hu : ∃ u : E4, ‖u‖ = 1 ∧ ∀ x ∈ X, t < ⟪u, x⟫_ℝ) : FiveColourable X t := by
  sorry

/-- Corollary (minimum degree six): in a vertex-critical non-5-colourable configuration every point has
at least 6 diametral partners; any θ ∈ (90°, 180°). -/
theorem mindeg6 (Y : Finset E4) (t : ℝ) (hY : Admissible Y t) (ht1 : -1 < t) (ht2 : t < 0)
    (hnot : ¬ FiveColourable Y t) (hcrit : ∀ y ∈ Y, FiveColourable (Y.erase y) t) :
    ∀ y ∈ Y, 6 ≤ deg Y t y := by
  sorry

/-- Proposition C60: for -0.6667 ≤ t ≤ -0.43 (diametral angle in [115.47°, 131.81°]) a nonempty finite set of unit
vectors with all distinct inner products in [t, 1/2] has a point with at most 5 partners at inner product t. -/
theorem propC60 (Y : Finset E4) (t : ℝ) (hne : Y.Nonempty) (h1 : ∀ y ∈ Y, ‖y‖ = 1)
    (ht1 : -6667 / 10000 ≤ t) (ht2 : t ≤ -43 / 100)
    (hip : ∀ y ∈ Y, ∀ z ∈ Y, y ≠ z → t ≤ ⟪y, z⟫_ℝ ∧ ⟪y, z⟫_ℝ ≤ 1 / 2) :
    ∃ y ∈ Y, deg Y t y ≤ 5 := by
  sorry

/-- Borsuk form of Theorem B5: a finite set on a sphere of radius R (centre 0) whose diameter D satisfies
2R² < D² ≤ 2R²(1 + 0.4579) (diametral angle in (90°, arccos(-0.4579)]) splits into 5 parts of smaller diameter. -/
theorem borsuk_sph (S : Set E4) (hS : S.Finite) (R : ℝ) (hR : 0 < R) (hSR : ∀ x ∈ S, ‖x‖ = R)
    (hD1 : 2 * R ^ 2 < Metric.diam S ^ 2) (hD2 : Metric.diam S ^ 2 ≤ 2 * R ^ 2 * (1 + 4579 / 10000)) :
    ∃ A : Fin 5 → Set E4, S ⊆ ⋃ k, A k ∧ ∀ k, Metric.diam (A k ∩ S) < Metric.diam S := by
  sorry

end SphD13
