import Terms

/-! Verbatim Open3 interface from ../lean6/Route6.lean. Checked by replay.sh. -/
namespace Settle4
noncomputable section

abbrev E := EuclideanSpace ℝ (Fin 4)
def Splits (K : Set E) : Prop := ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1
def IsMinBall (K : Set E) (c : E) (R : ℝ) : Prop :=
  K ⊆ Metric.closedBall c R ∧ ∀ c' R', K ⊆ Metric.closedBall c' R' → R ≤ R'
def ContactRep (K : Set E) (c : E) (R : ℝ) (m : ℕ) : Prop :=
  ∃ (p : Fin m → E) (w : Fin m → ℝ), AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧
    (∀ a, 0 < w a) ∧ ∑ a, w a = 1 ∧ ∑ a, w a • p a = c
def Open3 : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/10 ≤ R ^ 2 → R ^ 2 ≤ 1/3 → ContactRep K c R 3 → Splits K

end
end Settle4
