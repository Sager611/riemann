import Transfer
import L7Route

/-! `L7Route` is the defining import of the Open3 row in `T4PFinal`. -/

namespace Open3Transfer

/-- The finite hypotheses are the route's own predicates, not new geometric assumptions. -/
theorem admissible_iff (F : Finset Settle4.E) (c : Settle4.E) (R : ℝ) :
    Admissible F c R ↔ Metric.diam (↑F : Set Settle4.E) ≤ 1 ∧
      Settle4.IsMinBall (↑F : Set Settle4.E) c R ∧ Settle4.ContactRep (↑F : Set Settle4.E) c R 3 := Iff.rfl

example : CruxFin.Open3 = Settle4.Open3 := rfl
example : CruxFin.Splits = Settle4.Splits := rfl

/-- In this row a three-contact representation is minimal, even when there are other contacts. -/
theorem no_smaller_rep (K : Set Settle4.E) (hK : IsCompact K) (hd : Metric.diam K ≤ 1)
    (c : Settle4.E) (R : ℝ) (hr : 1 / 4 < R ^ 2) (m : ℕ) (hm : m < 3) :
    ¬ Settle4.ContactRep K c R m := by
  intro hrep
  obtain ⟨hpos, hb⟩ := Settle4.rep_bound K hK hd c R m hrep
  have hm' : m = 1 ∨ m = 2 := by omega
  rcases hm' with rfl | rfl <;> norm_num at hb <;> linarith

/-- The exact Settle4 row follows if its still-uncovered inputs split. -/
theorem open3_of_endpoint_and_residual (T₀ : ℝ) (hT₀ : T₀ < 1) (endpoint : EndpointCol T₀)
    (residual : ∀ (K : Set Settle4.E), IsCompact K → Metric.diam K = 1 →
      ∀ (c : Settle4.E) (R : ℝ), Settle4.IsMinBall K c R → 3 / 10 ≤ R ^ 2 → R ^ 2 ≤ 1 / 3 →
        Settle4.ContactRep K c R 3 → (R ^ 2 < 1521 / 5000 ∨ 1 ≤ T₀ * scale (R ^ 2)) → Settle4.Splits K) :
    Settle4.Open3 := by
  intro K hK hd c R hmin hlow hhi hrep
  by_cases hlo : (1521 / 5000 : ℝ) ≤ R ^ 2
  · by_cases hcut : T₀ * scale (R ^ 2) < 1
    · exact compact_transfer T₀ hT₀ endpoint K hK hd c R hmin hrep hlo hhi hcut
    · exact residual K hK hd c R hmin hlow hhi hrep (Or.inr (le_of_not_gt hcut))
  · exact residual K hK hd c R hmin hlow hhi hrep (Or.inl (lt_of_not_ge hlo))

-- Boundary checks: identity at the endpoint, and equality is not below the unit cutoff.
example : scale (1 / 3) = 1 := by norm_num [scale]
example : (999 / 1000 : ℝ) * scale (1 / 3 - 1 / 6105) = 9999 / 10000 := by norm_num [scale]
example : (999 / 1000 : ℝ) * scale (1 / 3 - 2 / 10989) = 1 := by norm_num [scale]

end Open3Transfer

#check Open3Transfer.admissible_iff
#check Open3Transfer.no_smaller_rep
#check Open3Transfer.open3_of_endpoint_and_residual
#print axioms Open3Transfer.admissible_iff
#print axioms Open3Transfer.no_smaller_rep
#print axioms Open3Transfer.open3_of_endpoint_and_residual
