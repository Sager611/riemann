import Final
import RouteSignature

/-! No change to Settle4 definitions or parameters. -/
namespace Settle4

theorem open3_endpoint (K : Set E) (hk : IsCompact K) (hd : Metric.diam K = 1)
    (c : E) (R : ℝ) (hm : IsMinBall K c R) (hr : R^2 = 1/3) (hc : ContactRep K c R 3) :
    Splits K := Three.endpoint K hk hd c R hm hr hc

theorem open3_uniform_endpoint :
    ∃ T : ℝ, T < 1 ∧ ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R,
      IsMinBall K c R → R^2 = 1/3 → ContactRep K c R 3 →
      ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) ≤ T := by
  obtain ⟨T,ht,h⟩ := Three.uniform_endpoint
  exact ⟨T,ht,fun K hk hd c R hm hr hc => h K ⟨hk,hd,c,R,hm,hr,hc⟩⟩

theorem open3_of_below
    (below : ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
      3/10 ≤ R^2 → R^2 < 1/3 → ContactRep K c R 3 → Splits K) : Open3 := by
  intro K hk hd c R hm hl hu hc
  rcases hu.lt_or_eq with h|h
  · exact below K hk hd c R hm hl h hc
  exact open3_endpoint K hk hd c R hm h hc

#print axioms open3_uniform_endpoint
#print axioms open3_of_below

end Settle4
