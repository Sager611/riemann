import Finish

namespace Settle4

def Middle3 : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  30922/100000 < R^2 → R^2 ≤ 1/3 → ContactRep K c R 3 → Splits K

def Middle4 : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  30922/100000 < R^2 → R^2 < 36384/100000 → ContactRep K c R 4 → ¬ ContactRep K c R 3 → Splits K

def Middle5 : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  30922/100000 < R^2 → R^2 < 3659/10000 → ContactRep K c R 5 →
  ¬ ContactRep K c R 3 → ¬ ContactRep K c R 4 → Splits K

theorem middle_of_small
    (hs : ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
      R^2 ≤ 30922/100000 → Splits K) :
    Borsuk4 ↔ Middle3 ∧ Middle4 ∧ Middle5 := by
  rw [large_reduction]
  constructor
  · rintro ⟨a,b,c⟩
    exact ⟨fun K h d o r m l => a K h d o r m (by linarith),
      fun K h d o r m l => b K h d o r m (by linarith),
      fun K h d o r m l => c K h d o r m (by linarith)⟩
  rintro ⟨a,b,c⟩
  refine ⟨?_,?_,?_⟩
  · intro K h d o r m _ hu hc
    rcases le_or_gt (r^2) (30922/100000) with hl|hl
    · exact hs K h d o r m hl
    exact a K h d o r m hl hu hc
  · intro K h d o r m _ hu hc hn
    rcases le_or_gt (r^2) (30922/100000) with hl|hl
    · exact hs K h d o r m hl
    exact b K h d o r m hl hu hc hn
  intro K h d o r m _ hu hc hn hp
  rcases le_or_gt (r^2) (30922/100000) with hl|hl
  · exact hs K h d o r m hl
  exact c K h d o r m hl hu hc hn hp

end Settle4
