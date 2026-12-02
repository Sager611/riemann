import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.LinearCombination
import Mathlib.Topology.Baire.Lemmas
import Mathlib.Topology.Baire.CompleteMetrizable

/-! # Endpoint r = 3/10 of the central-cone regime (agent crux3)

Every compact K ⊆ closedBall c ρ in ℝ⁴ with diam K ≤ 1 and ρ² ≤ 3/10 splits into 5 parts of diameter < 1.
(BorsukCone.low_regime, agent lean4, has ρ² < 3/10.)  Proof: the five cones of a regular simplex fan w; a unit pair in
one closed cone forces equality in the cone inequality, i.e. the two points are c - (w a + w b)/√5, c - (w c + w d)/√5
for disjoint pairs {a,b}, {c,d}.  The set T of simplex fans is complete, the 15·8 "bad" sets are closed, and a bad set
with interior contradicts diam K ≤ 1 after a small rotation (product of two reflections); Baire gives a good fan.
Sections 1–2 copy the coordinate lemmas of Borsuk/agents/lean4/BorsukCone.lean. -/

open scoped InnerProductSpace

namespace CruxEndpoint

abbrev E := EuclideanSpace ℝ (Fin 4)

section Cone

variable (u : Fin 5 → E) (hu : ∀ i j, ⟪u i, u j⟫_ℝ = if i = j then 1 else -1/4)
include hu

theorem gram (j k : Fin 4) : ⟪-u j.succ, -u k.succ⟫_ℝ = if j = k then 1 else -1/4 := by
  rw [inner_neg_left, inner_neg_right, neg_neg, hu]
  simp [Fin.succ_inj]

theorem inner_comb (a : Fin 4 → ℝ) (j : Fin 4) :
    ⟪∑ k, a k • (-u k.succ), -u j.succ⟫_ℝ = 5/4 * a j - (∑ k, a k) / 4 := by
  rw [sum_inner]
  simp only [real_inner_smul_left, gram u hu]
  simp only [Fin.sum_univ_four]
  fin_cases j <;> simp <;> ring

theorem inner_comb0 (a : Fin 4 → ℝ) : ⟪∑ k, a k • (-u k.succ), u 0⟫_ℝ = (∑ k, a k) / 4 := by
  rw [sum_inner]
  simp only [real_inner_smul_left, inner_neg_left, hu, Fin.succ_ne_zero, ite_false]
  simp only [Fin.sum_univ_four]
  ring

theorem norm_comb (a : Fin 4 → ℝ) :
    ‖∑ k, a k • (-u k.succ)‖ ^ 2 = 5/4 * (∑ k, a k ^ 2) - (∑ k, a k) ^ 2 / 4 := by
  rw [← real_inner_self_eq_norm_sq, sum_inner]
  simp only [real_inner_smul_left]
  have h : ∀ k : Fin 4, ⟪-u k.succ, ∑ i, a i • (-u i.succ)⟫_ℝ = 5/4 * a k - (∑ i, a i) / 4 := fun k => by
    rw [real_inner_comm]; exact inner_comb u hu a k
  simp only [h]
  simp only [Fin.sum_univ_four]
  ring

theorem linIndep : LinearIndependent ℝ (fun k : Fin 4 => -u k.succ) := by
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  have h : ∀ j : Fin 4, 5/4 * g j - (∑ k, g k) / 4 = 0 := fun j => by
    rw [← inner_comb u hu g j, hg, inner_zero_left]
  have h0 := h 0
  have h1 := h 1
  have h2 := h 2
  have h3 := h 3
  simp only [Fin.sum_univ_four] at h0 h1 h2 h3
  fin_cases i <;> simp <;> linarith

theorem coords (x : E) : ∃ a : Fin 4 → ℝ, ∑ k, a k • (-u k.succ) = x := by
  have hspan := (linIndep u hu).span_eq_top_of_card_eq_finrank (by simp)
  have hx : x ∈ Submodule.span ℝ (Set.range (fun k : Fin 4 => -u k.succ)) := by
    rw [hspan]; exact Submodule.mem_top
  exact (Submodule.mem_span_range_iff_exists_fun ℝ).mp hx

theorem coord_nonneg (a : Fin 4 → ℝ) (x : E) (hx : ∑ k, a k • (-u k.succ) = x)
    (hcell : ∀ j, ⟪x, u j⟫_ℝ ≤ ⟪x, u 0⟫_ℝ) (k : Fin 4) : 0 ≤ a k := by
  have h1 := hcell k.succ
  have h2 : ⟪x, u k.succ⟫_ℝ = -(5/4 * a k - (∑ i, a i) / 4) := by
    rw [← inner_comb u hu a k, ← hx, inner_neg_right, neg_neg]
  rw [h2, ← hx, inner_comb0 u hu a] at h1
  linarith

/-- The cone certificate as an identity. -/
theorem cone_identity (a b : Fin 4 → ℝ) :
    5/3 * (‖∑ k, a k • (-u k.succ)‖ ^ 2 + ‖∑ k, b k • (-u k.succ)‖ ^ 2)
      - ‖∑ k, a k • (-u k.succ) - ∑ k, b k • (-u k.succ)‖ ^ 2
    = 5/6 * ∑ k, (a k + b k - ((∑ i, a i) + (∑ i, b i)) / 4) ^ 2
      + ((∑ i, a i) - (∑ i, b i)) ^ 2 / 24 + 5/6 * ∑ k, a k * b k := by
  have hsub : ∑ k, a k • (-u k.succ) - ∑ k, b k • (-u k.succ) = ∑ k, (a k - b k) • (-u k.succ) := by
    simp only [sub_smul, Finset.sum_sub_distrib]
  rw [hsub, norm_comb u hu, norm_comb u hu, norm_comb u hu]
  simp only [Fin.sum_univ_four]
  ring

end Cone

end CruxEndpoint
