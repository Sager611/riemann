import Parameters

namespace Balanced
open Metric Set Submodule
open scoped RealInnerProductSpace

variable {X : Set Four} {o : Four} {D R : ℝ}

theorem prescribed (hx : IsCompact X) (hd : diam X = D) (hD : 0 < D)
    (hc : X ⊆ closedBall o R) (hR : D/2 ≤ R) (hu : R ≤ D)
    (W : Submodule ℝ Four) (hw : Module.finrank ℝ W = 2) (F : W ≃ₗᵢ[ℝ] Plane) :
    ∃ K : Set Four, X ⊆ K ∧ IsCompact K ∧ diam K = D ∧ K ⊆ closedBall o R ∧
      ∃ (G : Wᗮ ≃ₗᵢ[ℝ] Plane) (a b c : ℝ) (e m : Four),
        Parameters K o D R W F G a b c e m := by
  obtain ⟨K,hs,hh,hd,hb,h⟩ := balanced hx hd hD hc hR hu
  have rank := W.finrank_add_finrank_orthogonal
  rw [hw,finrank_euclideanSpace_fin] at rank
  have hp : Module.finrank ℝ Wᗮ = 2 := by omega
  obtain ⟨e,he,m,h'⟩ := h Wᗮ hp
  obtain ⟨G,a,b,c,hp⟩ := pair_parameters hd hh W F hp h' he
  exact ⟨K,hs,hh,hd,hb,G,a,b,c,e,m,hp⟩

theorem three_contacts (hx : IsCompact X) (hd : diam X = D) (hD : 0 < D)
    (hc : X ⊆ closedBall o R) (hR : D/2 ≤ R) (hu : R ≤ D)
    (p : Fin 3 → Four) (w : Fin 3 → ℝ) (ha : AffineIndependent ℝ p)
    (hp : ∀ i, p i ∈ X) (hw : ∑ i, w i = 1) (ho : ∑ i, w i • p i = o) :
    let W := vectorSpan ℝ (range p)
    Module.finrank ℝ W = 2 ∧
    ∀ F : W ≃ₗᵢ[ℝ] Plane,
    ∃ K : Set Four, X ⊆ K ∧ IsCompact K ∧ diam K = D ∧ K ⊆ closedBall o R ∧
      ∃ (G : Wᗮ ≃ₗᵢ[ℝ] Plane) (a b c : ℝ) (e m : Four),
        Parameters K o D R W F G a b c e m ∧
        ∀ i, p i-o ∈ W ∧ ‖coord a b - uv W F (p i-o)‖^2 + c^2 ≤ 3*D^2/4 := by
  intro W
  have hW : Module.finrank ℝ W = 2 := ha.finrank_vectorSpan (by decide)
  refine ⟨hW,?_⟩
  intro F
  obtain ⟨K,hs,hk,hd,hb,G,a,b,c,e,m,h⟩ := prescribed hx hd hD hc hR hu W hW F
  refine ⟨K,hs,hk,hd,hb,G,a,b,c,e,m,h,?_⟩
  intro i
  have he : ∑ j, w j • (p i - p j) = p i-o := by
    simp only [smul_sub,Finset.sum_sub_distrib,← Finset.sum_smul,hw,one_smul,ho]
  have inW : p i-o ∈ W := by
    rw [← he]
    apply W.sum_mem
    intro j _
    exact W.smul_mem _ (vsub_mem_vectorSpan ℝ (mem_range_self i) (mem_range_self j))
  exact ⟨inW,h.contacts _ (hs (hp i)) inW⟩

#print axioms prescribed
#print axioms three_contacts
end Balanced
