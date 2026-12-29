import Labelling
import OpenRanges
import Pieces

namespace Small

theorem two_phase : separate positive positive 60 = true := by native_decide

theorem three_phase : Ban := by
  intro p q x y r hp hq hx hy ho h₁ h₂ h₃
  have hh : distTest p q x y (K shortArc) (Sn shortArc) ≤ 0 := by
    rw [← dist_exact hp hq];exact sub_nonpos.mpr h₁
  exact finite_triple (p := ⟨p,q,r.p,r.q⟩) (l := ⟨x,y,r.x,r.y⟩)
    ⟨hp,hq,r.hp,r.hq⟩ ⟨hx,hy,r.hx,r.hy⟩ short_compatible hh
    (saturation _ _ _ _ h₁ h₂ h₃ r.eq.ge) ho

end Small

namespace Settle4
open Set Metric

theorem small_radius {X : Set E} (hk : IsCompact X) (hd : diam X ≤ 1) {c : E} {R : ℝ}
    (hc : X ⊆ closedBall c R) (hr : R^2 ≤ 30922/100000) : Splits X := by
  let f := fun x : E => x-c
  have he : IsCompact (f '' X) := hk.image (by unfold f;fun_prop)
  have hh : Small.Diameter (f '' X) := by
    rintro _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩
    rw [show f x = x-c from rfl,show f y = y-c from rfl,dist_sub_right]
    exact (dist_le_diam_of_mem hk.isBounded hx hy).trans hd
  have hl : ∀ x ∈ f '' X, ‖x‖^2 ≤ 30922/100000 := by
    rintro _ ⟨x,hx,rfl⟩
    have hg := mem_closedBall.mp (hc hx)
    rw [dist_eq_norm] at hg
    exact (pow_le_pow_left₀ (norm_nonneg _) hg 2).trans hr
  obtain ⟨A,hA,h⟩ := Small.avoid_all Small.two_phase Small.three_phase he hl hh
  refine ⟨fun i => f ⁻¹' A i,?_,?_⟩
  · intro x hx
    obtain ⟨i,hi⟩ := mem_iUnion.mp (hA ⟨x,hx,rfl⟩)
    exact mem_iUnion.mpr ⟨i,hi⟩
  intro i
  apply lt_of_le_of_lt _ (h i)
  apply diam_le_of_forall_dist_le diam_nonneg
  rintro x ⟨a,b⟩ y ⟨u,v⟩
  rw [← dist_sub_right x y c]
  exact dist_le_diam_of_mem (he.isBounded.subset inter_subset_right)
    ⟨a,x,b,rfl⟩ ⟨u,y,v,rfl⟩

theorem middle_reduction : Borsuk4 ↔ Middle3 ∧ Middle4 ∧ Middle5 :=
  middle_of_small fun _ h d _ _ m l => small_radius h d.le m.1 l

#print axioms small_radius
#print axioms middle_reduction
end Settle4
