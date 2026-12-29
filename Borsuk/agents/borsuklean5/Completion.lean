import Width

/-! Complete in the ambient space only after adjoining the concentric
closed ball of radius D−R. This enforces the original radius constraint. -/
namespace Balanced
open Set Metric
open scoped RealInnerProductSpace

variable {E : Type*} [NormedAddCommGroup E]
    {D R : ℝ} {K X : Set E} {p q z c : E}

lemma maximal (hD : 0 < D) (h : BoundedBy D X) : ∃ K : Set E, X ⊆ K ∧ Full D K := by
  let S := {K : Set E | BoundedBy D K}
  have chain (C : Set (Set E)) (hc : C ⊆ S) (ht : IsChain (· ⊆ ·) C)
      (_ : C.Nonempty) : ∃ ub ∈ S, ∀ s ∈ C, s ⊆ ub := by
    refine ⟨⋃₀ C,?_,fun _ hs => subset_sUnion_of_mem hs⟩
    intro x hx y hy
    obtain ⟨A,hA,hx⟩ := mem_sUnion.mp hx
    obtain ⟨B,hB,hy⟩ := mem_sUnion.mp hy
    obtain ⟨T,hT,ha,hb⟩ := ht.directedOn _ hA _ hB
    exact (show BoundedBy D T from hc hT) x (ha hx) y (hb hy)
  obtain ⟨K,hx,hk⟩ := zorn_subset_nonempty S chain X h
  refine ⟨K,hx,hk.1,?_⟩
  intro p hp
  have he : insert p K ∈ S := by
    rintro x (rfl|hx) y (rfl|hy)
    · simpa using hD.le
    · exact hp _ hy
    · rw [dist_comm]; exact hp _ hx
    exact hk.1 _ hx _ hy
  exact hk.2 he (subset_insert _ _) (mem_insert _ _)

lemma Full.closed (h : Full D K) : IsClosed K := by
  have eq : K = ⋂ q ∈ K, closedBall q D := by
    ext x; simp only [mem_iInter,mem_closedBall]
    exact ⟨h.bound _ , h.add _⟩
  rw [eq]
  exact isClosed_iInter fun _ => isClosed_iInter fun _ => isClosed_closedBall

lemma enlarge (h : BoundedBy D X) (hc : X ⊆ closedBall c R) (hR : D/2 ≤ R) :
    BoundedBy D (X ∪ closedBall c (D-R)) := by
  have aux {x y : E} (hx : x ∈ X) (hy : y ∈ closedBall c (D-R)) : dist x y ≤ D := by
    have H := mem_closedBall.mp (hc hx)
    have G := mem_closedBall.mp hy
    linarith only [H,G,dist_triangle_right x y c]
  rintro p (hp|hp) q (hq|hq)
  · exact h _ hp _ hq
  · exact aux hp hq
  · rw [dist_comm]; exact aux hq hp
  linarith only [mem_closedBall.mp hp,mem_closedBall.mp hq,dist_triangle_right p q c,hR]

variable [InnerProductSpace ℝ E]

lemma enclosed (h : BoundedBy D K) (hc : closedBall c (D-R) ⊆ K)
    (hR : 0 ≤ R) (hD : R ≤ D) : K ⊆ closedBall c R := by
  intro x hx
  rw [mem_closedBall,dist_eq_norm]
  by_contra! h'
  let u := x-c
  have hp : 0 < ‖u‖ := hR.trans_lt h'
  let a := (D-R)/‖u‖
  have ha : 0 ≤ a := div_nonneg (sub_nonneg.mpr hD) hp.le
  have he : a*‖u‖ = D-R := div_mul_cancel₀ _ hp.ne'
  have hy : c-a • u ∈ closedBall c (D-R) := by
    rw [mem_closedBall,dist_eq_norm,sub_right_comm,sub_self,zero_sub,norm_neg,
      norm_smul,Real.norm_eq_abs,abs_of_nonneg ha,he]
  have hh := h _ hx _ (hc hy)
  have heq : x - (c-a • u) = (1+a) • u := by rw [add_smul,one_smul];unfold u;abel
  rw [dist_eq_norm,heq,norm_smul,Real.norm_eq_abs,abs_of_pos (by linarith : 0 < 1+a)] at hh
  change R < ‖u‖ at h'
  linarith

theorem completion [FiniteDimensional ℝ E] (hx : IsCompact X) (hd : diam X = D) (hD : 0 < D)
    (hc : X ⊆ closedBall c R) (hR : D/2 ≤ R) (hu : R ≤ D) :
    ∃ K : Set E, X ⊆ K ∧ c ∈ K ∧ IsCompact K ∧ diam K = D ∧ K ⊆ closedBall c R ∧ Full D K := by
  have b : BoundedBy D X := fun _ h _ g => (dist_le_diam_of_mem hx.isBounded h g).trans hd.le
  obtain ⟨K,hk,h⟩ := maximal hD (enlarge b hc hR)
  have i : X ⊆ K := subset_union_left.trans hk
  have j : closedBall c (D-R) ⊆ K := subset_union_right.trans hk
  have r := enclosed h.bound j (by linarith) hu
  have cmp := (isCompact_closedBall c R).of_isClosed_subset h.closed r
  exact ⟨K,i,j (mem_closedBall_self (sub_nonneg.mpr hu)),cmp,
    le_antisymm (diam_le_of_forall_dist_le hD.le h.bound)
      (hd.ge.trans (diam_mono i cmp.isBounded)),r,h⟩

end Balanced
