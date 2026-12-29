import Anchor
import Mathlib.Analysis.Normed.Module.Convex

noncomputable section
namespace Five
open Moment Set Metric
open scoped RealInnerProductSpace

lemma back {X : Set W} {o : W} (hx : Unit X) (h : Context.covered ((fun x => x-o) '' X)) :
    Context.covered X := by
  obtain ⟨A,hc,h⟩ := h
  refine ⟨fun i => (fun x => x-o) ⁻¹' A i,?_,?_⟩
  · intro x hx
    obtain ⟨i,hi⟩ := mem_iUnion.mp (hc ⟨x,hx,rfl⟩)
    exact mem_iUnion.mpr ⟨i,hi⟩
  intro i
  have hb : Bornology.IsBounded (A i ∩ (fun x => x-o) '' X) := by
    apply Bornology.IsBounded.subset _ inter_subset_right
    refine Metric.isBounded_iff.mpr ⟨1,?_⟩
    rintro _ ⟨x,h,rfl⟩ _ ⟨y,k,rfl⟩
    rw [dist_sub_right];exact hx _ h _ k
  apply diam_le_of_forall_dist_le (by norm_num)
  rintro x ⟨a,b⟩ y ⟨u,v⟩
  rw [← dist_sub_right x y o]
  exact (dist_le_diam_of_mem hb ⟨a,x,b,rfl⟩ ⟨u,y,v,rfl⟩).trans (h i)

lemma Unit.sub {X : Set W} (h : Unit X) (o : W) : Unit ((fun x => x-o) '' X) := by
  rintro _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩;rw [dist_sub_right];exact h _ hx _ hy

lemma Unit.bounded {X : Set W} (h : Unit X) : Bornology.IsBounded X :=
  Metric.isBounded_iff.mpr ⟨1,h⟩

theorem balanced_four {X : Set W} (hx : Unit X) (q : J → W) (w : J → ℝ)
    (o : W) (R : ℝ) (hw : ∀ i, 0 < w i) (hs : ∑ i,w i = 1) (hm : ∑ i,w i • q i = o)
    (he : ∀ i,dist (q i) o = R) (hk : 36384/100000 ≤ R^2)
    (hp : ∀ i j, dist (q i) (q j) ≤ 1) (hd : ∀ x ∈ X, ∀ i, dist x (q i) ≤ 1) :
    Context.covered X := by
  let p := fun i => q i-o
  have hg : Weighted p w := by
    refine ⟨hw,hs,?_⟩
    simp only [p,smul_sub,Finset.sum_sub_distrib,← Finset.sum_smul,hs,hm,one_smul,sub_self]
  apply back (o := o) hx
  apply anchored (hx.sub o) hg _ _ hk
  · rintro _ ⟨x,hx,rfl⟩ i
    unfold p;rw [← dist_eq_norm,dist_sub_right];exact hd x hx i
  · intro i j
    unfold p;rw [← dist_eq_norm,dist_sub_right];exact hp _ _
  intro i
  unfold p;rw [← dist_eq_norm,he]

lemma hull_unit {X : Set W} (hx : Unit X) : Unit (closedConvexHull ℝ X) := by
  rw [closedConvexHull_eq_closure_convexHull]
  have hb := isBounded_convexHull.mpr hx.bounded
  intro x h y k
  apply (dist_le_diam_of_mem hb.closure h k).trans
  rw [diam_closure,convexHull_diam]
  exact diam_le_of_forall_dist_le zero_le_one hx

lemma card (q : J → W) {n : ℕ} (p : Fin n → W) (ha : AffineIndependent ℝ p)
    (hp : ∀ i,p i ∈ range q) : n ≤ 4 := by
  choose f hf using hp
  have h : Function.Injective f := by
    intro i j e
    apply ha.injective
    rw [← hf i,← hf j,e]
  simpa [J] using Fintype.card_le_of_injective f h

end Five

namespace Settle4
open Set Metric

theorem four_anchors (X : Set E) (hb : Bornology.IsBounded X) (hd : diam X = 1)
    (q : Fin 4 → E) (hq : ∀ i, q i ∈ closedConvexHull ℝ X) (c : E) (R : ℝ)
    (h : IsMinBall (range q) c R) (hk : 36384/100000 ≤ R^2) :
    ∃ A : Fin 5 → Set E, X ⊆ ⋃ i, A i ∧ ∀ i, diam (A i ∩ X) ≤ 99999/100000 := by
  have hx : Five.Unit X := fun _ h _ g => (dist_le_diam_of_mem hb h g).trans hd.le
  have hc := Five.hull_unit hx
  have hu : range q ⊆ closedConvexHull ℝ X := range_subset_iff.mpr hq
  have he : diam (range q) ≤ 1 :=
    diam_le_of_forall_dist_le zero_le_one (fun _ a _ b => hc _ (hu a) _ (hu b))
  obtain ⟨n,hn,_,hg,p,w,ha,hp,hr,hw,hs,hm⟩ := contact_normal_form _ (finite_range q).isCompact
    he (range_nonempty q) c R h
  have hl := Five.card q p ha hp
  have hn' : n = 4 := by
    interval_cases n <;> norm_num at hg ⊢ <;> linarith
  subst n
  exact Five.balanced_four hx p w c R hw hs hm hr hk
    (fun i j => hc _ (hu (hp i)) _ (hu (hp j)))
    (fun x h i => hc _ (subset_closedConvexHull h) _ (hu (hp i)))

theorem four_rule : T4Rule (36384/100000) := by
  rintro X hx hd c R _ hk ⟨p,w,_,hp,hr,hw,hs,hm⟩
  have hu : Five.Unit X := fun _ h _ g => (dist_le_diam_of_mem hx.isBounded h g).trans hd.le
  obtain ⟨A,ha,hb⟩ := Five.balanced_four hu p w c R hw hs hm hr hk
    (fun i j => hu _ (hp i) _ (hp j)) (fun x h i => hu _ h _ (hp i))
  exact ⟨A,ha,fun i => (hb i).trans_lt (by norm_num)⟩

#print axioms four_anchors
#print axioms four_rule
end Settle4
