import Grid
import Shifted

noncomputable section
namespace Five
open Moment Set Metric
open scoped RealInnerProductSpace

variable {X : Set W} {p : J → W} {u : W} {m : J → ℝ} {μ R : ℝ}

theorem backed (hx : Unit X) (hq : ∀ i, p i ∈ X) (hu : u ∈ X)
    (l : Light p u m μ R) (ha : AffineIndependent ℝ p) (hl : 3659/10000 ≤ R)
    (hball : ∀ x ∈ X, ‖x‖^2 ≤ R) : Context.covered X := by
  obtain ⟨e,h,H,f⟩ := select p u ha
  have hp := f.pos l
  rcases le_or_gt (36384/100000) (R-h^2) with hs|hs
  · exact high_S hx hq l f hl hs
  have hh : 16*h^2 ≤ R := by
    have ht : 4*h ≤ H := by
      linarith only [f.relation l,mul_le_mul_of_nonneg_right l.cap (add_nonneg f.2.2.2.1 hp)]
    have he := real_inner_le_norm e u
    rw [f.2.2.1,f.1,one_mul] at he
    linarith only [pow_le_pow_left₀ (mul_nonneg (by norm_num) hp) (ht.trans he) 2,l.last]
  have hr : R ≤ 3884/10000 := by linarith
  obtain ⟨c,b,v⟩ := select_band hl hr hp hh hs
  let ctx := v.model l f
  apply back (o := -(h • e)) hx
  apply ctx.generalized v.check
  · rintro _ ⟨x,hx',rfl⟩ i
    dsimp only [projected]
    rw [sub_neg_eq_add,add_sub_add_right_eq_sub,← dist_eq_norm];exact hx x hx' _ (hq i)
  · rintro _ ⟨x,hx',rfl⟩
    have hx0 : ‖x‖ ≤ 5/8 := le_of_sq_le_sq (by linarith [hball x hx']) (by norm_num)
    have hc : ‖x- -(h • e)‖ ≤ 5/8 + 156/1000 := by
      rw [sub_neg_eq_add]
      refine (norm_add_le _ _).trans (add_le_add hx0 ?_)
      rw [norm_smul,f.1,mul_one,Real.norm_eq_abs,abs_of_nonneg hp]
      exact v.z.trans v.up
    dsimp
    linarith only [pow_le_pow_left₀ (norm_nonneg _) hc 2]
  · rintro _ ⟨x,hx',rfl⟩
    have ht := abs_real_inner_le_norm e x
    rw [f.1,one_mul,abs_le] at ht
    have hx0 : ‖x‖ ≤ 5/8 := le_of_sq_le_sq (by linarith [hball x hx']) (by norm_num)
    dsimp
    rw [sub_neg_eq_add,inner_add_right,real_inner_smul_right,real_inner_self_eq_norm_sq,f.1,
      Cell.floor,ite_eq_right v.pos]
    push_cast;linarith
  intro d
  rintro _ ⟨x,hx',rfl⟩
  dsimp
  rw [sub_neg_eq_add]
  exact translate_rule v f l ctx d hs.le (hball _ hx') (by rw [← dist_eq_norm];exact hx x hx' _ hu)

lemma shift_affine (q : Fin 5 → W) (h : AffineIndependent ℝ q) (c : W) :
    AffineIndependent ℝ (fun i => q i-c) := by
  rw [affineIndependent_iff_linearIndependent_vsub ℝ _ 0] at *
  simpa only [vsub_eq_sub,sub_sub_sub_cancel_right] using h

lemma five (hx : Unit X) (p : Fin 5 → W) (w : Fin 5 → ℝ)
    (ha : AffineIndependent ℝ p) (hp : ∀ i, p i ∈ X) (hr : ∀ i, ‖p i‖^2 = R)
    (hw : ∀ i, 0 < w i) (hs : ∑ i,w i = 1) (hm : ∑ i,w i • p i = 0)
    (hl : 3659/10000 ≤ R) (hball : ∀ x ∈ X, ‖x‖^2 ≤ R) : Context.covered X := by
  obtain ⟨i,hi⟩ := Finite.exists_min w
  let σ : Equiv.Perm (Fin 5) := Equiv.swap (Fin.last 4) i
  have hσ : σ (Fin.last 4) = i := Equiv.swap_apply_left _ _
  let f : J ↪ Fin 5 := ⟨fun j => σ j.castSucc,σ.injective.comp (Fin.castSucc_injective 4)⟩
  have h₁ := (Equiv.sum_comp σ w).trans hs
  have h₂ := (Equiv.sum_comp σ (fun j => w j • p j)).trans hm
  rw [Fin.sum_univ_castSucc, hσ] at h₁ h₂
  have hd (i j : Fin 5) : ‖p i-p j‖ ≤ 1 := by rw [← dist_eq_norm];exact hx _ (hp i) _ (hp j)
  have he : Light (p ∘ f) (p i) (w ∘ f) (w i) R :=
    ⟨hw i,fun j => hi (f j),h₁,h₂,fun j => hr (f j),hr i,
      fun a b => hd (f a) (f b),fun j => hd (f j) i⟩
  exact backed hx (fun j => hp (f j)) (hp i) he (ha.comp_embedding f) hl hball

end Five

namespace Settle4
open Set Metric

theorem five_uniform (X : Set E) (hx : IsCompact X) (hd : diam X = 1) (c : E)
    (R : ℝ) (hm : IsMinBall X c R) (hl : 3659/10000 ≤ R^2) (hc : ContactRep X c R 5) :
    ∃ A : Fin 5 → Set E, X ⊆ ⋃ i, A i ∧ ∀ i, diam (A i ∩ X) ≤ 99999/100000 := by
  obtain ⟨p,w,ha,hp,hr,hw,hs,hb⟩ := hc
  have hu : Five.Unit X := fun _ h _ g => (dist_le_diam_of_mem hx.isBounded h g).trans hd.le
  apply Five.back (o := c) hu
  apply Five.five (hu.sub c) _ w (Five.shift_affine p ha c) (fun i => ⟨_,hp i,rfl⟩)
    (fun i => by rw [← dist_eq_norm,hr]) hw hs _ hl
  · rintro _ ⟨x,hx,rfl⟩
    dsimp
    rw [← dist_eq_norm]
    exact pow_le_pow_left₀ dist_nonneg (hm.1 hx) 2
  simp only [smul_sub,Finset.sum_sub_distrib,← Finset.sum_smul,hb,hs,one_smul,sub_self]

theorem five_rule : P7Rule (3659/10000) := by
  intro X hx hd c R hm hl hc
  obtain ⟨A,hA,h⟩ := five_uniform X hx hd c R hm hl hc
  exact ⟨A,hA,fun i => (h i).trans_lt (by norm_num)⟩

theorem large_reduction : Borsuk4 ↔ Open3 ∧ Open4 (36384/100000) ∧ Open5 (3659/10000) :=
  borsuk4_iff_open _ _ four_rule five_rule

#print axioms five_uniform
#print axioms large_reduction
end Settle4
