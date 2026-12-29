import Light

noncomputable section
namespace Five
open Moment Set Metric Submodule
open scoped RealInnerProductSpace

def Foot (q : J → W) (u : W) (e : W) (h H : ℝ) :=
  ‖e‖ = 1 ∧ (∀ i, ⟪e,q i⟫ = -h) ∧ ⟪e,u⟫ = H ∧ 0 ≤ H ∧
  (∀ x : W, ⟪e,x⟫ = 0 → ∀ t : ℝ, ∃ w : W, sum w = t ∧ cols q w = x-(t*h) • e)

variable {q : J → W} {u : W} {m : J → ℝ} {μ R h H : ℝ} {e : W}

lemma select (q : J → W) (u : W) (ha : AffineIndependent ℝ q) :
    ∃ e h H, Foot q u e h H := by
  let V := vectorSpan ℝ (range q)
  have hv : Module.finrank ℝ V = 3 := ha.finrank_vectorSpan (by decide)
  have hv' : Module.finrank ℝ Vᗮ = 1 := by
    have hh := V.finrank_add_finrank_orthogonal
    rw [hv,finrank_euclideanSpace_fin] at hh
    omega
  have ha' : ∃ e ∈ Vᗮ, ‖e‖ = 1 ∧ 0 ≤ ⟪e,u⟫ := by
    have : Nontrivial Vᗮ := Module.finrank_pos_iff.mp (by rw [hv'];decide : 0 < Module.finrank ℝ Vᗮ)
    obtain ⟨a,ha⟩ := exists_ne (0 : Vᗮ)
    let v := ‖a‖⁻¹ • a
    have hv : ‖v‖ = 1 := by
      unfold v;rw [norm_smul,Real.norm_eq_abs,abs_inv,abs_norm,inv_mul_cancel₀ (norm_ne_zero_iff.mpr ha)]
    have he : ‖(v:W)‖ = 1 := hv
    rcases le_total 0 ⟪(v:W),u⟫ with h|h
    · exact ⟨_,v.property,he,h⟩
    exact ⟨-(v:W),Vᗮ.neg_mem v.property,by rw [norm_neg,he],by rw [inner_neg_left];linarith⟩
  obtain ⟨e,he,h1,hp⟩ := ha'
  let a := -⟪e,q 0⟫
  have hs : ℝ ∙ e = Vᗮ := by
    refine eq_of_le_of_finrank_eq ((span_singleton_le_iff_mem _ _).mpr he) ?_
    rw [finrank_span_singleton (by intro h;rw [h,norm_zero] at h1;norm_num at h1 : e ≠ 0),hv']
  have mem (x : W) : ⟪e,x⟫ = 0 ↔ x ∈ V := by
    rw [← mem_orthogonal_singleton_iff_inner_right,hs,orthogonal_orthogonal]
  have direction (i : J) : ⟪e,q i⟫ = -a := by
    have hg := (mem (q i-q 0)).mpr (vsub_mem_vectorSpan ℝ (mem_range_self i) (mem_range_self 0))
    rw [inner_sub_right] at hg
    unfold a;linarith
  refine ⟨e,a,⟪e,u⟫,h1,direction,rfl,hp,?_⟩
  intro x hx t
  let v := x-(t*a) • e
  have hv : v - t • q 0 ∈ V := by
    rw [← mem]
    unfold v
    rw [inner_sub_right,inner_sub_right,real_inner_smul_right,real_inner_smul_right,
      real_inner_self_eq_norm_sq,h1,direction,hx];ring
  have hg (z : W) (hz : z ∈ V) : ∃ w : W, sum w = 0 ∧ cols q w = z := by
    unfold V at hz
    rw [vectorSpan_range_eq_span_range_vsub_right ℝ q 0] at hz
    induction hz using Submodule.span_induction with
    | mem r hr =>
      obtain ⟨i,rfl⟩ := hr
      exact ⟨delta i-delta 0,by simp [sum,delta,Finset.sum_sub_distrib],
        by rw [map_sub,col_delta,col_delta];rfl⟩
    | zero => exact ⟨0,by simp [sum],map_zero _⟩
    | add z y _ _ iz iy =>
      obtain ⟨a,ha,za⟩ := iz
      obtain ⟨b,hb,yb⟩ := iy
      exact ⟨a+b,by simp [sum,Finset.sum_add_distrib] at ha hb ⊢;rw [ha,hb,add_zero],
        by rw [map_add,za,yb]⟩
    | smul s z _ ih =>
      obtain ⟨a,ha,za⟩ := ih
      exact ⟨s • a,by simp [sum,← Finset.mul_sum] at ha ⊢;simp [ha],by rw [map_smul,za]⟩
  obtain ⟨w,hw,hv⟩ := hg _ hv
  refine ⟨w+t • delta 0,?_,?_⟩
  · simp [sum,delta,Finset.sum_add_distrib] at hw ⊢
    rw [hw]
  rw [map_add,hv,map_smul,col_delta,sub_add_cancel]

def projected (q : J → W) (e : W) (h : ℝ) := fun i => q i + h • e

namespace Foot

variable (f : Foot q u e h H) (l : Light q u m μ R)
include f

lemma relation (l : Light q u m μ R) : μ*(H+h) = h := by
  have he := congrArg (fun x => ⟪e,x⟫) l.bal
  simp only [inner_add_right,inner_sum,real_inner_smul_right,f.2.1,f.2.2.1,
    ← Finset.sum_mul,inner_zero_right] at he
  linarith only [he,congrArg (fun s : ℝ => s*h) l.sumw]

lemma pos (l : Light q u m μ R) : 0 ≤ h := by
  have he := f.relation l
  have hp := mul_nonneg l.pos.le f.2.2.2.1
  apply nonneg_of_mul_nonneg_right _ (show 0 < 1-μ by linarith [l.cap])
  linarith

lemma ring4 (l : Light q u m μ R) : Ring4 (projected q e h) (R-h^2) e := by
  refine ⟨?_,f.1,?_⟩
  · intro i
    unfold projected
    rw [norm_add_sq_real,l.sq,norm_smul,Real.norm_eq_abs,abs_of_nonneg (f.pos l),f.1,
      real_inner_smul_right,real_inner_comm,f.2.1]
    ring
  intro i
  simp only [projected,inner_add_right,real_inner_smul_right,real_inner_self_eq_norm_sq,f.1,f.2.1]
  ring

lemma center : ∃ w : W, sum w = 1 ∧ cols (projected q e h) w = 0 := by
  obtain ⟨w,hw,he⟩ := f.2.2.2.2 0 (inner_zero_right e) 1
  refine ⟨w,hw,?_⟩
  simp only [projected,col_eq,smul_add,Finset.sum_add_distrib,← Finset.sum_smul]
  change cols q w + sum w • (h • e) = _
  rw [he,hw,one_mul,one_smul];abel

end Foot

lemma shift_deficit (q : J → W) (e : W) (h : ℝ) :
    deficit (projected q e h) = deficit q := by
  ext i j; simp [deficit,projected]

end Five
