import Balanced
import Mathlib.Analysis.InnerProductSpace.Projection.Reflection
import Mathlib.LinearAlgebra.AffineSpace.FiniteDimensional

/-! Three contact coordinates in a prescribed plane. Retain the whole
completion and an actual frame, not only scalar feasibility conditions. -/
noncomputable section
namespace Balanced
open Metric Set Submodule
open scoped RealInnerProductSpace

abbrev Plane := EuclideanSpace ℝ (Fin 2)
abbrev Four := EuclideanSpace ℝ (Fin 4)

def axes {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
    (h : Module.finrank ℝ E = 2) : E ≃ₗᵢ[ℝ] Plane :=
  ((stdOrthonormalBasis ℝ E).reindex (finCongr h)).repr

def horizontal : Plane := !₂[1,0]
def vertical (t : ℝ) : Plane := !₂[0,t]

lemma horiz_unit : ‖horizontal‖ = 1 := by
  apply (sq_eq_sq₀ (norm_nonneg _) zero_le_one).mp
  simp [horizontal,EuclideanSpace.real_norm_sq_eq,Fin.sum_univ_two]

lemma vert_norm (t : ℝ) (hp : 0 ≤ t) : ‖vertical t‖ = t := by
  apply (sq_eq_sq₀ (norm_nonneg _) hp).mp
  simp [vertical,EuclideanSpace.real_norm_sq_eq,Fin.sum_univ_two]

lemma ortho (t : ℝ) : ⟪horizontal,vertical t⟫ = 0 := by
  simp [horizontal,vertical,PiLp.inner_apply,Fin.sum_univ_two]

lemma position {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
    (h : Module.finrank ℝ E = 2) (e m : E) (he : ‖e‖ = 1) (hm : ⟪m,e⟫ = 0) :
    ∃ G : E ≃ₗᵢ[ℝ] Plane, G e = horizontal ∧ G m = vertical ‖m‖ := by
  let f := axes h
  let g := (ℝ ∙ (f e - horizontal))ᗮ.reflection
  have hg : g (f e) = horizontal :=
    reflection_sub (by rw [f.norm_map, he,horiz_unit])
  let j := (ℝ ∙ (g (f m) - vertical ‖m‖))ᗮ.reflection
  have hj : j (g (f m)) = vertical ‖m‖ :=
    reflection_sub (by rw [g.norm_map, f.norm_map, vert_norm _ (norm_nonneg m)])
  have heq : j horizontal = horizontal := by
    apply reflection_mem_subspace_eq_self
    rw [mem_orthogonal_singleton_iff_inner_left,inner_sub_right,ortho,← hg,
      g.inner_map_map,f.inner_map_map,real_inner_comm,hm,sub_zero]
  exact ⟨(f.trans g).trans j, by change j (g (f e)) = _;rw [hg,heq],hj⟩

def uv (W : Submodule ℝ Four) (F : W ≃ₗᵢ[ℝ] Plane) (x : Four) : Plane :=
  F (W.orthogonalProjectionOnto x)

def coord (a b : ℝ) : Plane := !₂[a,b]

structure Parameters (K : Set Four) (o : Four) (D R : ℝ) (W : Submodule ℝ Four)
    (F : W ≃ₗᵢ[ℝ] Plane) (G : Wᗮ ≃ₗᵢ[ℝ] Plane) (a b c : ℝ) (e m : Four) : Prop where
  direction : e ∈ Wᗮ
  unit : Pair K o D R e m
  horizontal_m : uv W F m = coord a b
  vertical_m : uv Wᗮ G m = vertical c
  nonneg : 0 ≤ c
  bound : a^2 + b^2 + c^2 ≤ R^2-D^2/4
  plus : uv Wᗮ G (m+(D/2) • e) = coord (D/2) c
  minus : uv Wᗮ G (m-(D/2) • e) = coord (-(D/2)) c
  contacts : ∀ p ∈ K, p-o ∈ W → ‖coord a b - uv W F (p-o)‖^2 + c^2 ≤ 3*D^2/4

lemma decompose (W : Submodule ℝ Four) (F : W ≃ₗᵢ[ℝ] Plane) (G : Wᗮ ≃ₗᵢ[ℝ] Plane)
    (x : Four) : ‖x‖^2 = ‖uv W F x‖^2 + ‖uv Wᗮ G x‖^2 := by
  rw [uv,uv,F.norm_map,G.norm_map,W.norm_sq_eq_add_norm_sq_projection]

lemma pair_parameters {K : Set Four} {o e m : Four} {D R : ℝ} (hd : diam K = D)
    (hk : IsCompact K) (W : Submodule ℝ Four) (F : W ≃ₗᵢ[ℝ] Plane)
    (hu : Module.finrank ℝ Wᗮ = 2) (h : Pair K o D R e m) (he : e ∈ Wᗮ) :
    ∃ (G : Wᗮ ≃ₗᵢ[ℝ] Plane) (a b c : ℝ), Parameters K o D R W F G a b c e m := by
  let u : Wᗮ := ⟨e,he⟩
  let w := Wᗮ.orthogonalProjectionOnto m
  have ho : ⟪w,u⟫ = 0 := by
    rw [show w = Wᗮ.orthogonalProjectionOnto m from rfl,inner_orthogonalProjectionOnto_eq_of_mem_right]
    exact h.2.1
  obtain ⟨G,hG,hG'⟩ := position hu u w h.1 ho
  have hes : Wᗮ.orthogonalProjectionOnto e = u :=
    Wᗮ.orthogonalProjectionOnto_mem_subspace_eq_self u
  have H (s : ℝ) : uv Wᗮ G (m+s • e) = coord s ‖w‖ := by
    rw [uv,map_add,map_smul,hes,map_add,map_smul,hG,hG']
    ext i;fin_cases i <;> simp [vertical,horizontal,coord]
  let a := (uv W F m) 0
  let b := (uv W F m) 1
  have Hm : uv W F m = coord a b := by ext i;fin_cases i <;> rfl
  refine ⟨G,a,b,‖w‖,he,h,Hm,hG',norm_nonneg _,?_,H _,by rw [sub_eq_add_neg, ← neg_smul,H],?_⟩
  · have hr := h.2.2.1
    rw [decompose W F G,Hm,show uv Wᗮ G m = _ from hG',vert_norm _ (norm_nonneg w)] at hr
    simpa [EuclideanSpace.real_norm_sq_eq,coord,Fin.sum_univ_two] using hr
  intro p hp hW
  have hdist := (dist_le_diam_of_mem hk.isBounded h.2.2.2.1 hp).trans hd.le
  have Hdist := pow_le_pow_left₀ dist_nonneg hdist 2
  rw [dist_eq_norm,show o+m+(D/2) • e-p = (m+(D/2) • e)-(p-o) by abel,
    decompose W F G] at Hdist
  have hsub (x y : Four) (S : Submodule ℝ Four) (L : S ≃ₗᵢ[ℝ] Plane) :
      uv S L (x-y) = uv S L x - uv S L y := by unfold uv;rw [map_sub,map_sub]
  have h0 : uv Wᗮ G (p-o) = 0 := by
    rw [uv,W.orthogonalProjectionOnto_orthogonal_apply_eq_zero hW,map_zero]
  have h1 : uv W F (m+(D/2) • e) = coord a b := by
    rw [← Hm,uv,map_add,map_smul,W.orthogonalProjectionOnto_apply_of_mem_orthogonal he,
      smul_zero,add_zero];rfl
  have Hc : ‖coord (D/2) ‖w‖‖^2 = (D/2)^2+‖w‖^2 := by
    simp [coord,EuclideanSpace.real_norm_sq_eq,Fin.sum_univ_two]
  rw [hsub,hsub _ _ _ G,H,h0,sub_zero,h1,Hc] at Hdist
  linarith

end Balanced
