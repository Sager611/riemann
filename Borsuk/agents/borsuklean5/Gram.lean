import Diagonal

/-! No change-of-frame axiom. Extend the projected Gram identity by
one chosen normal, then divide by the positive spectral square root. -/
noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

def cols (p : J → W) : Op where
  toFun x := ∑ i, x i • p i
  map_add' x y := by simp [add_smul,Finset.sum_add_distrib]
  map_smul' t x := by simp [Finset.smul_sum,mul_smul]

lemma col_eq (p : J → W) (x : W) : cols p x = ∑ i, x i • p i := rfl
lemma col_delta (p : J → W) (i : J) : cols p (delta i) = p i := by
  simp [col_eq,delta,ite_smul]

def deficit (p : J → W) : Mat ℝ :=
  Matrix.of fun i j => if i = j then 0 else 1 - ‖p i - p j‖^2

lemma deficit_ok {p : J → W} (h : ∀ i j, ‖p i - p j‖ ≤ 1) : Deficit (deficit p) := by
  constructor
  · intro i j
    simp only [deficit,Matrix.of_apply]
    split
    · exact le_rfl
    nlinarith [h i j,norm_nonneg (p i-p j)]
  · intro i; simp [deficit]
  intro i j
  simp [deficit,eq_comm,norm_sub_rev (p j) (p i)]

structure Ring4 (p : J → W) (S : ℝ) (e : W) : Prop where
  sq : ∀ i, ‖p i‖^2 = S
  unit : ‖e‖ = 1
  ortho : ∀ i, ⟪e,p i⟫ = 0

namespace Ring4

variable {p : J → W} {S : ℝ} {e : W} {n : ℝ}

lemma gram (h : Ring4 p S e) (i j : J) :
    2*⟪p i,p j⟫ = (if i = j then 1 else 0) + deficit p i j - (1-2*S) := by
  by_cases he : i = j
  · subst j
    simp [deficit,h.sq]
  simp [deficit,he,norm_sub_sq_real,h.sq];ring

lemma bilinear (h : Ring4 p S e) (x y : W) :
    2*⟪cols p x,cols p y⟫ = ⟪x,y⟫+⟪x,op (deficit p) y⟫-(1-2*S)*sum x*sum y := by
  rw [col_eq,col_eq,pairing,PiLp.inner_apply x y]
  have he (i : J) :
      2*⟪x i • p i,∑ j, y j • p j⟫ =
        ⟪x i,y i⟫ + (∑ j,x i*y j*deficit p i j) - (1-2*S)*x i*sum y := by
    have hh : ⟪x i,y i⟫ = ∑ j : J, x i*y j*(if i=j then 1 else 0) := by
      simp [mul_comm]
    rw [hh,inner_sum,Finset.mul_sum,← Finset.sum_add_distrib,sum,Finset.mul_sum,← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro j _
    rw [real_inner_smul_left, real_inner_smul_right]
    linarith only [congrArg (fun t : ℝ => x i*y j*t) (h.gram i j)]
  rw [sum_inner,Finset.mul_sum]
  simp only [he,Finset.sum_sub_distrib,Finset.sum_add_distrib,← Finset.sum_mul,← Finset.mul_sum]
  rfl

lemma col_orth (h : Ring4 p S e) (x : W) : ⟪e,cols p x⟫ = 0 := by
  simp [col_eq,inner_sum,real_inner_smul_right,h.ortho]

def extended (p : J → W) (e : W) : Op where
  toFun x := Real.sqrt 2 • cols p (H0 x) + ⟪pole,x⟫ • e
  map_add' x y := by simp [map_add,smul_add,inner_add_right,add_smul];abel
  map_smul' t x := by simp [real_inner_smul_right,smul_add,smul_smul,mul_comm]

lemma extended_eq (p : J → W) (e x : W) :
    extended p e x = Real.sqrt 2 • cols p (H0 x) + ⟪pole,x⟫ • e := rfl

lemma extended_dot (h : Ring4 p S e) (x y : W) :
    ⟪extended p e x,extended p e y⟫ = ⟪x,y+sand (op (deficit p)) y⟫ := by
  have he := h.bilinear (H0 x) (H0 y)
  rw [show sum (H0 x) = 0 from H0_sum x] at he
  have hp := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  rw [extended_eq,extended_eq,inner_add_left,inner_add_right,inner_add_right,
    inner_add_right,split_inner x y]
  simp only [real_inner_smul_left,real_inner_smul_right,
    h.col_orth,real_inner_self_eq_norm_sq,h.unit,sand,
    Module.End.mul_apply,← H0_symm x]
  rw [real_inner_comm e (cols p (H0 x)),h.col_orth]
  linarith only [he,congrArg (fun t : ℝ => t*⟪cols p (H0 x),cols p (H0 y)⟫) hp]

def rotation (h : Ring4 p S e) (s : Spectrum (sand (op (deficit p))) n) :
    W ≃ₗᵢ[ℝ] W := by
  let f := (extended p e).comp (s.diag Spectrum.invRoot)
  have he (x : W) : ‖f x‖ = ‖x‖ := by
    apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    rw [← real_inner_self_eq_norm_sq,← real_inner_self_eq_norm_sq]
    unfold f
    rw [LinearMap.comp_apply,s.diag_eq,h.extended_dot,← s.root_root, s.root_inv,
      ← s.self, s.root_inv]
  let g : W →ₗᵢ[ℝ] W := ⟨f,he⟩
  exact LinearIsometryEquiv.ofSurjective g
    (LinearMap.surjective_of_injective g.injective)

end Ring4
end Five
