import Operators

noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

def pole : W := (2:ℝ) • ee
def sum (x : W) := ∑ i, x i
def delta (i : J) : W := WithLp.toLp 2 fun j => if i = j then 1 else 0

lemma pole_apply (i : J) : pole i = 1/2 := by norm_num [pole,ee]
lemma sum_pole : sum pole = 2 := by norm_num [sum,pole_apply,Fin.sum_univ_four]
lemma sum_ee : sum ee = 1 := by norm_num [sum,ee,Fin.sum_univ_four]
lemma sum_delta (i : J) : sum (delta i) = 1 := by simp [sum,delta]

lemma proj_eq (x : W) : H0 x = x - sum x • ee := by
  ext i
  rw [H0_apply]
  simp [PiLp.sub_apply,PiLp.smul_apply,ee,sum];ring

lemma pole_inner (x : W) : ⟪pole,x⟫ = sum x / 2 := by
  rw [PiLp.inner_apply]
  simp only [pole_apply,Real.inner_apply,sum,Fin.sum_univ_four];ring

lemma pole_norm : ‖pole‖ = 1 := by
  have he := pole_inner pole
  rw [sum_pole,real_inner_self_eq_norm_sq] at he
  nlinarith [norm_nonneg pole]

lemma pole_proj : H0 pole = 0 := by rw [proj_eq,sum_pole,pole,sub_self]

lemma split_inner (x y : W) :
    ⟪x,y⟫ = ⟪H0 x,H0 y⟫ + ⟪pole,x⟫*⟪pole,y⟫ := by
  rw [H0_symm,H0_twice,proj_eq y,inner_sub_right,real_inner_smul_right,
    pole_inner y,pole,real_inner_smul_left,real_inner_comm ee x]
  ring

lemma delta_dot (i : J) (x : W) : ⟪delta i,x⟫ = x i := by
  simp [PiLp.inner_apply,delta]

lemma flat (x : W) : ⟪ee,H0 x⟫ = 0 := by
  rw [← H0_symm,proj_eq,sum_ee,one_smul,sub_self,inner_zero_left]

lemma split_vec (x : W) : H0 x + ⟪pole,x⟫ • pole = x := by
  rw [proj_eq,pole_inner,pole,smul_smul,div_mul_cancel₀ _ (by norm_num : (2:ℝ) ≠ 0)]
  abel

namespace Spectrum
variable {Z : Op} {n : ℝ} (s : Spectrum (sand Z) n)

def diag (f : ℝ → ℝ) : Op where
  toFun := s.apply f
  map_add' x y := by
    apply s.basis.repr.injective
    ext i
    simp [mul_add]
  map_smul' t x := by
    apply s.basis.repr.injective
    ext i
    simp [mul_left_comm]

lemma diag_eq (f : ℝ → ℝ) (x : W) : s.diag f x = s.apply f x := rfl

lemma inv_root (x : W) : s.apply invRoot (s.apply root x) = x := by
  rw [s.apply_comp,show (fun t => invRoot t * root t) = (fun t => root t * invRoot t) from
    funext fun _ => mul_comm _ _,← s.apply_comp,s.root_inv]

lemma pin (f : ℝ → ℝ) (h : f 0 = 1) : s.apply f pole = pole := by
  apply s.basis.repr.injective
  ext i
  rw [coord]
  have he := s.eig pole i
  simp only [sand,Module.End.mul_apply,pole_proj,map_zero,PiLp.zero_apply] at he
  rcases mul_eq_zero.mp he.symm with a|a
  · rw [a,h,one_mul]
  rw [a,mul_zero]

lemma center (f : ℝ → ℝ) (x : W) (h : f 0 = 1) (hx : sum x = 0) : sum (s.apply f x) = 0 := by
  have he := s.self f pole x
  rw [s.pin _ h,pole_inner,pole_inner,hx] at he
  linarith

end Spectrum
end Five
