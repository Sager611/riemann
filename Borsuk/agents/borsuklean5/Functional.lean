import Scalar
import Mathlib.Analysis.InnerProductSpace.Spectrum

/-! Spectral calculus used for the anchor and fifth-contact inequalities. -/
noncomputable section
namespace Five
open scoped RealInnerProductSpace
abbrev W := EuclideanSpace ℝ (Fin 4)
abbrev Op := W →ₗ[ℝ] W

structure Spectrum (M : Op) (n : ℝ) where
  basis : OrthonormalBasis (Fin 4) ℝ W
  ev : Fin 4 → ℝ
  eig : ∀ x i, basis.repr (M x) i = ev i * basis.repr x i
  bound : ∀ i, |ev i| ≤ n
  small : n < 1

namespace Spectrum
variable {M : Op} {n : ℝ}

def build (h : M.IsSymmetric) (hb : ∀ x, ‖M x‖ ≤ n*‖x‖) (hn : n < 1) :
    Spectrum M n := by
  have hd : Module.finrank ℝ W = 4 := finrank_euclideanSpace_fin
  let b := h.eigenvectorBasis hd
  refine ⟨b,h.eigenvalues hd,h.eigenvectorBasis_apply_self_apply hd,?_,hn⟩
  intro i
  have he : M (b i) = (h.eigenvalues hd i) • b i := h.apply_eigenvectorBasis hd i
  have ht := hb (b i)
  rwa [he,norm_smul,Real.norm_eq_abs,b.norm_eq_one,mul_one,mul_one] at ht

variable (s : Spectrum M n)

def apply (f : ℝ → ℝ) (x : W) : W :=
  s.basis.repr.symm (WithLp.toLp 2 fun i => f (s.ev i) * s.basis.repr x i)

@[simp] lemma coord (f : ℝ → ℝ) (x : W) (i : Fin 4) :
    s.basis.repr (s.apply f x) i = f (s.ev i) * s.basis.repr x i := by
  unfold apply;rw [LinearIsometryEquiv.apply_symm_apply]

lemma self (f : ℝ → ℝ) (x y : W) : ⟪s.apply f x,y⟫ = ⟪x,s.apply f y⟫ := by
  rw [← s.basis.repr.inner_map_map (s.apply f x) y,
    ← s.basis.repr.inner_map_map x (s.apply f y),PiLp.inner_apply,PiLp.inner_apply]
  apply Finset.sum_congr rfl
  intro i _
  rw [coord,coord,Real.inner_apply,Real.inner_apply];ring

lemma apply_bound {f g : ℝ → ℝ} {a : ℝ} (ha : 0 ≤ a)
    (h : ∀ t, |t| ≤ n → |f t - g t| ≤ a) (x : W) :
    ‖s.apply f x - s.apply g x‖ ≤ a * ‖x‖ := by
  apply le_of_sq_le_sq _ (mul_nonneg ha (norm_nonneg _))
  rw [← s.basis.repr.norm_map (s.apply f x-s.apply g x),
    ← s.basis.repr.norm_map x, mul_pow,EuclideanSpace.real_norm_sq_eq,
    EuclideanSpace.real_norm_sq_eq,Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [map_sub,PiLp.sub_apply,coord,coord,← sub_mul,mul_pow]
  exact mul_le_mul_of_nonneg_right
    (by simpa only [sq_abs] using pow_le_pow_left₀ (abs_nonneg _) (h _ (s.bound i)) 2)
    (sq_nonneg _)

lemma ev_pos (i : Fin 4) : 0 < 1 + s.ev i := by linarith [(abs_le.mp (s.bound i)).1,s.small]

def root (t : ℝ) : ℝ := Real.sqrt (1+t)
def invRoot (t : ℝ) := 1 / root t
def inv (t : ℝ) := 1 / (1+t)

lemma apply_id (x : W) : s.apply (fun _ => 1) x = x := by
  apply s.basis.repr.injective
  ext i;rw [coord,one_mul]

lemma apply_comp (f g : ℝ → ℝ) (x : W) :
    s.apply f (s.apply g x) = s.apply (fun t => f t*g t) x := by
  apply s.basis.repr.injective
  ext i;rw [coord,coord,coord,mul_assoc]

lemma root_root (x : W) : s.apply root (s.apply root x) = x + M x := by
  apply s.basis.repr.injective
  ext i
  rw [coord,coord,map_add,PiLp.add_apply,s.eig,← mul_assoc,← sq,root,
    Real.sq_sqrt (s.ev_pos i).le];ring

lemma root_inv (x : W) : s.apply root (s.apply invRoot x) = x := by
  apply s.basis.repr.injective
  ext i
  rw [coord,coord,invRoot,← mul_assoc,mul_one_div,root,
    div_self (Real.sqrt_pos.mpr (s.ev_pos i)).ne',one_mul]

lemma inv_inv (x : W) : s.apply invRoot (s.apply invRoot x) = s.apply inv x := by
  apply s.basis.repr.injective
  ext i
  rw [coord,coord,coord,invRoot,← mul_assoc,← sq,div_pow,one_pow,root,
    Real.sq_sqrt (s.ev_pos i).le];rfl

end Spectrum
end Five
