import Shift

noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

abbrev Perm := Equiv.Perm J
def turn (σ : Perm) : W ≃ₗᵢ[ℝ] W where
  toFun x := WithLp.toLp 2 fun i => x (σ i)
  invFun x := WithLp.toLp 2 fun i => x (σ.symm i)
  left_inv x := by ext i; simp
  right_inv x := by ext i; simp
  map_add' x y := by ext i; rfl
  map_smul' t x := by ext i; rfl
  norm_map' x := by
    apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
    rw [EuclideanSpace.real_norm_sq_eq,EuclideanSpace.real_norm_sq_eq]
    exact Equiv.sum_comp σ (fun i => (x i)^2)

@[simp] lemma turn_pt (σ : Perm) (x : W) (i : J) : turn σ x i = x (σ i) := rfl
@[simp] lemma turn_sum (σ : Perm) (x : W) : sum (turn σ x) = sum x := Equiv.sum_comp σ _
@[simp] lemma turn_ee (σ : Perm) : turn σ ee = ee := by ext i; rfl
@[simp] lemma turn_pole (σ : Perm) : turn σ pole = pole := by simp [pole]
lemma turn_H0 (σ : Perm) (x : W) : turn σ (H0 x) = H0 (turn σ x) := by simp [proj_eq]

lemma permute (p : J → W) (σ : Perm) (i j : J) :
    deficit (p ∘ σ) i j = deficit p (σ i) (σ j) := by simp [deficit,σ.injective.eq_iff]

lemma rows_permute (p : J → W) (σ : Perm) (i : J) :
    ∑ j, deficit (p ∘ σ) i j = ∑ j, deficit p (σ i) j := by
  simp only [permute];exact Equiv.sum_comp σ _

lemma total_permute (p : J → W) (σ : Perm) :
    totalD (deficit (p ∘ σ)) = totalD (deficit p) := by
  simp only [totalD,rows_permute]
  rw [Equiv.sum_comp σ (fun i => ∑ j, deficit p i j)]

lemma turned_op (p : J → W) (σ : Perm) (x : W) :
    op (deficit (p ∘ σ)) (turn σ x) = turn σ (op (deficit p) x) := by
  ext i
  simp only [op_apply,turn_pt,permute]
  exact Equiv.sum_comp σ (fun j => deficit p (σ i) j*x j)

lemma turned_sand (p : J → W) (σ : Perm) (x : W) :
    sand (op (deficit (p ∘ σ))) (turn σ x) = turn σ (sand (op (deficit p)) x) := by
  simp only [sand,Module.End.mul_apply,← turn_H0,turned_op]

lemma turned_col (p : J → W) (σ : Perm) (x : W) :
    cols (p ∘ σ) (turn σ x) = cols p x := Equiv.sum_comp σ (fun j => x j • p j)

namespace Ring4

variable {p : J → W} {S : ℝ} {e : W} {n : ℝ} (h : Ring4 p S e)
    (s : Spectrum (sand (op (deficit p))) n)

lemma perm (h : Ring4 p S e) (σ : Perm) : Ring4 (p ∘ σ) S e :=
  ⟨fun i => h.sq (σ i),h.unit,fun i => h.ortho (σ i)⟩

def reorder (σ : Perm) : Spectrum (sand (op (deficit (p ∘ σ)))) n where
  basis := s.basis.map (turn σ)
  ev := s.ev
  eig := by
    intro x i
    obtain ⟨x,rfl⟩ := (turn σ).surjective x
    rw [turned_sand]
    simp [OrthonormalBasis.map,s.eig]
  bound := s.bound
  small := s.small

lemma turn_apply (σ : Perm) (f : ℝ → ℝ) (x : W) :
    (reorder s σ).apply f (turn σ x) = turn σ (s.apply f x) := by
  simp [Spectrum.apply,reorder,OrthonormalBasis.map]

lemma turn_rotation (σ : Perm) (x : W) :
    (h.perm σ).rotation (reorder s σ) (turn σ x) = h.rotation s x := by
  rw [eval_inv,turn_apply,eval_inv,extended_eq,extended_eq,← turn_H0,turned_col,
    pole_inner,turn_sum,pole_inner]

end Ring4
end Five
