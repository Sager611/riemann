import Gram

/-! Spectral coordinates of the centroid and the anchor averages. -/
noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

lemma inner_ident {x y : W} (h : ∀ z, ⟪z,x⟫ = ⟪z,y⟫) : x = y := by
  ext i
  have he := h (delta i)
  rwa [delta_dot,delta_dot] at he

namespace Ring4

variable {p : J → W} {S : ℝ} {e : W} {n : ℝ}
    (h : Ring4 p S e) (s : Spectrum (sand (op (deficit p))) n)
include h s

lemma eval_inv (x : W) :
    h.rotation s x = extended p e (s.apply Spectrum.invRoot x) := rfl

lemma eval_root (x : W) :
    h.rotation s (s.apply Spectrum.root x) = extended p e x := by rw [eval_inv,s.inv_root]

lemma rot_pole : h.rotation s pole = e := by
  rw [eval_inv,s.pin _ (by simp [Spectrum.invRoot,Spectrum.root]),extended_eq,pole_proj,
    map_zero,smul_zero,zero_add,real_inner_self_eq_norm_sq,pole_norm,one_pow,one_smul]

lemma shift : h.rotation s (s.apply Spectrum.invRoot (vec (op (deficit p)))) =
    Real.sqrt 2 • cols p ee := by
  apply inner_ident
  intro z
  obtain ⟨x,rfl⟩ := (h.rotation s).surjective z
  rw [(h.rotation s).inner_map_map,← s.self]
  conv_rhs => rw [eval_inv]
  let a := s.apply Spectrum.invRoot x
  have hh := h.bilinear (H0 a) ee
  rw [show sum (H0 a) = 0 from H0_sum a,real_inner_comm ee (H0 a),flat] at hh
  change ⟪a,vec _⟫ = ⟪extended p e a,_⟫
  rw [vec,← H0_symm,extended_eq,inner_add_left,real_inner_smul_left,real_inner_smul_left,
    real_inner_smul_right,real_inner_smul_right,h.col_orth,← mul_assoc,← pow_two,
    Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
  linarith

lemma shift_sq :
    ⟪ee,op (deficit p) ee⟫/2 -
      ⟪vec (op (deficit p)),s.apply Spectrum.inv (vec (op (deficit p)))⟫/2 = 3/8-S := by
  have hs := congrArg (fun x : W => ‖x‖^2) (shift h s)
  simp only [LinearIsometryEquiv.norm_map,norm_smul,Real.norm_eq_abs,abs_of_nonneg
    (Real.sqrt_nonneg _),mul_pow,Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)] at hs
  rw [← s.inv_inv,← s.self,real_inner_self_eq_norm_sq,hs]
  have hb := h.bilinear ee ee
  rw [sum_ee,real_inner_self_eq_norm_sq,real_inner_self_eq_norm_sq] at hb
  have he : ‖ee‖^2 = 1/4 := by
    norm_num [EuclideanSpace.real_norm_sq_eq,ee,Fin.sum_univ_four]
  linarith

lemma tail_repr (k : J) :
    h.rotation s (s.apply Spectrum.root (H0 (tail k)) +
      s.apply Spectrum.invRoot (vec (op (deficit p)))) =
    Real.sqrt 2 • cols p (tail k) := by
  rw [map_add,eval_root,shift,extended_eq,H0_twice,pole_inner,show sum (H0 (tail k)) = 0
    from H0_sum _,zero_div,zero_smul,add_zero,tail_split,map_sub,smul_sub,sub_add_cancel]

lemma split_point (x : W) : let z := (h.rotation s).symm x;
    x = h.rotation s (H0 z) + ⟪e,x⟫ • e := by
  intro z
  have he : ⟪e,x⟫ = ⟪pole,z⟫ := by
    simpa [z,rot_pole] using (h.rotation s).inner_map_map pole z
  have hh := congrArg (h.rotation s) (split_vec z)
  rw [map_add,map_smul,h.rot_pole] at hh
  rw [he,hh];exact ((h.rotation s).apply_symm_apply x).symm

end Ring4
end Five
