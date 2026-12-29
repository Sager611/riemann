import ChartSwap

noncomputable section
namespace Small

def rotateE (a : ℝ) (x : E) : E :=
  WithLp.toLp 2 ![Real.cos a*x 0-Real.sin a*x 1,Real.sin a*x 0+Real.cos a*x 1,x 2,x 3]

lemma rotate_tuple (a : ℝ) (x : E) :
    tuple (rotate a ⟨x 0,x 1,x 2,x 3⟩) = (rotateE a x).ofLp := rfl

lemma rotate_e_iso (a : ℝ) (x : E) : ‖rotateE a x‖ = ‖x‖ := by
  apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [EuclideanSpace.real_norm_sq_eq,EuclideanSpace.real_norm_sq_eq,Fin.sum_univ_four,
    Fin.sum_univ_four]
  exact rotate_norm ⟨x 0,x 1,x 2,x 3⟩ a

lemma rotate_e_inv (a : ℝ) (x : E) : rotateE (-a) (rotateE a x) = x := by
  ext i
  have he := Real.sin_sq_add_cos_sq a
  fin_cases i <;> simp [rotateE] <;> linarith only
    [congrArg (fun t : ℝ => t*x 0) he,congrArg (fun t : ℝ => t*x 1) he]

def tilt (a : ℝ) : E ≃ₗᵢ[ℝ] E where
  toFun := rotateE a
  invFun := rotateE (-a)
  left_inv := rotate_e_inv a
  right_inv x := by simpa using rotate_e_inv (-a) x
  map_add' x y := by ext i;fin_cases i <;> simp [rotateE] <;> ring
  map_smul' t x := by ext i;fin_cases i <;> simp [rotateE] <;> ring
  norm_map' := rotate_e_iso a

def shift {v : Gen} (h : Regular v) (i : Circle) : Group4 :=
  iso.symm ((chart v h).trans ((tilt (angle i)).trans (chart v h).symm))

lemma physical_shift {v : Gen} (h : Regular v) (i : Circle) (x : E) :
    physical v (iso (shift h i) x) = rotate (angle i) (physical v x) := by
  have he : chart v h (iso (shift h i) x) = rotateE (angle i) (chart v h x) := by
    rw [shift,iso.apply_symm_apply]
    simp [tilt]
  have hg (x : E) : clean v x =
      ⟨chart v h x 0,chart v h x 1,chart v h x 2,chart v h x 3⟩ := by
    simp only [reconstruct];rfl
  unfold physical
  rw [hg,hg,he]
  simp [rotateE,coords,Vec.map,rotate];ring_nf;simp

lemma angle_mod (n : ℕ) (v : Vec ℝ) :
    rotate (angle (n:Circle)) v = rotate (n*stepA) v := by
  have he : (n:ℝ)*stepA = angle (n:Circle) + (n/24796:ℕ)*(2*Real.pi) := by
    unfold angle stepA
    rw [ZMod.val_natCast]
    have hn : (↑(n%24796):ℝ)+24796*↑(n/24796:ℕ)=n := by exact_mod_cast Nat.mod_add_div n 24796
    linarith only [congrArg (fun t : ℝ => t*Real.pi) hn]
  rw [he]
  simp [rotate,Real.sin_add_nat_mul_two_pi,Real.cos_add_nat_mul_two_pi]

lemma action {v : Gen} (h : Regular v) (i : Circle) (k : ℕ) (x : E) :
    physical v (iso (shift h (i+k)) x) =
    rotate (k*stepA) (physical v (iso (shift h i) x)) := by
  rw [physical_shift,physical_shift]
  conv_lhs => rw [show i+(k:Circle) = ((k+i.val:ℕ):Circle) by simp [add_comm],angle_mod]
  conv_rhs => rhs; rw [← ZMod.natCast_zmod_val i,angle_mod]
  rw [Nat.cast_add,add_mul,rot_law]

lemma pairwise {v : Gen} (h : Regular v) (i : Circle) (k : ℕ) (g : Group4)
    {x y : E} (hxy : dist x y ≤ 1) :
    di (physical v (iso (shift h (i+k)*g) x))
      (rotate (k*stepA) (physical v (iso (shift h i*g) y))) ≤ (U:ℝ)^4 := by
  have he (j : Circle) (x : E) : iso (shift h j*g) x = iso (shift h j) (iso g x) := by
    rw [map_mul];rfl
  rw [he,he,← action h i,physical_diam h,← map_sub,LinearIsometryEquiv.norm_map,← map_sub,
    LinearIsometryEquiv.norm_map,← dist_eq_norm]
  exact mul_le_of_le_one_left (by positivity) (by nlinarith [dist_nonneg (x:=x) (y:=y)])

end Small
