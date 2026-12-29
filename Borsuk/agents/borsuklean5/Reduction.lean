import Products

/-! The projected product is not a power of the deficit matrix.
Project explicitly, including the last factor. -/
noncomputable section
namespace Five.Moment
open scoped RealInnerProductSpace

def sand (Z : Op) := H0*Z*H0
def vec (Z : Op) := H0 (Z ee)

lemma reduced (Z : Op) (_h : Z.IsSymmetric) (k j : J) (i : Fin 6) :
    ⟪X j,(Z*(H0*Z)^i.val) (mix k i)⟫ =
      ⟪X j, (sand Z ^ (i.val+1)) (H0 (tail k))⟫ +
      2*(i.val+1:ℝ)*⟪X j,(sand Z ^ i.val) (vec Z)⟫ := by
  have aux (n : ℕ) (x : W) : ((H0 * Z)^(n+1)) x = (sand Z ^ n) ((H0*Z) x) := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [pow_succ' _ (n+1),pow_succ' (sand Z), Module.End.mul_apply, Module.End.mul_apply (sand Z),← ih,pow_succ' _ n]
      simp only [sand,Module.End.mul_apply,H0_twice]
  have proj (n : ℕ) (x : W) :
      ⟪X j,(Z*(H0*Z)^n) x⟫ = ⟪X j,(sand Z ^ n) ((H0*Z) x)⟫ := by
    rw [← aux,pow_succ',Module.End.mul_apply,Module.End.mul_apply,Module.End.mul_apply,← H0_symm,X_fixed]
  have he : mix k i = H0 (tail k) + (2*(i.val+1:ℝ)) • ee := by
    rw [tail_split,mix];module
  rw [proj,he,map_add,map_smul,map_add,map_smul,inner_add_right,
    real_inner_smul_right]
  congr 1
  rw [pow_succ];simp only [sand,Module.End.mul_apply,H0_twice]

lemma reduced' (Z : Op) (h : Z.IsSymmetric) (i : ℕ) :
    ⟪ee,(Z*(H0*Z)^(i+1)) ee⟫ = ⟪vec Z, (sand Z ^ i) (vec Z)⟫ := by
  have aux (n : ℕ) : ((H0 * Z)^(n+1)) ee = (sand Z ^ n) (vec Z) := by
    induction n with
    | zero => simp [vec]
    | succ n ih =>
      rw [pow_succ' _ (n+1),pow_succ' (sand Z), Module.End.mul_apply, Module.End.mul_apply (sand Z),← ih,pow_succ' _ n]
      simp only [sand,Module.End.mul_apply,H0_twice]
  rw [Module.End.mul_apply,← h,← aux,vec,H0_symm,pow_succ',
    Module.End.mul_apply,Module.End.mul_apply,H0_twice]

lemma spectral (M : Op) {n : ℝ} (s : Spectrum M n) (x y v : W) :
    ⟪x,s.apply A6 y + s.apply B5 v⟫ =
      ⟪x,y⟫ + ∑ i : Fin 6, r (bin i.succ) *
        (⟪x,(M^(i.val+1)) y⟫ + 2*(i.val+1:ℝ)*⟪x,(M^i.val) v⟫) := by
  let f (i : Fin 6) : W := r (bin i.succ) •
    ((M^(i.val+1)) y + (2*(i.val+1:ℝ)) • (M^i.val) v)
  have he : s.apply A6 y + s.apply B5 v = y + ∑ i, f i := by
    apply s.basis.repr.injective
    ext j
    rw [map_add,map_add,PiLp.add_apply,PiLp.add_apply,map_sum,WithLp.ofLp_sum,Finset.sum_apply,s.coord,s.coord]
    simp only [f,map_add,map_smul,PiLp.add_apply,PiLp.smul_apply,smul_eq_mul,s.power]
    norm_num [Fin.sum_univ_succ,bin,r,A6,B5]
    ring
  rw [he,inner_add_right,inner_sum]
  simp only [f,real_inner_smul_right,inner_add_right]

lemma spectral' (M : Op) {n : ℝ} (s : Spectrum M n) (v : W) :
    ⟪v,s.apply C4 v⟫ =
      ∑ i : Fin 5, (-1:ℝ)^i.val * ⟪v,(M^i.val) v⟫ := by
  have he : s.apply C4 v = ∑ i : Fin 5, (-1:ℝ)^i.val • (M^i.val) v := by
    apply s.basis.repr.injective
    ext j
    rw [map_sum,WithLp.ofLp_sum,Finset.sum_apply,s.coord]
    simp only [map_smul,PiLp.smul_apply,smul_eq_mul,s.power]
    norm_num [Fin.sum_univ_succ,C4]
    ring
  rw [he,inner_sum];simp only [real_inner_smul_right]

lemma exact_payment (c : Cell) (k j : J) (w : I → ℝ) (h : (T c w).IsSymmetric)
    {n : ℝ} (s : Spectrum (sand (T c w)) n) :
    payment c k j w =
      ⟪X j,s.apply A6 (H0 (tail k)) + s.apply B5 (vec (T c w))⟫ - ⟪X j,H0 (tail k)⟫ -
      (rho c k j:ℝ)/2 * (⟪ee,T c w ee⟫/2 - ⟪vec (T c w),s.apply C4 (vec (T c w))⟫/2) := by
  rw [payment_eq,spectral _ s,spectral' _ s]
  simp only [money,reduced _ h,Finset.sum_sub_distrib,← Finset.mul_sum]
  rw [add_sub_cancel_left,Fin.sum_univ_succ (n := 5) (f := fun i =>
    (-1:ℝ)^i.val / 2 * ⟪ee,(T c w * (H0*T c w)^i.val) ee⟫)]
  simp only [Fin.val_zero,Fin.val_succ,pow_zero,mul_one,reduced' _ h]
  have aux (i : Fin 5) : (-1:ℝ)^(i.val+1)/2 *
      ⟪vec (T c w), (sand (T c w)^i.val) (vec (T c w))⟫ =
      (-1/2)*((-1:ℝ)^i.val * ⟪vec (T c w), (sand (T c w)^i.val) (vec (T c w))⟫) := by
    rw [pow_succ];ring
  simp only [aux,← Finset.mul_sum]
  ring

end Five.Moment
