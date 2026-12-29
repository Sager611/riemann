import Functional

namespace Five.Spectrum
open scoped RealInnerProductSpace
variable {M : Op} {n : ℝ} (s : Spectrum M n)

theorem tail_A (x : W) : ‖s.apply root x - s.apply A6 x‖ ≤
    (A6 (-n) - Real.sqrt (1-n))*‖x‖ := by
  have hn := (abs_nonneg _).trans (s.bound 0)
  have he := (scalar s.small (show |(0:ℝ)| ≤ n by simpa using hn)).1
  exact s.apply_bound ((abs_nonneg _).trans he) (fun _ h => (scalar s.small h).1) x

theorem tail_B (x : W) : ‖s.apply invRoot x - s.apply B5 x‖ ≤
    (1/Real.sqrt (1-n) - B5 (-n))*‖x‖ := by
  have hn := (abs_nonneg _).trans (s.bound 0)
  have he := (scalar s.small (show |(0:ℝ)| ≤ n by simpa using hn)).2.1
  exact s.apply_bound ((abs_nonneg _).trans he) (fun _ h => (scalar s.small h).2.1) x

theorem tail_C (x : W) : ‖s.apply inv x - s.apply C4 x‖ ≤ n^5/(1-n)*‖x‖ := by
  have hn := (abs_nonneg _).trans (s.bound 0)
  exact s.apply_bound (div_nonneg (by positivity) (sub_nonneg.mpr s.small.le))
    (fun _ h => (scalar s.small h).2.2) x

lemma power (k : ℕ) (y : W) (i : Fin 4) :
    s.basis.repr ((M^k) y) i = s.ev i ^k * s.basis.repr y i := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ',Module.End.mul_apply,s.eig,ih,pow_succ',mul_assoc]

lemma pair_error (x y z : W) :
    |⟪x,s.apply root y + s.apply invRoot z⟫ - ⟪x,s.apply A6 y + s.apply B5 z⟫| ≤
      ‖x‖ * (‖y‖*(A6 (-n) - Real.sqrt (1-n)) + ‖z‖*(1/Real.sqrt (1-n) - B5 (-n))) := by
  rw [← inner_sub_right,add_sub_add_comm]
  apply (abs_real_inner_le_norm _ _).trans
  apply mul_le_mul_of_nonneg_left _ (norm_nonneg _)
  apply (norm_add_le _ _).trans
  rw [mul_comm ‖y‖,mul_comm ‖z‖]
  exact add_le_add (s.tail_A y) (s.tail_B z)

lemma quadratic_error (x : W) (hx : ‖x‖ ≤ n/4) :
    |⟪x,s.apply inv x⟫/2 - ⟪x,s.apply C4 x⟫/2| ≤ n^7/(32*(1-n)) := by
  rw [← sub_div,abs_div,abs_of_pos (by norm_num : (0:ℝ) < 2),← inner_sub_right]
  have hn := (abs_nonneg _).trans (s.bound 0)
  have hp := sub_pos.mpr s.small
  have a := (abs_real_inner_le_norm _ _).trans
    (mul_le_mul hx ((s.tail_C x).trans (mul_le_mul_of_nonneg_left hx
      (div_nonneg (by positivity) hp.le))) (norm_nonneg _) (by positivity))
  apply (div_le_div_of_nonneg_right a (by norm_num : (0:ℝ) ≤ 2)).trans
  exact le_of_eq (by field_simp;ring)

lemma root_drift (x : W) : ‖s.apply root x - x‖ ≤ (1 - Real.sqrt (1-n)) * ‖x‖ := by
  have hn := (abs_nonneg _).trans (s.bound 0)
  have hl := Real.sq_sqrt (sub_nonneg.mpr s.small.le)
  conv_lhs => arg 1; rhs; rw [← s.apply_id x]
  apply s.apply_bound (by nlinarith [Real.sqrt_nonneg (1-n)])
  intro t ht
  have he : 0 ≤ 1 + t := by linarith [(abs_le.mp ht).1,s.small]
  have hh := Real.sqrt_le_sqrt (show 1-n ≤ 1+t by linarith [(abs_le.mp ht).1])
  have hg := Real.sq_sqrt he
  unfold root
  rw [abs_le]
  constructor
  · linarith
  have hu : (Real.sqrt (1+t) + Real.sqrt (1-n))^2 ≤ 4 := by
    linarith only [sq_nonneg (Real.sqrt (1+t) - Real.sqrt (1-n)),hl,hg,(abs_le.mp ht).2]
  nlinarith only [hu]

end Five.Spectrum
