import Budget

noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

variable {D : Mat ℝ} {a n : ℝ} {x : W}

lemma op_symm (h : Deficit D) : (op D).IsSymmetric := by
  intro u v
  rw [real_inner_comm,pairing,pairing,Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  rw [h.sym j i,mul_comm (v j)]

lemma op_nonneg (h : Deficit D) (hx : ∀ i, 0 ≤ x i) (i : J) : 0 ≤ op D x i :=
  by rw [op_apply];exact Finset.sum_nonneg fun j _ => mul_nonneg (h.pos i j) (hx j)

lemma Deficit.row_le (h : Deficit D) (i : J) : (∑ j, D i j) ≤ totalD D := by
  let row : J → ℝ := fun j => ∑ k, D j k
  have ha (j : J) : D j i ≤ row j := Finset.single_le_sum (f := D j)
    (fun k _ => h.pos j k) (Finset.mem_univ _)
  have he : ∑ j ∈ Finset.univ.erase i, D j i = row i := by
    have ht := Finset.sum_erase_add Finset.univ (fun j => D j i) (Finset.mem_univ i)
    rw [h.diag,add_zero] at ht
    rw [ht]
    unfold row;exact Finset.sum_congr rfl fun j _ => h.sym _ _
  have hh := Finset.sum_le_sum (s := Finset.univ.erase i) fun j _ => ha j
  rw [he] at hh
  have hb := Finset.sum_erase_add Finset.univ row (Finset.mem_univ i)
  change row i ≤ (∑ j, row j)/2
  linarith

lemma Deficit.bound (h : Deficit D) (rows : ∀ i, (∑ j, D i j) ≤ n) (x : W) :
    ‖op D x‖ ≤ n * ‖x‖ := by
  have hn : 0 ≤ n := (Finset.sum_nonneg (fun j _ => h.pos 0 j)).trans (rows 0)
  have aux (i : J) : (op D x i)^2 ≤ n * ∑ j, D i j * (x j)^2 := by
    have hu : (∑ j, D i j * x j)^2 ≤ (∑ j, D i j) * ∑ j, D i j * (x j)^2 := by
      have he := Finset.sum_nonneg (s := Finset.univ) (fun j _ =>
        Finset.sum_nonneg (s := Finset.univ) fun k _ =>
          mul_nonneg (mul_nonneg (h.pos i j) (h.pos i k)) (sq_nonneg (x j-x k)))
      simp only [Fin.sum_univ_four] at he ⊢
      linarith only [he]
    exact hu.trans (mul_le_mul_of_nonneg_right (rows i) (Finset.sum_nonneg fun j _ =>
      mul_nonneg (h.pos i j) (sq_nonneg _)))
  apply le_of_sq_le_sq _ (mul_nonneg hn (norm_nonneg _))
  rw [mul_pow, EuclideanSpace.real_norm_sq_eq,EuclideanSpace.real_norm_sq_eq]
  apply (Finset.sum_le_sum fun i _ => aux i).trans
  rw [← Finset.mul_sum,sq,mul_assoc]
  apply mul_le_mul_of_nonneg_left _ hn
  rw [Finset.sum_comm,Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [← Finset.sum_mul]
  have hi : (∑ j, D j i) ≤ n :=
    le_trans (Finset.sum_le_sum (fun j _ => (h.sym j i).le)) (rows i)
  exact mul_le_mul_of_nonneg_right hi (sq_nonneg _)

lemma proj_contract (x : W) : ‖H0 x‖ ≤ ‖x‖ := by
  have hu := real_inner_le_norm (H0 x) x
  have he : ⟪H0 x,x⟫ = ‖H0 x‖^2 := by
    rw [← real_inner_self_eq_norm_sq,← H0_symm (H0 x),H0_twice]
  rw [he,sq] at hu
  rcases (norm_nonneg (H0 x)).eq_or_lt with hz|hz
  · rw [← hz];exact norm_nonneg _
  exact le_of_mul_le_mul_left hu hz

lemma Deficit.spec (h : Deficit D) (rows : ∀ i, (∑ j, D i j) ≤ n) (hn : n < 1) :
    Nonempty (Spectrum (sand (op D)) n) := by
  have h0 : 0 ≤ n := (Finset.sum_nonneg (fun j _ => h.pos 0 j)).trans (rows 0)
  have hs : (sand (op D)).IsSymmetric := by
    intro x y
    simp only [sand,Module.End.mul_apply,H0_symm (op D (H0 x)),op_symm h _ (H0 y)]
    rw [H0_symm]
  exact ⟨Spectrum.build hs (fun x => (proj_contract _).trans ((h.bound rows _).trans
    (mul_le_mul_of_nonneg_left (proj_contract x) h0))) hn⟩

lemma Deficit.norm_vec (h : Deficit D) (rows : ∀ i, (∑ j, D i j) ≤ n) :
    ‖vec (op D)‖ ≤ n/4 := by
  have hh : ∀ i, 0 ≤ op D ee i := op_nonneg h (fun _ => by change (0:ℝ) ≤ 1/4;norm_num)
  let y := op D ee
  have he (i : J) : y i ≤ n/4 := by
    have h' := rows i
    unfold y
    rw [op_apply]
    change (∑ j, D i j * (1/4)) ≤ _
    rw [← Finset.sum_mul];linarith
  have h₀ : 0 ≤ n/4 := (hh 0).trans (he 0)
  have comp (u : ℝ) :
      ‖H0 y‖^2 ≤ ∑ i, (y i - u)^2 := by
    rw [EuclideanSpace.real_norm_sq_eq]
    simp only [H0_apply,Fin.sum_univ_four]
    linarith only [sq_nonneg (y 0+y 1+y 2+y 3-4*u)]
  apply le_of_sq_le_sq ((comp (n/8)).trans _) h₀
  have hu (i : J) : (y i-n/8)^2 ≤ (n/8)^2 := by
    linarith only [mul_nonneg (hh i) (sub_nonneg.mpr (he i))]
  simp only [Fin.sum_univ_four]
  linarith only [hu 0,hu 1,hu 2,hu 3]

def weights (D : Mat ℝ) (s : ℝ) : I → ℝ :=
  ![D 0 1/s,D 0 2/s,D 0 3/s,D 1 2/s,D 1 3/s,D 2 3/s,1-totalD D/s]

lemma Deficit.rep (h : Deficit D) {c : Cell} (hp : 0 < r (Moment.budget c)) (hu : totalD D ≤ r (Moment.budget c)) :
    ∃ w : I → ℝ, (∀ i, 0 ≤ w i) ∧ (∑ i, w i = 1) ∧ T c w = op D := by
  let s := r (Moment.budget c)
  have hsum : totalD D = D 0 1+D 0 2+D 0 3+D 1 2+D 1 3+D 2 3 := by
    simp only [totalD,Fin.sum_univ_four,h.diag]
    linarith only [h.sym 0 1,h.sym 0 2,h.sym 0 3,h.sym 1 2,h.sym 1 3,h.sym 2 3]
  refine ⟨weights D s,?_,?_,?_⟩
  · have hm := sub_nonneg.mpr ((div_le_one hp).mpr hu)
    intro i
    fin_cases i <;> first | exact hm | exact div_nonneg (h.pos _ _) hp.le
  · simp [weights,Fin.sum_univ_succ,hsum];ring
  have e (i j : J) : s * emean (weights D s) i j = D i j := by
    have hn : s ≠ 0 := hp.ne'
    fin_cases i <;> fin_cases j <;> norm_num [emean,weights,edge,Fin.sum_univ_succ,h.diag] <;>
      rw [mul_div_cancel₀ _ hn] <;> first | rfl | exact h.sym _ _
  ext x i
  simp only [T, LinearMap.smul_apply,PiLp.smul_apply,smul_eq_mul,op_apply,Finset.mul_sum,
    ← mul_assoc]
  exact Finset.sum_congr rfl (fun j _ => by rw [← e i j])

end Five
