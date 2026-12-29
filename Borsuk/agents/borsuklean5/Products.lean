import Decode

/-! Decode all six integer moments as pairings of projected powers. -/
noncomputable section
namespace Five.Moment
open scoped RealInnerProductSpace

def op (A : Mat ℝ) : Op where
  toFun x := WithLp.toLp 2 fun i => ∑ j, A i j * x j
  map_add' x y := by ext i; simp [mul_add,Finset.sum_add_distrib]
  map_smul' t x := by ext i; simp [Finset.mul_sum,mul_left_comm]

lemma op_apply (A : Mat ℝ) (x : W) (i : J) : op A x i = ∑ j, A i j * x j := rfl
lemma op_mul (A B : Mat ℝ) : op (A*B) = op A * op B := by
  ext x i
  simp only [Module.End.mul_apply,op_apply,Matrix.mul_apply,Finset.sum_mul,Finset.mul_sum,mul_assoc]
  rw [Finset.sum_comm]
lemma op_pow (A : Mat ℝ) (n : ℕ) : op (A^n) = (op A)^n := by
  induction n with
  | zero => ext x i;simp [op_apply,Matrix.one_apply]
  | succ n ih => rw [pow_succ,op_mul,ih,pow_succ]
lemma pairing (A : Mat ℝ) (x y : W) :
    ⟪x,op A y⟫ = ∑ i, ∑ j, x i * y j * A i j := by
  rw [PiLp.inner_apply]
  simp only [Real.inner_apply,op_apply,Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _; ring

def H0 : Op := (1/4:ℝ) • op proj
def T (c : Cell) (w : I → ℝ) := r (budget c) • op (emean w)
def ee : W := WithLp.toLp 2 fun _ => 1/4
def X (j : J) : W := WithLp.toLp 2 fun i => (xx j i:ℝ)/4
def tail (k : J) : W := WithLp.toLp 2 fun i => (ww k i:ℝ)/12

lemma H0_apply (x : W) (i : J) : H0 x i = x i - (∑ j, x j)/4 := by
  fin_cases i <;> simp [H0,op_apply,proj,base,Fin.sum_univ_four] <;> ring

lemma H0_sum (x : W) : ∑ i, H0 x i = 0 := by
  simp only [H0_apply,Finset.sum_sub_distrib,Finset.sum_const,Finset.card_univ,
    Fintype.card_fin,nsmul_eq_mul]
  norm_num;ring

lemma H0_id {x : W} (h : ∑ i, x i = 0) : H0 x = x := by
  ext i; rw [H0_apply,h];ring

lemma H0_twice (x : W) : H0 (H0 x) = H0 x := H0_id (H0_sum x)

lemma H0_symm (x y : W) : ⟪H0 x,y⟫ = ⟪x,H0 y⟫ := by
  rw [PiLp.inner_apply,PiLp.inner_apply]
  simp only [H0_apply,Real.inner_apply,Fin.sum_univ_four];ring

lemma X_fixed (j : J) : H0 (X j) = X j := by
  apply H0_id
  fin_cases j <;> norm_num [X,xx,Fin.sum_univ_four]

lemma tail_split (k : J) : H0 (tail k) = tail k - ee := by
  ext i
  rw [H0_apply, PiLp.sub_apply]
  fin_cases k <;> norm_num [tail,ww,ee,Fin.sum_univ_four]

lemma product (c : Cell) (w : I → ℝ) (n : ℕ) :
    T c w * (H0 * T c w)^n =
      ((r (budget c)) * (r (budget c) / 4)^n) • op (emean w * (proj * emean w)^n) := by
  rw [op_mul,op_pow,op_mul,T,H0,smul_mul_assoc,mul_smul_comm,
    smul_mul_assoc,smul_smul,show r (budget c)*(1/4:ℝ) = r (budget c)/4 by ring,
    smul_pow,mul_smul_comm,smul_smul]

def mix (k : J) (i : Fin 6) := tail k + ((2:ℝ)*i.val+1) • ee

def money (c : Cell) (w : I → ℝ) (k j : J) (i : Fin 6) :=
  let Z := T c w * (H0*T c w)^i.val
  r (bin i.succ)*⟪X j, Z (mix k i)⟫ -
    ((rho c k j:ℝ)/2)*((-1:ℝ)^i.val / 2 * ⟪ee,Z ee⟫)

lemma payment_eq (c : Cell) (k j : J) (w : I → ℝ) :
    payment c k j w = ∑ i, money c w k j i := by
  apply Finset.sum_congr rfl
  intro i _
  unfold money
  simp only [product,LinearMap.smul_apply,real_inner_smul_right,pairing,
    Finset.mul_sum,← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro x _
  apply Finset.sum_congr rfl
  intro y _
  simp [slope,charge,r,X,ee,mix,tail,pow_succ]
  ring

end Five.Moment
