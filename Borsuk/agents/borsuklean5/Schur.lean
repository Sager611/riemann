import MatrixCode
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Linarith

/-! A total integer positivity checker. The rounded quotient has error
less than one per entry; n times the identity absorbs the whole error. -/
noncomputable section
namespace Small

variable {n : ℕ}

lemma thaw_freeze (M : Sq n) : thaw (freeze M) = M := by
  ext i j;simp [thaw,freeze]

def Sym (M : Sq n) := ∀ i j, M i j = M j i

def form (M : Sq n) (x : Fin n → ℝ) :=
  ∑ i, ∑ j, (M i j:ℝ)*x i*x j

lemma Sym.next {M : Sq (n+1)} (h : Sym M) : Sym (step M) := by
  intro i j
  unfold step
  rw [h i.succ j.succ,h i.succ 0,h 0 j.succ,mul_comm (M 0 i.succ)]
  simp [eq_comm]

lemma ediv_error (x y : ℤ) (hy : 0 < y) :
    |(x:ℝ)/y - ((x/y:ℤ):ℝ)| ≤ 1 := by
  have he : (((x/y:ℤ):ℝ))*y + ((x%y:ℤ):ℝ) = x := by exact_mod_cast (show x/y*y+x%y=x by rw [add_comm,mul_comm,Int.emod_add_mul_ediv])
  have hh : (0:ℝ) ≤ ((x%y:ℤ):ℝ) := by exact_mod_cast Int.emod_nonneg x hy.ne'
  have hu : ((x%y:ℤ):ℝ) < y := by exact_mod_cast Int.emod_lt_of_pos x hy
  have hp : (0:ℝ) < y := by exact_mod_cast hy
  rw [abs_le]
  constructor
  · rw [le_sub_iff_add_le,le_div_iff₀ hp];linarith
  rw [sub_le_iff_le_add,div_le_iff₀ hp];linarith

lemma bound_error (a x y : ℝ) (h : |a| ≤ 1) :
    a*x*y ≤ (x^2+y^2)/2 := by
  apply (le_abs_self _).trans
  rw [abs_mul,abs_mul,mul_assoc]
  apply (mul_le_of_le_one_left (mul_nonneg (abs_nonneg _) (abs_nonneg _)) h).trans
  linarith only [sq_nonneg (|x|-|y|),sq_abs x,sq_abs y]

lemma reduced (M : Sq (n+1)) (h : Sym M) (hp : 0 < M 0 0) (v : Fin n → ℝ) :
    form (step M) v ≤
      form (fun i j => M i.succ j.succ) v -
      (∑ i, (M 0 i.succ:ℝ)*v i)^2 / (M 0 0:ℝ) := by
  let A (i j : Fin n) : ℝ := ((M 0 i.succ:ℝ) * M 0 j.succ) / M 0 0
  have bound (i j : Fin n) :
      (step M i j:ℝ)*v i*v j ≤ (M i.succ j.succ:ℝ)*v i*v j -
      A i j*v i*v j + ((v i)^2+(v j)^2)/2 - if i=j then (n:ℝ)*(v i)^2 else 0 := by
    have he := ediv_error (M 0 i.succ * M 0 j.succ) _ hp
    rw [Int.cast_mul] at he
    have hg := bound_error _ (v i) (v j) he
    unfold A step
    rw [h i.succ 0]
    split <;> push_cast <;> first | subst j;linarith | linarith
  have hh := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
    Finset.sum_le_sum (s := Finset.univ) fun j _ => bound i j
  have aux : ∑ i, ∑ j, A i j*v i*v j = (∑ i,(M 0 i.succ:ℝ)*v i)^2 / (M 0 0:ℝ) := by
    rw [sq,Finset.sum_mul,Finset.sum_div]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.mul_sum,Finset.sum_div]
    apply Finset.sum_congr rfl
    intro j _
    unfold A;ring
  simp only [Finset.sum_sub_distrib,Finset.sum_add_distrib,Finset.sum_ite_eq,
    Finset.mem_univ,↓reduceIte,← Finset.sum_div,Finset.sum_const,Finset.card_univ,
    Fintype.card_fin,nsmul_eq_mul,← Finset.mul_sum] at hh
  unfold form
  linarith only [hh,aux]

lemma schur (M : Sq (n+1)) (h : Sym M) (hp : 0 < M 0 0)
    (ih : ∀ v, 0 ≤ form (step M) v) (x : Fin (n+1) → ℝ) :
    0 ≤ form M x := by
  let v (i : Fin n) := x i.succ
  let y := ∑ i,(M 0 i.succ:ℝ)*v i
  have hb := (ih v).trans (reduced _ h hp v)
  have he : form M x = (M 0 0:ℝ)*(x 0)^2 + 2*x 0*y +
      form (fun i j => M i.succ j.succ) v := by
    unfold form
    rw [Fin.sum_univ_succ,Fin.sum_univ_succ]
    simp only [Fin.sum_univ_succ (n := n),Finset.sum_add_distrib,h _ 0]
    unfold y v
    simp only [mul_assoc,mul_comm (x 0),Finset.mul_sum]
    rw [← Finset.mul_sum];ring
  have ht : (0:ℝ) < M 0 0 := by exact_mod_cast hp
  rw [he]
  apply nonneg_of_mul_nonneg_right _ ht
  rw [sub_nonneg,div_le_iff₀ ht] at hb
  linarith only [hb,sq_nonneg ((M 0 0:ℝ)*x 0+y)]

theorem pd_ok (M : Sq n) (h : Sym M) (hc : pd n (freeze M) = true) (x : Fin n → ℝ) :
    0 ≤ form M x := by
  induction n with
  | zero => simp [form]
  | succ n ih =>
    rw [pd,thaw_freeze] at hc
    exact schur M h (of_decide_eq_true (Bool.and_eq_true_iff.mp hc).1)
      (ih _ h.next (Bool.and_eq_true_iff.mp hc).2) x

end Small
