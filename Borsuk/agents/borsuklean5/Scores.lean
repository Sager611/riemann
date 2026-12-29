import Mean
import Distance

namespace Five.Moment

/-- 4× centred sorted gap vectors; 12× suffix averaging vectors. -/
def xx (j i : J) : ℤ := if i.val ≤ j.val then 3-j.val else -(j.val+1:ℤ)
def ww (k i : J) : ℤ := if 3 < k.val + 1 + i.val then (12:ℤ)/(k.val+1) else 0
def entry (m : Packet) (k j : J) (i : I) := sum4 fun r =>
  (sum4 fun z => xx j z * m i z r) * (ww k r + 6*i.val - 3)
def diag (m : Packet) (i : I) := sum4 fun x => sum4 fun y => m i x y

def sum6 (f : I → ℤ) := f 1+f 2+f 3+f 4+f 5+f 6

structure Coeff where
  den : ℤ
  a : I → ℤ
  b : I → ℤ
  rhs : ℤ
  beta : ℤ

def score (α : Coeff) (k j : J) (m : Packet) :=
  sum6 fun i => 2 * α.a i * entry m k j i - α.beta * α.b i * diag m i

def check (α : Coeff) (k j : J) : Bool := words.all fun z =>
  decide (score α k j z.2 ≤ α.rhs * z.2 0 0 0)

noncomputable section

def revenue (α : Coeff) (k j : J) (A : I → Mat ℝ) :=
  ∑ r : Fin 6, ∑ x : J, ∑ y : J,
    (2 * (α.a r.succ:ℝ) * xx j x * (ww k y + 6*(r.succ.val:ℝ) - 3) -
      (α.beta:ℝ) * α.b r.succ) * A r.succ x y

def val (α : Coeff) (k j : J) (m : Packet) : ℝ :=
  (score α k j m : ℝ) - α.rhs * (m 0 0 0:ℝ)

lemma sum6_eq (f : I → ℤ) : sum6 f = ∑ r : Fin 6, f r.succ := by
  simp [Fin.sum_univ_succ,sum6];ring

lemma val_eq (α : Coeff) (k j : J) (m : Packet) :
    val α k j m = revenue α k j (fun i => Matrix.of fun x y => (m i x y:ℝ)) +
      -(α.rhs:ℝ) * m 0 0 0 := by
  unfold val score revenue
  rw [sum6_eq,Int.cast_sum,sub_eq_add_neg, neg_mul]
  congr 1
  apply Finset.sum_congr rfl
  intro r _
  simp only [entry,diag,sum4_eq,Int.cast_sub,Int.cast_mul,Int.cast_add,Int.cast_sum,
    Int.cast_ofNat,Int.cast_natCast,Matrix.of_apply]
  rw [Finset.sum_comm (f := fun x y => (m r.succ x y:ℝ))]
  simp only [Finset.mul_sum,Finset.sum_mul,← Finset.sum_sub_distrib]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro x _
  apply Finset.sum_congr rfl
  intro y _
  ring

lemma average (α : Coeff) (k j : J) (w : I → ℝ) :
    total w (val α k j) words = revenue α k j (means w 6) +
      -(α.rhs:ℝ)*means w 6 0 0 0 := by
  rw [show val α k j = _ from funext (val_eq α k j)]
  simp only [revenue,Matrix.of_apply,total_add,total_sum,total_mul]
  rfl

theorem moment_bound (α : Coeff) (k j : J) (w : I → ℝ) (hw : ∀ i, 0 ≤ w i)
    (hu : ∑ i, w i = 1) (h : check α k j = true) :
    revenue α k j (fun i => emean w * (proj * emean w)^(i.val-1)) ≤ α.rhs := by
  have hp : total w (val α k j) words ≤ 0 := by
    apply upper _ _ hw
    intro z hz
    unfold val
    have hg : score α k j z.2 ≤ α.rhs * z.2 0 0 0 :=
      of_decide_eq_true (List.all_eq_true.mp h z hz)
    exact sub_nonpos.mpr (by exact_mod_cast hg)
  rw [average,means_zero w hu,Matrix.one_apply_eq] at hp
  simp only [revenue,raw w hu,Fin.val_succ,Nat.add_sub_cancel] at hp ⊢
  linarith

end
end Five.Moment
