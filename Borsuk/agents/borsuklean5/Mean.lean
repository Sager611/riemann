import Words

noncomputable section
namespace Five.Moment

variable {M : Type}

lemma total_add (w : I → ℝ) (l : Table M) (g h : M → ℝ) :
    total w (fun x => g x + h x) l = total w g l + total w h l := by
  induction l with
  | nil => simp [total]
  | cons p l ih =>
    rcases p with ⟨k,x⟩
    rw [cons_total,cons_total,cons_total,ih];ring

lemma total_mul (w : I → ℝ) (l : Table M) (g : M → ℝ) (c : ℝ) :
    total w (fun x => c * g x) l = c * total w g l := by
  induction l with
  | nil => simp [total]
  | cons p l ih =>
    rcases p with ⟨k,x⟩
    rw [cons_total,cons_total,ih];ring

lemma total_sum {ι : Type} [Fintype ι] (w : I → ℝ) (l : Table M) (g : ι → M → ℝ) :
    total w (fun x => ∑ i, g i x) l = ∑ i, total w (g i) l := by
  classical
  have aux (s : Finset ι) :
      total w (fun x => ∑ i ∈ s, g i x) l = ∑ i ∈ s, total w (g i) l := by
    induction s using Finset.induction_on with
    | empty => simp [total]
    | @insert i s hi ih =>
      simp only [Finset.sum_insert hi,total_add,ih]
  exact aux _

def proj : Mat ℝ := Matrix.of fun i j => base i j
def emean (w : I → ℝ) : Mat ℝ := Matrix.of fun i j => ∑ t, w t * edge t i j

def means (w : I → ℝ) (n : ℕ) (k : I) : Mat ℝ :=
  Matrix.of fun i j => total w (fun m => m k i j) (table step unit n)

def pmeans (w : I → ℝ) (n : ℕ) (k : I) : Mat ℝ :=
  Matrix.of fun i j => total w (fun m => row m k i j) (table step unit n)

lemma means_cast (w : I → ℝ) (n : ℕ) (i j : J) (k : I) :
    means w (n+1) k i j = ∑ t, w t *
      total w (fun m => (step t m k i j:ℝ)) (table step unit n) := by
  exact next_total w (fun m : Packet => (m k i j:ℝ)) (by simp) step _

lemma means_zero (w : I → ℝ) (hw : ∑ i, w i = 1) (n : ℕ) : means w n 0 = 1 := by
  induction n with
  | zero =>
    ext i j
    simp [means,table,unit,total,weight,Matrix.one_apply]
  | succ n ih =>
    ext i j
    rw [means_cast]
    simp only [step_zero,← Finset.sum_mul,hw,one_mul]
    exact congrArg (fun m : Mat ℝ => m i j) ih

lemma pmeans_zero (w : I → ℝ) (hw : ∑ i, w i = 1) (n : ℕ) : pmeans w n 0 = 1 :=
  means_zero w hw n

lemma pmeans_succ (w : I → ℝ) (n : ℕ) (k : Fin 6) :
    pmeans w n k.succ = proj * means w n k.succ := by
  ext i j
  simp only [pmeans,proj,Matrix.of_apply,row_succ,Int.cast_sum,Int.cast_mul,
    total_sum,total_mul,Matrix.mul_apply,means]

lemma means_succ (w : I → ℝ) (n : ℕ) (k : Fin 6) :
    means w (n+1) k.succ = emean w * pmeans w n k.castSucc := by
  ext i j
  rw [means_cast]
  simp only [step_succ,Int.cast_sum,Int.cast_mul,total_sum,total_mul,
    Matrix.mul_apply,emean,pmeans,Matrix.of_apply,Finset.sum_mul,Finset.mul_sum,mul_assoc]
  rw [Finset.sum_comm]

lemma expect (w : I → ℝ) (hw : ∑ i, w i = 1) (k : I) (n : ℕ) (h : k.val ≤ n) :
    pmeans w n k = (proj * emean w)^k.val := by
  induction k using Fin.induction generalizing n with
  | zero => simp [pmeans_zero w hw]
  | succ k ih =>
    cases n
    · simp at h
    case succ n =>
      rw [pmeans_succ,means_succ,ih n (by simpa using h),Fin.val_succ,pow_succ']
      exact (mul_assoc _ _ _).symm

lemma raw (w : I → ℝ) (hw : ∑ i, w i = 1) (k : Fin 6) :
    means w 6 k.succ = emean w * (proj * emean w)^k.val := by
  rw [means_succ _ 5,expect _ hw _ _ (show k.val ≤ 5 from Nat.le_of_lt_succ k.isLt)];rfl

end Five.Moment
