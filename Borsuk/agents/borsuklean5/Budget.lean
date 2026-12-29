import Horizontal

/-! Average six separate two-weight bounds. No sign hypothesis on the
balancing coefficients is needed after the coarse s₀ < 1 bound. -/
noncomputable section
namespace Five
open Moment

def cost (m : J → ℝ) (D : Mat ℝ) :=
  ∑ i, ∑ j, m i * m j * D i j
def totalD (D : Mat ℝ) := (∑ i, ∑ j, D i j)/2
def sqsum (m : J → ℝ) := ∑ i, m i ^ 2
def dev (m : J → ℝ) (a : ℝ) := ∑ i, (m i-a)^2

structure Deficit (D : Mat ℝ) : Prop where
  pos : ∀ i j, 0 ≤ D i j
  diag : ∀ i, D i i = 0
  sym : ∀ i j, D i j = D j i

variable {m : J → ℝ} {a s d : ℝ} {D : Mat ℝ}

lemma dev_eq (m : J → ℝ) (a : ℝ) : dev m a = sqsum m - 2*a*(∑ i, m i) + 4*a^2 := by
  simp only [dev,sqsum,Fin.sum_univ_four];ring

lemma dev_pos (m : J → ℝ) (a : ℝ) : 0 ≤ dev m a :=
  Finset.sum_nonneg fun _ _ => sq_nonneg _

lemma four (x y z w a s : ℝ) (h : x+y+z+w = 4*a) (hs : 0 ≤ s) (hu : s ≤ 1) :
    4*s*a^2 ≤ (2+s)*((x-a)^2+(y-a)^2+(z-a)^2+(w-a)^2+2*s*x*y) := by
  have he : w = 4*a-x-y-z := by linarith
  rw [he]
  have hp := add_pos_of_pos_of_nonneg (by norm_num : (0:ℝ) < 2) hs
  have aux : 0 ≤ (2+s)*((1-s)*(x-y)^2+(z-(4*a-x-y-z))^2) := by
    have hu' := sub_nonneg.mpr hu
    positivity
  linarith only [aux,sq_nonneg ((2+s)*(x+y)-4*a)]

lemma dev_pair (m : J → ℝ) (h : ∑ i, m i = 4*a) (hs : 0 ≤ s) (hu : s ≤ 1)
    (i j : J) (hij : i ≠ j) : 4*s*a^2 ≤ (2+s)*(dev m a+2*s*m i*m j) := by
  rw [Fin.sum_univ_four] at h
  have aux (x y z w : ℝ) (he : x+y+z+w = 4*a)
      (hf : dev m a = (x-a)^2+(y-a)^2+(z-a)^2+(w-a)^2) :
      4*s*a^2 ≤ (2+s)*(dev m a+2*s*x*y) := by
    rw [hf]
    exact four _ _ _ _ _ _ he hs hu
  unfold dev at *
  simp only [Fin.sum_univ_four] at *
  fin_cases i <;> fin_cases j <;> first | exact (hij rfl).elim | skip
  all_goals
    simp only [Fin.reduceFinMk]
    first
    | exact aux _ _ (m 0) (m 1) (by linarith) (by ring)
    | exact aux _ _ (m 0) (m 2) (by linarith) (by ring)
    | exact aux _ _ (m 0) (m 3) (by linarith) (by ring)
    | exact aux _ _ (m 1) (m 2) (by linarith) (by ring)
    | exact aux _ _ (m 1) (m 3) (by linarith) (by ring)
    | exact aux _ _ (m 2) (m 3) (by linarith) (by ring)

lemma Deficit.total_pos (h : Deficit D) : 0 ≤ totalD D :=
  div_nonneg (Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => h.pos i j) (by norm_num)

lemma cost_pos (h : Deficit D) (hm : ∀ i, 0 ≤ m i) : 0 ≤ cost m D :=
  Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ =>
    mul_nonneg (mul_nonneg (hm i) (hm j)) (h.pos i j)

lemma Deficit.average (h : Deficit D) (m : J → ℝ) (ha : ∑ i, m i = 4*a)
    (hs : 0 ≤ s) (hu : s ≤ 1) :
    totalD D * (4*s*a^2) ≤ (2+s)*(totalD D*dev m a+s*cost m D) := by
  have aux (i j : J) : D i j * (4*s*a^2) ≤
      (2+s)*(D i j*dev m a+2*s*(m i*m j*D i j)) := by
    by_cases eq : i = j
    · simp [eq,h.diag]
    linarith only [mul_le_mul_of_nonneg_left (dev_pair m ha hs hu i j eq) (h.pos i j)]
  have he := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
    Finset.sum_le_sum (s := Finset.univ) fun j _ => aux i j
  simp only [← Finset.mul_sum,Finset.sum_add_distrib,← Finset.sum_mul] at he
  unfold totalD cost
  linarith only [he]

lemma Deficit.coarse (h : Deficit D) (hm : ∀ i, 0 ≤ m i) (ha : ∑ i, m i = 4*a)
    (hsmall : 3*(dev m a+cost m D) < 4*a^2) : totalD D < 1 := by
  by_contra! h'
  have he := h.average m ha (s := 1) zero_le_one le_rfl
  have h₀ := mul_lt_mul_of_pos_left hsmall (zero_lt_one.trans_le h')
  have hp := le_mul_of_one_le_left (cost_pos h hm) h'
  linarith only [hp,he,h₀]

lemma Deficit.budget (h : Deficit D) (hm : ∑ i, m i = 1) (hu : totalD D ≤ 1)
    (hdev : dev m (1/4) + cost m D ≤ 2*d) (hd : 1-8*d > 0) :
    totalD D ≤ 16*d/(1-8*d) := by
  rw [le_div_iff₀ hd]
  rcases h.total_pos.eq_or_lt with hz|hz
  · have zero (i j : J) : D i j = 0 := by
      have hh := Finset.single_le_sum (f := fun i => ∑ j, D i j)
        (fun i _ => Finset.sum_nonneg fun j _ => h.pos i j) (Finset.mem_univ i)
      have hi := Finset.single_le_sum (f := D i) (fun j _ => h.pos i j) (Finset.mem_univ j)
      unfold totalD at hz
      exact le_antisymm (by linarith only [hh,hi,hz]) (h.pos i j)
    have hc : cost m D = 0 := by simp [cost,zero]
    rw [← hz,zero_mul]
    linarith [dev_pos m (1/4)]
  have he := h.average m (a := 1/4) (by linarith) h.total_pos hu
  apply le_of_mul_le_mul_left _ hz
  have hg := mul_le_mul_of_nonneg_left hdev (mul_nonneg
    (show 0 ≤ 2+totalD D by linarith) hz.le)
  linarith only [he,hg]

end Five
