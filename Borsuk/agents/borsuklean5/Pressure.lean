import Simplex

noncomputable section
namespace Small
open scoped RealInnerProductSpace

def largeAngle (v : Gen) (p q : J → ℝ) :=
  (9539/15461)*‖combine v p‖*‖combine v q‖ ≤ -⟪combine v p,combine v q⟫

lemma weights.nz {v : Gen} {p : J → ℝ} (h : Regular v) (hp : weights p) :
    0 < ‖combine v p‖ := by
  apply norm_pos_iff.mpr
  intro hg
  have he := hp.2
  simp [sum4,h.inject hg] at he

lemma separation {x y : E} (hx : ‖x‖^2 ≤ 30922/100000) (hy : ‖y‖^2 ≤ 30922/100000)
    (hd : ‖x-y‖ = 1) :
    x ≠ 0 ∧ y ≠ 0 ∧ (9539/15461)*‖x‖*‖y‖ ≤ -⟪x,y⟫ := by
  have he := congrArg (· ^2) hd
  rw [norm_sub_sq_real] at he
  refine ⟨?_,?_,?_⟩
  · intro h;rw [h,zero_sub,norm_neg] at hd;rw [hd] at hy;norm_num at hy
  · intro h;rw [h,sub_zero] at hd;rw [hd] at hx;norm_num at hx
  linarith only [hx,hy,he,sq_nonneg (‖x‖-‖y‖)]

variable {v : Gen} {p q : J → ℝ}

lemma pressure {x y : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hh : (9539/15461)*‖x • combine v p‖*‖y • combine v q‖ ≤
      -⟪x • combine v p,y • combine v q⟫) : largeAngle v p q := by
  rw [norm_smul,norm_smul,Real.norm_eq_abs,Real.norm_eq_abs,abs_of_pos hx,abs_of_pos hy,
    real_inner_smul_left,real_inner_smul_right] at hh
  unfold largeAngle
  apply le_of_mul_le_mul_left _ (mul_pos hx hy)
  linarith only [hh]

lemma Regular.sq (h : Regular v) (p : J → ℝ) :
    4*‖combine v p‖^2 = 5*(∑ i,p i^2)-sum4 p^2 := by
  simpa only [real_inner_self_eq_norm_sq,pow_two] using h.pair p p

def projection (v : Gen) (p r : J → ℝ) :=
  ∀ i, 0 ≤ ⟪v i,combine v p⟫ + ⟪v i,combine v r⟫

lemma projection_iff (h : Regular v) (hp : weights p) (r : J → ℝ) :
    projection v p r ↔ ∀ i, 1 + sum4 r ≤ 5*(p i + r i) := by
  simp only [projection,h.dot,hp.2]
  exact forall_congr' fun i => by constructor <;> intro hi <;> linarith only [hi]

lemma projection.lower {r q : J → ℝ} (hr : projection v p r) (hq : weights q) :
    -⟪combine v p,combine v q⟫ ≤ ⟪combine v r,combine v q⟫ := by
  have hu := Finset.sum_nonneg (s := Finset.univ) fun i _ => mul_nonneg (hq.1 i) (hr i)
  simp only [mul_add,Finset.sum_add_distrib] at hu
  simp only [show combine v q = ∑ i,q i • v i from rfl,inner_sum]
  simp only [real_inner_smul_right,real_inner_comm (v _) (combine v p),
    real_inner_comm (v _) (combine v r)]
  linarith

lemma projection.sq {r q : J → ℝ} (hr : projection v p r) (h : Regular v)
    (hq : weights q) (hl : largeAngle v p q) :
    (mm:ℝ)*‖combine v p‖^2 ≤ nn*‖combine v r‖^2 := by
  have ht := le_of_mul_le_mul_right (hl.trans
    ((hr.lower hq).trans (real_inner_le_norm _ _))) (weights.nz h hq)
  have he := pow_le_pow_left₀ (by positivity) ht 2
  norm_num [mm,nn];linarith only [he]

lemma projection.strict {r q : J → ℝ} (hr : projection v p r) (h : Regular v)
    (hp : weights p) (hq : weights q) (hl : largeAngle v p q) :
    3*‖combine v p‖^2 < 8*‖combine v r‖^2 := by
  have he := hr.sq h hq hl
  norm_num [mm,nn] at he
  linarith only [he,sq_pos_of_pos (weights.nz h hp)]

def x₂ (p : J → ℝ) := (p 0+p 1)/3

def two (p : J → ℝ) : J → ℝ := ![0,0,x₂ p-p 2,x₂ p-p 3]

lemma first_case (h : Regular v) (hp : weights p) (hq : weights q) (hl : largeAngle v p q)
    (ho : Antitone p) : p 0/2 < p 1 := by
  by_contra! h'
  let r : J → ℝ := ![0,p 0/2-p 1,p 0/2-p 2,p 0/2-p 3]
  have hs := hp.2
  simp [sum4,Fin.sum_univ_four] at hs
  have a : p 2 ≤ p 0/2 := (ho (by decide : (1:J) ≤ 2)).trans h'
  have b : p 3 ≤ p 0/2 := (ho (by decide : (1:J) ≤ 3)).trans h'
  have hr : projection v p r := by
    rw [projection_iff h hp]
    intro i
    fin_cases i <;> norm_num [r,sum4,Fin.sum_univ_four] <;> linarith [hp.1 0]
  have hu := hr.strict h hp hq hl
  have he := h.sq r
  have hg := h.sq p
  simp [sum4,r,Fin.sum_univ_four] at he hg
  have aux (i : J) (hi : p i ≤ p 0/2) := mul_nonneg (hp.1 i) (sub_nonneg.mpr hi)
  linarith only [he,hg,hu,aux 1 h',aux 2 a,aux 3 b,mul_nonneg (hp.1 1) (hp.1 2),
    mul_nonneg (hp.1 1) (hp.1 3),mul_nonneg (hp.1 2) (hp.1 3)]

lemma last_case (h : Regular v) (hp : weights p) (hq : weights q) (hl : largeAngle v p q)
    (ho : Antitone p) : p 2 < x₂ p := by
  by_contra! h'
  unfold x₂ at h'
  let a := (p 0+p 1+p 2)/4
  let r : J → ℝ := ![0,0,0,a-p 3]
  have hs := hp.2
  simp [sum4,Fin.sum_univ_four] at hs
  have h₁ := ho (by decide : (0:J) ≤ 2)
  have h₂ := ho (by decide : (1:J) ≤ 2)
  have hr : projection v p r := by
    rw [projection_iff h hp]
    intro i
    fin_cases i <;> norm_num [r,a,sum4,Fin.sum_univ_four] <;> linarith
  have hu := hr.strict h hp hq hl
  have he := h.sq r
  have hg := h.sq p
  simp [sum4,r,a,Fin.sum_univ_four] at he hg
  have hx : 0 ≤ p 0+p 1+p 2-2*p 3 := by
    linarith [ho (by decide : (2:J) ≤ 3),hp.1 3]
  linarith only [he,hg,hu,mul_nonneg (hp.1 3) hx,sq_nonneg (p 0-p 1),
    sq_nonneg (p 0-p 2),sq_nonneg (p 1-p 2)]

end Small
