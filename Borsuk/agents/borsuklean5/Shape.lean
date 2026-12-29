import Pressure

noncomputable section
namespace Small
open scoped RealInnerProductSpace

def fromWeight (p : J → ℝ) : Params :=
  ⟨(p 2+p 3)*U,(p 0-p 1)*U,(p 2-p 3)*U⟩

lemma shape {s d f : ℝ} (_hs : 0 ≤ s) (hf : |f| ≤ s)
    (ht : 5*s+3*|f| ≤ 2*U) (he : (mm:ℝ)*w s d f ≤ nn*b s f) : 10*s ≤ U := by
  by_contra! h
  unfold w b mm nn at he
  push_cast at he
  rcases le_total (4*s) (U:ℝ) with h₁|h₁
  · have hh := pow_le_pow_left₀ (abs_nonneg _) hf 2
    rw [sq_abs] at hh
    linarith only [he,hh,sq_nonneg d,
      mul_nonneg (sub_nonneg.mpr h.le) (sub_nonneg.mpr h₁),
      mul_nonneg (sub_nonneg.mpr h.le) u0.le,
      mul_nonneg (sub_nonneg.mpr h₁) u0.le,sq_pos_of_pos u0]
  have hg : (3*|f|)^2 ≤ (2*(U:ℝ)-5*s)^2 := by
    exact pow_le_pow_left₀ (by positivity) (by linarith) 2
  rw [mul_pow,sq_abs] at hg
  have hr : 5*s ≤ 2*(U:ℝ) := by linarith [abs_nonneg f]
  linarith only [he,hg,sq_nonneg d,
    mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr hr),
    mul_nonneg (sub_nonneg.mpr h₁) u0.le,
    mul_nonneg (sub_nonneg.mpr hr) u0.le,sq_pos_of_pos u0]

variable {v : Gen} {p q : J → ℝ}

lemma raw_norm (h : Regular v) (hp : weights p) :
    w (fromWeight p).s (fromWeight p).d (fromWeight p).f = 24*‖combine v p‖^2*U^2 := by
  have hg := h.sq p
  have hs := hp.2
  simp only [sum4,Fin.sum_univ_four] at hg hs
  unfold fromWeight w
  dsimp only
  rw [u]
  have he : p 0 = 1-p 1-p 2-p 3 := by linarith
  rw [he] at hg ⊢
  linarith only [hg]

lemma raw_proj (h : Regular v) (hp : weights p) :
    b (fromWeight p).s (fromWeight p).f = 24*‖combine v (two p)‖^2*U^2 := by
  have hg := h.sq (two p)
  have hs := hp.2
  have hu : sum4 (two p) = (p 0+p 1)/3-p 2 + ((p 0+p 1)/3-p 3) := by simp [sum4,Fin.sum_univ_four,two,x₂]
  rw [hu,Fin.sum_univ_four] at hg
  simp only [show two p 0 = 0 from rfl,show two p 1 = 0 from rfl,show two p 2 = (p 0+p 1)/3-p 2 from rfl,show two p 3 = (p 0+p 1)/3-p 3 from rfl] at hg
  simp [sum4,Fin.sum_univ_four] at hs
  unfold fromWeight b
  dsimp only
  rw [u]
  have he : p 0 = 1-p 1-p 2-p 3 := by linarith
  rw [he] at hg
  linarith only [hg]

def prominent (p : J → ℝ) := 0 ≤ p 0 ∧ 0 ≤ p 1 ∧ 0 ≤ p 2 ∧ 0 ≤ p 3 ∧
  (p 0+p 1)/3 ≤ p 0 ∧ (p 0+p 1)/3 ≤ p 1 ∧ p 2 ≤ (p 0+p 1)/3 ∧ p 3 ≤ (p 0+p 1)/3

lemma sorted_prominent (h : Regular v) (hp : weights p) (hq : weights q)
    (hl : largeAngle v p q) (ho : Antitone p) : prominent p := by
  have h₀ := first_case h hp hq hl ho
  have h₁ := last_case h hp hq hl ho
  unfold x₂ at h₁
  have h₂ := ho (by decide : (0:J) ≤ 1)
  have h₃ := ho (by decide : (2:J) ≤ 3)
  exact ⟨hp.1 _,hp.1 _,hp.1 _,hp.1 _,by linarith,by linarith,by linarith,by linarith⟩

lemma two_valid (h : Regular v) (hp : weights p) (he : prominent p) :
    projection v p (two p) := by
  rw [projection_iff h hp]
  obtain ⟨a,b,c,d,e,f,g,i⟩ := he
  have hs := hp.2
  simp [sum4,Fin.sum_univ_four] at hs
  intro j
  fin_cases j <;> norm_num [two,x₂,sum4,Fin.sum_univ_four] <;> linarith

lemma shape_ok (h : Regular v) (hp : weights p) (hq : weights q)
    (hl : largeAngle v p q) (hd : prominent p) : Legal (fromWeight p) := by
  have hu := (two_valid h hp hd).sq h hq hl
  have hm : (mm:ℝ)*w (fromWeight p).s (fromWeight p).d (fromWeight p).f ≤
      nn*b (fromWeight p).s (fromWeight p).f := by
    rw [raw_norm h hp,raw_proj h hp]
    linarith only [mul_le_mul_of_nonneg_right hu (sq_nonneg (U:ℝ))]
  have hs := hp.2
  simp [sum4,Fin.sum_univ_four] at hs
  obtain ⟨a,b,c,d,e,f,g,i⟩ := hd
  have hv : 0 ≤ (fromWeight p).s := mul_nonneg (add_nonneg c d) u0.le
  have ht : |(fromWeight p).f| ≤ (fromWeight p).s := by
    simp only [fromWeight,abs_mul,abs_of_pos u0]
    exact mul_le_mul_of_nonneg_right (by rw [abs_le];constructor <;> linarith) u0.le
  refine ⟨hv,shape hv ht ?_ hm,ht,?_,hm⟩
  · simp only [fromWeight,abs_mul,abs_of_pos u0,← mul_assoc,← add_mul]
    apply mul_le_mul_of_nonneg_right _ u0.le
    rw [← le_sub_iff_add_le',mul_comm,← le_div_iff₀ (by norm_num : (0:ℝ) < 3),abs_le]
    constructor <;> linarith
  simp only [fromWeight,abs_mul,abs_of_pos u0,← mul_assoc]
  apply mul_le_of_le_one_left u0.le
  rw [mul_comm,← le_div_iff₀ (by norm_num : (0:ℝ) < 3),abs_le]
  constructor <;> linarith

lemma big (h : Regular v) (hp : weights p) (he : Legal (fromWeight p)) :
    1/4 ≤ ‖combine v p‖^2 := by
  have hs := he.2.1
  have hb := raw_norm h hp
  unfold w at hb
  rw [u] at hs hb
  linarith only [hs,hb,sq_nonneg (fromWeight p).s,sq_nonneg (fromWeight p).d,
    sq_nonneg (fromWeight p).f]

lemma leading (hp : weights p) (he : Legal (fromWeight p)) (hd : prominent p) :
    3/10 ≤ p 0 ∧ 3/10 ≤ p 1 := by
  have hs := hp.2
  have hf := he.2.1
  simp [sum4,Fin.sum_univ_four] at hs
  simp [fromWeight,U] at hf
  obtain ⟨_,_,_,_,a,b,_⟩ := hd
  constructor <;> linarith

end Small
