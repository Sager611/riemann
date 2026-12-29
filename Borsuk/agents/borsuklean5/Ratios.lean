import Trim

noncomputable section
namespace Small

variable {s d f x y z : ℝ}

lemma wmono (hx : x ≤ s) (hu : 10*s ≤ U) (hy : d^2 ≤ y^2) (hz : f^2 ≤ z^2) :
    w s d f ≤ w x y z := by
  unfold w
  linarith only [hy,hz,mul_nonneg (sub_nonneg.mpr hx) (show (0:ℝ) ≤ U-s-x by linarith [u0])]

lemma zmono (hx : x ≤ s) (hu : 10*s ≤ U) (hl : 0 ≤ x)
    (hy : d^2 ≤ y^2) (hz : f^2 ≤ z^2) :
    x^2/w x y z ≤ s^2/w s d f :=
  div_le_div₀ (sq_nonneg _) (pow_le_pow_left₀ hl hx 2) (wpos hu) (wmono hx hu hy hz)

lemma dmono (hx : x ≤ s) (hu : 10*s ≤ U) (hy : y^2 ≤ d^2) (hz : f^2 ≤ z^2) :
    y^2 / w x y z ≤ d^2 / w s d f := by
  apply le_trans (div_le_div_of_nonneg_left (sq_nonneg _) (wpos hu)
    (wmono hx hu le_rfl hz))
  rw [div_le_div_iff₀ (wpos hu) (wpos hu)]
  have he := mul_nonneg (sub_nonneg.mpr hy) (wpos (d := 0) (f := f) hu).le
  unfold w at *
  linarith only [he]

lemma cmono (hx : x ≤ s) (hu : 10*s ≤ U) (hl : 0 ≤ x)
    (hy : d^2 ≤ y^2) (hz : f^2 ≤ z^2) :
    (3*U-5*s)^2 / w s y z ≤ (3*U-5*x)^2 / w x d f := by
  have he : 0 ≤ 3*(U:ℝ)-5*s := by linarith [u0]
  have he' : (3*U-5*s)^2 ≤ (3*U-5*x)^2 :=
    pow_le_pow_left₀ he (by linarith) 2
  have hg := mul_le_mul he' hy (sq_nonneg _) (sq_nonneg _)
  have hk := mul_le_mul he' hz (sq_nonneg _) (sq_nonneg _)
  have hh := mul_le_mul he' (pow_le_pow_left₀ hl hx 2) (sq_nonneg _) (sq_nonneg _)
  rw [div_le_div_iff₀ (wpos hu) (wpos (by linarith : 10*x ≤ U))]
  unfold w
  linarith only [hg,hk,hh]

def vector (s d f : ℝ) : Vec ℝ :=
  ⟨(3*U-5*s) * U/Real.sqrt (w s d f),Real.sqrt 5*s*U/Real.sqrt (w s d f),
   Real.sqrt 15*d*U/Real.sqrt (w s d f),Real.sqrt 15*f*U/Real.sqrt (w s d f)⟩

def signs (s d f : ℝ) := Real.sqrt 15*d*U/Real.sqrt (w s d f)

lemma scale_ratio {a : ℝ} {n m : ℤ} (hn : 0 ≤ n) (hm : 0 < m)
    (hw : 0 < a) (hu : (n:ℝ)/m ≤ x^2/a) :
    (rad n m:ℝ)^2 ≤ (x*U/Real.sqrt a)^2 := by
  apply (rad_down hn hm).trans
  rw [div_pow,Real.sq_sqrt hw.le,mul_pow]
  simp only [div_eq_mul_inv] at hu ⊢
  linarith only [mul_le_mul_of_nonneg_right hu (sq_nonneg (U:ℝ))]

lemma scale_ratio' {a : ℝ} {n m : ℤ} (hm : 0 < m)
    (hw : 0 < a) (hu : x^2/a ≤ (n:ℝ)/m) :
    (x*U/Real.sqrt a)^2 ≤ (ru n m:ℝ)^2 := by
  apply le_trans _ (rad_up hm)
  rw [div_pow,Real.sq_sqrt hw.le,mul_pow]
  simp only [div_eq_mul_inv] at hu ⊢
  linarith only [mul_le_mul_of_nonneg_right hu (sq_nonneg (U:ℝ))]

lemma sign_sq (s d f : ℝ) (hu : 10*s ≤ U) :
    (signs s d f)^2 = (d^2 / w s d f) * (15*(U:ℝ)^2) := by
  unfold signs
  rw [div_pow,Real.sq_sqrt (wpos hu).le,mul_pow,mul_pow,Real.sq_sqrt (by norm_num)]
  ring

lemma posU : (0:ℝ) ≤ 15*(U:ℝ)^2 := by positivity

lemma sign_bounds {a b c : I} (hs : Mem a s) (hd : Mem b d) (hf : Mem c f)
    (hu : 10*(a.h:ℝ) ≤ U) : Mem (diff a b c) (signs s d f) := by
  have ht := le_trans (mul_le_mul_of_nonneg_left hs.2 (by norm_num : (0:ℝ) ≤ 10)) hu
  have hl := le_trans (mul_le_mul_of_nonneg_left hs.1 (by norm_num : (0:ℝ) ≤ 10)) ht
  have scale (x : ℤ) (y : ℝ) :
      15*(x:ℝ)*x*U^2/y = ((x:ℝ)^2/y) * (15*U^2) := by ring
  have he := sign_sq s d f ht
  have hp : (0:ℤ) < 15 := by decide
  constructor
  · simp only [diff]
    split
    next h =>
      have hn : (0:ℝ) ≤ b.l := by exact_mod_cast h
      have hd' := hn.trans hd.1
      have hu' := dmono hs.1 ht (pow_le_pow_left₀ hn hd.1 2) hf.top2
      apply le_of_sq_le_sq _ (by unfold signs;have := u0;positivity)
      apply (rad_down (mul_nonneg (mul_nonneg hp.le h) h) (wint_pos hl)).trans
      rw [wint,he]; push_cast;rw [scale]
      linarith only [mul_le_mul_of_nonneg_right hu' posU]
    next h =>
      rw [Int.cast_neg,neg_le]
      by_cases hg : 0 ≤ d
      · exact le_trans (neg_nonpos.mpr (by unfold signs;have := u0;positivity)) up_pos
      apply le_of_sq_le_sq _ up_pos
      rw [neg_sq,he]
      apply le_trans _ (rad_up (wint_pos hu))
      rw [wint];push_cast;rw [scale]
      have ht' : d^2 ≤ (b.l:ℝ)^2 := by nlinarith only [hd.1,hg]
      linarith only [mul_le_mul_of_nonneg_right (dmono hs.2 hu ht' hf.bot2) posU]
  simp only [diff]
  split
  next h =>
    have hn : (b.h:ℝ) ≤ 0 := by exact_mod_cast h
    have hg := hd.2.trans hn
    rw [Int.cast_neg,le_neg]
    apply le_of_sq_le_sq _ (by
      unfold signs
      exact neg_nonneg.mpr (div_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos
          (Real.sqrt_nonneg _) hg) u0.le) (Real.sqrt_nonneg _)))
    rw [neg_sq,he]
    apply (rad_down (by nlinarith [sq_nonneg b.h]) (wint_pos hl)).trans
    rw [wint];push_cast;rw [scale]
    have ht' : (b.h:ℝ)^2 ≤ d^2 := by nlinarith only [hd.2,hn]
    linarith only [mul_le_mul_of_nonneg_right (dmono hs.1 ht ht' hf.top2) posU]
  next h =>
    by_cases hz : d ≤ 0
    · exact le_trans (div_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos
          (Real.sqrt_nonneg _) hz) u0.le) (Real.sqrt_nonneg _)) up_pos
    apply le_of_sq_le_sq _ up_pos
    rw [he]
    apply le_trans _ (rad_up (wint_pos hu))
    rw [wint];push_cast;rw [scale]
    linarith only [mul_le_mul_of_nonneg_right
      (dmono hs.2 hu (pow_le_pow_left₀ (le_of_not_ge hz) hd.2 2) hf.bot2) posU]

end Small
