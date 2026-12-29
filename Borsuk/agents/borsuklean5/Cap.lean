import Cash

/-! Absorb the height dependence of the third gap coefficient, or
use the uniform squared-radius cap instead. -/
noncomputable section
namespace Five
open Moment
open scoped RealInnerProductSpace

variable {c : Cell} {b : J → J → Coeff} {R h : ℝ} {S : ℝ}
    {p : J → W} {u e : W} {m : J → ℝ} {μ H : ℝ}

lemma excess_low (v : Band c b R h) (Y : W) (hy : ‖Y‖ ≤ r (yr c)) :
    r (rise c)*gamma c - excess c ≤ R/(2*Real.sqrt 2) := by
  have he : r (rise c) = r (lower c)*(1/r (mu c)-1) := by unfold r rise;push_cast;rfl
  have eq : r (rise c)*gamma c - (r (G c)/r (mu c)-1)/(4*Real.sqrt 2) =
      (1-r (G c))/(4*Real.sqrt 2) := by
    rw [he]
    unfold gamma
    have hu := v.lp
    have hm := v.mpositive
    field_simp;ring
  have hd : 0 ≤ 1-Real.sqrt (1-r (freq c)) := by
    have hn : 0 < r (freq c) := by unfold r;exact_mod_cast (horizontal_data v.hor).1
    have := Real.sq_sqrt (sub_nonneg.mpr v.small.le)
    nlinarith
  have hp := mul_nonneg (mul_nonneg (Real.sqrt_nonneg (3/4)) ((norm_nonneg _).trans hy)) hd
  have hg := div_le_div_of_nonneg_right (show 1-r (G c) ≤ 2*R by linarith [v.gle])
    (by positivity : 0 ≤ 4*Real.sqrt 2)
  rw [show 2*R/(4*Real.sqrt 2) = R/(2*Real.sqrt 2) by ring] at hg
  unfold excess
  linarith only [eq,hg,hp]

lemma small_gamma (v : Band c b R h) {z : ℝ} (_hz : 0 ≤ z)
    (hu : 3*z^2/4 ≤ R) : R + R*z/Real.sqrt 2 ≤ 1-r (L c) := by
  have hl := v.low.trans v.l
  have hr := v.u.trans v.high
  have hs : z/Real.sqrt 2 ≤ 51/100 := by
    apply le_of_sq_le_sq _ (by norm_num)
    rw [div_pow,Real.sq_sqrt (by norm_num)]
    linarith
  rw [mul_div_assoc]
  linarith only [hr,v.l,mul_le_mul_of_nonneg_left hs (by linarith : 0 ≤ R)]

lemma cap_interpolate (v : Band c b R h) (Y : W) (hy : ‖Y‖ ≤ r (yr c))
    {A B t z q : ℝ} (hq : q ≤ R) (hA : 0 ≤ A) (hz : 0 ≤ z)
    (hz' : 3*z^2/4 ≤ R) (hm : r (rise c) ≤ H)
    (hb : B ≤ excess c + gamma c * (H-r (rise c)))
    (hh : q - 2*H*t - A - 2*B*z ≤ 1-R) :
    q - 2*r (rise c)*t - A - 2*excess c*z ≤ 1-r (L c) := by
  rcases le_total (t+gamma c*z) 0 with ht|ht
  · linarith only [hh,v.l,mul_le_mul_of_nonneg_right hb hz,
      mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hm) ht]
  have hi := small_gamma v hz hz'
  rw [mul_div_assoc] at hi
  have he := excess_low v Y hy
  rw [show R/(2*Real.sqrt 2) = R*(Real.sqrt 2)⁻¹/2 by ring] at he
  rw [div_eq_mul_inv z] at hi
  linarith only [hi,hA,hq,mul_le_mul_of_nonneg_right he hz,
    mul_nonneg v.rise_pos.le ht]

lemma cap_basic (v : Band c b R h) (Y : W) (hy : ‖Y‖ ≤ r (yr c))
    {A B t z q : ℝ} (hq : q ≤ R) (hA : 0 ≤ A) (hz : 0 ≤ z)
    (hm : r (rise c) ≤ H) (hb : B ≤ Real.sqrt (3/4)*r (yr c))
    (hh : q - 2*H*t - A - 2*B*z ≤ 1-R) :
    q - 2*r (rise c)*t - A - 2*(Real.sqrt (3/4)*r (yr c))*z ≤ 1-r (L c) := by
  rcases le_total t 0 with ht|ht
  · linarith only [v.l,hh,mul_le_mul_of_nonneg_right hb hz,
      mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hm) ht]
  have hg := mul_nonneg (mul_nonneg (Real.sqrt_nonneg (3/4)) ((norm_nonneg _).trans hy)) hz
  linarith only [v.gp,hg,hq,hA,mul_nonneg v.rise_pos.le ht,v.l]

lemma cap_final (v : Band c b R h) (Y : W) (hy : ‖Y‖ ≤ r (yr c))
    {A B t z q : ℝ} (hq : q ≤ R) (hA : 0 ≤ A) (hz : 0 ≤ z)
    (hz' : 3*z^2/4 ≤ R) (hm : r (rise c) ≤ H)
    (hb : B ≤ excess c + gamma c * (H-r (rise c)))
    (hb' : B ≤ Real.sqrt (3/4)*r (yr c))
    (hh : q - 2*H*t - A - 2*B*z ≤ 1-R) :
    q - 2*r (rise c)*t - A - 2*r (zr c)*z ≤ 1-r (L c) := by
  have hi := cap_interpolate v Y hy hq hA hz hz' hm hb hh
  have hj := cap_basic v Y hy hq hA hz hm hb' hh
  have he := bound_cap v Y hy
  have hp := bounds (Bool.and_eq_true_iff.mp (Bool.and_eq_true_iff.mp (Bool.and_eq_true_iff.mp v.vert).1).1).2
  have hc : Real.sqrt (3/4)*r (yr c) ≤ r (up (3/4))*r (yr c) :=
    mul_le_mul_of_nonneg_right (by simpa [r] using hp.2.2) ((norm_nonneg _).trans hy)
  have eq : r (zr c) = min (r (up (3/4))*r (yr c))
      ((r (G c)/r (mu c)-1)/(4*r (root 2)) +
        r (up (3/4))*r (yr c)*(1-r (root (1-freq c)))) := by
    unfold r zr;push_cast;rfl
  rw [eq]
  rcases le_total (r (up (3/4))*r (yr c)) ((r (G c)/r (mu c)-1)/(4*r (root 2)) +
        r (up (3/4))*r (yr c)*(1-r (root (1-freq c)))) with h|h
  · rw [min_eq_left h];linarith only [hj,mul_le_mul_of_nonneg_right hc hz]
  rw [min_eq_right h];linarith only [hi,mul_le_mul_of_nonneg_right he hz]

end Five
