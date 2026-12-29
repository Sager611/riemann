import SmallI

/-! Scale by U. Cone constraints, monotone trimming and exact radial estimate. -/
noncomputable section
namespace Small

def w (s d f : ℝ) := 9*(U:ℝ)^2-30*U*s+30*s^2+15*d^2+15*f^2
def b (s f : ℝ) := (2*(U:ℝ)-5*s)^2+15*f^2
def loss (s : ℝ) := (nn:ℝ) * (4*(U:ℝ)^2-20*U*s+40*s^2) -
  (mm:ℝ)*(9*(U:ℝ)^2-30*U*s+45*s^2)

def feasible (s d f : ℝ) := 0 ≤ s ∧ 10*s ≤ U ∧ |f| ≤ s ∧ 3*|d| ≤ U ∧
  (mm:ℝ)*w s d f ≤ nn*b s f

def region (a : Box) := 0 ≤ a.s.l ∧ 10*a.s.h ≤ U

lemma wint (s d f : ℤ) : (W s d f:ℝ) = w s d f := by
  unfold W w;push_cast;ring

lemma bint (s f : ℤ) : (N s f:ℝ) = b s f := by
  unfold N b;push_cast;ring

lemma lint (s : ℤ) : (L s:ℝ) = loss s := by
  unfold L loss;push_cast;ring

lemma wpos {s d f : ℝ} (h : 10*s ≤ U) : 0 < w s d f := by
  unfold w
  rw [u] at *
  linarith only [h,sq_nonneg s,sq_nonneg d,sq_nonneg f]

lemma wint_pos {s d f : ℤ} (h : 10*(s:ℝ) ≤ U) : 0 < W s d f := by
  have he := wpos (d := d) (f := f) h
  rw [← wint] at he;exact_mod_cast he

lemma bpos {s f : ℝ} (h : 10*s ≤ U) : 0 < b s f := by
  unfold b
  have he : 0 < 2*(U:ℝ)-5*s := by linarith [u0]
  exact add_pos_of_pos_of_nonneg (sq_pos_of_pos he) (by positivity)

lemma loss_mono {x y : ℝ} (hxy : x ≤ y) (hu : 10*y ≤ U) : loss y ≤ loss x := by
  unfold loss nn mm
  push_cast
  linarith only [mul_nonneg (sub_nonneg.mpr hxy)
    (show 0 ≤ 20*(U:ℝ)-20*x-20*y - (U:ℝ) by linarith [u0]),
    mul_nonneg (sub_nonneg.mpr hxy) u0.le,
    mul_nonneg (sub_nonneg.mpr hxy) (show 0 ≤ (U:ℝ)-5*x-5*y by linarith)]

lemma cut_le {z lo hi : ℤ} {s : ℝ} (n : ℕ) (h : (z:ℝ) ≤ loss s)
    (hh : s ≤ hi) (hu : 10*s ≤ U) : s ≤ (cut z lo hi n:ℝ) := by
  induction n generalizing lo hi with
  | zero => exact hh
  | succ n ih =>
    rw [cut]
    split
    · exact hh
    dsimp only
    split
    · exact ih hh
    next ht =>
      apply ih
      by_contra! h'
      have hl := h.trans (loss_mono h'.le hu)
      rw [← lint] at hl
      exact ht (by exact_mod_cast hl)

lemma cut_upper (z lo hi : ℤ) (n : ℕ) : cut z lo hi n ≤ hi := by
  induction n generalizing lo hi with
  | zero => exact le_rfl
  | succ n ih =>
    rw [cut]
    split
    · exact le_rfl
    dsimp only
    split
    · exact ih _ _
    exact (ih _ _).trans (by omega)

lemma sharp {s t d g f : ℝ} (hs : 0 ≤ s) (h : s ≤ t) (ht : 10*t ≤ U)
    (hd : g^2 ≤ d^2) (hf : f^2 ≤ t^2) :
    b t f * w s g f ≤ b s f * w t d f := by
  have he : 0 < 2*(U:ℝ)-5*t := by linarith [u0]
  have hb : 0 ≤ (2*(U:ℝ)-5*s)^2 - (2*(U:ℝ)-5*t)^2 :=
    sub_nonneg.mpr (pow_le_pow_left₀ he.le (by linarith) 2)
  have he' : w t g f ≤ w t d f := by unfold w;linarith
  apply le_trans _ (mul_le_mul_of_nonneg_left he' (bpos (by linarith : 10*s ≤ U)).le)
  have hu := u0
  have hyp : 0 ≤ t-s := sub_nonneg.mpr h
  have H (a z : ℝ) (ha : a ≤ t) (hz : z ≤ t) :
      (U:ℝ)^2 ≤ (2*(U:ℝ)-5*a)*(U-z) := by
    linarith only [mul_le_mul (show 3*(U:ℝ)/2 ≤ 2*U-5*a by linarith)
      (show 9*(U:ℝ)/10 ≤ U-z by linarith) (by positivity) (by linarith : 0 ≤ 2*(U:ℝ)-5*a),
      sq_nonneg (U:ℝ)]
  have he'' : 100*f^2 ≤ (U:ℝ)^2 := by
    linarith only [hf,pow_le_pow_left₀ (by linarith : 0 ≤ 10*t) ht 2]
  have hg : f^2*(2*(U:ℝ)-s-t) ≤ (U:ℝ)^2/100*(2*U) := by
    exact mul_le_mul (by linarith) (by linarith) (by linarith) (by positivity)
  have heq : 0 ≤ 3*(U:ℝ)*((2*U-5*s)*(U-t)+(2*U-5*t)*(U-s)) -
      15*f^2*(2*(U:ℝ)-s-t) := by
    linarith only [mul_le_mul_of_nonneg_left (H s t h le_rfl) hu.le,
      mul_le_mul_of_nonneg_left (H t s le_rfl h) hu.le,hg,pow_nonneg hu.le 3]
  unfold b w
  linarith only [mul_nonneg hb (sq_nonneg g),mul_nonneg hyp heq]

end Small
