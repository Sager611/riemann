import Mathlib

/-! Finite and algebraic steps of PROOF.md: Lemma 0 (sides), Lemma 1, two estimates of Lemma 2, Lemma 3, step (d) of Lemma 5, the convexity step of Proposition 6. -/

open Finset

namespace FourContacts

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- Lemma 0: a point of the segment between two unit vectors is at least as long as the midpoint. -/
theorem side_norm (a b : V) (ha : ‖a‖ = 1) (hb : ‖b‖ = 1) (t : ℝ) :
    (1 + inner ℝ a b) / 2 ≤ ‖(1 - t) • a + t • b‖ ^ 2 := by
  have h : ‖(1 - t) • a + t • b‖ ^ 2 = 1 - 2 * t * (1 - t) * (1 - inner ℝ a b) := by
    rw [norm_add_sq_real, norm_smul, norm_smul, ha, hb, real_inner_smul_left, real_inner_smul_right]
    simp only [mul_one, Real.norm_eq_abs, sq_abs]
    ring
  have hc : inner ℝ a b ≤ 1 := by
    have := real_inner_le_norm a b
    rw [ha, hb] at this
    linarith
  rw [h]
  nlinarith [mul_nonneg (sub_nonneg.2 hc) (sq_nonneg (2 * t - 1))]

/-- Lemma 1: the three heavy contacts of four have a convex combination within 1/3 of the centre. -/
theorem heavy_triple (w : Fin 4 → ℝ) (v : Fin 4 → V) (hv : ∀ i, ‖v i‖ = 1) (hw : ∀ i, 0 < w i)
    (h1 : ∑ i, w i = 1) (hmin : ∀ i, w 3 ≤ w i) (h0 : ∑ i, w i • v i = 0) :
    ‖(1 - w 3)⁻¹ • (w 0 • v 0 + w 1 • v 1 + w 2 • v 2)‖ ≤ 1 / 3 := by
  have h4 : w 3 ≤ 1 / 4 := by
    rw [Fin.sum_univ_four] at h1
    have a := hmin 0
    have b := hmin 1
    have c := hmin 2
    linarith
  have hs : w 0 • v 0 + w 1 • v 1 + w 2 • v 2 = -(w 3 • v 3) := by
    rw [Fin.sum_univ_four] at h0
    exact eq_neg_of_add_eq_zero_left h0
  have hp : 0 < 1 - w 3 := by linarith
  rw [hs, norm_smul, norm_neg, norm_smul, hv 3, mul_one, Real.norm_eq_abs, Real.norm_eq_abs,
    abs_of_pos (hw 3), abs_of_pos (inv_pos.mpr hp), inv_mul_le_iff₀ hp]
  linarith

/-- Lemma 2 (c): B is at least 5/3. -/
theorem five_weights (w : Fin 5 → ℝ) (h2 : ∀ i, w i < 1 / 2) (h1 : ∑ i, w i = 1) :
    5 / 3 ≤ ∑ i, w i / (1 - 2 * w i) := by
  have h : ∀ i, 1 / 3 + 25 / 9 * (w i - 1 / 5) ≤ w i / (1 - 2 * w i) := by
    intro i
    have hp : 0 < 1 - 2 * w i := by linarith [h2 i]
    rw [le_div_iff₀ hp]
    nlinarith [sq_nonneg (w i - 1 / 5)]
  calc (5 : ℝ) / 3 = ∑ i, (1 / 3 + 25 / 9 * (w i - 1 / 5)) := by
        rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib, h1]
        simp
        norm_num
    _ ≤ _ := Finset.sum_le_sum fun i _ => h i

/-- Lemma 2 (c): the mean square is at most 1/6. -/
theorem five_mean (B : ℝ) (h : 5 / 3 ≤ B) : (3 - B) / (3 * (1 + B)) ≤ 1 / 6 := by
  rw [div_le_iff₀ (by linarith)]
  linarith

/-- Lemma 2 (b): the estimate at weight at least 0.274. -/
theorem four_mean (w m : ℝ) (h0 : 0.274 ≤ w) (h1 : w ≤ 1) (h2 : m ≤ 0.6171) :
    (1 - 2 * w - w ^ 2 + m * w * (1 - w)) / 3 ≤ 1 / 6 := by
  have a : m * (w * (1 - w)) ≤ 0.6171 * (w * (1 - w)) :=
    mul_le_mul_of_nonneg_right h2 (mul_nonneg (by linarith) (by linarith))
  nlinarith [mul_nonneg (sub_nonneg.2 h0) (sub_nonneg.2 h0)]

/-- Lemma 3 (moving half-spaces). -/
theorem moving_halfspace {ι : Type*} [Fintype ι] (w : ι → ℝ) (hw : ∀ l, 0 ≤ w l) (h1 : ∑ l, w l = 1)
    (e z : ι → V) (c : V) (s : ι → ℝ) (s0 D : ℝ) (hs0 : 0 < s0) (hs : ∀ l, s0 ≤ s l)
    (he : ∀ l, ‖e l‖ ≤ 1) (hD : ∀ l, ‖e l - c‖ ^ 2 ≤ D)
    (h : ∀ l m, (s l + s m) / 2 - s0 / 2 * ‖e l - e m‖ ^ 2 + s0 / 2 * D ≤
      (inner ℝ (e l) (z m) + inner ℝ (e m) (z l)) / 2) :
    (∑ l, w l * s l) * (1 + ‖∑ l, w l • e l‖ ^ 2) / 2 ≤ inner ℝ (∑ l, w l • e l) (∑ l, w l • z l) := by
  set E := ∑ l, w l • e l with hE
  set S := ∑ l, w l * s l with hS
  set A := ∑ l, w l * ‖e l‖ ^ 2 with hA
  have dbl : ∀ f : ι → ι → ℝ, ∑ l, ∑ m, w l * w m * f l m = ∑ l, ∑ m, w l * w m * f m l := by
    intro f
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun l _ => Finset.sum_congr rfl fun m _ => by ring
  have left : ∀ f : ι → ℝ, ∑ l, ∑ m, w l * w m * f l = ∑ l, w l * f l := by
    intro f
    refine Finset.sum_congr rfl fun l _ => ?_
    have : ∀ m, w l * w m * f l = w l * f l * w m := fun m => by ring
    simp only [this]
    rw [← Finset.mul_sum, h1, mul_one]
  have right : ∀ f : ι → ℝ, ∑ l, ∑ m, w l * w m * f m = ∑ l, w l * f l := by
    intro f
    rw [dbl fun l m => f m]
    exact left f
  have innerE : ∀ y : ι → V, inner ℝ E (∑ m, w m • y m) = ∑ l, ∑ m, w l * w m * inner ℝ (e l) (y m) := by
    intro y
    rw [hE, sum_inner]
    refine Finset.sum_congr rfl fun l _ => ?_
    rw [inner_sum]
    refine Finset.sum_congr rfl fun m _ => ?_
    rw [real_inner_smul_left, real_inner_smul_right]
    ring
  have EE : ‖E‖ ^ 2 = ∑ l, ∑ m, w l * w m * inner ℝ (e l) (e m) := by
    rw [← real_inner_self_eq_norm_sq, ← innerE e]
  have sq : ∑ l, ∑ m, w l * w m * ‖e l - e m‖ ^ 2 = 2 * (A - ‖E‖ ^ 2) := by
    have : ∀ l m, w l * w m * ‖e l - e m‖ ^ 2 =
        w l * w m * ‖e l‖ ^ 2 + w l * w m * ‖e m‖ ^ 2 - 2 * (w l * w m * inner ℝ (e l) (e m)) := by
      intro l m
      rw [norm_sub_sq_real]
      ring
    simp only [this, Finset.sum_sub_distrib, Finset.sum_add_distrib]
    rw [left fun l => ‖e l‖ ^ 2, right fun l => ‖e l‖ ^ 2]
    simp only [← Finset.mul_sum]
    rw [← EE, ← hA]
    ring
  have EZ : S - s0 * (A - ‖E‖ ^ 2) + s0 / 2 * D ≤ inner ℝ E (∑ l, w l • z l) := by
    have sym : inner ℝ E (∑ l, w l • z l) =
        ∑ l, ∑ m, w l * w m * ((inner ℝ (e l) (z m) + inner ℝ (e m) (z l)) / 2) := by
      have a := innerE z
      have b := dbl fun l m => inner ℝ (e l) (z m)
      have : ∀ l m, w l * w m * ((inner ℝ (e l) (z m) + inner ℝ (e m) (z l)) / 2) =
          1 / 2 * (w l * w m * inner ℝ (e l) (z m)) + 1 / 2 * (w l * w m * inner ℝ (e m) (z l)) := by
        intro l m
        ring
      simp only [this, Finset.sum_add_distrib, ← Finset.mul_sum]
      rw [← b, ← a]
      ring
    have low : ∑ l, ∑ m, w l * w m * ((s l + s m) / 2 - s0 / 2 * ‖e l - e m‖ ^ 2 + s0 / 2 * D) =
        S - s0 * (A - ‖E‖ ^ 2) + s0 / 2 * D := by
      have : ∀ l m, w l * w m * ((s l + s m) / 2 - s0 / 2 * ‖e l - e m‖ ^ 2 + s0 / 2 * D) =
          1 / 2 * (w l * w m * s l) + 1 / 2 * (w l * w m * s m) -
            s0 / 2 * (w l * w m * ‖e l - e m‖ ^ 2) + s0 / 2 * D * (w l * w m) := by
        intro l m
        ring
      simp only [this, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
      rw [left s, right s, sq]
      simp only [h1, mul_one]
      rw [← hS]
      ring
    rw [sym, ← low]
    exact Finset.sum_le_sum fun l _ => Finset.sum_le_sum fun m _ =>
      mul_le_mul_of_nonneg_left (h l m) (mul_nonneg (hw l) (hw m))
  have hV : A - ‖E‖ ^ 2 ≤ D := by
    have a : ∑ l, w l * ‖e l - c‖ ^ 2 = A - 2 * inner ℝ E c + ‖c‖ ^ 2 := by
      have : ∀ l, w l * ‖e l - c‖ ^ 2 = w l * ‖e l‖ ^ 2 - 2 * (w l * inner ℝ (e l) c) + w l * ‖c‖ ^ 2 := by
        intro l
        rw [norm_sub_sq_real]
        ring
      simp only [this, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
      rw [h1, ← hA, hE, sum_inner]
      simp only [real_inner_smul_left]
      ring
    have b : ∑ l, w l * ‖e l - c‖ ^ 2 ≤ D := by
      calc _ ≤ ∑ l, w l * D := Finset.sum_le_sum fun l _ => mul_le_mul_of_nonneg_left (hD l) (hw l)
        _ = D := by rw [← Finset.sum_mul, h1, one_mul]
    have d := norm_sub_sq_real E c
    nlinarith [sq_nonneg ‖E - c‖]
  have hA1 : A ≤ 1 := by
    calc A ≤ ∑ l, w l * 1 := Finset.sum_le_sum fun l _ =>
          mul_le_mul_of_nonneg_left (by nlinarith [he l, norm_nonneg (e l)]) (hw l)
      _ = 1 := by simp [h1]
  have hS1 : s0 ≤ S := by
    calc s0 = ∑ l, w l * s0 := by rw [← Finset.sum_mul, h1, one_mul]
      _ ≤ S := Finset.sum_le_sum fun l _ => mul_le_mul_of_nonneg_left (hs l) (hw l)
  have hV0 : 0 ≤ A - ‖E‖ ^ 2 := by
    have : 0 ≤ ∑ l, ∑ m, w l * w m * ‖e l - e m‖ ^ 2 := Finset.sum_nonneg fun l _ =>
      Finset.sum_nonneg fun m _ => mul_nonneg (mul_nonneg (hw l) (hw m)) (sq_nonneg _)
    linarith [sq]
  nlinarith [mul_nonneg hs0.le (sub_nonneg.2 hV), mul_nonneg (sub_nonneg.2 hS1) (by linarith : 0 ≤ 1 - ‖E‖ ^ 2),
    mul_nonneg hs0.le (sub_nonneg.2 hA1)]

/-- Lemma 3, second form. -/
theorem halfspace_norm (S n i : ℝ) (hS : 0 ≤ S) (h : S * (1 + n ^ 2) / 2 ≤ i) : n * S ≤ i := by
  nlinarith [mul_nonneg hS (sq_nonneg (n - 1))]

/-- Lemma 5 (d), pieces on the sphere. -/
theorem inside_sphere (E f x : V) (R lam : ℝ) (hE : 0 < inner ℝ E f) (h : ‖E‖ * R ≤ inner ℝ E f)
    (hx : ‖x‖ ≤ R) (hl : x = lam • f) : lam ≤ 1 := by
  by_contra hc
  rw [not_le] at hc
  have a : inner ℝ E x = lam * inner ℝ E f := by rw [hl, real_inner_smul_right]
  have b := real_inner_le_norm E x
  have c : ‖E‖ * ‖x‖ ≤ ‖E‖ * R := mul_le_mul_of_nonneg_left hx (norm_nonneg E)
  nlinarith

/-- Lemma 5 (d), pieces on the ball of a contact. -/
theorem inside_ball (E f x p : V) (d lam : ℝ) (hE : 0 < inner ℝ E f) (h : ‖E‖ * d ≤ inner ℝ E (f - p))
    (hx : ‖x - p‖ ≤ d) (hl : x = lam • f) : lam ≤ 1 := by
  by_contra hc
  rw [not_le] at hc
  have a : inner ℝ E (x - p) = lam * inner ℝ E f - inner ℝ E p := by rw [inner_sub_right, hl, real_inner_smul_right]
  have a' : inner ℝ E (f - p) = inner ℝ E f - inner ℝ E p := inner_sub_right _ _ _
  have b := real_inner_le_norm E (x - p)
  have c : ‖E‖ * ‖x - p‖ ≤ ‖E‖ * d := mul_le_mul_of_nonneg_left hx (norm_nonneg E)
  nlinarith

/-- Proposition 6: interpolated points are not further apart than the corner values. -/
theorem interp_dist {ι : Type*} [Fintype ι] (w : ι → ℝ) (hw : ∀ l, 0 ≤ w l) (h1 : ∑ l, w l = 1)
    (a b : ι → V) (T : ℝ) (h : ∀ l, ‖a l - b l‖ ≤ T) : ‖∑ l, w l • a l - ∑ l, w l • b l‖ ≤ T := by
  rw [← Finset.sum_sub_distrib]
  calc ‖∑ l, (w l • a l - w l • b l)‖ ≤ ∑ l, ‖w l • a l - w l • b l‖ := norm_sum_le _ _
    _ ≤ ∑ l, w l * T := Finset.sum_le_sum fun l _ => by
        rw [← smul_sub, norm_smul, Real.norm_eq_abs, abs_of_nonneg (hw l)]
        exact mul_le_mul_of_nonneg_left (h l) (hw l)
    _ = T := by rw [← Finset.sum_mul, h1, one_mul]

end FourContacts

#print axioms FourContacts.side_norm
#print axioms FourContacts.heavy_triple
#print axioms FourContacts.five_weights
#print axioms FourContacts.five_mean
#print axioms FourContacts.four_mean
#print axioms FourContacts.moving_halfspace
#print axioms FourContacts.halfspace_norm
#print axioms FourContacts.inside_sphere
#print axioms FourContacts.inside_ball
#print axioms FourContacts.interp_dist
