import One

/-! Convex form of the last clause of (A). -/
noncomputable section
namespace Three

lemma alpha_bounds (t c : Test) : 0 ≤ alpha t c ∧ alpha t c ≤ 1 := by
  unfold alpha
  split
  · norm_num
  split
  · norm_num
  next h =>
    have hp : 0 < t.N := lt_of_not_ge (fun e => h (.inl e))
    split
    · norm_num
    next he =>
      have h' := lt_of_not_ge he
      exact ⟨(div_pos hp (hp.trans h')).le, (div_le_one (hp.trans h')).2 h'.le⟩

lemma alpha_N (t c : Test) (ht : 3 - 2 * t.M ≠ 0) (_hc : 3 - 2 * c.M ≠ 0)
    (hp : 0 < alpha t c) : alpha t c * c.N ≤ t.N := by
  unfold alpha at hp ⊢
  rw [ite_eq_right ht] at hp ⊢
  split
  next h => rw [ite_eq_left h] at hp; exact False.elim (lt_irrefl _ hp)
  next h =>
    have hpos : 0 < t.N := lt_of_not_ge (fun e => h (.inl e))
    split
    next he => simpa using he
    next he =>
      have hn := hpos.trans (lt_of_not_ge he)
      exact le_of_eq (div_mul_cancel₀ _ hn.ne')

namespace Ray

variable {b t c : Ray} {s : ℝ} {d : V}

def g (x : Ray) : ℝ := (2 * x.m - x.m ^ 2) / (1 - 2 * x.m)
def z (x b : Ray) : ℝ := 3 - 2 * (x.test b).M
def f (s : ℝ) (x b : Ray) : ℝ := s * x.z b / (1 - 2 * x.m)

lemma gmono (gc : c.Good s) (hct : c.m ≤ t.m) (ht : t.m < 1 / 2) : c.g ≤ t.g := by
  unfold g
  rw [div_le_div_iff₀ (by linarith : 0 < 1 - 2 * c.m) (by linarith : 0 < 1 - 2 * t.m)]
  have he : 0 ≤ 2 - t.m - c.m + 2 * t.m * c.m := by
    linarith [mul_nonneg (gc.lo.trans hct) gc.lo]
  linarith only [mul_nonneg (sub_nonneg.mpr hct) he]

lemma zpos (gb : b.Good s) (ht : t.m < 1 / 2) : 0 < t.z b := by
  have he : t.mu / b.mu < 3 / 2 := by
    rw [div_lt_iff₀ gb.mupos]
    unfold mu
    linarith [gb.lo]
  change 0 < 3 - 2 * (t.mu / b.mu)
  linarith

lemma fmono (gb : b.Good s) (hs : 0 < s) (hct : c.m ≤ t.m) (ht : t.m < 1 / 2) :
    f s c b ≤ f s t b := by
  unfold f
  rw [div_le_div_iff₀ (by linarith : 0 < 1 - 2 * c.m) (by linarith : 0 < 1 - 2 * t.m)]
  rw [mul_assoc, mul_assoc]
  apply mul_le_mul_of_nonneg_left _ hs.le
  apply le_of_mul_le_mul_left _ gb.mupos
  change b.mu * ((3 - 2 * (c.mu / b.mu)) * _) ≤ b.mu * ((3 - 2 * (t.mu / b.mu)) * _)
  have he := gb.mupos
  field_simp
  unfold mu
  linarith only [mul_nonneg gb.lo (sub_nonneg.mpr hct)]

lemma expand (gb : b.Good s) (gt : t.Good s) (ht : t.m < 1 / 2) :
    t.R = f s t b * ((t.test b).N + 1) + t.g := by
  rw [repr gt ht]
  have hz := (zpos gb ht).ne'
  change _ = (s * t.z b / (1 - 2 * t.m)) * (t.P.sq / t.z b - 1 + 1) + t.g
  unfold g
  rw [sub_add_cancel]
  field_simp
  ring

lemma upper (gb : b.Good s) (gc : c.Good s) (hs : 0 < s)
    (hct : c.m ≤ t.m) (ht : t.m < 1 / 2) :
    c.R ≤ f s t b * ((c.test b).N + 1) + t.g := by
  have hc := hct.trans_lt ht
  rw [expand gb gc hc]
  apply add_le_add (mul_le_mul_of_nonneg_right (fmono gb hs hct ht) _) (gmono gc hct ht)
  change 0 ≤ c.P.sq / c.z b - 1 + 1
  rw [sub_add_cancel]
  exact div_nonneg (by unfold V.sq V.dot; nlinarith [sq_nonneg c.P.x, sq_nonneg c.P.y])
    (zpos gb hc).le

lemma mixR (gb : b.Good s) (gt : t.Good s) (gc : c.Good s) (hs : 0 < s)
    (axis : b.P = east) (hbt : b.m ≤ t.m) (hct : c.m ≤ t.m) (ht : t.m < 1 / 2)
    (least : b.before t) :
    let a := alpha (t.test b) (c.test b)
    a * c.R + (1 - a) * b.R ≤ t.R := by
  intro a
  obtain ⟨ha, ha'⟩ : 0 ≤ a ∧ a ≤ 1 := alpha_bounds _ _
  rcases ha.eq_or_lt with he | hp
  · rw [← he]; simpa using (least ht).2
  have hb := upper gb gb hs hbt ht
  have hb0 : (b.test b).N = 0 := by
    simp only [Test.N, test, axis, sq_east, div_self gb.mupos.ne']
    norm_num
  rw [hb0, zero_add, mul_one] at hb
  have hc := upper gb gc hs hct ht
  have hN := alpha_N (t.test b) (c.test b) (zpos gb ht).ne' (zpos gb (hct.trans_lt ht)).ne' hp
  have hf : 0 ≤ f s t b := div_nonneg (mul_nonneg hs.le (zpos gb ht).le) (by linarith)
  rw [expand gb gt ht]
  change a * _ ≤ _ at hN
  linarith only [mul_le_mul_of_nonneg_left hc ha,
    mul_le_mul_of_nonneg_left hb (sub_nonneg.mpr ha'), mul_le_mul_of_nonneg_left hN hf]

end Ray
end Three

noncomputable section
namespace Three

def blend (a : ℝ) (u v : V) : V :=
  ⟨a * u.x + (1-a) * v.x, a * u.y + (1-a) * v.y⟩

lemma dot_blend (a : ℝ) (u v w : V) :
    w.dot (blend a u v) = a * w.dot u + (1-a) * w.dot v := by
  unfold blend V.dot; ring

lemma det_blend (a : ℝ) (u v w : V) :
    w.det (blend a u v) = a * w.det u + (1-a) * w.det v := by
  unfold blend V.det; ring

namespace Ray
variable {b t c : Ray} {s : ℝ} {d : V}

lemma mixW (gb : b.Good s) (gt : t.Good s) (gc : c.Good s) (hs : 0 < s)
    (axis : b.P = east) (hbt : b.m ≤ t.m) (hct : c.m ≤ t.m)
    (least : b.before t) (rb : t.Rel b) (rc : t.Rel c) :
    t.W.dot (blend (alpha (t.test b) (c.test b)) c.P b.P) ≤ 1 * t.W.dot t.P := by
  let a := alpha (t.test b) (c.test b)
  obtain ⟨ha, ha'⟩ : 0 ≤ a ∧ a ≤ 1 := alpha_bounds _ _
  have aux {x : Ray} (h : x.m ≤ t.m) : x.m < 1 / 2 ∨ t.q = 0 := by
    rcases gt.hi.eq_or_lt with he | he
    · exact .inr (gt.top he)
    · exact .inl (h.trans_lt he)
  have hc := mul_le_mul_of_nonneg_left (rc.w (aux hct)) ha
  have hb := mul_le_mul_of_nonneg_left (rb.w (aux hbt)) (sub_nonneg.mpr ha')
  have hq : t.q * (a * c.R + (1-a) * b.R) ≤ t.q * t.R := by
    rcases gt.hi.eq_or_lt with he | he
    · simp [gt.top he]
    exact mul_le_mul_of_nonneg_left (mixR gb gt gc hs axis hbt hct he least) gt.q0
  have hm : a * c.m + (1-a) * b.m ≤ t.m := by
    linarith only [mul_le_mul_of_nonneg_left hct ha,
      mul_le_mul_of_nonneg_left hbt (sub_nonneg.mpr ha')]
  rw [dot_blend, gt.we]
  change a * _ + (1-a) * _ ≤ _
  unfold price at hc hb ⊢
  linarith only [hc, hb, hq, mul_le_mul_of_nonneg_left hm gt.u0]

lemma clause (gb : b.Good s) (gt : t.Good s) (gc : c.Good s) (hs : 0 < s)
    (axis : b.P = east) (hbt : b.m ≤ t.m) (hct : c.m ≤ t.m)
    (least : b.before t) (rb : t.Rel b) (rc : t.Rel c)
    (hit : t.Hit d) (hy : t.P.y ≤ 0) (hd : 0 ≤ t.P.det c.P) :
    alpha (t.test b) (c.test b) * d.nu c.P ≤ d.nu t.P := by
  have hw := mixW gb gt gc hs axis hbt hct least rb rc
  have hv : 0 ≤ t.P.det (blend (alpha (t.test b) (c.test b)) c.P b.P) := by
    obtain ⟨h, h'⟩ := alpha_bounds (t.test b) (c.test b)
    rw [det_blend, axis, det_east]
    exact add_nonneg (mul_nonneg h hd) (mul_nonneg (sub_nonneg.mpr h') (by linarith))
  have h := hit.Wbound gt hv hw
  rw [det_blend, axis, det_east] at h
  unfold V.nu
  linarith only [h]

end Ray
end Three
