import Geometry

/-! REDUCTION Lemma 7, with limiting points allowed. -/
noncomputable section
namespace Three

@[simp] theorem dot_east (v : V) : v.dot east = v.x := by simp [V.dot, east]
@[simp] theorem east_dot (v : V) : east.dot v = v.x := by simp [V.dot, east]
@[simp] theorem det_east (v : V) : v.det east = -v.y := by simp [V.det, east]
@[simp] theorem east_det (v : V) : east.det v = v.y := by simp [V.det, east]
@[simp] theorem sq_east : east.sq = 1 := by simp [V.sq, east, V.dot]

namespace Ray

variable {b t c : Ray} {s : ℝ} {d : V}

def test (t b : Ray) : Test := ⟨t.P, t.mu / b.mu⟩

lemma testK (t c : Ray) (gb : b.Good s) : Kfac (t.test b) (c.test b) = t.K c := by
  simp only [Kfac, test, K, div_div_div_cancel_right₀ gb.mupos.ne']

lemma mass (gb : b.Good s) : 1 ≤ (t.test b).M ↔ b.m ≤ t.m := by
  change 1 ≤ t.mu / b.mu ↔ _
  rw [le_div_iff₀ gb.mupos, one_mul]
  simp [mu]

lemma repr (gt : t.Good s) (ht : t.m < 1 / 2) :
    t.R = (s * t.P.sq + 2 * t.m - t.m ^ 2) / (1 - 2 * t.m) :=
  (eq_div_iff (by linarith : 1 - 2 * t.m ≠ 0)).2 (by rw [mul_comm]; exact gt.quad ht)

lemma subMass (gb : b.Good s) (gt : t.Good s) (axis : b.P = east) (hs : 0 < s)
    (lt : t.m < b.m) (least : b.before t) :
    1 < t.P.sq ∧ Ms t.P.sq * b.mu ≤ t.mu ∧ Ms t.P.sq * (b.R + b.m) ≤ t.R + t.m := by
  have ht := lt.trans_le gb.hi
  obtain ⟨hb, hR⟩ := least ht
  have rb := repr gb hb
  rw [axis, sq_east, mul_one] at rb
  have rt := repr gt ht
  have h := hR
  rw [rb, rt] at h
  obtain ⟨hr, hq⟩ := HalfCircle.quotient_bound s t.P.sq b.m t.m hs gt.lo lt hb h
  have h3 : 0 < 3 * t.P.sq - 1 := by linarith
  have h2 : 0 < 2 * t.P.sq := by linarith
  refine ⟨hr, ?_, ?_⟩
  · have hb' : 0 < 1 - 2 * b.m := by linarith
    have ht' : 0 < 1 - 2 * t.m := by linarith
    rw [div_le_div_iff₀ hb' ht'] at h
    have key : 0 ≤ (b.m - t.m) * (2 - b.m - t.m + 2 * b.m * t.m) :=
      mul_nonneg (by linarith) (by linarith [mul_nonneg gb.lo gt.lo])
    have he : 1 - 2 * t.m ≤ t.P.sq * (1 - 2 * b.m) := by
      apply le_of_mul_le_mul_left _ hs
      linarith only [key, h]
    unfold Ms mu
    rw [div_mul_eq_mul_div, div_le_iff₀ h3]
    linarith only [he, mul_nonneg gt.lo (sub_nonneg.mpr hr.le)]
  · rw [← rb, ← rt] at hq
    have hrt : 0 < t.R + t.m := by
      rw [rt]
      exact add_pos_of_pos_of_nonneg (div_pos
        (by nlinarith [mul_pos hs (show 0 < t.P.sq by linarith), gt.lo])
        (by linarith)) gt.lo
    rw [div_le_div_iff₀ hrt h2] at hq
    unfold Ms
    rw [div_mul_eq_mul_div, div_le_iff₀ h3]
    linarith only [hq]

/-- The sub-case estimate on W, using ε ≤ p+q, without splitting ε. -/
lemma price_le (gt : t.Good s) {f : ℝ} (hR : b.R ≤ t.R) (hb : 0 ≤ b.R)
    (hf1 : f ≤ 1) (hm : f * b.mu ≤ t.mu) (hq : f * (b.R + b.m) ≤ t.R + t.m) :
    f * t.price b ≤ t.price t := by
  unfold price
  unfold mu at hm
  by_cases hu : f * b.m ≤ t.m
  · have hr : f * b.R ≤ t.R := by linarith only [hR, mul_le_mul_of_nonneg_right hf1 hb]
    linarith only [mul_le_mul_of_nonneg_left hu gt.u0, mul_le_mul_of_nonneg_left hr gt.q0,
      mul_le_mul_of_nonneg_left hf1 gt.p0]
  · linarith only [mul_le_mul_of_nonneg_left hm gt.p0, mul_le_mul_of_nonneg_left hq gt.q0,
      mul_le_mul_of_nonneg_right gt.umax (show 0 ≤ f * b.m - t.m by linarith)]

end Ray
end Three

namespace Three.Ray
noncomputable section

variable {b t : Ray} {s : ℝ} {d : V}

lemma Wcmp (_gb : b.Good s) (gt : t.Good s) (h : t.Rel b)
    (least : b.before t) (hm : b.m ≤ t.m) : t.W.dot b.P ≤ t.W.dot t.P := by
  rw [gt.we]
  rcases gt.hi.eq_or_lt with he | ht
  · have hq := gt.top he
    apply (h.w (.inr hq)).trans
    unfold price
    rw [hq]
    linarith only [mul_le_mul_of_nonneg_left hm gt.u0]
  · apply (h.w (.inl (lt_of_le_of_lt hm ht))).trans
    unfold price
    linarith only [mul_le_mul_of_nonneg_left hm gt.u0,
      mul_le_mul_of_nonneg_left (least ht).2 gt.q0]

lemma nu0 (gb : b.Good s) (gt : t.Good s) (axis : b.P = east) (h : t.Rel b)
    (least : b.before t) (hm : b.m ≤ t.m) (hit : t.Hit d) (hy : t.P.y ≤ 0) :
    0 ≤ d.nu t.P := by
  have hw := Wcmp gb gt h least hm
  rw [axis] at hw
  have hw' := hit.Wbound gt (v := east) (k := 1) (by simpa using hy) (by simpa using hw)
  rw [one_mul, det_east] at hw'
  unfold V.nu
  linarith

lemma one (gb : b.Good s) (gt : t.Good s) (axis : b.P = east) (hs : 0 < s)
    (h : t.Rel b) (h' : b.Rel t) (least : b.before t) (hit : t.Hit d) (hy : t.P.y ≤ 0) :
    S d b.mu (t.test b) := by
  have hx : t.P.x ≤ max 1 (t.mu / b.mu) := by
    have hu := gb.yd
    rw [axis] at hu
    have he := Y₁ gb h' hu.le (by rw [axis, east_dot]; exact zero_le_one)
      (by rw [axis, det_east]; linarith)
    rw [axis, east_dot, east_dot, show east.x = 1 from rfl, mul_one] at he
    exact he
  refine ⟨hit.dot.le, hit.det.le, hy, ?_⟩
  rcases le_or_gt b.m t.m with hm | hm
  · have hm' : 1 ≤ t.mu / b.mu := (mass gb).2 hm
    rw [max_eq_right hm'] at hx
    refine .inl ⟨hm', ?_, hx, nu0 gb gt axis h least hm hit hy⟩
    change t.mu / b.mu ≤ _
    rw [div_le_div_iff₀ gb.mupos (by linarith [gb.mupos] : 0 < 2 * b.mu)]
    linarith only [mul_le_mul_of_nonneg_right gt.mu3 gb.mupos.le]
  · have hm' : t.mu / b.mu ≤ 1 := (div_le_iff₀ gb.mupos).2
      (by unfold mu; linarith)
    rw [max_eq_left hm'] at hx
    obtain ⟨hr, hf, hq⟩ := subMass gb gt axis hs hm least
    have ht := hm.trans_le gb.hi
    obtain ⟨hb, hR⟩ := least ht
    have hbR : 0 ≤ b.R := by
      rw [repr gb hb, axis, sq_east, mul_one]
      exact div_nonneg (by nlinarith [gb.lo]) (by linarith)
    have hpos : 0 < Ms t.P.sq := div_pos (by linarith) (by linarith)
    have hf1 : Ms t.P.sq ≤ 1 := by
      unfold Ms
      rw [div_le_iff₀ (by linarith : 0 < 3 * t.P.sq - 1)]
      linarith
    have hw := (mul_le_mul_of_nonneg_left (h.w (.inl hb)) hpos.le).trans
      (price_le gt hR hbR hf1 hf hq)
    rw [← gt.we, axis] at hw
    have hw' := hit.Wbound gt (v := east) (k := 1 / Ms t.P.sq)
      (by simpa using hy) (by rw [one_div, le_inv_mul_iff₀ hpos]; exact hw)
    rw [det_east, one_div, le_inv_mul_iff₀ hpos] at hw'
    exact .inr ⟨div_le_div_of_nonneg_right gt.mu1 gb.mupos.le, hm', hx, hr.le,
      (le_div_iff₀ gb.mupos).2 hf, hw'⟩

end
end Three.Ray
