import Mix

/-! Pairwise comparisons, REDUCTION Lemma 8. -/
noncomputable section
namespace Three.Ray
variable {b t c : Ray} {s : ℝ} {d e : V}

lemma free_pos (hc : c.Hit e) (ey : e.y < 0) (cy : 0 < c.P.y) : 0 < e.x := by
  apply pos_of_mul_pos_right _ hc.det.le
  have he : e.x * e.det c.P = e.sq * c.P.y - e.y * e.dot c.P := by
    unfold V.sq V.dot V.det; ring
  rw [mul_comm, he]
  have hsq : 0 ≤ e.sq := by unfold V.sq V.dot; nlinarith [sq_nonneg e.x, sq_nonneg e.y]
  linarith only [mul_nonneg hsq cy.le, mul_neg_of_neg_of_pos ey hc.dot]

lemma free (gb : b.Good s) (gt : t.Good s) (gc : c.Good s) (axis : b.P = east)
    (rbt : b.Rel t) (rbc : b.Rel c) (rct : c.Rel t)
    (hc : c.Hit e) (ey : e.y < 0) (cy : 0 < c.P.y) (ty : t.P.y ≤ 0) :
    F e (t.test b) := by
  have ex := free_pos hc ey cy
  have be : 0 ≤ e.dot b.P := by rw [axis, dot_east]; exact ex.le
  change e.dot t.P ≤ _
  rcases le_total 0 (b.Y.det e) with h | h
  · have hy := Y₁ gb rbt h be (by simp [axis, ty])
    rw [axis, dot_east] at hy
    exact hy.trans (mul_le_mul_of_nonneg_right (K3 gt gb) ex.le)
  rcases le_or_gt (e.dot t.P) 0 with ht | ht
  · exact ht.trans (by positivity)
  have hc' := Y₂ gb rbc h be (by rw [axis, east_det]; exact cy.le)
  have det : 0 ≤ t.P.det c.P := by
    apply nonneg_of_mul_nonneg_right _ ex
    have hi : e.x * t.P.det c.P = e.dot t.P * c.P.y - e.dot c.P * t.P.y := by
      unfold V.dot V.det; ring
    rw [hi]
    exact sub_nonneg.mpr ((mul_nonpos_of_nonneg_of_nonpos hc.dot.le ty).trans (mul_pos ht cy).le)
  have ht' := Y₁ gc rct hc.y hc.dot.le det
  rw [axis, dot_east] at hc'
  apply ht'.trans
  apply (mul_le_mul_of_nonneg_left hc' (K0 t c)).trans
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (KK3 gt gc gb) ex.le

lemma ahead (gb : b.Good s) (gt : t.Good s) (gc : c.Good s) (hs : 0 < s)
    (axis : b.P = east) (least : b.before t)
    (rb : t.Rel b) (rc : t.Rel c) (rct : c.Rel t)
    (ht : t.Hit d) (hc : c.Hit e) (ty : t.P.y ≤ 0) (hd : 0 ≤ t.P.det c.P) :
    A d e (t.test b) (c.test b) := by
  have h := Y₁ gc rct hc.y hc.dot.le hd
  refine ⟨hd, ?_, ?_⟩
  · rw [testK _ _ gb]; exact h
  intro hm hp
  apply clause gb gt gc hs axis ((mass gb).1 hm) _ least rb rc ht ty hd
  by_contra! hct
  have hk : t.K c = 1 := max_eq_left ((div_le_iff₀ gc.mupos).2
    (by unfold mu; linarith))
  rw [hk, one_mul] at h
  exact not_lt.mpr h hp

lemma behind (gb : b.Good s) (gc : c.Good s) (rct : c.Rel t)
    (ht : t.Hit d) (hc : c.Hit e) (dy : d.y < 0) (ey : e.y < 0) (de : 0 < d.det e)
    (cy : c.P.y ≤ 0) (hd : t.P.det c.P ≤ 0) (hy : c.Y.det d ≤ 0) :
    B d (t.test b) (c.test b) := by
  have hdc : 0 < d.det c.P := by
    have hi : e.y * d.det c.P = d.det e * c.P.y + d.y * e.det c.P := by
      unfold V.det; ring
    by_contra! h
    linarith only [hi, mul_nonneg_of_nonpos_of_nonpos ey.le h,
      mul_nonpos_of_nonneg_of_nonpos de.le cy, mul_neg_of_neg_of_pos dy hc.det]
  have hpc : 0 ≤ d.dot c.P := by
    have hi : d.det t.P * d.dot c.P = d.dot t.P * d.det c.P - d.sq * t.P.det c.P := by
      unfold V.sq V.dot V.det; ring
    have hsq : 0 ≤ d.sq := by unfold V.sq V.dot; nlinarith [sq_nonneg d.x, sq_nonneg d.y]
    apply nonneg_of_mul_nonneg_right _ ht.det
    rw [hi]
    exact sub_nonneg.mpr ((mul_nonpos_of_nonneg_of_nonpos hsq hd).trans (mul_pos ht.dot hdc).le)
  refine ⟨hd, ?_⟩
  rw [testK _ _ gb]
  exact Y₂ gc rct hy hpc (by rw [V.flip]; linarith)

end Three.Ray
