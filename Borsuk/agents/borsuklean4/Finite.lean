import Edge

/-! The finite theorem for the abstract slack model, conditional only on OSI. -/
noncomputable section
namespace Three

lemma coords_dot (u v : V) {s : V} (hs : s.sq = 1) :
    u.dot v = s.dot u * s.dot v + s.det u * s.det v := by
  simpa only [V.frame, V.dot, hs, one_mul] using (V.dot_frame s u v).symm

lemma coords_det (u v : V) {s : V} (hs : s.sq = 1) :
    u.det v = s.dot u * s.det v - s.det u * s.dot v := by
  rw [← one_mul (u.det v), ← hs]; unfold V.sq V.dot V.det; ring

/-- Strict inequalities follow from the supports, even though the arcs are closed. -/
lemma quadrant (z : Ray) {s : V} (hs : s.sq = 1)
    (hy : 0 < z.Y.dot z.P) (hw : 0 < z.W.dot z.P)
    (y₁ : 0 ≤ s.dot z.Y) (y₂ : s.det z.Y ≤ 0)
    (w₁ : s.dot z.W ≤ 0) (w₂ : 0 ≤ s.det z.W)
    (p₁ : 0 ≤ s.dot z.P) (p₂ : 0 ≤ s.det z.P) :
    z.Hit s ∧ 0 < z.Y.det z.P ∧ z.Y.dot z.W ≤ 0 := by
  rw [coords_dot _ _ hs] at hy hw
  have he : 0 < s.dot z.Y * s.dot z.P := by
    linarith only [hy, mul_nonpos_of_nonpos_of_nonneg y₂ p₂]
  have hf : 0 < s.det z.W * s.det z.P := by
    linarith only [hw, mul_nonpos_of_nonpos_of_nonneg w₁ p₁]
  have yp := pos_of_mul_pos_left he p₁
  have xp := pos_of_mul_pos_right he y₁
  have xd := pos_of_mul_pos_right hf w₂
  refine ⟨⟨by rw [V.flip]; linarith, w₁, xp, xd⟩, ?_, ?_⟩
  · rw [coords_det _ _ hs]
    linarith only [mul_pos yp xd, mul_nonpos_of_nonpos_of_nonneg y₂ p₁]
  rw [coords_dot _ _ hs]
  exact add_nonpos (mul_nonpos_of_nonneg_of_nonpos y₁ w₁) (mul_nonpos_of_nonpos_of_nonneg y₂ w₂)

structure Witness (X : Set Pt) where
  s : V
  w : Pt
  x : Pt
  y : Pt
  hs : s.sq = 1
  hw : w ∈ X
  hx : x ∈ X
  hy : y ∈ X
  path : Path s w x y

namespace Witness
variable {X : Set Pt}

def ray (a : Witness X) : Ray :=
  ⟨a.x.P, a.y.pole, a.w.pole, a.x.m, a.x.R, a.w.j, a.w.k, a.w.cost⟩

lemma edge (a : Witness X) (g : ∀ x ∈ X, Pt.good x) : a.x.Edge :=
  ⟨g a.x a.hx, a.path.2.1, a.path.2.2.2.1⟩

lemma sound (a : Witness X) (g : ∀ x ∈ X, Pt.good x) :
    a.ray.Good 3 ∧ a.ray.Hit a.s := by
  have e := a.edge g
  obtain ⟨wr, _, yr, _, _, wx, xy, w₁, w₂, x₁, x₂, y₁, y₂⟩ := a.path
  have gw := g a.w a.hw
  have gy := g a.y a.hy
  rw [slack_comm] at wx
  have yp : 0 < a.ray.Y.dot a.ray.P :=
    (Pt.touch e xy).symm ▸ Pt.price_pos e gy yr
  have wp : 0 < a.ray.W.dot a.ray.P :=
    (Pt.touch e wx).symm ▸ Pt.price_pos e gw wr
  have xh : 0 ≤ a.s.dot a.x.P := by
    convert div_nonneg x₁ e.zp.le using 1
    unfold Pt.P V.dot; ring
  have xd : 0 ≤ a.s.det a.x.P := by
    convert div_nonneg x₂ e.zp.le using 1
    unfold Pt.P V.det; ring
  obtain ⟨hit, yd, yw⟩ := quadrant a.ray a.hs yp wp
    (by unfold ray Pt.pole V.dot; unfold V.dot at y₁; linarith only [y₁])
    (by unfold ray Pt.pole V.det; unfold V.det at y₂; linarith only [y₂])
    (by unfold ray Pt.pole V.dot; unfold V.dot at w₁; linarith only [w₁])
    (by unfold ray Pt.pole V.det; unfold V.det at w₂; linarith only [w₂])
    xh xd
  exact ⟨⟨e.lo, e.hi.le, fun _ => e.quad, yp, yd, yw, wp, Pt.touch e wx, gw.2.1, gw.2.2.1,
    (Pt.cost_pos gw wr).le, Pt.cost_le gw, fun h => (e.hi.ne h).elim⟩, hit⟩

lemma related (a b : Witness X) (g : ∀ x ∈ X, Pt.good x)
    (k : ∀ x ∈ X, ∀ y ∈ X, 0 ≤ slack x y) : a.ray.Rel b.ray := by
  obtain ⟨_, _, yr, _, yk, _, xy, _⟩ := a.path
  exact ⟨Pt.Yrel (b.edge g) (a.edge g) (g _ a.hy) yr yk (k _ b.hx _ a.hy) xy,
    fun _ => Pt.support_le (b.edge g) (k _ b.hx _ a.hw)⟩

end Witness

/-- REDUCTION, Theorem 9. -/
theorem finite_of_osi (ho : OSI) : C := by
  intro X hf g k
  by_contra! h
  have all : ∀ d : V, d.sq = 1 → ∃ a : Witness X, a.ray.Hit d := by
    intro d hd
    obtain ⟨w, hw, x, hx, y, hy, path⟩ := h d hd
    let a : Witness X := ⟨d,w,x,y,hd,hw,hx,hy,path⟩
    exact ⟨a, (a.sound g).2⟩
  obtain ⟨a, _⟩ := all east sq_east
  have ff : (Set.range (@Witness.x X)).Finite := hf.subset (by
    rintro _ ⟨z, rfl⟩; exact z.hx)
  obtain ⟨_, ⟨b, rfl⟩, hb⟩ := Set.exists_min_image _ Pt.R ff ⟨a.x, a, rfl⟩
  exact no_cover ho Witness.ray b 3 (by norm_num) (fun z => (z.sound g).1)
    (fun z _ => ⟨(b.edge g).hi, hb z.x ⟨z, rfl⟩⟩) (fun z t => z.related t g k) all

#print axioms finite_of_osi
end Three
