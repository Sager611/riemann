import Normalize

/-! The quadric and support equations on one edge in slack coordinates. -/
noncomputable section
namespace Three

lemma slack_comm (x y : Pt) : slack x y = slack y x := by unfold slack V.dot; ring

namespace Pt

def Z (x : Pt) := 3 * x.j - x.d
def m (x : Pt) := x.d / x.Z
def R (x : Pt) := (3 * x.k - x.d) / x.Z
def P (x : Pt) : V := ⟨x.b.x / x.Z, x.b.y / x.Z⟩
def pole (w : Pt) : V := ⟨-2 * w.b.x, -2 * w.b.y⟩
def cost (w : Pt) := w.j + w.k - w.d
def price (w x : Pt) := w.j + w.k * x.R + w.cost * x.m

structure Edge (x : Pt) : Prop where
  good : x.good
  reg : x.reg
  i0 : x.i = 0

variable {x w y : Pt}

lemma cross (a : Pt) {p q : ℝ} (hs : p + q = 1 + a.d)
    (hsq : 3 * (p ^ 2 + q ^ 2) + 2 * a.b.sq - a.d ^ 2 = 3) :
    a.b.sq = 3 * p * q - 3 * a.d - a.d ^ 2 := by
  linarith only [hsq, congrArg (fun z : ℝ => z ^ 2) hs]

lemma Edge.sum (e : x.Edge) : x.j + x.k = 1 + x.d := by
  have h := e.good.2.2.2.2.2.1
  linarith [e.i0]

lemma Edge.bsq (e : x.Edge) : x.b.sq = 3 * x.j * x.k - 3 * x.d - x.d ^ 2 := by
  apply cross x e.sum
  have h := e.good.2.2.2.2.2.2
  unfold slack at h
  rw [e.i0] at h
  unfold V.sq
  linarith

lemma Edge.coords (e : x.Edge) : x.d < x.j ∧ x.d < x.k := by
  obtain ⟨_, hj, hk, _, hd, _, _⟩ := e.good
  have h0 := e.sum
  obtain ⟨_, hj', hk'⟩ := e.reg
  have hsq : 0 ≤ x.b.sq := add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)
  rw [e.bsq] at hsq
  constructor
  · exact HalfCircle.coord_gt_depth _ _ _ hd h0 hj hsq (by rintro ⟨a,b⟩; linarith)
  · exact HalfCircle.coord_gt_depth x.k x.j _ hd (by linarith) hk
      (by linarith) (by rintro ⟨a,b⟩; linarith)

lemma Edge.zp (e : x.Edge) : 0 < x.Z := by
  unfold Z; linarith [e.good.2.2.2.1, e.coords.1]

lemma Edge.lo (e : x.Edge) : 0 ≤ x.m := div_nonneg e.good.2.2.2.1 e.zp.le

lemma Edge.hi (e : x.Edge) : x.m < 1 / 2 := by
  unfold m
  rw [div_lt_iff₀ e.zp]
  unfold Z; linarith [e.coords.1]

lemma Edge.rp (e : x.Edge) : 0 < x.R :=
  div_pos (by linarith [e.coords.2, e.good.2.2.2.1]) e.zp

lemma Edge.quad (e : x.Edge) :
    (1 - 2 * x.m) * x.R = 3 * x.P.sq + 2 * x.m - x.m ^ 2 := by
  have he : x.P.sq = x.b.sq / x.Z ^ 2 := by unfold V.sq V.dot P; ring
  rw [he, e.bsq]
  exact HalfCircle.quadric _ _ _ e.sum e.zp.ne'

lemma cost_pos (h : w.good) (hr : w.reg) : 0 < w.cost := by
  unfold cost; linarith [h.2.2.2.2.2.1, hr.1]

lemma price_pos (e : x.Edge) (h : w.good) (hr : w.reg) : 0 < w.price x := by
  have he := cost_pos h hr
  obtain ⟨_, hj, hk, hd, _⟩ := h
  apply add_pos_of_pos_of_nonneg _ (mul_nonneg he.le e.lo)
  rcases hj.eq_or_lt with heq | hp
  · unfold cost at he
    exact add_pos_of_nonneg_of_pos hj (mul_pos (by linarith) e.rp)
  exact add_pos_of_pos_of_nonneg hp (mul_nonneg hk e.rp.le)

/-- Exact slack division, with unnormalised normals. -/
lemma support (e : x.Edge) (w : Pt) :
    slack x w / x.Z = w.price x - w.pole.dot x.P := by
  have hz := e.zp
  unfold price cost R m pole P slack V.dot
  rw [e.i0]
  field_simp
  unfold Z
  ring

lemma support_le (e : x.Edge) (h : 0 ≤ slack x w) : w.pole.dot x.P ≤ w.price x :=
  sub_nonneg.mp ((support e w) ▸ div_nonneg h e.zp.le : 0 ≤ w.price x - w.pole.dot x.P)

lemma touch (e : x.Edge) (h : slack x w = 0) : w.pole.dot x.P = w.price x := by
  have he := support e w
  rw [h, zero_div] at he
  linarith

lemma cost_le (h : w.good) : w.cost ≤ w.j + w.k := sub_le_self _ h.2.2.2.1

lemma Yrel {t : Pt} (et : t.Edge) (e : x.Edge) (g : y.good) (hr : y.reg)
    (hy : y.k = 0) (h : 0 ≤ slack t y) (ht : slack x y = 0) :
    y.pole.dot t.P ≤ max 1 ((1+t.m)/(1+x.m)) * y.pole.dot x.P := by
  rw [touch e ht]
  apply (support_le et h).trans
  have habenonneg : 0 ≤ y.price x := (price_pos e g hr).le
  rcases le_total t.m x.m with hm | hm
  · apply le_trans _ (le_mul_of_one_le_left habenonneg (le_max_left _ _))
    unfold price
    rw [hy]
    linarith only [mul_le_mul_of_nonneg_left hm (cost_pos g hr).le]
  apply le_trans _ (mul_le_mul_of_nonneg_right (le_max_right _ _) habenonneg)
  rw [div_mul_eq_mul_div, le_div_iff₀ (by linarith [e.lo] : 0 < 1 + x.m)]
  have he := cost_le g
  rw [hy] at he
  unfold price
  rw [hy]
  linarith only [mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr he)]

end Pt
end Three
