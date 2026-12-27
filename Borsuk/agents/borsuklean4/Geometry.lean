import Terms
import HalfCircle

/-! Oriented supporting normals, allowing limiting mass 1/2. -/
noncomputable section
namespace Three

def V.left (v : V) : V := ⟨-v.y, v.x⟩

theorem V.comm (a b : V) : a.dot b = b.dot a := by unfold dot; ring
theorem V.flip (a b : V) : a.det b = -b.det a := by unfold det; ring
theorem V.perp (a b : V) : a.left.dot b = a.det b := by simp only [left, dot, det]; ring
theorem V.turn (a b : V) : a.det b.left = b.dot a := by simp only [left, dot, det]; ring

/-- Turn a support inequality. Includes both Y and W and both senses of rotation. -/
theorem project {u v a b : V} {k : ℝ} (ha : 0 < u.dot a) (hv : 0 ≤ v.dot a)
    (h : u.dot b ≤ k * u.dot a) (hs : u.det v * a.det b ≤ 0) :
    v.dot b ≤ k * v.dot a := by
  apply le_of_mul_le_mul_left _ ha
  have he : u.dot a * v.dot b - u.dot b * v.dot a = u.det v * a.det b := by
    unfold V.dot V.det; ring
  linarith only [he, hs, mul_le_mul_of_nonneg_right h hv]

structure Ray where
  P : V
  Y : V
  W : V
  m : ℝ
  R : ℝ
  p : ℝ
  q : ℝ
  u : ℝ

namespace Ray

def mu (a : Ray) := 1 + a.m
def K (a b : Ray) := max 1 (a.mu / b.mu)
def price (a b : Ray) := a.p + a.q * b.R + a.u * b.m
def before (a b : Ray) := b.m < 1 / 2 → a.m < 1 / 2 ∧ a.R ≤ b.R

/-- Only use the left angular endpoint and the two supporting inequalities.
The right endpoint is W rotated by −90°. -/
structure Hit (a : Ray) (d : V) : Prop where
  y : 0 ≤ a.Y.det d
  w : d.dot a.W ≤ 0
  dot : 0 < d.dot a.P
  det : 0 < d.det a.P

structure Good (a : Ray) (s : ℝ) : Prop where
  lo : 0 ≤ a.m
  hi : a.m ≤ 1 / 2
  quad : a.m < 1 / 2 → (1 - 2 * a.m) * a.R = s * a.P.sq + 2 * a.m - a.m ^ 2
  yp : 0 < a.Y.dot a.P
  yd : 0 < a.Y.det a.P
  yw : a.Y.dot a.W ≤ 0
  wp : 0 < a.W.dot a.P
  we : a.W.dot a.P = a.price a
  p0 : 0 ≤ a.p
  q0 : 0 ≤ a.q
  u0 : 0 ≤ a.u
  umax : a.u ≤ a.p + a.q
  top : a.m = 1 / 2 → a.q = 0

structure Rel (a b : Ray) : Prop where
  y : a.Y.dot b.P ≤ b.K a * a.Y.dot a.P
  w : b.m < 1/2 ∨ a.q = 0 → a.W.dot b.P ≤ a.price b

variable {a b : Ray} {s : ℝ} {d e : V}

lemma Good.mu1 (h : a.Good s) : 1 ≤ a.mu := by unfold mu; linarith [h.lo]
lemma Good.mupos (h : a.Good s) : 0 < a.mu := by linarith [h.mu1]
lemma Good.mu3 (h : a.Good s) : a.mu ≤ 3 / 2 := by unfold mu; linarith [h.hi]

lemma K1 (x y : Ray) : 1 ≤ x.K y := le_max_left _ _
lemma K0 (x y : Ray) : 0 ≤ x.K y := le_trans zero_le_one (K1 x y)

lemma K3 (ha : a.Good s) (hb : b.Good s) : a.K b ≤ 3 / 2 := by
  apply max_le (by norm_num : (1:ℝ) ≤ 3/2)
  rw [div_le_iff₀ hb.mupos]
  linarith [hb.mu1, ha.mu3]

lemma KK3 {c : Ray} (ha : a.Good s) (hb : b.Good s) (hc : c.Good s) :
    a.K b * b.K c ≤ 3 / 2 := by
  rcases max_choice (1 : ℝ) (a.mu / b.mu) with h | h
  · rw [show a.K b = 1 from h, one_mul]
    exact K3 hb hc
  rcases max_choice (1 : ℝ) (b.mu / c.mu) with g | g
  · rw [show b.K c = 1 from g, mul_one]
    exact K3 ha hb
  rw [show a.K b = _ from h, show b.K c = _ from g, div_mul_div_cancel₀ hb.mupos.ne']
  exact le_trans (le_max_right _ _) (K3 ha hc)

/-- Lemma 4, precisely the persistence direction: an earlier hit persists at
a later sample as long as it has not passed the left endpoint. -/
lemma Hit.persist (h : a.Hit e) (g : a.Good s) (de : 0 < d.det e) (y : 0 ≤ a.Y.det d) :
    a.Hit d := by
  have key (v : V) : a.Y.det e * d.dot v =
      d.det e * a.Y.dot v + a.Y.det d * e.dot v := by unfold V.det V.dot; ring
  have key' : a.Y.det e * d.det a.P =
      d.det e * a.Y.det a.P + a.Y.det d * e.det a.P := by unfold V.det; ring
  have pos : 0 < a.Y.det e * d.dot a.P := by
    rw [key]; exact add_pos_of_pos_of_nonneg (mul_pos de g.yp) (mul_nonneg y h.dot.le)
  have he : 0 < a.Y.det e :=
    lt_of_le_of_ne h.y fun hz => by rw [← hz, zero_mul] at pos; exact lt_irrefl _ pos
  refine ⟨y, ?_, pos_of_mul_pos_right pos he.le, ?_⟩
  · apply le_of_mul_le_mul_left _ he
    rw [mul_zero, key]
    exact add_nonpos (mul_nonpos_of_nonneg_of_nonpos de.le g.yw)
      (mul_nonpos_of_nonneg_of_nonpos y h.w)
  · apply pos_of_mul_pos_right _ he.le
    rw [key']
    exact add_pos_of_pos_of_nonneg (mul_pos de g.yd) (mul_nonneg y h.det.le)

lemma Y₁ (g : a.Good s) (h : a.Rel b) (hd : 0 ≤ a.Y.det d) (hp : 0 ≤ d.dot a.P)
    (hb : 0 ≤ b.P.det a.P) : d.dot b.P ≤ b.K a * d.dot a.P := by
  apply project g.yp hp h.y
  rw [V.flip a.P]
  exact mul_nonpos_of_nonneg_of_nonpos hd (neg_nonpos.mpr hb)

lemma Y₂ (g : a.Good s) (h : a.Rel b) (hd : a.Y.det d ≤ 0) (hp : 0 ≤ d.dot a.P)
    (hb : 0 ≤ a.P.det b.P) : d.dot b.P ≤ b.K a * d.dot a.P :=
  project g.yp hp h.y (mul_nonpos_of_nonpos_of_nonneg hd hb)

lemma Hit.Wbound (h : a.Hit d) (g : a.Good s) {v : V} {k : ℝ}
    (hv : 0 ≤ a.P.det v) (hw : a.W.dot v ≤ k * a.W.dot a.P) :
    d.det v ≤ k * d.det a.P := by
  rw [← V.perp, ← V.perp]
  exact project g.wp (by rw [V.perp]; exact h.det.le) hw
    (mul_nonpos_of_nonpos_of_nonneg (by rw [V.turn]; exact h.w) hv)

end Ray

/-- Coordinates already rotated and scaled relative to the least-R point. -/
structure Scene (I : Type) where
  scale : ℝ
  pos : 0 < scale
  pt : I → Ray
  base : I
  axis : (pt base).P = east
  good : ∀ i, (pt i).Good scale
  least : ∀ i, (pt base).before (pt i)
  rel : ∀ i j, (pt i).Rel (pt j)
  cover : ∀ d : V, d.sq = 1 → ∃ i, (pt i).Hit d

end Three
