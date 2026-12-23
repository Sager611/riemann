import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
Three contacts at squared circumradius 1/3, scaled so that a unit pair has squared distance 3.
Checked here: the distance identity (N), the projection lemma, and the finite reduction.
Stated but open: `ClaimPEndpoint`.
Not formalised: the path criterion, the mean lemma, compactness, and the open inequality (star).
-/

noncomputable section

namespace Endpoint

/-- A point (u, b) of the plane of the contacts plus its orthogonal plane. -/
structure Pt where
  u1 : ℝ
  u2 : ℝ
  b1 : ℝ
  b2 : ℝ

variable (t : ℝ)

/-- depth below the unit sphere -/
def dep (x : Pt) : ℝ := 1 - (x.u1 ^ 2 + x.u2 ^ 2 + x.b1 ^ 2 + x.b2 ^ 2)
/-- contact coordinates; the contacts are (1,0), (-1/2, t/2), (-1/2, -t/2) with t^2 = 3 -/
def a0 (x : Pt) : ℝ := (1 + dep x) / 3 + 2 / 3 * x.u1
def a1 (x : Pt) : ℝ := (1 + dep x) / 3 + 2 / 3 * (-x.u1 / 2 + t / 2 * x.u2)
def a2 (x : Pt) : ℝ := (1 + dep x) / 3 + 2 / 3 * (-x.u1 / 2 - t / 2 * x.u2)
def sq (x y : Pt) : ℝ :=
  (x.u1 - y.u1) ^ 2 + (x.u2 - y.u2) ^ 2 + (x.b1 - y.b1) ^ 2 + (x.b2 - y.b2) ^ 2
def adot (x y : Pt) : ℝ := a0 x * a0 y + a1 t x * a1 t y + a2 t x * a2 t y
def bdot (x y : Pt) : ℝ := x.b1 * y.b1 + x.b2 * y.b2

theorem identity_N (ht : t ^ 2 = 3) (x y : Pt) :
    3 - sq x y = 3 * adot t x y + 2 * bdot x y - dep x * dep y := by
  simp only [sq, adot, bdot, a0, a1, a2, dep]
  linear_combination (-(2 / 3) * x.u2 * y.u2) * ht

theorem coord_sum (x : Pt) : a0 x + a1 t x + a2 t x = 1 + dep x := by
  simp only [a0, a1, a2]; ring

theorem coord_sq (ht : t ^ 2 = 3) (x : Pt) :
    a0 x ^ 2 + a1 t x ^ 2 + a2 t x ^ 2 = 1 + dep x ^ 2 / 3 - 2 / 3 * (x.b1 ^ 2 + x.b2 ^ 2) := by
  simp only [a0, a1, a2, dep]
  linear_combination (2 / 9 * x.u2 ^ 2) * ht

/-- the three contact constraints are exactly the nonnegativity of the coordinates -/
theorem contact_iff (ht : t ^ 2 = 3) (x : Pt) :
    sq x ⟨1, 0, 0, 0⟩ = 3 - 3 * a0 x ∧ sq x ⟨-1 / 2, t / 2, 0, 0⟩ = 3 - 3 * a1 t x ∧
      sq x ⟨-1 / 2, -t / 2, 0, 0⟩ = 3 - 3 * a2 t x := by
  refine ⟨?_, ?_, ?_⟩
  · simp only [sq, a0, dep]; ring
  · simp only [sq, a1, dep]; linear_combination (1 / 4) * ht
  · simp only [sq, a2, dep]; linear_combination (1 / 4) * ht

lemma tau_ge {m q s d : ℝ} (h1 : m + q + s = 1 + d) (h2 : m ^ 2 + q ^ 2 + s ^ 2 ≤ 1 + d ^ 2 / 3)
    (hd : 0 ≤ d) (hd' : d ≤ 1 / 2) : d ≤ q + s := by
  by_contra h
  have he : 0 < d - (q + s) := by linarith
  have hm : m = 1 + (d - (q + s)) := by linarith
  rw [hm] at h2
  nlinarith [sq_nonneg (q - s), sq_nonneg (d - (q + s)), sq_nonneg d, mul_pos he he,
    mul_nonneg hd he.le]

lemma same_max {m m' d d' r : ℝ} (h : d ≤ m) (h' : d' ≤ m') (hd : 0 ≤ d) (hd' : 0 ≤ d')
    (hr : 0 ≤ r) : d * d' ≤ m * m' + r := by
  have := mul_le_mul h h' hd' (hd.trans h)
  linarith

lemma diff_max {m q s m' q' s' d d' : ℝ} (hs : s ≤ m) (hq : 0 ≤ q) (hq' : 0 ≤ q')
    (hs0 : 0 ≤ s) (hd' : 0 ≤ d') (h1 : d ≤ q + s) (h2 : d' ≤ q' + s') (h3 : d' ≤ m') :
    d * d' ≤ m * q' + q * m' + s * s' := by
  have e1 : s * q' ≤ m * q' := mul_le_mul_of_nonneg_right hs hq'
  have e2 : s * d' ≤ s * (q' + s') := mul_le_mul_of_nonneg_left h2 hs0
  have e3 : q * d' ≤ q * m' := mul_le_mul_of_nonneg_left h3 hq
  have e4 : d * d' ≤ (q + s) * d' := mul_le_mul_of_nonneg_right h1 hd'
  nlinarith

theorem dot_ge {x0 x1 x2 y0 y1 y2 d e : ℝ} (hx0 : 0 ≤ x0) (hx1 : 0 ≤ x1) (hx2 : 0 ≤ x2)
    (hy0 : 0 ≤ y0) (hy1 : 0 ≤ y1) (hy2 : 0 ≤ y2) (hd : 0 ≤ d) (he : 0 ≤ e) (hde : d + e ≤ 1 / 2)
    (sx : x0 + x1 + x2 = 1 + d) (sy : y0 + y1 + y2 = 1 + e)
    (qx : x0 ^ 2 + x1 ^ 2 + x2 ^ 2 ≤ 1 + d ^ 2 / 3) (qy : y0 ^ 2 + y1 ^ 2 + y2 ^ 2 ≤ 1 + e ^ 2 / 3) :
    d * e ≤ x0 * y0 + x1 * y1 + x2 * y2 := by
  have d1 : d ≤ 1 / 2 := by linarith
  have e1 : e ≤ 1 / 2 := by linarith
  have tx0 : d ≤ x1 + x2 := tau_ge (m := x0) (by linarith) (by linarith) hd d1
  have tx1 : d ≤ x0 + x2 := tau_ge (m := x1) (by linarith) (by linarith) hd d1
  have tx2 : d ≤ x0 + x1 := tau_ge (m := x2) (by linarith) (by linarith) hd d1
  have ty0 : e ≤ y1 + y2 := tau_ge (m := y0) (by linarith) (by linarith) he e1
  have ty1 : e ≤ y0 + y2 := tau_ge (m := y1) (by linarith) (by linarith) he e1
  have ty2 : e ≤ y0 + y1 := tau_ge (m := y2) (by linarith) (by linarith) he e1
  have cx : (x1 ≤ x0 ∧ x2 ≤ x0) ∨ (x0 ≤ x1 ∧ x2 ≤ x1) ∨ (x0 ≤ x2 ∧ x1 ≤ x2) := by
    rcases le_total x0 x1 with h | h <;> rcases le_total x1 x2 with h' | h' <;>
      rcases le_total x0 x2 with h'' | h'' <;> first
        | exact Or.inl ⟨by linarith, by linarith⟩
        | exact Or.inr (Or.inl ⟨by linarith, by linarith⟩)
        | exact Or.inr (Or.inr ⟨by linarith, by linarith⟩)
  have cy : (y1 ≤ y0 ∧ y2 ≤ y0) ∨ (y0 ≤ y1 ∧ y2 ≤ y1) ∨ (y0 ≤ y2 ∧ y1 ≤ y2) := by
    rcases le_total y0 y1 with h | h <;> rcases le_total y1 y2 with h' | h' <;>
      rcases le_total y0 y2 with h'' | h'' <;> first
        | exact Or.inl ⟨by linarith, by linarith⟩
        | exact Or.inr (Or.inl ⟨by linarith, by linarith⟩)
        | exact Or.inr (Or.inr ⟨by linarith, by linarith⟩)
  have p01 := mul_nonneg hx0 hy0
  have p11 := mul_nonneg hx1 hy1
  have p22 := mul_nonneg hx2 hy2
  rcases cx with ⟨u, v⟩ | ⟨u, v⟩ | ⟨u, v⟩ <;> rcases cy with ⟨u', v'⟩ | ⟨u', v'⟩ | ⟨u', v'⟩
  · have := same_max (m := x0) (m' := y0) (r := x1 * y1 + x2 * y2) (d := d) (d' := e)
      (by linarith) (by linarith) hd he (by linarith)
    linarith
  · have := diff_max (m := x0) (q := x1) (s := x2) (m' := y1) (q' := y0) (s' := y2) (d := d) (d' := e)
      v hx1 hy0 hx2 he (by linarith) (by linarith) (by linarith)
    linarith
  · have := diff_max (m := x0) (q := x2) (s := x1) (m' := y2) (q' := y0) (s' := y1) (d := d) (d' := e)
      u hx2 hy0 hx1 he (by linarith) (by linarith) (by linarith)
    linarith
  · have := diff_max (m := x1) (q := x0) (s := x2) (m' := y0) (q' := y1) (s' := y2) (d := d) (d' := e)
      v hx0 hy1 hx2 he (by linarith) (by linarith) (by linarith)
    linarith
  · have := same_max (m := x1) (m' := y1) (r := x0 * y0 + x2 * y2) (d := d) (d' := e)
      (by linarith) (by linarith) hd he (by linarith)
    linarith
  · have := diff_max (m := x1) (q := x2) (s := x0) (m' := y2) (q' := y1) (s' := y0) (d := d) (d' := e)
      u hx2 hy1 hx0 he (by linarith) (by linarith) (by linarith)
    linarith
  · have := diff_max (m := x2) (q := x0) (s := x1) (m' := y0) (q' := y2) (s' := y1) (d := d) (d' := e)
      v hx0 hy2 hx1 he (by linarith) (by linarith) (by linarith)
    linarith
  · have := diff_max (m := x2) (q := x1) (s := x0) (m' := y1) (q' := y2) (s' := y0) (d := d) (d' := e)
      u hx1 hy2 hx0 he (by linarith) (by linarith) (by linarith)
    linarith
  · have := same_max (m := x2) (m' := y2) (r := x0 * y0 + x1 * y1) (d := d) (d' := e)
      (by linarith) (by linarith) hd he (by linarith)
    linarith

/-- Projection lemma: a unit pair in the ball and in the three contact balls never has an acute
transverse angle, and the transverse product is at most minus the contact product. -/
theorem projection (ht : t ^ 2 = 3) (x y : Pt) (hx : 0 ≤ dep x) (hy : 0 ≤ dep y)
    (x0 : 0 ≤ a0 x) (x1 : 0 ≤ a1 t x) (x2 : 0 ≤ a2 t x)
    (y0 : 0 ≤ a0 y) (y1 : 0 ≤ a1 t y) (y2 : 0 ≤ a2 t y) (hu : sq x y = 3) :
    bdot x y ≤ -adot t x y ∧ bdot x y ≤ 0 := by
  have hde : dep x + dep y ≤ 1 / 2 := by
    have h : sq x y + ((x.u1 + y.u1) ^ 2 + (x.u2 + y.u2) ^ 2 + (x.b1 + y.b1) ^ 2 + (x.b2 + y.b2) ^ 2)
        = 4 - 2 * (dep x + dep y) := by simp only [sq, dep]; ring
    nlinarith [sq_nonneg (x.u1 + y.u1), sq_nonneg (x.u2 + y.u2), sq_nonneg (x.b1 + y.b1),
      sq_nonneg (x.b2 + y.b2)]
  have h := dot_ge x0 x1 x2 y0 y1 y2 hx hy hde (coord_sum t x) (coord_sum t y)
    (by rw [coord_sq t ht x]; nlinarith [sq_nonneg x.b1, sq_nonneg x.b2])
    (by rw [coord_sq t ht y]; nlinarith [sq_nonneg y.b1, sq_nonneg y.b2])
  have hN := identity_N t ht x y
  rw [hu] at hN
  have h0 : 0 ≤ adot t x y := by
    simp only [adot]
    linarith [mul_nonneg x0 y0, mul_nonneg x1 y1, mul_nonneg x2 y2]
  have h' : dep x * dep y ≤ adot t x y := h
  constructor <;> linarith

/-- Finite reduction, for any set of points: failure of every rotated template is the same as one
bad pair per template, all points mutually compatible. -/
theorem finite_reduction {V I C : Type*} (unit ok : V → V → Prop) (cell : I → C → Set V) :
    (∃ X : Set V, (∀ x ∈ X, ∀ y ∈ X, ok x y) ∧
        ∀ s, ∃ c, ∃ x ∈ X, ∃ y ∈ X, x ∈ cell s c ∧ y ∈ cell s c ∧ unit x y) ↔
      ∃ x y : I → V, (∀ s, ∃ c, x s ∈ cell s c ∧ y s ∈ cell s c ∧ unit (x s) (y s)) ∧
        ∀ s r, ok (x s) (x r) ∧ ok (x s) (y r) ∧ ok (y s) (x r) ∧ ok (y s) (y r) := by
  constructor
  · rintro ⟨X, hX, h⟩
    choose c x hx y hy h1 h2 h3 using h
    exact ⟨x, y, fun s => ⟨c s, h1 s, h2 s, h3 s⟩, fun s r =>
      ⟨hX _ (hx s) _ (hx r), hX _ (hx s) _ (hy r), hX _ (hy s) _ (hx r), hX _ (hy s) _ (hy r)⟩⟩
  · rintro ⟨x, y, h, hok⟩
    refine ⟨Set.range x ∪ Set.range y, ?_, fun s => ?_⟩
    · rintro _ (⟨s, rfl⟩ | ⟨s, rfl⟩) _ (⟨r, rfl⟩ | ⟨r, rfl⟩)
      · exact (hok s r).1
      · exact (hok s r).2.1
      · exact (hok s r).2.2.1
      · exact (hok s r).2.2.2
    · obtain ⟨c, h1, h2, h3⟩ := h s
      exact ⟨c, x s, Or.inl ⟨s, rfl⟩, y s, Or.inr ⟨s, rfl⟩, h1, h2, h3⟩

/-- Claim P at the endpoint, in uniform form (t is a square root of 3); X may be any set, finite or not. OPEN: stated, not proved here.
The points lie in the ball and the three contact balls, so the contacts may be added to X. -/
def ClaimPEndpoint : Prop :=
  ∃ T : ℝ, T < 1 ∧ ∀ X : Set Pt,
    (∀ x ∈ X, 0 ≤ dep x ∧ 0 ≤ a0 x ∧ 0 ≤ a1 t x ∧ 0 ≤ a2 t x) →
    (∀ x ∈ X, ∀ y ∈ X, sq x y ≤ 3) →
    ∃ c : Pt → Fin 5, ∀ x ∈ X, ∀ y ∈ X, c x = c y → sq x y ≤ 3 * T ^ 2

/-- The arithmetic step of the explicit angle band, at R = 1971/2000. -/
theorem band_step : (3 - 2 * (1971 / 2000 : ℝ)) * (135 / 64 - 1971 / 2000) ^ 2 <
    45 / 32 * (1971 / 2000 * (4 * (1971 / 2000) - 3)) := by norm_num

end Endpoint

end

#print axioms Endpoint.identity_N
#print axioms Endpoint.contact_iff
#print axioms Endpoint.projection
#print axioms Endpoint.finite_reduction
#print axioms Endpoint.band_step
