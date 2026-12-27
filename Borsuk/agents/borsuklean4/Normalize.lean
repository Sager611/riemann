import Path

/-! A least-radius ray suffices; no angle lifts or trigonometric identities. -/
noncomputable section
namespace Three

namespace V
variable {a : V}

lemma sq_pos {v : V} (h : 0 < v.dot a) : 0 < a.sq := by
  by_cases hx : a.x = 0
  · have hy : a.y ≠ 0 := by intro e; simp [V.dot, hx, e] at h
    simpa [V.sq, V.dot, hx] using mul_self_pos.mpr hy
  exact add_pos_of_pos_of_nonneg (mul_self_pos.mpr hx) (mul_self_nonneg _)

def frame (a v : V) : V := ⟨a.dot v, a.det v⟩
def divide (a v : V) : V := ⟨a.dot v / a.sq, a.det v / a.sq⟩

lemma ident (ha : 0 < a.sq) : a.divide a = east := by
  have hd : a.det a = 0 := by unfold det; ring
  exact congrArg₂ V.mk (div_self ha.ne') (by rw [hd, zero_div])

lemma dot_frame (u v w : V) : (u.frame v).dot (u.frame w) = u.sq * v.dot w := by
  unfold frame sq dot det; ring

lemma dot_div (ha : 0 < a.sq) (v w : V) :
    (a.frame v).dot (a.divide w) = v.dot w := by
  have he : (a.frame v).dot (a.divide w) = (a.frame v).dot (a.frame w) / a.sq := by
    unfold divide frame dot; ring
  rw [he, dot_frame, mul_div_cancel_left₀ _ ha.ne']

lemma det_div (ha : 0 < a.sq) (v w : V) :
    (a.frame v).det (a.divide w) = v.det w := by
  have he : (a.frame v).det (a.divide w) = a.sq * v.det w / a.sq := by
    unfold divide frame sq dot det; ring
  rw [he, mul_div_cancel_left₀ _ ha.ne']

lemma sq_div (ha : 0 < a.sq) (v : V) : a.sq * (a.divide v).sq = v.sq := by
  rw [show v.sq = (a.frame v).dot (a.divide v) from (dot_div ha v v).symm]
  unfold divide frame sq dot
  have h : 0 < a.dot a := ha
  field_simp

def liftDir (a d : V) : V :=
  ⟨(a.x * d.x - a.y * d.y) / Real.sqrt a.sq, (a.y * d.x + a.x * d.y) / Real.sqrt a.sq⟩

lemma unit_lift (ha : 0 < a.sq) {d : V} (hd : d.sq = 1) : (a.liftDir d).sq = 1 := by
  have he : (a.liftDir d).sq = a.sq * d.sq / (Real.sqrt a.sq)^2 := by
    unfold liftDir sq dot; ring
  rw [he, Real.sq_sqrt ha.le, hd, mul_one, div_self ha.ne']

lemma frame_lift (ha : 0 < a.sq) (d : V) :
    a.frame (a.liftDir d) = ⟨Real.sqrt a.sq * d.x, Real.sqrt a.sq * d.y⟩ := by
  have h := Real.sq_sqrt ha.le
  have hp := Real.sqrt_pos.mpr ha
  unfold frame liftDir
  apply congrArg₂
  · change a.x * _ + a.y * _ = _
    field_simp
    rw [h]; unfold sq dot; ring
  · change a.x * _ - a.y * _ = _
    field_simp
    rw [h]; unfold sq dot; ring

end V

namespace Ray

def norm (a : V) (x : Ray) : Ray :=
  { x with P := a.divide x.P, Y := a.frame x.Y, W := a.frame x.W }

variable {a d : V} {x y : Ray} {s : ℝ}

lemma Good.normed (h : x.Good s) (ha : 0 < a.sq) : (x.norm a).Good (s * a.sq) := by
  refine ⟨h.lo, h.hi, ?_, ?_, ?_, ?_, ?_, ?_, h.p0, h.q0, h.u0, h.umax, h.top⟩
  · intro hm
    simp only [norm, h.quad hm, mul_assoc s, V.sq_div ha]
  · simpa only [norm, V.dot_div ha] using h.yp
  · simpa only [norm, V.det_div ha] using h.yd
  · simpa only [norm, V.dot_frame] using mul_nonpos_of_nonneg_of_nonpos ha.le h.yw
  · simpa only [norm, V.dot_div ha] using h.wp
  · simp only [norm, price, V.dot_div ha]; exact h.we

lemma Rel.normed (h : x.Rel y) (ha : 0 < a.sq) : (x.norm a).Rel (y.norm a) := by
  constructor
  · simp only [norm, V.dot_div ha]; exact h.y
  · intro h'
    simp only [norm, V.dot_div ha]
    exact h.w h'

lemma Hit.normed (h : x.Hit (a.liftDir d)) (ha : 0 < a.sq) : (x.norm a).Hit d := by
  have hp := Real.sqrt_pos.mpr ha
  have eq := V.frame_lift ha d
  constructor
  · have he : (a.frame x.Y).det (a.frame (a.liftDir d)) = a.sq * x.Y.det (a.liftDir d) := by
      unfold V.frame V.det V.sq V.dot; ring
    rw [eq] at he
    apply nonneg_of_mul_nonneg_right _ hp
    convert mul_nonneg ha.le h.y using 1
    rw [← he]
    simp only [norm, V.det]; ring
  · have he := V.dot_frame a (a.liftDir d) x.W
    rw [eq] at he
    apply le_of_mul_le_mul_left _ hp
    rw [mul_zero]
    convert mul_nonpos_of_nonneg_of_nonpos ha.le h.w using 1
    rw [← he]
    simp only [norm, V.dot]; ring
  · have he := V.dot_div ha (a.liftDir d) x.P
    rw [eq] at he
    apply pos_of_mul_pos_right _ hp.le
    convert h.dot using 1
    rw [← he]
    simp only [norm, V.dot]; ring
  · have he := V.det_div ha (a.liftDir d) x.P
    rw [eq] at he
    apply pos_of_mul_pos_right _ hp.le
    convert h.det using 1
    rw [← he]
    simp only [norm, V.det]; ring

end Ray

theorem no_cover (ho : OSI) {I : Type} (p : I → Ray) (b : I) (s : ℝ) (hs : 0 < s)
    (g : ∀ i, (p i).Good s) (m : ∀ i, (p b).before (p i))
    (r : ∀ i j, (p i).Rel (p j))
    (h : ∀ d : V, d.sq = 1 → ∃ i, (p i).Hit d) : False := by
  have ha := V.sq_pos (g b).yp
  refine Scene.impossible (I := I) ⟨s * (p b).P.sq, mul_pos hs ha, fun i => (p i).norm (p b).P,
    b, V.ident ha, fun i => (g i).normed ha, m, fun i j => (r i j).normed ha, ?_⟩ ho
  intro d hd
  obtain ⟨i, hi⟩ := h _ (V.unit_lift ha hd)
  exact ⟨i, hi.normed ha⟩

end Three
