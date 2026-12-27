import Search

/-! No angles are estimated. Each row certifies exactly the mesh and endpoint
inequalities used below. -/
namespace Three.Cert
open Box

def Prior (d : V) (μ : ℝ) (t : Test) (e : V) (l : ℝ) : Prop :=
  F e t ∨ ∃ c, S e μ c ∧ e.lam c.P ≤ l ∧ (A d e t c ∨ B d t c)

def Near (d e : V) (l : ℝ) : Prop :=
  0 < d.dot e ∧ 0 < d.det e ∧ 3/2 * (e.x + l) ≤ d.dot e * (d.x + 3)

structure Safe (d : V) : Prop where
  sq : d.sq = 1
  down : d.y < 0
  back : d.x < 0 → 1/2 - 3*d.x ≤ -5*d.y

variable {d e : V} {t c : Test} {μ l : ℝ} {sub : Bool}

lemma sq_xy (hs : d.sq = 1) : d.x*d.x + d.y*d.y = 1 := hs

lemma abs_y (hs : d.sq = 1) : -1 ≤ d.y := by nlinarith [sq_xy hs, sq_nonneg d.x]

lemma Mode.xle (ht : Mode sub d μ t) (hμ : 1 ≤ μ) : t.P.x ≤ 3/2 := by
  have hm := ht.max hμ
  obtain ⟨_,_,_,h⟩ := ht
  cases sub
  · exact h.2.2.1.trans hm
  exact h.2.2.1.trans (by norm_num)

lemma Mode.nu (ht : Mode sub d μ t) (hμ : 1 ≤ μ) (hd : Safe d) (hla : d.lam t.P ≤ 3) :
    (startNu sub).Has (d.nu t.P) := by
  have hx := ht.xle hμ
  have hy := ht.2.2.1
  have hdy := hd.down
  have hb := abs_y hd.sq
  constructor
  · obtain ⟨_,_,_,h⟩ := ht
    cases sub
    · exact vzero.le.trans h.2.2.2
    have hr := h.2.2.2.1
    have hf : 2/3 ≤ Ms t.P.sq := by
      unfold Ms
      rw [le_div_iff₀ (by linarith : 0 < 3*t.P.sq-1)]
      linarith
    have lo : val (startNu true).l = -(3/8 : ℝ) := by norm_num [val,startNu,Q]
    rw [lo]
    unfold V.nu
    linarith [h.2.2.2.2.2, mul_le_mul_of_nonneg_right hf (neg_nonneg.mpr hdy.le)]
  · have hi : val (startNu sub).h = 5 := by norm_num [val,startNu,Q]
    rw [hi]
    rcases le_or_gt 0 d.x with hd' | hd'
    · unfold V.nu V.det
      linarith only [mul_nonpos_of_nonneg_of_nonpos hd' hy,
        mul_le_mul_of_nonpos_left hx hdy.le, hb]
    apply le_of_mul_le_mul_left _ (neg_pos.mpr hdy)
    linarith only [x_eq t.P hd.sq, hx, mul_le_mul_of_nonpos_right hla hd'.le, hd.back hd']

lemma first (ht : Mode sub d μ t) (hμ : 1 ≤ μ) (hd : Safe d) (hx : 1/2 ≤ d.x) :
    d.lam t.P ≤ 3 := by
  have he : d.x * d.dot t.P - d.y * d.det t.P = t.P.x := by
    rw [← one_mul t.P.x, ← hd.sq]; unfold V.sq V.dot V.det; ring
  have hq := mul_nonpos_of_nonpos_of_nonneg hd.down.le ht.2.1
  unfold V.lam
  linarith only [hx, ht.xle hμ, he, hq, mul_le_mul_of_nonneg_right hx ht.1]

lemma dot_le_one (hd : d.sq = 1) (he : e.sq = 1) : d.dot e ≤ 1 := by
  unfold V.dot
  nlinarith only [sq_xy hd, sq_xy he, sq_nonneg (d.x-e.x), sq_nonneg (d.y-e.y)]

lemma projection (p : V) (hd : d.sq = 1) :
    e.dot p = d.dot e * d.dot p + d.det e * d.det p := by
  rw [← one_mul (e.dot p), ← hd]; unfold V.sq V.dot V.det; ring

lemma fact3 (ht : Mode sub d μ t) (hμ : 1 ≤ μ) (hmμ : μ ≤ 3/2) (hc : S e μ c) :
    1 ≤ Kfac t c ∧ Kfac t c ≤ 3/2 := by
  have hl : 1/μ ≤ c.M := by
    rcases hc.2.2.2 with h|h
    · exact le_trans (one_div_le_one_div_of_le zero_lt_one hμ) (by simpa using h.1)
    exact h.1
  have hu : t.M ≤ 3/(2*μ) := by
    obtain ⟨_,_,_,hm⟩ := ht
    cases sub
    · exact hm.2.1
    exact hm.2.1.trans ((one_le_div (by linarith : 0 < 2 * μ)).2 (by linarith))
  refine ⟨le_max_left _ _, max_le (by norm_num) ?_⟩
  rw [div_le_iff₀ ((one_div_pos.mpr (by linarith : 0 < μ)).trans_le hl)]
  apply hu.trans
  rw [show 3/(2*μ) = 3/2 * (1/μ) by ring]
  exact mul_le_mul_of_nonneg_left hl (by norm_num)

lemma later (ht : Mode sub d μ t) (hμ : 1 ≤ μ) (hm : μ ≤ 3/2) (hd : Safe d) (he : Safe e)
    (hl : 0 ≤ l) (hn : Near d e l) (h : Prior d μ t e l) : d.lam t.P ≤ 3 := by
  obtain ⟨h0,h1,h2⟩ := hn
  have h3 : d.dot e * d.dot t.P ≤ e.dot t.P := by
    rw [projection (e := e) t.P hd.sq]
    exact le_add_of_nonneg_right (mul_nonneg h1.le ht.2.1)
  unfold V.lam
  suffices d.dot e * d.dot t.P ≤ 3/2 * (e.x + l) by
    linarith only [le_of_mul_le_mul_left (this.trans h2) h0]
  rcases h with hf | ⟨c,hc,hlc,ha|hb⟩
  · unfold F at hf
    linarith only [hf,h3,hl]
  · have hk := (fact3 ht hμ hm hc).2
    unfold V.lam at hlc
    linarith only [h3, ha.2.1, mul_le_mul_of_nonneg_right hk hc.1, hlc]
  · obtain ⟨hk,hk'⟩ := fact3 ht hμ hm hc
    have hd' : d.dot c.P ≤ e.dot c.P := by
      rw [projection _ he.sq]
      have hneg : e.det d ≤ 0 := by unfold V.det at *; linarith only [h1]
      linarith only [mul_nonpos_of_nonpos_of_nonneg hneg hc.2.1,
        mul_le_mul_of_nonneg_right (dot_le_one he.sq hd.sq) hc.1]
    unfold V.lam at hlc
    linarith only [mul_le_mul_of_nonneg_right (dot_le_one hd.sq he.sq) ht.1, hb.2,
      mul_le_mul_of_nonneg_left hd' (zero_le_one.trans hk),
      mul_le_mul_of_nonneg_right hk' hc.1, hlc]

end Three.Cert
