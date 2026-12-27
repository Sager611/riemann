import Box

/-! Polar boxes: a fixed direction and ranges for λ,ν in its frame. -/
namespace Three.Cert
open Box

def Mode (sub : Bool) (d : V) (μ : ℝ) (t : Test) : Prop :=
  0 ≤ d.dot t.P ∧ 0 ≤ d.det t.P ∧ t.P.y ≤ 0 ∧
  if sub then
    1 / μ ≤ t.M ∧ t.M ≤ 1 ∧ t.P.x ≤ 1 ∧ 1 ≤ t.P.sq ∧ Ms t.P.sq ≤ t.M ∧
    Ms t.P.sq * (-d.y) ≤ d.det t.P
  else 1 ≤ t.M ∧ t.M ≤ 3 / (2 * μ) ∧ t.P.x ≤ t.M ∧ 0 ≤ d.nu t.P

lemma mode {d μ t} (h : S d μ t) : ∃ sub, Mode sub d μ t := by
  obtain ⟨a,b,c,h|h⟩ := h
  · exact ⟨false,a,b,c,h⟩
  exact ⟨true,a,b,c,h⟩

structure Dir.Covers (e : Dir) (d : V) (l : ℝ) : Prop where
  x : e.x.Has d.x
  y : e.y.Has d.y
  L : e.L.Has l
  sq : d.sq = 1
  down : d.y < 0

structure Cell.Holds (c : Cell) (d : V) (t : Test) : Prop where
  la : c.la.Has (d.lam t.P)
  nu : c.nu.Has (d.nu t.P)

structure Pic.Holds (p : Pic) (d : V) (t : Test) : Prop where
  x : p.x.Has t.P.x
  y : p.y.Has t.P.y
  dot : p.dot.Has (d.dot t.P)
  det : p.det.Has (d.det t.P)
  r : p.r.Has t.P.sq

variable {e f : Dir} {l m μ : ℝ} {d v : V} {c : Cell} {t u : Test} {p q : Pic}

lemma x_eq (v : V) (h : d.sq = 1) :
    1 + d.lam v * d.x - d.nu v * d.y = v.x := by
  unfold V.sq V.dot at h
  unfold V.lam V.nu V.dot V.det
  linarith only [h, congrArg (fun z : ℝ => z * v.x) h]

lemma y_eq (v : V) (h : d.sq = 1) :
    d.lam v * d.y + d.nu v * d.x = v.y := by
  unfold V.sq V.dot at h
  unfold V.lam V.nu V.dot V.det
  linarith only [congrArg (fun z : ℝ => z * v.y) h]

lemma plotting (he : e.Covers d l) (hc : c.Holds d t) : (plot e c).Holds d t := by
  have hx := (unit.add (hc.la.mul he.x)).sub (hc.nu.mul he.y)
  have hy := (hc.la.mul he.y).add (hc.nu.mul he.x)
  have ha := he.x.add hc.la
  have hb := hc.nu.sub he.y
  rw [x_eq _ he.sq] at hx
  rw [y_eq _ he.sq] at hy
  rw [V.lam, add_sub_cancel] at ha
  rw [V.nu, add_sub_cancel_right] at hb
  have hr := (ha.mul ha).add (hb.mul hb)
  have hi : d.dot t.P * d.dot t.P + d.det t.P * d.det t.P = t.P.sq := by
    rw [← one_mul t.P.sq, ← he.sq]; unfold V.sq V.dot V.det; ring
  rw [hi] at hr
  exact ⟨hx,hy,ha,hb, ((hx.mul hx).add (hy.mul hy)).meet hr⟩

lemma turning (he : e.Covers d l) (hf : f.Covers v m) (hc : c.Holds d t) :
    (turn e f c).Has (v.dot t.P) := by
  have h := (he.x.mul hf.x).add (he.y.mul hf.y)
  have g := (he.x.mul hf.y).sub (he.y.mul hf.x)
  have r := (hf.x.add (hc.la.mul h)).add (hc.nu.mul g)
  convert r using 1
  · rfl
  unfold V.dot
  linarith only [congrArg (fun z : ℝ => z * v.x) (x_eq t.P he.sq),
    congrArg (fun z : ℝ => z * v.y) (y_eq t.P he.sq)]

lemma proj_spec (he : e.Covers d l) (hp : p.Holds v t) :
    (proj e p).Has (d.dot t.P) := (he.x.mul hp.x).add (he.y.mul hp.y)

lemma orth_spec (he : e.Covers d l) (hp : p.Holds v t) :
    (orth e p).Has (d.nu t.P) := ((he.x.mul hp.y).sub (he.y.mul hp.x)).add he.y

lemma cross_spec (hp : p.Holds d t) (hq : q.Holds v u) :
    (cross p q).Has (t.P.det u.P) := (hp.x.mul hq.y).sub (hp.y.mul hq.x)

lemma ms_spec (hp : p.Holds d t) (hr : 1 ≤ t.P.sq) : val (ms p) ≤ Ms t.P.sq := by
  have hh : (Q : ℝ) ≤ p.r.h := by
    have h := hr.trans hp.r.hi
    rw [val, le_div_iff₀ qpos, one_mul] at h; exact h
  have hd : (0:ℝ) < 3*p.r.h-Q := by linarith [qpos]
  apply (down_div (2*p.r.h) (show (0:ℤ) < 3*p.r.h-Q by exact_mod_cast hd)).trans
  push_cast
  unfold Ms
  rw [div_le_div_iff₀ hd (by linarith : 0 < 3*t.P.sq-1)]
  have he := hp.r.hi
  rw [val, le_div_iff₀ qpos] at he
  linarith only [he]

variable {sub : Bool} {a : Box}

lemma massLo_spec (hp : p.Holds d t) (h : Mode sub d μ t) (ha : a.Has t.M) :
    val (massLo p sub a) ≤ t.M := by
  obtain ⟨_,_,_,hm⟩ := h
  cases sub
  · simp only [massLo, Bool.false_eq_true, ↓reduceIte, val_max]
    exact max_le ha.lo (hp.x.lo.trans hm.2.2.1)
  simp only [massLo, ↓reduceIte, val_max]
  exact max_le ha.lo ((ms_spec hp hm.2.2.2.1).trans hm.2.2.2.2.1)

lemma valid_spec (he : e.Covers d l) (hp : p.Holds d t) (h : Mode sub d μ t)
    (ha : a.Has t.M) : valid e p sub a = true := by
  have low := val_le.mp ((massLo_spec hp h ha).trans ha.hi)
  obtain ⟨hd,hf,hy,hm⟩ := h
  have hy' := val_le.mp ((hp.y.lo.trans hy).trans vzero.ge)
  have hd' := val_le.mp ((vzero.le.trans hd).trans hp.dot.hi)
  have hf' := val_le.mp ((vzero.le.trans hf).trans hp.det.hi)
  simp only [valid, hy', hd', hf', low, decide_true, Bool.true_and]
  cases sub
  · exact decide_eq_true (val_le.mp ((vone.le.trans hm.1).trans ha.hi))
  have hr := hm.2.2.2.1
  have hl := (point_spec (ms p)).mul he.y.neg
  have hu := mul_le_mul_of_nonneg_right (ms_spec hp hr) (neg_nonneg.mpr he.down.le)
  exact Bool.and_eq_true_iff.mpr ⟨Bool.and_eq_true_iff.mpr
    ⟨decide_eq_true (val_le.mp ((hp.x.lo.trans hm.2.2.1).trans vone.ge)),
      decide_eq_true (val_le.mp ((vone.le.trans hr).trans hp.r.hi))⟩,
    decide_eq_true (val_le.mp (((hl.lo.trans hu).trans hm.2.2.2.2.2).trans hp.det.hi))⟩

end Three.Cert
