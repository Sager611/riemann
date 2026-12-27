import Normal

/-! Case 3, first limit as a minimum on a compact set of witnesses. -/
namespace Three
open Set Normal

structure Sparse (X : Set Pt) (c : ℝ) : Prop where
  model : Model X
  lo : 0 < c
  hi : c ≤ 1
  i : ∀ x ∈ X, c*x.rad ≤ x.ti
  k : ∀ x ∈ X, c*x.rad ≤ x.tk

def Stage (X : Set Pt) (s : V) (r c : ℝ) : Set (Pt × Normal × Normal) :=
  (stratum X s r c ×ˢ ({a | a.Supports X c} ×ˢ {a | a.Supports X c})) ∩
  {z | z.2.1.q ≤ 2*r ∧ z.2.1.value z.1 ≤ 0 ∧ z.2.2.value z.1 ≤ 0 ∧
    0 ≤ s.dot z.2.1.v ∧ s.det z.2.1.v ≤ 0 ∧ s.dot z.2.2.v ≤ 0 ∧ 0 ≤ s.det z.2.2.v}

namespace Sparse
variable {X : Set Pt} {s : V} {c r u : ℝ}

lemma stage_compact (h : Sparse X c) (s : V) (r : ℝ) : IsCompact (Stage X s r c) := by
  have hc := compact_supports X c
  apply ((compact_stratum h.model s r c).prod (hc.prod hc)).inter_right
  simp only [ofPred_and]
  unfold V.dot V.det
  repeat' first | apply IsClosed.inter | apply isClosed_le
  all_goals fun_prop

lemma approximate (h : Sparse X c) (hn : ¬ Paint X) (hs : s.sq = 1)
    (hu : Small u) (hr : Small r) (hc : 4*r < c) (hur : u ≤ r) :
    ∃ z ∈ Stage X s r c, z.1.i ≤ 2*u := by
  have m := h.model
  have ht : ThinOn X s c := fun x hx _ => h.i x hx
  obtain ⟨x,w,p⟩ := get_forced m hn hs hu hr ht hc
  have gx := m.good x p.hx
  have gw := m.good w p.hw
  have rw' := p.ow.reg hu hr gw
  have xi := p.xi.trans (mul_le_of_le_one_right (by linarith [hu.1]) (Pt.rad1 gx))
  rcases p.next with he|⟨y,hy,oy,qy,yk,ye⟩
  · have hi := p.xi.trans (mul_le_mul_of_nonneg_right
      (show 2*u ≤ 2*r by linarith) x.rad0)
    exact (double_block rfl hi he (h.k _ p.hx) (Pt.tpos gx (p.ox.reg hu hr gx)).2.2
      x.rad0 hc).elim
  have gy := m.good y hy
  have ry := oy.reg hu hr gy
  have hw := at_spec m h.lo h.hi p.hw rw' (h.i _ p.hw)
  have hy' := at_spec m h.lo h.hi hy ry (h.i _ hy)
  refine ⟨(x,atPoint y,atPoint w),⟨⟨⟨p.hx,p.ox.j,p.ox.k,p.qx.1,p.qx.2,
    p.cost m hu hr ht h.hi⟩,hy',hw⟩,at_q hr.1.le gy ry yk,
    at_touch gx gy ry ye,at_touch gx gw rw' p.wx,?_,?_,?_,?_⟩,xi⟩
  · change 0 ≤ s.dot (atPoint y).v
    rw [at_dot]
    exact div_nonneg (by linarith [qy.1]) (den_pos gy ry).le
  · change s.det (atPoint y).v ≤ 0
    rw [at_det]
    exact div_nonpos_of_nonpos_of_nonneg (by linarith [qy.2]) (den_pos gy ry).le
  · change s.dot (atPoint w).v ≤ 0
    rw [at_dot]
    exact div_nonpos_of_nonpos_of_nonneg (by linarith [p.qw.1]) (den_pos gw rw').le
  change 0 ≤ s.det (atPoint w).v
  rw [at_det]
  exact div_nonneg (by linarith [p.qw.2]) (den_pos gw rw').le

lemma first (h : Sparse X c) (hn : ¬ Paint X) (hs : s.sq = 1)
    (hr : Small r) (hc : 4*r < c) :
    ∃ z ∈ Stage X s r c, z.1.Edge := by
  obtain ⟨z,hz,_⟩ := h.approximate hn hs hr hr hc le_rfl
  obtain ⟨y,hy,hmin⟩ := (h.stage_compact s r).exists_isMinOn
    (f := fun z => z.1.i) ⟨z,hz⟩ (by fun_prop)
  refine ⟨y,hy,edge_of_stratum h.model hr hy.1.1 ?_⟩
  by_contra he
  have h0 := (h.model.good _ hy.1.1.1).1.lt_of_ne (Ne.symm he)
  obtain ⟨v,hv,hl⟩ := h.approximate hn hs (u := min r (y.1.i/4))
    ⟨lt_min hr.1 (by positivity), (min_le_left _ _).trans hr.2⟩ hr hc (min_le_left _ _)
  have hm : y.1.i ≤ v.1.i := hmin hv
  linarith only [hm,hl,min_le_right r (y.1.i/4),h0]

end Sparse
end Three
