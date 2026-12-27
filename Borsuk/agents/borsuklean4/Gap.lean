import Force

/-! Case 1. Find a single phase at which contact i admits no active point
in A₁ and a linear tangency bound holds in A₂. -/
namespace Three
open Set

variable {X : Set Pt} {s : V} {x w y : Pt} {c r u : ℝ}

def Gap (X : Set Pt) : Prop :=
  ∃ (s : V) (c : ℝ), s.sq = 1 ∧ 0 < c ∧ c ≤ 1 ∧ ThinOn X s c ∧
    ∀ x ∈ X, x.i = 0 → firstQ s x → x.rad = 0

lemma min_bound (gx : x.good) (gy : y.good) (h : slack x y = 0) :
    min x.j x.k * y.ti ≤ x.rad*y.rad := by
  apply le_trans _ (Pt.bound gx gy h)
  unfold Pt.ti Pt.prod
  linarith only [mul_le_mul_of_nonneg_right (min_le_left x.j x.k) gy.2.1,
    mul_le_mul_of_nonneg_right (min_le_right x.j x.k) gy.2.2.1, mul_nonneg gx.1 gy.1]

lemma Forced.cost (m : Model X) (hu : Small u) (hr : Small r) (ht : ThinOn X s c)
    (hc : c ≤ 1) (p : Forced X s u r x w) : min x.j x.k * c ≤ x.rad := by
  have g := m.good _ p.hx
  have ha := le_min g.2.1 g.2.2.1
  rcases p.next with h|⟨y,hy,oy,qy,_,he⟩
  · have h' := mul_le_mul_of_nonneg_right (show 2*r ≤ 1 by linarith [hr.2]) x.rad0
    linarith only [h, h', min_le_left x.j x.k, mul_le_mul_of_nonneg_left hc ha]
  have gy := m.good y hy
  have h0 := Pt.active gy g (oy.reg hu hr gy) (p.ox.reg hu hr g)
    (by rw [slack_comm];exact he)
  apply le_of_mul_le_mul_right _ h0
  rw [mul_assoc]
  exact (mul_le_mul_of_nonneg_left (ht y hy qy) ha).trans (min_bound g gy he)

def stratum (X : Set Pt) (s : V) (r c : ℝ) :=
  {x | x ∈ X ∧ r^2 ≤ 3*x.tj ∧ r^2 ≤ 3*x.tk ∧
    0 ≤ s.dot x.b ∧ 0 ≤ s.det x.b ∧ min x.j x.k * c ≤ x.rad}

lemma compact_stratum (m : Model X) (s : V) (r c : ℝ) : IsCompact (stratum X s r c) := by
  unfold stratum V.dot V.det
  simp only [ofPred_and, ofPred_mem_eq]
  apply m.compact.inter_right
  repeat' first | apply IsClosed.inter | apply isClosed_le
  all_goals fun_prop

lemma edge_of_stratum (m : Model X) (hr : Small r) (hx : x ∈ stratum X s r c)
    (h : x.i = 0) : x.Edge := by
  have hg := m.good _ hx.1
  have he := hg.2.2.2.2.2.1
  have hf := hg.2.2.2.1
  have hp := sq_pos_of_pos hr.1
  exact ⟨hg, Pt.reg_of_t hg (by unfold Pt.ti; linarith)
    (by linarith [hx.2.1]) (by linarith [hx.2.2.1]), h⟩

lemma Gap.paint (g : Gap X) (m : Model X) : Paint X := by
  by_contra hn
  obtain ⟨v,a,hv,hp,ha,hthin,hgap⟩ := g
  let R := a/8
  have hr : Small R := ⟨by unfold R; positivity, by unfold R; linarith⟩
  have aux (b : ℝ) (hb : Small b) :
      ∃ z ∈ stratum X v R a, z.i ≤ 2*b := by
    obtain ⟨z,w,p⟩ := get_forced m hn hv hb hr hthin (by unfold R; linarith)
    exact ⟨z,⟨p.hx,p.ox.j,p.ox.k,p.qx.1,p.qx.2,p.cost m hb hr hthin ha⟩,
      p.xi.trans (mul_le_of_le_one_right (by linarith [hb.1]) (Pt.rad1 (m.good _ p.hx)))⟩
  obtain ⟨z,hz,_⟩ := aux R hr
  obtain ⟨x,hx,hmin⟩ := (compact_stratum m v R a).exists_isMinOn ⟨z,hz⟩ Pt.ci.continuousOn
  have hx0 : x.i = 0 := by
    have hg := (m.good x hx.1).1
    by_contra he
    have hi := hg.lt_of_ne (Ne.symm he)
    obtain ⟨y,hy,hl⟩ := aux (min R (x.i/4))
      ⟨lt_min hr.1 (by positivity), (min_le_left _ _).trans hr.2⟩
    have h' : x.i ≤ y.i := hmin hy
    linarith only [h',hl,min_le_right R (x.i/4),hi]
  have edge := edge_of_stratum m hr hx hx0
  obtain ⟨hf,_,_,hu,hw,hc⟩ := hx
  have hb := hgap x hf hx0 ⟨hu,hw⟩
  have ha' := edge.good.2.2.2.1
  have hy := mul_pos (lt_min (ha'.trans_lt edge.coords.1) (ha'.trans_lt edge.coords.2)) hp
  linarith

end Three
