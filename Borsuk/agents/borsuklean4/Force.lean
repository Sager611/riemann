import Arc

/-! A common obstruction for the gapped and empty cases. -/
namespace Three
open Set

variable {X : Set Pt} {u r c : ℝ} {s : V} {x : Pt}

lemma V.left_sq (s : V) : s.left.sq = s.sq := by unfold left sq dot; ring
lemma V.left_det (s t : V) : s.left.det t = -s.dot t := by unfold left det dot; ring

lemma sector_cover (x : Pt) (s : V) :
    firstQ s x ∨ firstQ s.left x ∨ firstQ s.left.left x ∨ firstQ s.left.left.left x := by
  simp only [firstQ,V.perp,V.left_det]
  rcases le_total 0 (s.dot x.b) with a|a <;> rcases le_total 0 (s.det x.b) with b|b
  · exact .inl ⟨a,b⟩
  · exact .inr (.inr (.inr ⟨by linarith,by linarith⟩))
  · exact .inr (.inl ⟨b,by linarith⟩)
  · exact .inr (.inr (.inl ⟨by linarith,by linarith⟩))

lemma quadrants (m : Model X) (hu : Small u) (hr : Small r) (hs : s.sq = 1) :
    Arcs X (hood X Pt.ti u) (hood X Pt.tj r) (hood X Pt.tk r)
      (cell X u r s) (cell X u r s.left) (cell X u r s.left.left) (cell X u r s.left.left.left) := by
  have hc {v : V} := safeCell (s := v) m hu hr
  refine ⟨(hood_i m hu).1,(hood_j m hr).1,(hood_k m hr).1,
    hc hs,hc (by simp only [V.left_sq,hs]),
    hc (by simp only [V.left_sq,hs]),hc (by simp only [V.left_sq,hs]),
    fun _ h => h.1,fun _ h => h.1,fun _ h => h.1,fun _ h => h.1,
    fun _ h => h.1,fun _ h => h.1,?_⟩
  intro x hx
  rcases le_total (3*x.ti) (u^2) with hi|hi
  · exact .inl ⟨hx,hi⟩
  right
  rcases le_total (3*x.tj) (r^2) with hj|hj
  · exact .inl ⟨hx,hj⟩
  right
  rcases le_total (3*x.tk) (r^2) with hk|hk
  · exact .inl ⟨hx,hk⟩
  right
  have o : Out u r x := ⟨hi,hj,hk⟩
  rcases sector_cover x s with h|h|h|h
  · exact .inl ⟨hx,o,h⟩
  · exact .inr (.inl ⟨hx,o,h⟩)
  · exact .inr (.inr (.inl ⟨hx,o,h⟩))
  exact .inr (.inr (.inr ⟨hx,o,h⟩))

def ThinOn (X : Set Pt) (s : V) (c : ℝ) : Prop :=
  ∀ y ∈ X, secondQ s y → c * y.rad ≤ y.ti

lemma blocked_i (m : Model X) (hu : Small u) (hx : x ∈ X)
    (h : ∃ q ∈ hood X Pt.ti u, slack x q = 0) : x.i ≤ 2*u*x.rad := by
  obtain ⟨q,hq,e⟩ := h
  have gx := m.good x hx
  have gq := m.good q hq.1
  exact contact_bound (a := Pt.i) gx gq ((hood_i m hu).2 _ hq) gx.1 (Pt.prod_ge gx gq).1 e

lemma blocked_j (m : Model X) (hr : Small r) (hx : x ∈ X)
    (h : ∃ q ∈ hood X Pt.tj r, slack x q = 0) : x.j ≤ 2*r*x.rad := by
  obtain ⟨q,hq,e⟩ := h
  have gx := m.good x hx
  have gq := m.good q hq.1
  exact contact_bound (a := Pt.j) gx gq ((hood_j m hr).2 _ hq) gx.2.1 (Pt.prod_ge gx gq).2.1 e

lemma blocked_k (m : Model X) (hr : Small r) (hx : x ∈ X)
    (h : ∃ q ∈ hood X Pt.tk r, slack x q = 0) : x.k ≤ 2*r*x.rad := by
  obtain ⟨q,hq,e⟩ := h
  have gx := m.good x hx
  have gq := m.good q hq.1
  exact contact_bound (a := Pt.k) gx gq ((hood_k m hr).2 _ hq) gx.2.2.1 (Pt.prod_ge gx gq).2.2 e

lemma double_block {a b d B r c : ℝ} (hd : d = a+b)
    (ha : a ≤ 2*r*B) (hb : b ≤ 2*r*B) (h : c*B ≤ d) (hp : 0 < d)
    (hB : 0 ≤ B) (hr : 4*r < c) : False := by
  rcases hB.eq_or_lt with he|he
  · rw [← he] at ha hb
    linarith
  linarith only [mul_lt_mul_of_pos_right hr he, ha,hb,hd,h]

structure Forced (X : Set Pt) (s : V) (u r : ℝ) (x w : Pt) : Prop where
  hx : x ∈ X
  ox : Out u r x
  qx : firstQ s x
  xi : x.i ≤ 2*u*x.rad
  hw : w ∈ X
  ow : Out u r w
  qw : fourthQ s w
  wx : slack x w = 0
  next : x.j ≤ 2*r*x.rad ∨
    ∃ y ∈ X, Out u r y ∧ secondQ s y ∧ y.k ≤ 2*r*y.rad ∧ slack x y = 0

lemma get_forced (m : Model X) (h : ¬ Paint X) (hs : s.sq = 1)
    (hu : Small u) (hr : Small r) (hthin : ThinOn X s c) (hc : 4*r < c) :
    ∃ x w, Forced X s u r x w := by
  have aux {y : Pt} (hy : y ∈ cell X u r s.left) : secondQ s y := by
    obtain ⟨_,_,a,b⟩ := hy
    rw [V.perp] at a
    rw [V.left_det] at b
    exact ⟨by linarith,a⟩
  have hj : ∀ y ∈ Block (cell X u r s.left) (hood X Pt.tk r), ∀ q ∈ hood X Pt.tj r,
      slack y q ≠ 0 := by
    rintro y ⟨hy,hk⟩ q hq e
    have hg := m.good y hy.1
    have rp := (Pt.tpos hg (hy.2.1.reg hu hr hg)).1
    exact double_block rfl (blocked_j m hr hy.1 ⟨_,hq,e⟩) (blocked_k m hr hy.1 hk)
      (hthin _ hy.1 (aux hy)) rp y.rad0 hc
  obtain ⟨x,⟨⟨⟨hx,ox,qx⟩,hi⟩,w,⟨hw,ow,aw,bw⟩,ew⟩,y,hy,ey⟩ :=
    (quadrants m hu hr hs).force m h hj
  simp only [V.perp,V.left_det] at aw bw
  refine ⟨x,w,hx,ox,qx,blocked_i m hu hx hi,hw,ow,⟨by linarith,by linarith⟩,ew,?_⟩
  rcases hy with hy|hy
  · exact .inr ⟨y,hy.1.1,hy.1.2.1,aux hy.1,blocked_k m hr hy.1.1 hy.2,ey⟩
  exact .inl (blocked_j m hr hx ⟨_,hy,ey⟩)

end Three
