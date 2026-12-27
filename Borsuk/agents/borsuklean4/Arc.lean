import Contact
import Peel

/-! Compact neighbourhoods and quadrants. -/
namespace Three
open Set

def Small (r : ℝ) : Prop := 0 < r ∧ r ≤ 1/4

def hood (X : Set Pt) (f : Pt → ℝ) (r : ℝ) := {x | x ∈ X ∧ 3*f x ≤ r^2}

structure Out (u r : ℝ) (x : Pt) : Prop where
  i : u^2 ≤ 3*x.ti
  j : r^2 ≤ 3*x.tj
  k : r^2 ≤ 3*x.tk

def cell (X : Set Pt) (u r : ℝ) (s : V) : Set Pt :=
  {x | x ∈ X ∧ Out u r x ∧ 0 ≤ s.dot x.b ∧ 0 ≤ s.det x.b}

def firstQ (s : V) (x : Pt) : Prop := 0 ≤ s.dot x.b ∧ 0 ≤ s.det x.b
def secondQ (s : V) (x : Pt) : Prop := s.dot x.b ≤ 0 ∧ 0 ≤ s.det x.b
def fourthQ (s : V) (x : Pt) : Prop := 0 ≤ s.dot x.b ∧ s.det x.b ≤ 0

variable {X : Set Pt} {u r : ℝ} {s : V} {x : Pt}

lemma Out.reg (o : Out u r x) (hu : Small u) (hr : Small r) (g : x.good) : x.reg := by
  have a := sq_pos_of_pos hu.1
  have b := sq_pos_of_pos hr.1
  exact Pt.reg_of_t g (by linarith [o.i]) (by linarith [o.j]) (by linarith [o.k])

lemma SafeHood (m : Model X) (hr : Small r) {f a : Pt → ℝ} (hf : Continuous f)
    (hs : ∀ x : Pt, x.good → a x + f x = 1+x.d)
    (hb : ∀ x : Pt, x.good → x.rad^2 ≤ 3*f x)
    (ha : ∀ x y : Pt, x.good → y.good → a x * a y ≤ x.prod y) :
    SafeSet (hood X f r) ∧ ∀ x ∈ hood X f r, 1/2 ≤ a x ∧ x.rad ≤ r := by
  have h (x) (hx : x ∈ hood X f r) : 1/2 ≤ a x ∧ x.rad ≤ r := by
    have g := m.good _ hx.1
    have he := hx.2
    have hp := hr.1
    constructor
    · nlinarith only [he,hs _ g,g.2.2.2.1,sq_le_sq₀ hp.le (by norm_num : (0:ℝ) ≤ 1/4) |>.mpr hr.2]
    exact (sq_le_sq₀ x.rad0 hp.le).mp ((hb x g).trans he)
  refine ⟨⟨?_,?_⟩,h⟩
  · exact m.compact.inter_right (isClosed_le (continuous_const.mul hf) continuous_const)
  intro x hx y hy
  have gx := m.good x hx.1
  have gy := m.good y hy.1
  refine lt_of_le_of_ne (m.compat x hx.1 y hy.1) ?_
  intro e
  have he := (ha x y gx gy).trans (Pt.bound gx gy e.symm)
  obtain ⟨ax,bx⟩ := h _ hx
  obtain ⟨ay',by'⟩ := h _ hy
  nlinarith only [he,mul_le_mul ax ay' (by norm_num) (by linarith),
    mul_le_mul (bx.trans hr.2) (by'.trans hr.2) y.rad0 (by norm_num : (0:ℝ) ≤ 1/4)]

lemma hood_i (m : Model X) (hr : Small r) :
    SafeSet (hood X Pt.ti r) ∧ ∀ x ∈ hood X Pt.ti r, 1/2 ≤ x.i ∧ x.rad ≤ r :=
  SafeHood m hr (a := Pt.i) Pt.cti
    (fun x g => by unfold Pt.ti; linarith [g.2.2.2.2.2.1])
    (fun _ g => (Pt.rad_t g).1) (fun _ _ g h => (Pt.prod_ge g h).1)

lemma hood_j (m : Model X) (hr : Small r) :
    SafeSet (hood X Pt.tj r) ∧ ∀ x ∈ hood X Pt.tj r, 1/2 ≤ x.j ∧ x.rad ≤ r :=
  SafeHood m hr (a := Pt.j) Pt.ctj
    (fun x g => by unfold Pt.tj; linarith [g.2.2.2.2.2.1])
    (fun _ g => (Pt.rad_t g).2.1) (fun _ _ g h => (Pt.prod_ge g h).2.1)

lemma hood_k (m : Model X) (hr : Small r) :
    SafeSet (hood X Pt.tk r) ∧ ∀ x ∈ hood X Pt.tk r, 1/2 ≤ x.k ∧ x.rad ≤ r :=
  SafeHood m hr (a := Pt.k) Pt.ctk
    (fun x g => by unfold Pt.tk; linarith [g.2.2.2.2.2.1])
    (fun _ g => (Pt.rad_t g).2.2) (fun _ _ g h => (Pt.prod_ge g h).2.2)

lemma contact_bound {q : Pt} {a : Pt → ℝ} (gx : x.good) (gq : q.good)
    (hn : 1/2 ≤ a q ∧ q.rad ≤ r) (h0 : 0 ≤ a x) (ha : a x*a q ≤ x.prod q)
    (he : slack x q = 0) : a x ≤ 2*r*x.rad := by
  have h := ha.trans (Pt.bound gx gq he)
  linarith only [h, mul_le_mul_of_nonneg_left hn.1 h0, mul_le_mul_of_nonneg_left hn.2 x.rad0]

lemma safeCell (m : Model X) (hu : Small u) (hr : Small r) (hs : s.sq = 1) :
    SafeSet (cell X u r s) := by
  constructor
  · suffices IsClosed {x : Pt | Out u r x ∧ 0 ≤ s.dot x.b ∧ 0 ≤ s.det x.b} from
      m.compact.inter_right this
    have ho : IsClosed {x : Pt | Out u r x} := by
      have he : {x : Pt | Out u r x} =
          {x | u^2 ≤ 3*x.ti} ∩ {x | r^2 ≤ 3*x.tj} ∩ {x | r^2 ≤ 3*x.tk} := by
        ext x
        exact ⟨fun h => ⟨⟨h.i,h.j⟩,h.k⟩,fun h => ⟨h.1.1,h.1.2,h.2⟩⟩
      rw [he]
      exact ((isClosed_le (by fun_prop) (by fun_prop)).inter
        (isClosed_le (by fun_prop) (by fun_prop))).inter (isClosed_le (by fun_prop) (by fun_prop))
    simp only [ofPred_and]
    unfold V.dot V.det
    exact ho.inter ((isClosed_le (by fun_prop) (by fun_prop)).inter
      (isClosed_le (by fun_prop) (by fun_prop)))
  rintro x ⟨hx,ox,ax,bx⟩ y ⟨hy,oy,ay',by'⟩
  have gx := m.good x hx
  have gy := m.good y hy
  refine lt_of_le_of_ne (m.compat _ hx _ hy) ?_
  intro e
  have h := Pt.strict gx gy (ox.reg hu hr gx) (oy.reg hu hr gy) e.symm
  rw [coords_dot _ _ hs] at h
  exact not_lt.mpr (add_nonneg (mul_nonneg ax ay') (mul_nonneg bx by')) h

end Three
