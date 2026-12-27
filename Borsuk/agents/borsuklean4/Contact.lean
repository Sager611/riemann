import Space
import Endpoint

/-! Compact model algebra: depth, distance from a contact and transverse separation. -/
noncomputable section
namespace Three

def Pt.ti (x : Pt) := x.j + x.k
def Pt.tj (x : Pt) := x.i + x.k
def Pt.tk (x : Pt) := x.i + x.j
def Pt.rad (x : Pt) := Real.sqrt x.b.sq
def Pt.prod (x y : Pt) := x.i*y.i + x.j*y.j + x.k*y.k

@[fun_prop] lemma Pt.cti : Continuous Pt.ti := cj.add ck
@[fun_prop] lemma Pt.ctj : Continuous Pt.tj := ci.add ck
@[fun_prop] lemma Pt.ctk : Continuous Pt.tk := ci.add cj
@[fun_prop] lemma Pt.crad : Continuous Pt.rad := by unfold rad V.sq V.dot; fun_prop

variable {x y : Pt}

lemma V.sq_nonneg (v : V) : 0 ≤ v.sq := add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)
lemma Pt.rad0 (x : Pt) : 0 ≤ x.rad := Real.sqrt_nonneg _
lemma Pt.rad_sq (x : Pt) : x.rad^2 = x.b.sq := Real.sq_sqrt x.b.sq_nonneg
lemma Pt.rad1 (g : x.good) : x.rad ≤ 1 := by nlinarith [x.rad_sq, (Pt.bounds g).2.2.2]
lemma Pt.zero (h : x.rad = 0) : x.b.x = 0 ∧ x.b.y = 0 := by
  have he := x.rad_sq
  rw [h] at he
  unfold V.sq V.dot at he
  constructor <;> nlinarith [sq_nonneg x.b.x, sq_nonneg x.b.y]

lemma Pt.cauchy (x y : Pt) : -x.b.dot y.b ≤ x.rad*y.rad := by
  apply le_of_sq_le_sq _ (mul_nonneg x.rad0 y.rad0)
  rw [mul_pow,x.rad_sq,y.rad_sq]
  unfold V.sq V.dot
  linarith only [sq_nonneg (x.b.x*y.b.y-x.b.y*y.b.x)]

lemma Pt.depth (g : x.good) : x.d ≤ x.ti ∧ x.d ≤ x.tj ∧ x.d ≤ x.tk := by
  obtain ⟨hi,hj,hk,_⟩ := (Pt.bounds g)
  have hs := g.2.2.2.2.2.1
  unfold ti tj tk
  constructor
  · linarith
  constructor <;> linarith

lemma Pt.tpos (g : x.good) (r : x.reg) : 0 < x.ti ∧ 0 < x.tj ∧ 0 < x.tk := by
  obtain ⟨hi,hj,hk⟩ := r
  have hs := g.2.2.2.2.2.1
  have hd := g.2.2.2.1
  unfold ti tj tk
  constructor
  · linarith
  constructor <;> linarith

lemma Pt.reg_of_t (g : x.good) (hi : 0 < x.ti) (hj : 0 < x.tj) (hk : 0 < x.tk) :
    x.reg := by
  have aux (a b c : ℝ) (s : a+b+c = 1+x.d)
      (sq : a^2+b^2+c^2 ≤ 1 + x.d^2/3) (ha : a ≤ 1) (ht : 0 < b+c) : a < 1 := by
    rcases ha.eq_or_lt with he | he
    · have h : b+c=x.d := by linarith
      rw [he, ← h] at sq
      nlinarith [sq_nonneg (b-c), sq_pos_of_pos ht]
    exact he
  have hs := g.2.2.2.2.2.1
  obtain ⟨a,b,c,_⟩ := (Pt.bounds g)
  exact ⟨aux _ _ _ hs (Pt.sq_bound g) a hi,
    aux x.j x.i x.k (by linarith) (by linarith [(Pt.sq_bound g)]) b hj,
    aux x.k x.i x.j (by linarith) (by linarith [(Pt.sq_bound g)]) c hk⟩

lemma Pt.rad_t (g : x.good) : x.rad^2 ≤ 3*x.ti ∧ x.rad^2 ≤ 3*x.tj ∧ x.rad^2 ≤ 3*x.tk := by
  obtain ⟨_,_,_,hd,hd',hs,hq⟩ := g
  unfold slack at hq
  rw [rad_sq]
  unfold V.sq ti tj tk
  have hh := mul_nonneg hd (sub_nonneg.mpr hd')
  refine ⟨?_,?_,?_⟩ <;>
    linarith only [hs,hq,hh,hd,sq_nonneg x.i,sq_nonneg x.j,sq_nonneg x.k,
      sq_nonneg (x.i-1),sq_nonneg (x.j-1),sq_nonneg (x.k-1)]

lemma Pt.prod_lo (g : x.good) (h : y.good) (hs : x.d+y.d ≤ 1/2) :
    x.d*y.d ≤ x.prod y :=
  _root_.Endpoint.dot_ge g.1 g.2.1 g.2.2.1 h.1 h.2.1 h.2.2.1 g.2.2.2.1 h.2.2.2.1 hs
    g.2.2.2.2.2.1 h.2.2.2.2.2.1 (Pt.sq_bound g) (Pt.sq_bound h)

lemma Pt.unit_depth (g : x.good) (h : y.good) (hu : slack x y = 0) :
    x.d+y.d ≤ 1/2 := by
  have hx := g.2.2.2.2.2.2
  have hy := h.2.2.2.2.2.2
  have hs : (x.i+y.i)+(x.j+y.j)+(x.k+y.k)=2+x.d+y.d := by
    linarith [g.2.2.2.2.2.1,h.2.2.2.2.2.1]
  unfold slack V.dot at hx hy hu
  linarith only [hx,hy,hu,congrArg (fun z : ℝ => z^2) hs,
    sq_nonneg (x.i+y.i-(x.j+y.j)),sq_nonneg (x.j+y.j-(x.k+y.k)),
    sq_nonneg (x.k+y.k-(x.i+y.i)),sq_nonneg (x.b.x+y.b.x),sq_nonneg (x.b.y+y.b.y)]

lemma Pt.angle (g : x.good) (h : y.good) (hu : slack x y = 0) :
    x.prod y ≤ -x.b.dot y.b := by
  have he := prod_lo g h (unit_depth g h hu)
  unfold prod at *
  unfold slack at hu
  linarith

lemma Pt.bound (g : x.good) (h : y.good) (hu : slack x y = 0) :
    x.prod y ≤ x.rad*y.rad := (angle g h hu).trans (x.cauchy y)

lemma Pt.prod_ge (g : x.good) (h : y.good) :
    x.i*y.i ≤ x.prod y ∧ x.j*y.j ≤ x.prod y ∧ x.k*y.k ≤ x.prod y := by
  have hi := mul_nonneg g.1 h.1
  have hj := mul_nonneg g.2.1 h.2.1
  have hk := mul_nonneg g.2.2.1 h.2.2.1
  unfold prod
  exact ⟨by linarith, by linarith, by linarith⟩

lemma Pt.prod_pos (g : x.good) (h : y.good) (rx : x.reg) (ry : y.reg) :
    0 < x.prod y := by
  have aux {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (he : a*b ≤ x.prod y)
      (lo : x.prod y ≤ 0) : a = 0 ∨ b = 0 :=
    mul_eq_zero.mp (le_antisymm (he.trans lo) (mul_nonneg ha hb))
  by_contra! h0
  obtain ⟨ai,aj,ak⟩ := tpos g rx
  obtain ⟨bi,bj,bk⟩ := tpos h ry
  unfold ti tj tk at *
  obtain ⟨hi,hj,hk⟩ := prod_ge g h
  rcases aux g.1 h.1 hi h0 with e|e <;> rcases aux g.2.1 h.2.1 hj h0 with f|f <;>
    rcases aux g.2.2.1 h.2.2.1 hk h0 with l|l <;> linarith

lemma Pt.strict (g : x.good) (h : y.good) (rx : x.reg) (ry : y.reg) (hu : slack x y = 0) :
    x.b.dot y.b < 0 := by linarith only [prod_pos g h rx ry, angle g h hu]

lemma Pt.active (g : x.good) (h : y.good) (rx : x.reg) (ry : y.reg) (hu : slack x y = 0) :
    0 < x.rad := pos_of_mul_pos_left ((prod_pos g h rx ry).trans_le (bound g h hu)) y.rad0

end Three
