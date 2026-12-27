import Tangent

/-! Compactified supporting inequalities: divide by |b| + τᵢ, not by |b|. -/
noncomputable section
namespace Three

structure Normal where
  v : V
  p : ℝ
  q : ℝ
  u : ℝ

namespace Normal
open Set TopologicalSpace

def tuple (a : Normal) := (a.v,a.p,a.q,a.u)
instance : TopologicalSpace Normal := induced tuple inferInstance
lemma ct : Continuous tuple := continuous_induced_dom
instance : T2Space Normal := T2Space.of_injective_continuous (f := tuple)
  (by rintro ⟨a,b,c,d⟩ ⟨a',b',c',d'⟩ h; simpa [tuple] using h) ct
@[fun_prop] lemma cv : Continuous v := ct.fst
@[fun_prop] lemma cp : Continuous p := ct.snd.fst
@[fun_prop] lemma cq : Continuous q := ct.snd.snd.fst
@[fun_prop] lemma cu : Continuous u := ct.snd.snd.snd
@[fun_prop] lemma cmk {α : Type} [TopologicalSpace α] {v : α → V} {p q u : α → ℝ}
    (hv : Continuous v) (hp : Continuous p) (hq : Continuous q) (hu : Continuous u) :
    Continuous (fun t => Normal.mk (v t) (p t) (q t) (u t)) :=
  continuous_induced_rng.mpr (hv.prodMk (hp.prodMk (hq.prodMk hu)))

def value (a : Normal) (x : Pt) :=
  3*(x.j*a.p + x.k*a.q) - x.d*(a.p + a.q - a.u) - a.v.dot x.b
def price (a : Normal) (m R : ℝ) := a.p + a.q*R + a.u*m

@[fun_prop] lemma cvalue {α : Type} [TopologicalSpace α] {a : α → Normal} {x : α → Pt}
    (ha : Continuous a) (hx : Continuous x) : Continuous (fun z => (a z).value (x z)) := by
  unfold value V.dot; fun_prop

structure Supports (a : Normal) (X : Set Pt) (c : ℝ) : Prop where
  p0 : 0 ≤ a.p
  q0 : 0 ≤ a.q
  u0 : 0 ≤ a.u
  umax : a.u ≤ a.p+a.q
  lower : c/2 ≤ a.p+a.q
  upper : a.p+a.q ≤ 1
  norm : a.v.sq ≤ 4
  sup : ∀ t ∈ X, t.Edge → 0 ≤ a.value t

variable {a : Normal} {X : Set Pt} {c : ℝ} {x y : Pt}

lemma compact_supports (X : Set Pt) (c : ℝ) : IsCompact {a : Normal | a.Supports X c} := by
  have hc : IsClosed {a : Normal | a.Supports X c} := by
    have eq : {a : Normal | a.Supports X c} =
        {a : Normal | 0 ≤ a.p ∧ 0 ≤ a.q ∧ 0 ≤ a.u ∧ a.u ≤ a.p+a.q ∧
          c/2 ≤ a.p+a.q ∧ a.p+a.q ≤ 1 ∧ a.v.sq ≤ 4 ∧
          ∀ t ∈ X, t.Edge → 0 ≤ a.value t} := by
      ext a
      exact ⟨fun (h : a.Supports X c) => ⟨h.p0,h.q0,h.u0,h.umax,h.lower,h.upper,h.norm,h.sup⟩,
        fun ⟨h,i,j,k,l,m,n,o⟩ => ⟨h,i,j,k,l,m,n,o⟩⟩
    rw [eq]
    simp only [ofPred_and, ofPred_forall]
    repeat' first | apply IsClosed.inter | (apply isClosed_iInter; intro _) | apply isClosed_le
    all_goals fun_prop
  let f : (Fin 5 → ℝ) → Normal := fun w => ⟨⟨w 0,w 1⟩,w 2,w 3,w 4⟩
  have hf : Continuous f := by unfold f; fun_prop
  refine (isCompact_Icc.image hf).of_isClosed_subset hc
    (s := f '' Icc (fun _ => -2) (fun _ => 2)) ?_
  intro a ha
  obtain ⟨h,i,j,k,_,m,n,_⟩ := (show a.Supports X c from ha)
  unfold V.sq V.dot at n
  refine ⟨![a.v.x,a.v.y,a.p,a.q,a.u],⟨?_,?_⟩,rfl⟩
  all_goals intro z; fin_cases z <;> simp <;> nlinarith [sq_nonneg a.v.x,sq_nonneg a.v.y]

def den (y : Pt) := y.rad + y.ti
def atPoint (y : Pt) : Normal :=
  ⟨⟨-2*y.b.x/den y,-2*y.b.y/den y⟩,y.j/den y,y.k/den y,y.cost/den y⟩

lemma den_pos (g : y.good) (r : y.reg) : 0 < den y :=
  add_pos_of_nonneg_of_pos y.rad0 (Pt.tpos g r).1

lemma value_at (x y : Pt) :
    (atPoint y).value x = (slack x y - 3*x.i*y.i) / den y := by
  unfold value atPoint Pt.cost slack V.dot; ring

lemma at_spec (m : Model X) (_hc : 0 < c) (hc' : c ≤ 1) (hy : y ∈ X)
    (r : y.reg) (h : c*y.rad ≤ y.ti) : (atPoint y).Supports X c := by
  have g := m.good _ hy
  have hd := den_pos g r
  have sum : (atPoint y).p + (atPoint y).q = y.ti / den y := by
    simp only [atPoint, Pt.ti, add_div]
  refine ⟨div_nonneg g.2.1 hd.le,div_nonneg g.2.2.1 hd.le,
    div_nonneg (Pt.cost_pos g r).le hd.le,?_,?_,?_,?_,?_⟩
  · rw [sum]
    exact div_le_div_of_nonneg_right (Pt.cost_le g) hd.le
  · rw [sum, le_div_iff₀ hd]
    unfold den
    linarith only [h, mul_le_of_le_one_left (Pt.tpos g r).1.le hc']
  · rw [sum, div_le_iff₀ hd]
    unfold den; linarith [y.rad0]
  · have eq : (atPoint y).v.sq = 4*y.b.sq / (den y)^2 := by
      unfold atPoint V.sq V.dot; ring
    rw [eq,← y.rad_sq, div_le_iff₀ (sq_pos_of_pos hd)]
    have h' : y.rad ≤ den y := le_add_of_nonneg_right (Pt.tpos g r).1.le
    linarith only [(sq_le_sq₀ y.rad0 hd.le).mpr h']
  intro t ht et
  rw [value_at,et.i0,mul_zero,zero_mul,sub_zero]
  exact div_nonneg (m.compat _ ht _ hy) hd.le

lemma at_touch (gx : x.good) (gy : y.good) (ry : y.reg) (he : slack x y = 0) :
    (atPoint y).value x ≤ 0 := by
  rw [value_at,he]
  exact div_nonpos_of_nonpos_of_nonneg
    (sub_nonpos.mpr (mul_nonneg (mul_nonneg (by norm_num) gx.1) gy.1)) (den_pos gy ry).le

lemma at_q {r : ℝ} (hr : 0 ≤ r) (g : y.good) (ry : y.reg) (hy : y.k ≤ 2*r*y.rad) :
    (atPoint y).q ≤ 2*r := by
  apply (div_le_iff₀ (den_pos g ry)).2
  exact hy.trans (mul_le_mul_of_nonneg_left (le_add_of_nonneg_right (Pt.tpos g ry).1.le)
    (by linarith))

lemma at_dot (s : V) (x : Pt) : s.dot (atPoint x).v = -2*s.dot x.b / den x := by
  unfold V.dot atPoint; ring
lemma at_det (s : V) (x : Pt) : s.det (atPoint x).v = -2*s.det x.b / den x := by
  unfold V.det atPoint; ring

lemma value_div (e : x.Edge) (a : Normal) :
    a.value x / x.Z = a.price x.m x.R - a.v.dot x.P := by
  have hz := e.zp
  unfold value price Pt.m Pt.R Pt.P V.dot
  field_simp
  unfold Pt.Z
  ring

lemma Supports.dom (h : a.Supports X c) (hx : x ∈ X) (e : x.Edge) :
    a.v.dot x.P ≤ a.price x.m x.R :=
  sub_nonneg.mp ((value_div e a) ▸ div_nonneg (h.sup x hx e) e.zp.le :
    0 ≤ a.price x.m x.R - a.v.dot x.P)

lemma Supports.eq (h : a.Supports X c) (hx : x ∈ X) (e : x.Edge) (he : a.value x ≤ 0) :
    a.v.dot x.P = a.price x.m x.R := by
  have hz := value_div e a
  rw [le_antisymm he (h.sup _ hx e),zero_div] at hz
  linarith

end Normal
end Three
