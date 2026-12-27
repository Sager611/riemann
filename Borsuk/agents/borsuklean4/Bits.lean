import Span

/-! Case 2. A moving colour boundary in a frame of either orientation.
At the j-contact first rotate a quarter turn within the frame. -/
noncomputable section
namespace Three.Dense

abbrev Bits := Bool × Bool
abbrev Ink := Option Bits

structure Basis where
  up : Bool
  u : V
  unit : u.sq = 1

namespace Basis
def v (B : Basis) : V := if B.up then B.u.left else StepVec true B.u
def loc (B : Basis) (x : V) : V := ⟨B.u.dot x,B.v.dot x⟩
def glob (B : Basis) (x : V) : V :=
  ⟨B.u.x*x.x+B.v.x*x.y,B.u.y*x.x+B.v.y*x.y⟩

lemma dot (B : Basis) (x y : V) : (B.loc x).dot (B.loc y) = x.dot y := by
  have he := B.unit
  rw [← one_mul (x.dot y),← he]
  unfold loc v
  cases B.up <;> simp [V.sq, V.dot, V.left, StepVec] <;> ring

lemma gdot (B : Basis) (x y : V) : (B.glob x).dot (B.glob y) = x.dot y := by
  rw [← one_mul (x.dot y),← B.unit]
  unfold glob v
  cases B.up <;> simp [V.sq, V.dot, V.left, StepVec] <;> ring

lemma back (B : Basis) (x : V) : B.glob (B.loc x) = x := by
  have he := B.unit
  unfold V.sq V.dot at he
  have hx := congrArg (fun z : ℝ => z*x.x) he
  have hy := congrArg (fun z : ℝ => z*x.y) he
  unfold loc glob v
  cases B.up <;> simp only [V.dot, V.left, StepVec, ↓reduceIte, Bool.false_eq_true] <;>
    conv_rhs => rw [show x = ⟨x.x,x.y⟩ from rfl]
  all_goals apply congrArg₂ <;> linarith only [hx,hy]

lemma global_dot (B : Basis) (p x : V) : (B.glob p).dot x = p.dot (B.loc x) := by
  unfold glob loc V.dot;ring

lemma twist (B : Basis) (x : V) : B.glob x.left = neg (StepVec B.up (B.glob x)) := by
  unfold glob v
  cases B.up <;> simp [StepVec,V.left,neg] <;> ring

def side (B : Basis) (x : Pt) : V :=
  if 9/10 ≤ x.i then B.loc x.b else StepVec true (B.loc x.b)

lemma si (B : Basis) {x : Pt} (hi : I x) : B.side x = B.loc x.b :=
  ite_eq_left (show 9/10 ≤ x.i from hi)

lemma sj (B : Basis) {x : Pt} (g : x.good) (hj : J x) :
    B.side x = StepVec true (B.loc x.b) :=
  ite_eq_right (show ¬9/10 ≤ x.i from (disjoint g · hj))

lemma len (B : Basis) (x : Pt) : (B.side x).sq = x.rad^2 := by
  rw [Pt.rad_sq,← show (B.loc x.b).sq = x.b.sq from B.dot _ _]
  unfold side
  split
  · rfl
  simp [V.sq,V.dot,StepVec,add_comm]

end Basis

def sgn (x : ℝ) : Bool := decide (0 ≤ x)
def fixed (p : V) : Bool := sgn p.x
def cut (t : ℝ) (p : V) := (1-t)*p.y-t*p.x

def bit (t : ℝ) (p : V) : Bool :=
  if t = 1 then !(fixed p) else sgn (cut t p)

def Pos (a : Bool) (x : ℝ) := if a then 0 ≤ x else x ≤ 0
lemma sign_pos (z : ℝ) : Pos (sgn z) z := by
  unfold Pos sgn; split
  next h => exact of_decide_eq_true h
  next h => exact le_of_not_ge (fun e => h (decide_eq_true e))

lemma Pos.minus {a : Bool} {z : ℝ} (h : Pos a z) : Pos (!a) (-z) := by
  cases a <;> simp [Pos] at * <;> assumption

lemma Pos.prod {a : Bool} {x y : ℝ} (h : Pos a x) (g : Pos a y) : 0 ≤ x*y := by
  cases a
  · exact mul_nonneg_of_nonpos_of_nonpos h g
  exact mul_nonneg h g

lemma bit_pos (t : ℝ) (p : V) : Pos (bit t p) (cut t p) := by
  unfold bit
  split
  next h =>
    subst t
    rw [show cut 1 p = -p.x by unfold cut;ring]
    exact (sign_pos _).minus
  exact sign_pos _

def tint (B : Basis) (t : ℝ) (x : Pt) : Bits :=
  let p := B.side x
  if 9/10 ≤ x.i then (fixed p, bit t p) else (!bit t p, fixed p)

variable {x y : Pt} {t : ℝ} {B : Basis}

lemma tint_i (B : Basis) (t : ℝ) (hi : I x) :
    tint B t x = (fixed (B.side x),bit t (B.side x)) := ite_eq_left (show 9/10 ≤ x.i from hi)

lemma tint_j (B : Basis) (t : ℝ) (g : x.good) (hj : J x) :
    tint B t x = (!bit t (B.side x),fixed (B.side x)) :=
  ite_eq_right (show ¬9/10 ≤ x.i from (disjoint g · hj))

lemma init_pos (B : Basis) (x : Pt) :
    Pos (tint B 0 x).1 (B.loc x.b).x ∧ Pos (tint B 0 x).2 (B.loc x.b).y := by
  have eq (z : V) : bit 0 z = sgn z.y := by simp [cut,bit]
  unfold tint Basis.side
  split
  · simp only [eq,fixed]; exact ⟨sign_pos _,sign_pos _⟩
  simp only [eq,StepVec, ↓reduceIte, fixed]
  exact ⟨by simpa using (sign_pos (-(B.loc x.b).x)).minus,sign_pos _⟩

lemma init_safe (B : Basis) (he : tint B 0 x = tint B 0 y) : 0 ≤ x.b.dot y.b := by
  have h := init_pos B x
  rw [he] at h
  have g := init_pos B y
  rw [← B.dot]
  exact add_nonneg (h.1.prod g.1) (h.2.prod g.2)

lemma bits_safe (B : Basis) (ht : t ≤ 1) (gy : y.good) (hi : I x) (hj : J y)
    (he : tint B t x = tint B t y) : 0 ≤ x.b.dot y.b := by
  rw [tint_i B t hi,tint_j B t gy hj,Prod.mk.injEq] at he
  rcases ht.eq_or_lt with h|h
  · subst t
    simp [bit] at he
    grind
  have ha : Pos (fixed (B.side x)) (B.side x).x := sign_pos _
  have hb := bit_pos t (B.side x)
  rw [he.1] at ha
  rw [he.2] at hb
  have h₁ := ha.prod (bit_pos t (B.side y)).minus
  have h₂ := hb.prod (sign_pos (B.side y).x)
  rw [B.si hi,B.sj gy hj] at h₁ h₂
  rw [← B.dot]
  apply nonneg_of_mul_nonneg_right _ (sub_pos.mpr h)
  simp only [cut,StepVec,↓reduceIte,V.dot] at h₁ h₂ ⊢
  linarith only [h₁,h₂]

lemma state (B : Basis) (ht : t ≤ 1) (gx : x.good) (gy : y.good) (o : Opp x y)
    (hd : x.b.dot y.b < 0) : tint B t x ≠ tint B t y := by
  intro he
  rcases o with ⟨a,b⟩|⟨a,b⟩
  · exact hd.not_ge (bits_safe B ht gy a b he)
  rw [V.comm] at hd
  exact hd.not_ge (bits_safe B ht gx b a he.symm)

end Three.Dense
