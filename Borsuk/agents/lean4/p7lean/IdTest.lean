import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Data.Rat.Floor
import Mathlib.Algebra.Order.Floor.Ring

open scoped InnerProductSpace

namespace P7Red

abbrev E := EuclideanSpace ℝ (Fin 4)
def contactCell (p : Fin 5 → E) (i : Fin 5) : Set E :=
  {x | ∀ j, dist x (p i) ≤ dist x (p j) ∧ dist x (p j) ≤ 1}
def P7Cell (r₀ : ℝ) : Prop := ∀ (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ∀ i, Metric.diam (contactCell p i) < 1
def qf (M : Fin 4 → Fin 4 → ℝ) (x y : Fin 4 → ℝ) : ℝ := ∑ j, ∑ l, x j * M j l * y l
def pa : Fin 10 → Fin 5 := ![0, 0, 0, 0, 1, 1, 1, 2, 2, 3]
def pb : Fin 10 → Fin 5 := ![1, 2, 3, 4, 2, 3, 4, 3, 4, 4]
noncomputable def qv (D : ℝ) (v : Fin 11) (a b : Fin 5) : ℝ :=
  if h : v = 0 then 1 else
    if (a = pa (v.pred h) ∧ b = pb (v.pred h)) ∨ (a = pb (v.pred h) ∧ b = pa (v.pred h)) then 1 - D else 1
noncomputable def gramOf (q : Fin 5 → Fin 5 → ℝ) (j k : Fin 4) : ℝ :=
  if j = k then q 0 j.succ else (q 0 j.succ + q 0 k.succ - q j.succ k.succ) / 2
noncomputable def vertR (D : ℝ) (v : Fin 11) : Fin 4 → Fin 4 → ℝ := gramOf (qv D v)
noncomputable def Gb (M : Fin 4 → Fin 4 → ℝ) (d ν θ : Fin 4 → ℝ) : ℝ :=
  qf M (fun j => d j + ν j - 2 * θ j) (fun j => d j + ν j - 2 * θ j) / (4 * ∑ j, θ j)
    + (∑ j, (d j + ν j - 2 * θ j) * M j j) / 2 + ∑ j, θ j
def Valid (ν θ : Fin 4 → ℝ) : Prop := (∀ j, 0 ≤ ν j) ∧ (∀ j, 0 ≤ θ j) ∧ 0 < ∑ j, θ j
def DirGood (Ev : Fin 11 → Fin 4 → Fin 4 → ℝ) (d : Fin 4 → ℝ) : Prop :=
  ∃ ν₁ θ₁ ν₂ θ₂ : Fin 4 → ℝ, Valid ν₁ θ₁ ∧ Valid ν₂ θ₂ ∧ ∃ c : Fin 11 → Fin 4 → ℝ, ∀ v,
    qf (Ev v) (c v) (c v) ≤ 1 ∧ Gb (Ev v) d ν₁ θ₁ + Gb (Ev v) (fun j => -d j) ν₂ θ₂ < qf (Ev v) (c v) d

end P7Red

/-! ## Checker: generic structures (evaluated over ℚ, reasoned about over ℝ) -/

namespace P7Chk

structure V3 (α : Type) where
  x0 : α
  x1 : α
  x2 : α

structure V4 (α : Type) where
  x0 : α
  x1 : α
  x2 : α
  x3 : α

structure M4 (α : Type) where
  r0 : V4 α
  r1 : V4 α
  r2 : V4 α
  r3 : V4 α

/-- Multipliers of one leaf: (ν⁺, θ⁺) for direction d, (ν⁻, θ⁻) for -d. -/
structure Mult (α : Type) where
  nu1 : V4 α
  th1 : V4 α
  nu2 : V4 α
  th2 : V4 α

/-- Facet data: fixed coordinate k, its sign s, the three free columns of T. -/
structure Facet (α : Type) where
  k : Fin 4
  s : Bool
  c0 : V4 α
  c1 : V4 α
  c2 : V4 α

section Ops
variable {α : Type} [Field α] [LinearOrder α]

def V3.get (v : V3 α) : Fin 3 → α
  | 0 => v.x0
  | 1 => v.x1
  | 2 => v.x2
def V4.get (v : V4 α) : Fin 4 → α
  | 0 => v.x0
  | 1 => v.x1
  | 2 => v.x2
  | 3 => v.x3
def M4.row (M : M4 α) : Fin 4 → V4 α
  | 0 => M.r0
  | 1 => M.r1
  | 2 => M.r2
  | 3 => M.r3
def M4.get (M : M4 α) (j l : Fin 4) : α := (M.row j).get l
def V4.ofFn (f : Fin 4 → α) : V4 α := ⟨f 0, f 1, f 2, f 3⟩
def M4.ofFn (f : Fin 4 → Fin 4 → α) : M4 α := ⟨V4.ofFn (f 0), V4.ofFn (f 1), V4.ofFn (f 2), V4.ofFn (f 3)⟩

def V4.dot (x y : V4 α) : α := x.x0 * y.x0 + x.x1 * y.x1 + x.x2 * y.x2 + x.x3 * y.x3
def V4.sum (x : V4 α) : α := x.x0 + x.x1 + x.x2 + x.x3
def V4.add (x y : V4 α) : V4 α := ⟨x.x0 + y.x0, x.x1 + y.x1, x.x2 + y.x2, x.x3 + y.x3⟩
def V4.sub (x y : V4 α) : V4 α := ⟨x.x0 - y.x0, x.x1 - y.x1, x.x2 - y.x2, x.x3 - y.x3⟩
def V4.smul (a : α) (x : V4 α) : V4 α := ⟨a * x.x0, a * x.x1, a * x.x2, a * x.x3⟩
def V4.hmul (x y : V4 α) : V4 α := ⟨x.x0 * y.x0, x.x1 * y.x1, x.x2 * y.x2, x.x3 * y.x3⟩
def V4.abs (x : V4 α) : V4 α := ⟨|x.x0|, |x.x1|, |x.x2|, |x.x3|⟩
def V4.neg (x : V4 α) : V4 α := ⟨-x.x0, -x.x1, -x.x2, -x.x3⟩
def M4.mulV (M : M4 α) (x : V4 α) : V4 α := ⟨M.r0.dot x, M.r1.dot x, M.r2.dot x, M.r3.dot x⟩
def M4.diag (M : M4 α) : V4 α := ⟨M.r0.x0, M.r1.x1, M.r2.x2, M.r3.x3⟩
/-- Mask: 0 where ν_j ≥ rad_j (the multiplier follows d), else 1. -/
def maskV (rad ν : V4 α) : V4 α :=
  ⟨if rad.x0 ≤ ν.x0 then 0 else 1, if rad.x1 ≤ ν.x1 then 0 else 1,
   if rad.x2 ≤ ν.x2 then 0 else 1, if rad.x3 ≤ ν.x3 then 0 else 1⟩

/-- Q·x for Q = P1 E P1/(4Θ1) + P2 E P2/(4Θ2). -/
def Qmul (E : M4 α) (P1 P2 : V4 α) (Θ1 Θ2 : α) (x : V4 α) : V4 α :=
  ((P1.hmul (E.mulV (P1.hmul x))).smul (1 / (4 * Θ1))).add ((P2.hmul (E.mulV (P2.hmul x))).smul (1 / (4 * Θ2)))

def lcW1 (d0 : V4 α) (m : Mult α) : V4 α := (d0.add m.nu1).sub (m.th1.smul 2)
def lcW2 (d0 : V4 α) (m : Mult α) : V4 α := (d0.neg.add m.nu2).sub (m.th2.smul 2)
/-- Patch radius of z_j = Σ_i δ_i c_i(j), |δ_i| ≤ σ_i. -/
def lcRad (F : Facet α) (σ : V3 α) : V4 α := ((F.c0.abs.smul σ.x0).add (F.c1.abs.smul σ.x1)).add (F.c2.abs.smul σ.x2)
/-- Value of the bound at the patch centre. -/
def lcA (E : M4 α) (d0 : V4 α) (m : Mult α) (n : α) : α :=
  (lcW1 d0 m).dot (E.mulV (lcW1 d0 m)) / (4 * m.th1.sum) + (lcW1 d0 m).dot E.diag / 2 + m.th1.sum +
  ((lcW2 d0 m).dot (E.mulV (lcW2 d0 m)) / (4 * m.th2.sum) + (lcW2 d0 m).dot E.diag / 2 + m.th2.sum) -
  d0.dot (E.mulV d0) / n
/-- Gradient in z. -/
def lcG (E : M4 α) (F : Facet α) (σ : V3 α) (d0 : V4 α) (m : Mult α) (n : α) : V4 α :=
  (((maskV (lcRad F σ) m.nu1).hmul (((E.mulV (lcW1 d0 m)).smul (1 / (2 * m.th1.sum))).add (E.diag.smul (1 / 2)))).sub
    ((maskV (lcRad F σ) m.nu2).hmul (((E.mulV (lcW2 d0 m)).smul (1 / (2 * m.th2.sum))).add (E.diag.smul (1 / 2))))).sub
    ((E.mulV d0).smul (1 / n))
/-- Hessian in z applied to x. -/
def lcQ (E : M4 α) (F : Facet α) (σ : V3 α) (m : Mult α) (x : V4 α) : V4 α :=
  Qmul E (maskV (lcRad F σ) m.nu1) (maskV (lcRad F σ) m.nu2) m.th1.sum m.th2.sum x

/-- The leaf bound at one vertex Gram matrix E: A + lin + quad (d0 = T·centre, σ = half-widths, n ≥ ‖d0‖_E). -/
def leafCore (E : M4 α) (F : Facet α) (d0 : V4 α) (σ : V3 α) (m : Mult α) (n : α) : α :=
  let g := lcG E F σ d0 m n
  let q0 := lcQ E F σ m F.c0
  let q1 := lcQ E F σ m F.c1
  let q2 := lcQ E F σ m F.c2
  lcA E d0 m n + (σ.x0 * |F.c0.dot g| + σ.x1 * |F.c1.dot g| + σ.x2 * |F.c2.dot g|) +
    (σ.x0 * σ.x0 * |F.c0.dot q0| + σ.x0 * σ.x1 * |F.c0.dot q1| + σ.x0 * σ.x2 * |F.c0.dot q2| +
      (σ.x1 * σ.x0 * |F.c1.dot q0| + σ.x1 * σ.x1 * |F.c1.dot q1| + σ.x1 * σ.x2 * |F.c1.dot q2|) +
      (σ.x2 * σ.x0 * |F.c2.dot q0| + σ.x2 * σ.x1 * |F.c2.dot q1| + σ.x2 * σ.x2 * |F.c2.dot q2|))

def V4.nonneg (x : V4 α) : Prop := 0 ≤ x.x0 ∧ 0 ≤ x.x1 ∧ 0 ≤ x.x2 ∧ 0 ≤ x.x3

instance (x : V4 α) : Decidable x.nonneg := by unfold V4.nonneg; infer_instance

/-- T = I - J/7 as a map. -/
def Tmul (x : V4 α) : V4 α :=
  let s := (-1 / 7) * x.sum
  ⟨x.x0 + s, x.x1 + s, x.x2 + s, x.x3 + s⟩

def sgn (s : Bool) : α := if s then 1 else -1

/-- Full 4-vector from the free coordinates c and v_k = x. -/
def V4.ins (k : Fin 4) (x : α) (c : V3 α) : V4 α :=
  match k with
  | 0 => ⟨x, c.x0, c.x1, c.x2⟩
  | 1 => ⟨c.x0, x, c.x1, c.x2⟩
  | 2 => ⟨c.x0, c.x1, x, c.x2⟩
  | 3 => ⟨c.x0, c.x1, c.x2, x⟩

def cL (ax : Fin 3) (c σ : V3 α) : V3 α :=
  match ax with
  | 0 => ⟨c.x0 - σ.x0 / 2, c.x1, c.x2⟩
  | 1 => ⟨c.x0, c.x1 - σ.x1 / 2, c.x2⟩
  | 2 => ⟨c.x0, c.x1, c.x2 - σ.x2 / 2⟩
def cR (ax : Fin 3) (c σ : V3 α) : V3 α :=
  match ax with
  | 0 => ⟨c.x0 + σ.x0 / 2, c.x1, c.x2⟩
  | 1 => ⟨c.x0, c.x1 + σ.x1 / 2, c.x2⟩
  | 2 => ⟨c.x0, c.x1, c.x2 + σ.x2 / 2⟩
def sH (ax : Fin 3) (σ : V3 α) : V3 α :=
  match ax with
  | 0 => ⟨σ.x0 / 2, σ.x1, σ.x2⟩
  | 1 => ⟨σ.x0, σ.x1 / 2, σ.x2⟩
  | 2 => ⟨σ.x0, σ.x1, σ.x2 / 2⟩

/-- Column j of T = I - J/7. -/
def Tcol (j : Fin 4) : V4 α := V4.ofFn (fun i => if i = j then 6 / 7 else -1 / 7)

def mkFacet (k : Fin 4) (s : Bool) : Facet α := ⟨k, s, Tcol (k.succAbove 0), Tcol (k.succAbove 1), Tcol (k.succAbove 2)⟩

end Ops

/-- Certificate tree (binary splits). -/
inductive CTree where
  | leaf (m : Mult ℚ)
  | node (ax : Fin 3) (l r : CTree)

/-- Vertex Gram matrices over ℚ: same case structure as P7Red.qv / gramOf. -/
def qvQ (D : ℚ) (v : Fin 11) (a b : Fin 5) : ℚ :=
  if h : v = 0 then 1 else
    if (a = P7Red.pa (v.pred h) ∧ b = P7Red.pb (v.pred h)) ∨ (a = P7Red.pb (v.pred h) ∧ b = P7Red.pa (v.pred h))
    then 1 - D else 1
def gramQ (q : Fin 5 → Fin 5 → ℚ) (j k : Fin 4) : ℚ :=
  if j = k then q 0 j.succ else (q 0 j.succ + q 0 k.succ - q j.succ k.succ) / 2
def vertQ (D : ℚ) (v : Fin 11) : Fin 4 → Fin 4 → ℚ := gramQ (qvQ D v)

def p30 : ℚ := 2 ^ 30
def p60 : ℚ := 4 ^ 30
/-- Rational upper bound of √N for N ≥ 0. -/
def sqrtUp (N : ℚ) : ℚ := ((Nat.sqrt (⌈N * p60⌉).toNat + 1 : ℕ) : ℚ) / p30

def leafVal (E : M4 ℚ) (F : Facet ℚ) (d0 : V4 ℚ) (σ : V3 ℚ) (m : Mult ℚ) : ℚ :=
  leafCore E F d0 σ m (sqrtUp (d0.dot (E.mulV d0)))

def leafOK (Vs : Array (M4 ℚ)) (η : ℚ) (F : Facet ℚ) (c σ : V3 ℚ) (m : Mult ℚ) : Bool :=
  let d0 := Tmul (V4.ins F.k (sgn F.s) c)
  decide m.nu1.nonneg && decide m.th1.nonneg && decide m.nu2.nonneg && decide m.th2.nonneg &&
  decide (0 < m.th1.sum) && decide (0 < m.th2.sum) && Vs.all (fun E => decide (leafVal E F d0 σ m ≤ -η))

def treeOK (Vs : Array (M4 ℚ)) (η : ℚ) (F : Facet ℚ) : V3 ℚ → V3 ℚ → CTree → Bool
  | c, σ, .leaf m => leafOK Vs η F c σ m
  | c, σ, .node ax l r => treeOK Vs η F (cL ax c σ) (sH ax σ) l && treeOK Vs η F (cR ax c σ) (sH ax σ) r

def facetK (f : Fin 8) : Fin 4 := ⟨f.val / 2, by omega⟩
def facetS (f : Fin 8) : Bool := f.val % 2 == 0

def vertArr (D : ℚ) : Array (M4 ℚ) := Array.ofFn (fun v : Fin 11 => M4.ofFn (vertQ D v))

def certOK (D η : ℚ) (ts : Fin 8 → CTree) : Bool :=
  let Vs := vertArr D
  (List.finRange 8).all fun f => treeOK Vs η (mkFacet (facetK f) (facetS f)) ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (ts f)

/-! ## Parser: "N ax" | "L" + 16 integers (numerators over 2^24); facets 0..7 in preorder -/

def toQ (t : String) : ℚ := ((t.toInt?.getD 0 : ℤ) : ℚ) / 2 ^ 24

def parseTree : ℕ → List String → Option (CTree × List String)
  | 0, _ => none
  | fuel + 1, "N" :: ax :: rest => do
      let a ← ax.toNat?
      let (l, r1) ← parseTree fuel rest
      let (r, r2) ← parseTree fuel r1
      if h : a < 3 then pure (.node ⟨a, h⟩ l r, r2) else none
  | _ + 1, "L" :: rest =>
      match rest with
      | a0 :: a1 :: a2 :: a3 :: b0 :: b1 :: b2 :: b3 :: c0 :: c1 :: c2 :: c3 :: e0 :: e1 :: e2 :: e3 :: rest' =>
        some (.leaf ⟨⟨toQ a0, toQ a1, toQ a2, toQ a3⟩, ⟨toQ b0, toQ b1, toQ b2, toQ b3⟩,
          ⟨toQ c0, toQ c1, toQ c2, toQ c3⟩, ⟨toQ e0, toQ e1, toQ e2, toQ e3⟩⟩, rest')
      | _ => none
  | _ + 1, _ => none

def parseFacets : ℕ → List String → Option (List CTree)
  | 0, _ => some []
  | n + 1, ts => do
      let (t, rest) ← parseTree ts.length ts
      let more ← parseFacets n rest
      pure (t :: more)

def leafDummy : CTree := .leaf ⟨⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩

def certTreesL (data : String) : List CTree :=
  (parseFacets 8 ((data.splitOn " ").filter (· ≠ ""))).getD []

def certTrees (data : String) (f : Fin 8) : CTree := (certTreesL data).getD f.val leafDummy

end P7Chk

/-! ## Identity test -/
namespace P7Chk
open P7Red

set_option maxRecDepth 200000 in
set_option maxHeartbeats 0 in
theorem key_identity (E : M4 ℝ) (hE : ∀ j l, E.get j l = E.get l j) (F : Facet ℝ) (σ : V3 ℝ)
    (d0 : V4 ℝ) (m : Mult ℝ) (n : ℝ) (δ : Fin 3 → ℝ) :
    let z : Fin 4 → ℝ := fun j => δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j
    let P1 := maskV (lcRad F σ) m.nu1
    let P2 := maskV (lcRad F σ) m.nu2
    Gb E.get (fun j => d0.get j + z j) (fun j => m.nu1.get j - (1 - P1.get j) * z j) m.th1.get +
      Gb E.get (fun j => -(d0.get j + z j)) (fun j => m.nu2.get j + (1 - P2.get j) * z j) m.th2.get -
      qf E.get (fun j => d0.get j / n) (fun j => d0.get j + z j)
    = lcA E d0 m n + (δ 0 * F.c0.dot (lcG E F σ d0 m n) + δ 1 * F.c1.dot (lcG E F σ d0 m n) +
        δ 2 * F.c2.dot (lcG E F σ d0 m n)) +
      (δ 0 * δ 0 * F.c0.dot (lcQ E F σ m F.c0) + δ 0 * δ 1 * F.c0.dot (lcQ E F σ m F.c1) +
        δ 0 * δ 2 * F.c0.dot (lcQ E F σ m F.c2) +
       (δ 1 * δ 0 * F.c1.dot (lcQ E F σ m F.c0) + δ 1 * δ 1 * F.c1.dot (lcQ E F σ m F.c1) +
        δ 1 * δ 2 * F.c1.dot (lcQ E F σ m F.c2)) +
       (δ 2 * δ 0 * F.c2.dot (lcQ E F σ m F.c0) + δ 2 * δ 1 * F.c2.dot (lcQ E F σ m F.c1) +
        δ 2 * δ 2 * F.c2.dot (lcQ E F σ m F.c2))) := by
  intro z P1 P2
  have h10 := hE 1 0
  have h20 := hE 2 0
  have h30 := hE 3 0
  have h21 := hE 2 1
  have h31 := hE 3 1
  have h32 := hE 3 2
  simp only [M4.get, M4.row, V4.get] at h10 h20 h30 h21 h31 h32
  simp only [lcA, lcG, lcQ, Qmul, lcW1, lcW2, Gb, qf, z, Fin.sum_univ_four, M4.get, M4.row, V4.get, V4.dot,
    V4.sum, V4.add, V4.sub, V4.smul, V4.hmul, V4.neg, M4.mulV, M4.diag]
  rw [h10, h20, h30, h21, h31, h32]
  generalize m.th1.x0 + m.th1.x1 + m.th1.x2 + m.th1.x3 = S1
  generalize m.th2.x0 + m.th2.x1 + m.th2.x2 + m.th2.x3 = S2
  ring

end P7Chk
