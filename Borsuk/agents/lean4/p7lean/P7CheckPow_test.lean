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

noncomputable def defect (q : Fin 5 → Fin 5 → ℝ) (a : Fin 5) : ℝ := ∑ b, if b = a then 0 else 1 - q a b
noncomputable def cvec (β D : ℝ) (v : Fin 11) (j : Fin 4) : ℝ :=
  β * (defect (qv D v) j.succ - defect (qv D v) 0) / 2
noncomputable def GbP (M : Fin 4 → Fin 4 → ℝ) (c : Fin 4 → ℝ) (d ν θ : Fin 4 → ℝ) (t : ℝ) : ℝ :=
  qf M (fun j => d j + ν j - 2 * θ j) (fun j => d j + ν j - 2 * θ j) / (4 * ((∑ j, θ j) + t))
    + (∑ j, (d j + ν j - 2 * θ j) * M j j) / 2 - (∑ j, ν j * c j) + ((∑ j, θ j) + t)
def ValidP (ν θ : Fin 4 → ℝ) (t : ℝ) : Prop := (∀ j, 0 ≤ ν j) ∧ (∀ j, 0 ≤ θ j) ∧ 0 ≤ t ∧ 0 < (∑ j, θ j) + t
def DirGoodP (β D : ℝ) (d : Fin 4 → ℝ) : Prop :=
  ∃ (ν₁ θ₁ ν₂ θ₂ : Fin 4 → ℝ) (t₁ t₂ : ℝ), ValidP ν₁ θ₁ t₁ ∧ ValidP ν₂ θ₂ t₂ ∧ ∃ c : Fin 11 → Fin 4 → ℝ, ∀ v,
    qf (vertR D v) (c v) (c v) ≤ 1 ∧
    GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁ + GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂ <
      qf (vertR D v) (c v) d
noncomputable def Dp (p : Fin 5 → E) (a : Fin 5) : ℝ := ∑ b, if b = a then 0 else 1 - dist (p a) (p b) ^ 2
def powerCell (β : ℝ) (p : Fin 5 → E) (i : Fin 5) : Set E :=
  {x | ∀ j, dist x (p i) ^ 2 - β * Dp p i ≤ dist x (p j) ^ 2 - β * Dp p j ∧ dist x (p j) ≤ 1}
def P7Pow (r₀ β : ℝ) : Prop := ∀ (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ∀ i, Metric.diam (powerCell β p i) < 1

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

/-! ## Power-cell checker (Interface v2): per-vertex offsets c_v, extra multipliers t for ‖x − p₀‖ ≤ 1 -/

namespace P7Chk

/-- Multipliers of one leaf: (ν⁺, θ⁺, t⁺) for direction d, (ν⁻, θ⁻, t⁻) for -d. -/
structure MultP (α : Type) where
  nu1 : V4 α
  th1 : V4 α
  t1 : α
  nu2 : V4 α
  th2 : V4 α
  t2 : α

section OpsP
variable {α : Type} [Field α] [LinearOrder α]

def MultP.T1 (m : MultP α) : α := m.th1.sum + m.t1
def MultP.T2 (m : MultP α) : α := m.th2.sum + m.t2
def lpW1 (d0 : V4 α) (m : MultP α) : V4 α := (d0.add m.nu1).sub (m.th1.smul 2)
def lpW2 (d0 : V4 α) (m : MultP α) : V4 α := (d0.neg.add m.nu2).sub (m.th2.smul 2)
/-- Value of the bound at the patch centre (vertex Gram matrix E, offsets cv). -/
def lpA (E : M4 α) (cv d0 : V4 α) (m : MultP α) (n : α) : α :=
  (lpW1 d0 m).dot (E.mulV (lpW1 d0 m)) / (4 * m.T1) + (lpW1 d0 m).dot E.diag / 2 - m.nu1.dot cv + m.T1 +
  ((lpW2 d0 m).dot (E.mulV (lpW2 d0 m)) / (4 * m.T2) + (lpW2 d0 m).dot E.diag / 2 - m.nu2.dot cv + m.T2) -
  d0.dot (E.mulV d0) / n
/-- Gradient in z. -/
def lpG (E : M4 α) (cv : V4 α) (F : Facet α) (σ : V3 α) (d0 : V4 α) (m : MultP α) (n : α) : V4 α :=
  ((((maskV (lcRad F σ) m.nu1).hmul (((E.mulV (lpW1 d0 m)).smul (1 / (2 * m.T1))).add (E.diag.smul (1 / 2)))).sub
    ((maskV (lcRad F σ) m.nu2).hmul (((E.mulV (lpW2 d0 m)).smul (1 / (2 * m.T2))).add (E.diag.smul (1 / 2))))).sub
    ((E.mulV d0).smul (1 / n))).add (((maskV (lcRad F σ) m.nu2).sub (maskV (lcRad F σ) m.nu1)).hmul cv)
/-- Hessian in z applied to x. -/
def lpQ (E : M4 α) (F : Facet α) (σ : V3 α) (m : MultP α) (x : V4 α) : V4 α :=
  Qmul E (maskV (lcRad F σ) m.nu1) (maskV (lcRad F σ) m.nu2) m.T1 m.T2 x

/-- The leaf bound at one vertex (E, cv): A + lin + quad. -/
def leafCoreP (E : M4 α) (cv : V4 α) (F : Facet α) (d0 : V4 α) (σ : V3 α) (m : MultP α) (n : α) : α :=
  let g := lpG E cv F σ d0 m n
  let q0 := lpQ E F σ m F.c0
  let q1 := lpQ E F σ m F.c1
  let q2 := lpQ E F σ m F.c2
  lpA E cv d0 m n + (σ.x0 * |F.c0.dot g| + σ.x1 * |F.c1.dot g| + σ.x2 * |F.c2.dot g|) +
    (σ.x0 * σ.x0 * |F.c0.dot q0| + σ.x0 * σ.x1 * |F.c0.dot q1| + σ.x0 * σ.x2 * |F.c0.dot q2| +
      (σ.x1 * σ.x0 * |F.c1.dot q0| + σ.x1 * σ.x1 * |F.c1.dot q1| + σ.x1 * σ.x2 * |F.c1.dot q2|) +
      (σ.x2 * σ.x0 * |F.c2.dot q0| + σ.x2 * σ.x1 * |F.c2.dot q1| + σ.x2 * σ.x2 * |F.c2.dot q2|))

end OpsP

/-- Certificate tree (binary splits), power-cell leaves. -/
inductive CTreeP where
  | leaf (m : MultP ℚ)
  | node (ax : Fin 3) (l r : CTreeP)

def defectQ (q : Fin 5 → Fin 5 → ℚ) (a : Fin 5) : ℚ := ∑ b, if b = a then 0 else 1 - q a b
def cvecQ (β D : ℚ) (v : Fin 11) (j : Fin 4) : ℚ := β * (defectQ (qvQ D v) j.succ - defectQ (qvQ D v) 0) / 2

def leafValP (E : M4 ℚ) (cv : V4 ℚ) (F : Facet ℚ) (d0 : V4 ℚ) (σ : V3 ℚ) (m : MultP ℚ) : ℚ :=
  leafCoreP E cv F d0 σ m (sqrtUp (d0.dot (E.mulV d0)))

def leafOKP (Vs : Array (M4 ℚ × V4 ℚ)) (η : ℚ) (F : Facet ℚ) (c σ : V3 ℚ) (m : MultP ℚ) : Bool :=
  let d0 := Tmul (V4.ins F.k (sgn F.s) c)
  decide m.nu1.nonneg && decide m.th1.nonneg && decide m.nu2.nonneg && decide m.th2.nonneg &&
  decide (0 ≤ m.t1) && decide (0 ≤ m.t2) && decide (0 < m.T1) && decide (0 < m.T2) &&
  Vs.all (fun Ec => decide (leafValP Ec.1 Ec.2 F d0 σ m ≤ -η))

def treeOKP (Vs : Array (M4 ℚ × V4 ℚ)) (η : ℚ) (F : Facet ℚ) : V3 ℚ → V3 ℚ → CTreeP → Bool
  | c, σ, .leaf m => leafOKP Vs η F c σ m
  | c, σ, .node ax l r => treeOKP Vs η F (cL ax c σ) (sH ax σ) l && treeOKP Vs η F (cR ax c σ) (sH ax σ) r

def vertArrP (β D : ℚ) : Array (M4 ℚ × V4 ℚ) :=
  Array.ofFn (fun v : Fin 11 => (M4.ofFn (vertQ D v), V4.ofFn (cvecQ β D v)))

def certOKP (β D η : ℚ) (ts : Fin 8 → CTreeP) : Bool :=
  let Vs := vertArrP β D
  (List.finRange 8).all fun f => treeOKP Vs η (mkFacet (facetK f) (facetS f)) ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (ts f)

/-! ## Parser: "N ax" | "L" + 18 integers (ν⁺ θ⁺ t⁺ ν⁻ θ⁻ t⁻, numerators over 2^24); facets 0..7 in preorder -/

def parseTreeP : ℕ → List String → Option (CTreeP × List String)
  | 0, _ => none
  | fuel + 1, "N" :: ax :: rest => do
      let a ← ax.toNat?
      let (l, r1) ← parseTreeP fuel rest
      let (r, r2) ← parseTreeP fuel r1
      if h : a < 3 then pure (.node ⟨a, h⟩ l r, r2) else none
  | _ + 1, "L" :: rest =>
      match rest with
      | a0 :: a1 :: a2 :: a3 :: b0 :: b1 :: b2 :: b3 :: s1 :: c0 :: c1 :: c2 :: c3 :: e0 :: e1 :: e2 :: e3 :: s2 ::
          rest' =>
        some (.leaf ⟨⟨toQ a0, toQ a1, toQ a2, toQ a3⟩, ⟨toQ b0, toQ b1, toQ b2, toQ b3⟩, toQ s1,
          ⟨toQ c0, toQ c1, toQ c2, toQ c3⟩, ⟨toQ e0, toQ e1, toQ e2, toQ e3⟩, toQ s2⟩, rest')
      | _ => none
  | _ + 1, _ => none

def parseFacetsP : ℕ → List String → Option (List CTreeP)
  | 0, _ => some []
  | n + 1, ts => do
      let (t, rest) ← parseTreeP ts.length ts
      let more ← parseFacetsP n rest
      pure (t :: more)

def leafDummyP : CTreeP := .leaf ⟨⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, 0, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, 0⟩

def certTreesPL (data : String) : List CTreeP :=
  (parseFacetsP 8 ((data.splitOn " ").filter (· ≠ ""))).getD []

def certTreesP (data : String) (f : Fin 8) : CTreeP := (certTreesPL data).getD f.val leafDummyP

end P7Chk

/-! ## Soundness: checker success ⇒ DirGood on the cube surface -/

namespace P7Chk
open P7Red

/-! ### Casts ℚ → ℝ -/

noncomputable def V3.cast (v : V3 ℚ) : V3 ℝ := ⟨v.x0, v.x1, v.x2⟩
noncomputable def V4.cast (v : V4 ℚ) : V4 ℝ := ⟨v.x0, v.x1, v.x2, v.x3⟩
noncomputable def M4.cast (M : M4 ℚ) : M4 ℝ := ⟨M.r0.cast, M.r1.cast, M.r2.cast, M.r3.cast⟩
noncomputable def Mult.cast (m : Mult ℚ) : Mult ℝ := ⟨m.nu1.cast, m.th1.cast, m.nu2.cast, m.th2.cast⟩
noncomputable def Facet.cast (F : Facet ℚ) : Facet ℝ := ⟨F.k, F.s, F.c0.cast, F.c1.cast, F.c2.cast⟩

@[simp] theorem Mult.cast_nu1 (m : Mult ℚ) : m.cast.nu1 = m.nu1.cast := rfl
@[simp] theorem Mult.cast_th1 (m : Mult ℚ) : m.cast.th1 = m.th1.cast := rfl
@[simp] theorem Mult.cast_nu2 (m : Mult ℚ) : m.cast.nu2 = m.nu2.cast := rfl
@[simp] theorem Mult.cast_th2 (m : Mult ℚ) : m.cast.th2 = m.th2.cast := rfl
@[simp] theorem Facet.cast_c0 (F : Facet ℚ) : F.cast.c0 = F.c0.cast := rfl
@[simp] theorem Facet.cast_c1 (F : Facet ℚ) : F.cast.c1 = F.c1.cast := rfl
@[simp] theorem Facet.cast_c2 (F : Facet ℚ) : F.cast.c2 = F.c2.cast := rfl
@[simp] theorem Facet.cast_k (F : Facet ℚ) : F.cast.k = F.k := rfl
@[simp] theorem Facet.cast_s (F : Facet ℚ) : F.cast.s = F.s := rfl
@[simp] theorem V3.cast_x0 (v : V3 ℚ) : v.cast.x0 = (v.x0 : ℝ) := rfl
@[simp] theorem V3.cast_x1 (v : V3 ℚ) : v.cast.x1 = (v.x1 : ℝ) := rfl
@[simp] theorem V3.cast_x2 (v : V3 ℚ) : v.cast.x2 = (v.x2 : ℝ) := rfl

theorem cast_mask1 (a b : ℚ) : (((if a ≤ b then 0 else 1 : ℚ)) : ℝ) = if (a : ℝ) ≤ (b : ℝ) then 0 else 1 := by
  by_cases h : a ≤ b
  · have h' : (a : ℝ) ≤ (b : ℝ) := by exact_mod_cast h
    simp [h, h']
  · have h' : ¬ (a : ℝ) ≤ (b : ℝ) := by exact_mod_cast h
    simp [h, h']

theorem V4.cast_dot (x y : V4 ℚ) : ((x.dot y : ℚ) : ℝ) = x.cast.dot y.cast := by
  simp [V4.dot, V4.cast]
theorem V4.cast_sum (x : V4 ℚ) : ((x.sum : ℚ) : ℝ) = x.cast.sum := by
  simp [V4.sum, V4.cast]
theorem V4.cast_add (x y : V4 ℚ) : (x.add y).cast = x.cast.add y.cast := by
  simp [V4.add, V4.cast]
theorem V4.cast_sub (x y : V4 ℚ) : (x.sub y).cast = x.cast.sub y.cast := by
  simp [V4.sub, V4.cast]
theorem V4.cast_smul (a : ℚ) (x : V4 ℚ) : (x.smul a).cast = x.cast.smul (a : ℝ) := by
  simp [V4.smul, V4.cast]
theorem V4.cast_hmul (x y : V4 ℚ) : (x.hmul y).cast = x.cast.hmul y.cast := by
  simp [V4.hmul, V4.cast]
theorem V4.cast_abs (x : V4 ℚ) : x.abs.cast = x.cast.abs := by
  simp [V4.abs, V4.cast]
theorem V4.cast_neg (x : V4 ℚ) : x.neg.cast = x.cast.neg := by
  simp [V4.neg, V4.cast]
theorem M4.cast_mulV (M : M4 ℚ) (x : V4 ℚ) : (M.mulV x).cast = M.cast.mulV x.cast := by
  simp [M4.mulV, M4.cast, V4.cast, V4.dot]
theorem M4.cast_diag (M : M4 ℚ) : M.diag.cast = M.cast.diag := by
  simp [M4.diag, M4.cast, V4.cast]
theorem maskV_cast (rad ν : V4 ℚ) : (maskV rad ν).cast = maskV rad.cast ν.cast := by
  simp only [maskV, V4.cast, V4.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> split_ifs <;> simp_all [Rat.cast_le] <;> linarith

theorem Qmul_cast (E : M4 ℚ) (P1 P2 : V4 ℚ) (Θ1 Θ2 : ℚ) (x : V4 ℚ) :
    (Qmul E P1 P2 Θ1 Θ2 x).cast = Qmul E.cast P1.cast P2.cast (Θ1 : ℝ) (Θ2 : ℝ) x.cast := by
  simp only [Qmul, V4.cast_add, V4.cast_smul, V4.cast_hmul, M4.cast_mulV]
  push_cast; rfl
theorem lcW1_cast (d0 : V4 ℚ) (m : Mult ℚ) : (lcW1 d0 m).cast = lcW1 d0.cast m.cast := by
  simp only [lcW1, V4.cast_sub, V4.cast_add, V4.cast_smul]; push_cast; rfl
theorem lcW2_cast (d0 : V4 ℚ) (m : Mult ℚ) : (lcW2 d0 m).cast = lcW2 d0.cast m.cast := by
  simp only [lcW2, V4.cast_sub, V4.cast_add, V4.cast_smul, V4.cast_neg]; push_cast; rfl
theorem lcRad_cast (F : Facet ℚ) (σ : V3 ℚ) : (lcRad F σ).cast = lcRad F.cast σ.cast := by
  simp only [lcRad, V4.cast_add, V4.cast_smul, V4.cast_abs]; rfl
theorem lcA_cast (E : M4 ℚ) (d0 : V4 ℚ) (m : Mult ℚ) (n : ℚ) :
    ((lcA E d0 m n : ℚ) : ℝ) = lcA E.cast d0.cast m.cast (n : ℝ) := by
  simp only [lcA]; push_cast
  simp only [V4.cast_dot, V4.cast_sum, M4.cast_mulV, M4.cast_diag, lcW1_cast, lcW2_cast, Mult.cast_th1,
    Mult.cast_th2]
theorem lcG_cast (E : M4 ℚ) (F : Facet ℚ) (σ : V3 ℚ) (d0 : V4 ℚ) (m : Mult ℚ) (n : ℚ) :
    (lcG E F σ d0 m n).cast = lcG E.cast F.cast σ.cast d0.cast m.cast (n : ℝ) := by
  simp only [lcG, V4.cast_sub, V4.cast_hmul, V4.cast_add, V4.cast_smul, M4.cast_mulV, M4.cast_diag,
    maskV_cast, lcRad_cast, lcW1_cast, lcW2_cast]
  push_cast
  simp only [V4.cast_sum, Mult.cast_nu1, Mult.cast_nu2, Mult.cast_th1, Mult.cast_th2]
theorem lcQ_cast (E : M4 ℚ) (F : Facet ℚ) (σ : V3 ℚ) (m : Mult ℚ) (x : V4 ℚ) :
    (lcQ E F σ m x).cast = lcQ E.cast F.cast σ.cast m.cast x.cast := by
  simp only [lcQ, Qmul_cast, maskV_cast, lcRad_cast, V4.cast_sum, Mult.cast_nu1, Mult.cast_nu2, Mult.cast_th1,
    Mult.cast_th2]
theorem leafCore_cast (E : M4 ℚ) (F : Facet ℚ) (d0 : V4 ℚ) (σ : V3 ℚ) (m : Mult ℚ) (n : ℚ) :
    ((leafCore E F d0 σ m n : ℚ) : ℝ) = leafCore E.cast F.cast d0.cast σ.cast m.cast (n : ℝ) := by
  simp only [leafCore]; push_cast
  simp only [V4.cast_dot, lcA_cast, lcG_cast, lcQ_cast, Facet.cast_c0, Facet.cast_c1, Facet.cast_c2, V3.cast_x0,
    V3.cast_x1, V3.cast_x2]

/-! ### sqrtUp -/

theorem sqrtUp_pos (N : ℚ) : 0 < sqrtUp N := by
  unfold sqrtUp p30; positivity

theorem le_sqrtUp_sq (N : ℚ) : N ≤ sqrtUp N ^ 2 := by
  unfold sqrtUp p30 p60
  have h1 : N * 4 ^ 30 ≤ ((⌈N * 4 ^ 30⌉.toNat : ℕ) : ℚ) := by
    calc N * 4 ^ 30 ≤ (⌈N * 4 ^ 30⌉ : ℚ) := Int.le_ceil _
      _ ≤ (((⌈N * 4 ^ 30⌉.toNat : ℕ) : ℤ) : ℚ) := by exact_mod_cast Int.self_le_toNat _
      _ = ((⌈N * 4 ^ 30⌉.toNat : ℕ) : ℚ) := by push_cast; rfl
  set M := ⌈N * 4 ^ 30⌉.toNat
  have h2 : M < (Nat.sqrt M + 1) * (Nat.sqrt M + 1) := Nat.lt_succ_sqrt M
  have h3 : (M : ℚ) ≤ ((Nat.sqrt M + 1 : ℕ) : ℚ) * ((Nat.sqrt M + 1 : ℕ) : ℚ) := by exact_mod_cast h2.le
  rw [div_pow, le_div_iff₀ (by positivity)]
  nlinarith

/-! ### Vertex matrices -/

theorem qvQ_symm (D : ℚ) (v : Fin 11) (a b : Fin 5) : qvQ D v a b = qvQ D v b a := by
  unfold qvQ
  split_ifs <;> first | rfl | (exfalso; tauto)

theorem vertQ_symm (D : ℚ) (v : Fin 11) (j l : Fin 4) : vertQ D v j l = vertQ D v l j := by
  unfold vertQ gramQ
  by_cases h : j = l
  · subst h; rfl
  · rw [if_neg h, if_neg (Ne.symm h), qvQ_symm D v j.succ l.succ]; ring

theorem vertR_cast (D : ℚ) (v : Fin 11) (j l : Fin 4) :
    vertR (D : ℝ) v j l = ((vertQ D v j l : ℚ) : ℝ) := by
  simp only [vertR, vertQ, gramOf, gramQ, qv, qvQ]
  split_ifs <;> push_cast <;> ring

theorem ofFn_cast_get (f : Fin 4 → Fin 4 → ℚ) (j l : Fin 4) : (M4.ofFn f).cast.get j l = (f j l : ℝ) := by
  fin_cases j <;> fin_cases l <;> rfl

/-! ### The real leaf lemma -/

theorem zrad (δ0 δ1 δ2 s0 s1 s2 a b c : ℝ) (h0 : |δ0| ≤ s0) (h1 : |δ1| ≤ s1) (h2 : |δ2| ≤ s2) :
    |δ0 * a + δ1 * b + δ2 * c| ≤ s0 * |a| + s1 * |b| + s2 * |c| := by
  calc |δ0 * a + δ1 * b + δ2 * c| ≤ |δ0 * a + δ1 * b| + |δ2 * c| := abs_add_le _ _
    _ ≤ |δ0 * a| + |δ1 * b| + |δ2 * c| := by gcongr; exact abs_add_le _ _
    _ = |δ0| * |a| + |δ1| * |b| + |δ2| * |c| := by rw [abs_mul, abs_mul, abs_mul]
    _ ≤ s0 * |a| + s1 * |b| + s2 * |c| := by gcongr

theorem nu_minus_ok (r ν zj : ℝ) (hν : 0 ≤ ν) (hz : |zj| ≤ r) : 0 ≤ ν - (1 - (if r ≤ ν then 0 else 1)) * zj := by
  split_ifs with h
  · have := le_abs_self zj
    linarith
  · simpa using hν

theorem nu_plus_ok (r ν zj : ℝ) (hν : 0 ≤ ν) (hz : |zj| ≤ r) : 0 ≤ ν + (1 - (if r ≤ ν then 0 else 1)) * zj := by
  split_ifs with h
  · have := neg_abs_le zj
    linarith
  · simpa using hν

set_option maxRecDepth 200000 in
set_option maxHeartbeats 0 in
theorem key_identity (E : M4 ℝ) (hE : ∀ j l, E.get j l = E.get l j) (F : Facet ℝ) (σ : V3 ℝ)
    (d0 : V4 ℝ) (m : Mult ℝ) (n : ℝ) (δ : Fin 3 → ℝ) :
    Gb E.get (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j))
        (fun j => m.nu1.get j - (1 - (maskV (lcRad F σ) m.nu1).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th1.get +
      Gb E.get (fun j => -(d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)))
        (fun j => m.nu2.get j + (1 - (maskV (lcRad F σ) m.nu2).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th2.get -
      qf E.get (fun j => d0.get j / n) (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j))
    = lcA E d0 m n + (δ 0 * F.c0.dot (lcG E F σ d0 m n) + δ 1 * F.c1.dot (lcG E F σ d0 m n) +
        δ 2 * F.c2.dot (lcG E F σ d0 m n)) +
      (δ 0 * δ 0 * F.c0.dot (lcQ E F σ m F.c0) + δ 0 * δ 1 * F.c0.dot (lcQ E F σ m F.c1) +
        δ 0 * δ 2 * F.c0.dot (lcQ E F σ m F.c2) +
       (δ 1 * δ 0 * F.c1.dot (lcQ E F σ m F.c0) + δ 1 * δ 1 * F.c1.dot (lcQ E F σ m F.c1) +
        δ 1 * δ 2 * F.c1.dot (lcQ E F σ m F.c2)) +
       (δ 2 * δ 0 * F.c2.dot (lcQ E F σ m F.c0) + δ 2 * δ 1 * F.c2.dot (lcQ E F σ m F.c1) +
        δ 2 * δ 2 * F.c2.dot (lcQ E F σ m F.c2))) := by
  have h10 := hE 1 0
  have h20 := hE 2 0
  have h30 := hE 3 0
  have h21 := hE 2 1
  have h31 := hE 3 1
  have h32 := hE 3 2
  simp only [M4.get, M4.row, V4.get] at h10 h20 h30 h21 h31 h32
  simp only [lcA, lcG, lcQ, Qmul, lcW1, lcW2, Gb, qf, Fin.sum_univ_four, M4.get, M4.row, V4.get, V4.dot,
    V4.sum, V4.add, V4.sub, V4.smul, V4.hmul, V4.neg, M4.mulV, M4.diag]
  rw [h10, h20, h30, h21, h31, h32]
  generalize maskV (lcRad F σ) m.nu1 = P1
  generalize maskV (lcRad F σ) m.nu2 = P2
  generalize m.th1.x0 + m.th1.x1 + m.th1.x2 + m.th1.x3 = S1
  generalize m.th2.x0 + m.th2.x1 + m.th2.x2 + m.th2.x3 = S2
  ring

/-- One vertex: if the leaf bound is negative, the Lemma D bounds with the leaf multipliers beat the
linear minorant of the E-norm on the whole patch. -/
theorem leaf_real (E : M4 ℝ) (hE : ∀ j l, E.get j l = E.get l j) (F : Facet ℝ) (σ : V3 ℝ)
    (d0 : V4 ℝ) (m : Mult ℝ) (n : ℝ) (hval : leafCore E F d0 σ m n < 0)
    (δ : Fin 3 → ℝ) (hδ0 : |δ 0| ≤ σ.x0) (hδ1 : |δ 1| ≤ σ.x1) (hδ2 : |δ 2| ≤ σ.x2) :
    Gb E.get (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j))
        (fun j => m.nu1.get j - (1 - (maskV (lcRad F σ) m.nu1).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th1.get +
      Gb E.get (fun j => -(d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)))
        (fun j => m.nu2.get j + (1 - (maskV (lcRad F σ) m.nu2).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th2.get <
      qf E.get (fun j => d0.get j / n) (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) := by
  have key := key_identity E hE F σ d0 m n δ
  have b : ∀ (d s X : ℝ), |d| ≤ s → d * X ≤ s * |X| := fun d s X h => by
    calc d * X ≤ |d * X| := le_abs_self _
      _ = |d| * |X| := abs_mul _ _
      _ ≤ s * |X| := mul_le_mul_of_nonneg_right h (abs_nonneg _)
  have b2 : ∀ (d d' s s' Y : ℝ), |d| ≤ s → |d'| ≤ s' → d * d' * Y ≤ s * s' * |Y| := fun d d' s s' Y h h' => by
    calc d * d' * Y ≤ |d * d' * Y| := le_abs_self _
      _ = |d| * |d'| * |Y| := by rw [abs_mul, abs_mul]
      _ ≤ s * s' * |Y| := by
          gcongr <;> first | exact (abs_nonneg _).trans h | exact abs_nonneg _
  have hv := hval
  simp only [leafCore] at hv
  have := b _ _ (F.c0.dot (lcG E F σ d0 m n)) hδ0
  have := b _ _ (F.c1.dot (lcG E F σ d0 m n)) hδ1
  have := b _ _ (F.c2.dot (lcG E F σ d0 m n)) hδ2
  have := b2 _ _ _ _ (F.c0.dot (lcQ E F σ m F.c0)) hδ0 hδ0
  have := b2 _ _ _ _ (F.c0.dot (lcQ E F σ m F.c1)) hδ0 hδ1
  have := b2 _ _ _ _ (F.c0.dot (lcQ E F σ m F.c2)) hδ0 hδ2
  have := b2 _ _ _ _ (F.c1.dot (lcQ E F σ m F.c0)) hδ1 hδ0
  have := b2 _ _ _ _ (F.c1.dot (lcQ E F σ m F.c1)) hδ1 hδ1
  have := b2 _ _ _ _ (F.c1.dot (lcQ E F σ m F.c2)) hδ1 hδ2
  have := b2 _ _ _ _ (F.c2.dot (lcQ E F σ m F.c0)) hδ2 hδ0
  have := b2 _ _ _ _ (F.c2.dot (lcQ E F σ m F.c1)) hδ2 hδ1
  have := b2 _ _ _ _ (F.c2.dot (lcQ E F σ m F.c2)) hδ2 hδ2
  linarith

theorem qf_c_le (E : M4 ℝ) (d0 : V4 ℝ) (n : ℝ) (hn : 0 < n) (hN : d0.dot (E.mulV d0) ≤ n ^ 2) :
    qf E.get (fun j => d0.get j / n) (fun j => d0.get j / n) ≤ 1 := by
  have h : qf E.get (fun j => d0.get j / n) (fun j => d0.get j / n) = d0.dot (E.mulV d0) / n ^ 2 := by
    simp only [qf, Fin.sum_univ_four, V4.dot, M4.mulV, M4.get, M4.row, V4.get]
    field_simp
  rw [h, div_le_one (by positivity)]
  exact hN

end P7Chk

/-! ## Soundness, part 2: leaves, trees, facets -/

namespace P7Chk
open P7Red

theorem V4.cast_get (v : V4 ℚ) (j : Fin 4) : v.cast.get j = ((v.get j : ℚ) : ℝ) := by
  fin_cases j <;> rfl

@[simp] theorem V4.cast_x0 (v : V4 ℚ) : v.cast.x0 = (v.x0 : ℝ) := rfl
@[simp] theorem V4.cast_x1 (v : V4 ℚ) : v.cast.x1 = (v.x1 : ℝ) := rfl
@[simp] theorem V4.cast_x2 (v : V4 ℚ) : v.cast.x2 = (v.x2 : ℝ) := rfl
@[simp] theorem V4.cast_x3 (v : V4 ℚ) : v.cast.x3 = (v.x3 : ℝ) := rfl

theorem vert_get_cast (D : ℚ) (v : Fin 11) : (M4.ofFn (vertQ D v)).cast.get = vertR (D : ℝ) v := by
  funext j l; rw [ofFn_cast_get, vertR_cast]

theorem vert_symm (D : ℚ) (v : Fin 11) (j l : Fin 4) :
    (M4.ofFn (vertQ D v)).cast.get j l = (M4.ofFn (vertQ D v)).cast.get l j := by
  rw [ofFn_cast_get, ofFn_cast_get, vertQ_symm]

theorem V4.nonneg_cast {v : V4 ℚ} (h : v.nonneg) (j : Fin 4) : 0 ≤ v.cast.get j := by
  obtain ⟨h0, h1, h2, h3⟩ := h
  fin_cases j
  · show (0 : ℝ) ≤ (v.x0 : ℝ); exact_mod_cast h0
  · show (0 : ℝ) ≤ (v.x1 : ℝ); exact_mod_cast h1
  · show (0 : ℝ) ≤ (v.x2 : ℝ); exact_mod_cast h2
  · show (0 : ℝ) ≤ (v.x3 : ℝ); exact_mod_cast h3

theorem sum_cast_get (v : V4 ℚ) : ∑ j, v.cast.get j = ((v.sum : ℚ) : ℝ) := by
  simp [Fin.sum_univ_four, V4.get, V4.sum]

/-- Multiplier validity on the patch (mask 0: the multiplier follows z; |z_j| ≤ rad_j). -/
theorem mult_valid (F : Facet ℝ) (σ : V3 ℝ) (ν : V4 ℝ) (hν : ∀ j, 0 ≤ ν.get j)
    (δ : Fin 3 → ℝ) (h0 : |δ 0| ≤ σ.x0) (h1 : |δ 1| ≤ σ.x1) (h2 : |δ 2| ≤ σ.x2) (j : Fin 4) :
    0 ≤ ν.get j - (1 - (maskV (lcRad F σ) ν).get j) * (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j) ∧
    0 ≤ ν.get j + (1 - (maskV (lcRad F σ) ν).get j) * (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j) := by
  have hz := zrad (δ 0) (δ 1) (δ 2) σ.x0 σ.x1 σ.x2 (F.c0.get j) (F.c1.get j) (F.c2.get j) h0 h1 h2
  have hn := hν j
  fin_cases j <;>
    simp only [maskV, lcRad, V4.add, V4.smul, V4.abs, V4.get] at hz hn ⊢ <;>
    exact ⟨nu_minus_ok _ _ _ hn (by linarith), nu_plus_ok _ _ _ hn (by linarith)⟩

theorem leafOK_sound {D η : ℚ} (hη : 0 < η) (F : Facet ℚ) (c σ : V3 ℚ) (m : Mult ℚ)
    (h : leafOK (vertArr D) η F c σ m = true) (δ : Fin 3 → ℝ)
    (hδ0 : |δ 0| ≤ (σ.x0 : ℝ)) (hδ1 : |δ 1| ≤ (σ.x1 : ℝ)) (hδ2 : |δ 2| ≤ (σ.x2 : ℝ)) :
    DirGood (vertR (D : ℝ)) (fun j => (Tmul (V4.ins F.k (sgn F.s) c)).cast.get j +
      (δ 0 * F.c0.cast.get j + δ 1 * F.c1.cast.get j + δ 2 * F.c2.cast.get j)) := by
  simp only [leafOK, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨hν1, hθ1⟩, hν2⟩, hθ2⟩, hΘ1⟩, hΘ2⟩, hall⟩ := h
  set d0 := Tmul (V4.ins F.k (sgn F.s) c) with hd0
  have hv : ∀ v : Fin 11, leafVal (M4.ofFn (vertQ D v)) F d0 σ m ≤ -η := fun v => by
    rw [Array.all_eq_true] at hall
    have := hall v.val (by simp [vertArr])
    simpa [vertArr] using this
  have hσ0 : |δ 0| ≤ σ.cast.x0 := hδ0
  have hσ1 : |δ 1| ≤ σ.cast.x1 := hδ1
  have hσ2 : |δ 2| ≤ σ.cast.x2 := hδ2
  refine ⟨fun j => m.cast.nu1.get j - (1 - (maskV (lcRad F.cast σ.cast) m.cast.nu1).get j) *
      (δ 0 * F.cast.c0.get j + δ 1 * F.cast.c1.get j + δ 2 * F.cast.c2.get j), m.cast.th1.get,
    fun j => m.cast.nu2.get j + (1 - (maskV (lcRad F.cast σ.cast) m.cast.nu2).get j) *
      (δ 0 * F.cast.c0.get j + δ 1 * F.cast.c1.get j + δ 2 * F.cast.c2.get j), m.cast.th2.get,
    ⟨fun j => (mult_valid F.cast σ.cast m.cast.nu1 (V4.nonneg_cast hν1) δ hσ0 hσ1 hσ2 j).1,
      V4.nonneg_cast hθ1, by rw [Mult.cast_th1, sum_cast_get]; exact_mod_cast hΘ1⟩,
    ⟨fun j => (mult_valid F.cast σ.cast m.cast.nu2 (V4.nonneg_cast hν2) δ hσ0 hσ1 hσ2 j).2,
      V4.nonneg_cast hθ2, by rw [Mult.cast_th2, sum_cast_get]; exact_mod_cast hΘ2⟩,
    fun v j => d0.cast.get j / ((sqrtUp (d0.dot ((M4.ofFn (vertQ D v)).mulV d0)) : ℚ) : ℝ), fun v => ?_⟩
  rw [← vert_get_cast D v]
  set E := M4.ofFn (vertQ D v)
  set n : ℚ := sqrtUp (d0.dot (E.mulV d0))
  have hn : (0 : ℝ) < (n : ℝ) := by exact_mod_cast sqrtUp_pos _
  have hN : d0.cast.dot (E.cast.mulV d0.cast) ≤ (n : ℝ) ^ 2 := by
    rw [← M4.cast_mulV, ← V4.cast_dot]; exact_mod_cast le_sqrtUp_sq _
  have hval : leafCore E.cast F.cast d0.cast σ.cast m.cast (n : ℝ) < 0 := by
    rw [← leafCore_cast]
    have := hv v
    have h2 : ((leafVal E F d0 σ m : ℚ) : ℝ) ≤ ((-η : ℚ) : ℝ) := by exact_mod_cast this
    have h3 : (0 : ℝ) < (η : ℝ) := by exact_mod_cast hη
    simp only [leafVal] at h2
    push_cast at h2
    linarith
  exact ⟨qf_c_le E.cast d0.cast _ hn hN,
    leaf_real E.cast (vert_symm D v) F.cast σ.cast d0.cast m.cast _ hval δ hσ0 hσ1 hσ2⟩

/-- Columns of the facet are the derivative of its centre map. -/
def FacetAffine (F : Facet ℚ) : Prop := ∀ (c : V3 ℚ) (j : Fin 4),
  (Tmul (V4.ins F.k (sgn F.s) c)).get j =
    (Tmul (V4.ins F.k (sgn F.s) ⟨0, 0, 0⟩)).get j + (c.x0 * F.c0.get j + c.x1 * F.c1.get j + c.x2 * F.c2.get j)

theorem mkFacet_affine (k : Fin 4) (s : Bool) : FacetAffine (mkFacet k s) := by
  intro c j
  fin_cases k <;> fin_cases j <;>
    simp [mkFacet, Tmul, V4.ins, V4.get, Tcol, V4.ofFn, V4.sum, Fin.succAbove] <;> ring

theorem dir_shift (F : Facet ℚ) (hF : FacetAffine F) (c c' : V3 ℚ) (δ δ' : Fin 3 → ℝ)
    (e0 : (c'.x0 : ℝ) + δ' 0 = c.x0 + δ 0) (e1 : (c'.x1 : ℝ) + δ' 1 = c.x1 + δ 1)
    (e2 : (c'.x2 : ℝ) + δ' 2 = c.x2 + δ 2) :
    (fun j => (Tmul (V4.ins F.k (sgn F.s) c')).cast.get j +
      (δ' 0 * F.c0.cast.get j + δ' 1 * F.c1.cast.get j + δ' 2 * F.c2.cast.get j)) =
    (fun j => (Tmul (V4.ins F.k (sgn F.s) c)).cast.get j +
      (δ 0 * F.c0.cast.get j + δ 1 * F.c1.cast.get j + δ 2 * F.c2.cast.get j)) := by
  funext j
  have a1 : ((Tmul (V4.ins F.k (sgn F.s) c')).get j : ℝ) =
      (((Tmul (V4.ins F.k (sgn F.s) (⟨0, 0, 0⟩ : V3 ℚ))).get j : ℚ) : ℝ) +
      ((c'.x0 : ℝ) * (F.c0.get j : ℝ) + (c'.x1 : ℝ) * (F.c1.get j : ℝ) + (c'.x2 : ℝ) * (F.c2.get j : ℝ)) := by
    rw [hF c' j]; push_cast; ring
  have a2 : ((Tmul (V4.ins F.k (sgn F.s) c)).get j : ℝ) =
      (((Tmul (V4.ins F.k (sgn F.s) (⟨0, 0, 0⟩ : V3 ℚ))).get j : ℚ) : ℝ) +
      ((c.x0 : ℝ) * (F.c0.get j : ℝ) + (c.x1 : ℝ) * (F.c1.get j : ℝ) + (c.x2 : ℝ) * (F.c2.get j : ℝ)) := by
    rw [hF c j]; push_cast; ring
  simp only [V4.cast_get]
  rw [a1, a2]
  linear_combination (F.c0.get j : ℝ) * e0 + (F.c1.get j : ℝ) * e1 + (F.c2.get j : ℝ) * e2

theorem treeOK_sound {D η : ℚ} (hη : 0 < η) (F : Facet ℚ) (hF : FacetAffine F) :
    ∀ (t : CTree) (c σ : V3 ℚ), treeOK (vertArr D) η F c σ t = true →
    ∀ δ : Fin 3 → ℝ, |δ 0| ≤ (σ.x0 : ℝ) → |δ 1| ≤ (σ.x1 : ℝ) → |δ 2| ≤ (σ.x2 : ℝ) →
    DirGood (vertR (D : ℝ)) (fun j => (Tmul (V4.ins F.k (sgn F.s) c)).cast.get j +
      (δ 0 * F.c0.cast.get j + δ 1 * F.c1.cast.get j + δ 2 * F.c2.cast.get j))
  | .leaf m, c, σ, h, δ, h0, h1, h2 => leafOK_sound hη F c σ m h δ h0 h1 h2
  | .node ax l r, c, σ, h, δ, h0, h1, h2 => by
      simp only [treeOK, Bool.and_eq_true] at h
      obtain ⟨hl, hr⟩ := h
      have a0 := abs_le.mp h0
      have a1 := abs_le.mp h1
      have a2 := abs_le.mp h2
      fin_cases ax
      · by_cases hs : δ 0 ≤ 0
        · have := treeOK_sound hη F hF l (cL 0 c σ) (sH 0 σ) hl ![δ 0 + σ.x0 / 2, δ 1, δ 2]
            (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h1) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cL 0 c σ) δ _ (by simp [cL] <;> ring) (by simp [cL]) (by simp [cL])] at this
        · have := treeOK_sound hη F hF r (cR 0 c σ) (sH 0 σ) hr ![δ 0 - σ.x0 / 2, δ 1, δ 2]
            (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h1) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cR 0 c σ) δ _ (by simp [cR] <;> ring) (by simp [cR]) (by simp [cR])] at this
      · by_cases hs : δ 1 ≤ 0
        · have := treeOK_sound hη F hF l (cL 1 c σ) (sH 1 σ) hl ![δ 0, δ 1 + σ.x1 / 2, δ 2]
            (by simpa [sH] using h0) (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cL 1 c σ) δ _ (by simp [cL]) (by simp [cL] <;> ring) (by simp [cL])] at this
        · have := treeOK_sound hη F hF r (cR 1 c σ) (sH 1 σ) hr ![δ 0, δ 1 - σ.x1 / 2, δ 2]
            (by simpa [sH] using h0) (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cR 1 c σ) δ _ (by simp [cR]) (by simp [cR] <;> ring) (by simp [cR])] at this
      · by_cases hs : δ 2 ≤ 0
        · have := treeOK_sound hη F hF l (cL 2 c σ) (sH 2 σ) hl ![δ 0, δ 1, δ 2 + σ.x2 / 2]
            (by simpa [sH] using h0) (by simpa [sH] using h1) (by simp [sH]; rw [abs_le]; constructor <;> linarith)
          rwa [dir_shift F hF c (cL 2 c σ) δ _ (by simp [cL]) (by simp [cL]) (by simp [cL] <;> ring)] at this
        · have := treeOK_sound hη F hF r (cR 2 c σ) (sH 2 σ) hr ![δ 0, δ 1, δ 2 - σ.x2 / 2]
            (by simpa [sH] using h0) (by simpa [sH] using h1) (by simp [sH]; rw [abs_le]; constructor <;> linarith)
          rwa [dir_shift F hF c (cR 2 c σ) δ _ (by simp [cR]) (by simp [cR]) (by simp [cR] <;> ring)] at this

/-- T = I − J/7 as a real matrix. -/
noncomputable def Tmat : Matrix (Fin 4) (Fin 4) ℝ := Matrix.of fun i j => (if i = j then 1 else 0) - 1 / 7

theorem Tmat_surj : Function.Surjective Tmat.mulVec := by
  intro y
  refine ⟨fun j => y j + (y 0 + y 1 + y 2 + y 3) / 3, ?_⟩
  funext i
  fin_cases i <;> simp [Tmat, Matrix.mulVec, dotProduct, Fin.sum_univ_four] <;> ring

theorem dir_eq (k : Fin 4) (s : Bool) (u : Fin 4 → ℝ) (hk : u k = if s then 1 else -1) :
    Tmat.mulVec u = fun j => (Tmul (V4.ins (mkFacet k s : Facet ℚ).k (sgn (mkFacet k s : Facet ℚ).s) ⟨0, 0, 0⟩)).cast.get j +
      (u (k.succAbove 0) * (mkFacet k s : Facet ℚ).c0.cast.get j + u (k.succAbove 1) * (mkFacet k s : Facet ℚ).c1.cast.get j +
        u (k.succAbove 2) * (mkFacet k s : Facet ℚ).c2.cast.get j) := by
  funext j
  fin_cases k <;> fin_cases j <;> cases s <;>
    simp [Tmat, Matrix.mulVec, dotProduct, Fin.sum_univ_four, mkFacet, Tmul, V4.ins, V4.cast, V4.get, Tcol,
      V4.ofFn, V4.sum, sgn, Fin.succAbove] at hk ⊢ <;> rw [hk] <;> ring

theorem certOK_sound {D η : ℚ} (hη : 0 < η) (ts : Fin 8 → CTree) (h : certOK D η ts = true) :
    ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) → DirGood (vertR (D : ℝ)) (Tmat.mulVec u) := by
  intro u hu ⟨k, hk⟩
  simp only [certOK, List.all_eq_true, List.mem_finRange, true_implies] at h
  have hb : ∀ i : Fin 3, |u (k.succAbove i)| ≤ (((1 : ℚ)) : ℝ) := fun i => by simpa using hu _
  rcases (abs_eq zero_le_one).mp hk with hp | hm
  · have hf := h ⟨2 * k.val, by omega⟩
    have hfk : facetK ⟨2 * k.val, by omega⟩ = k := by ext; simp [facetK]
    have hfs : facetS ⟨2 * k.val, by omega⟩ = true := by simp [facetS]
    rw [hfk, hfs] at hf
    have := treeOK_sound hη (mkFacet k true) (mkFacet_affine k true) _ ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ hf
      (fun i => u (k.succAbove i)) (hb 0) (hb 1) (hb 2)
    rw [dir_eq k true u (by simpa using hp)]
    simpa using this
  · have hf := h ⟨2 * k.val + 1, by omega⟩
    have hfk : facetK ⟨2 * k.val + 1, by omega⟩ = k := by ext; simp [facetK]; omega
    have hfs : facetS ⟨2 * k.val + 1, by omega⟩ = false := by simp [facetS]
    rw [hfk, hfs] at hf
    have := treeOK_sound hη (mkFacet k false) (mkFacet_affine k false) _ ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ hf
      (fun i => u (k.succAbove i)) (hb 0) (hb 1) (hb 2)
    rw [dir_eq k false u (by simpa using hm)]
    simpa using this

end P7Chk

/-! ## Soundness of the power-cell checker: checker success ⇒ DirGoodP on the cube surface -/

namespace P7Chk
open P7Red

noncomputable def MultP.cast (m : MultP ℚ) : MultP ℝ :=
  ⟨m.nu1.cast, m.th1.cast, (m.t1 : ℝ), m.nu2.cast, m.th2.cast, (m.t2 : ℝ)⟩

@[simp] theorem MultP.cast_nu1 (m : MultP ℚ) : m.cast.nu1 = m.nu1.cast := rfl
@[simp] theorem MultP.cast_th1 (m : MultP ℚ) : m.cast.th1 = m.th1.cast := rfl
@[simp] theorem MultP.cast_t1 (m : MultP ℚ) : m.cast.t1 = (m.t1 : ℝ) := rfl
@[simp] theorem MultP.cast_nu2 (m : MultP ℚ) : m.cast.nu2 = m.nu2.cast := rfl
@[simp] theorem MultP.cast_th2 (m : MultP ℚ) : m.cast.th2 = m.th2.cast := rfl
@[simp] theorem MultP.cast_t2 (m : MultP ℚ) : m.cast.t2 = (m.t2 : ℝ) := rfl

theorem MultP.cast_T1 (m : MultP ℚ) : ((m.T1 : ℚ) : ℝ) = m.cast.T1 := by
  simp only [MultP.T1]; push_cast; rw [V4.cast_sum]; rfl
theorem MultP.cast_T2 (m : MultP ℚ) : ((m.T2 : ℚ) : ℝ) = m.cast.T2 := by
  simp only [MultP.T2]; push_cast; rw [V4.cast_sum]; rfl

theorem lpW1_cast (d0 : V4 ℚ) (m : MultP ℚ) : (lpW1 d0 m).cast = lpW1 d0.cast m.cast := by
  simp only [lpW1, V4.cast_sub, V4.cast_add, V4.cast_smul]; push_cast; rfl
theorem lpW2_cast (d0 : V4 ℚ) (m : MultP ℚ) : (lpW2 d0 m).cast = lpW2 d0.cast m.cast := by
  simp only [lpW2, V4.cast_sub, V4.cast_add, V4.cast_smul, V4.cast_neg]; push_cast; rfl
theorem lpA_cast (E : M4 ℚ) (cv d0 : V4 ℚ) (m : MultP ℚ) (n : ℚ) :
    ((lpA E cv d0 m n : ℚ) : ℝ) = lpA E.cast cv.cast d0.cast m.cast (n : ℝ) := by
  simp only [lpA]; push_cast
  simp only [V4.cast_dot, M4.cast_mulV, M4.cast_diag, lpW1_cast, lpW2_cast, MultP.cast_T1, MultP.cast_T2,
    MultP.cast_nu1, MultP.cast_nu2]
theorem lpG_cast (E : M4 ℚ) (cv : V4 ℚ) (F : Facet ℚ) (σ : V3 ℚ) (d0 : V4 ℚ) (m : MultP ℚ) (n : ℚ) :
    (lpG E cv F σ d0 m n).cast = lpG E.cast cv.cast F.cast σ.cast d0.cast m.cast (n : ℝ) := by
  simp only [lpG, V4.cast_sub, V4.cast_hmul, V4.cast_add, V4.cast_smul, M4.cast_mulV, M4.cast_diag,
    maskV_cast, lcRad_cast, lpW1_cast, lpW2_cast]
  push_cast
  simp only [MultP.cast_T1, MultP.cast_T2, MultP.cast_nu1, MultP.cast_nu2]
theorem lpQ_cast (E : M4 ℚ) (F : Facet ℚ) (σ : V3 ℚ) (m : MultP ℚ) (x : V4 ℚ) :
    (lpQ E F σ m x).cast = lpQ E.cast F.cast σ.cast m.cast x.cast := by
  simp only [lpQ, Qmul_cast, maskV_cast, lcRad_cast, MultP.cast_T1, MultP.cast_T2, MultP.cast_nu1,
    MultP.cast_nu2]
theorem leafCoreP_cast (E : M4 ℚ) (cv : V4 ℚ) (F : Facet ℚ) (d0 : V4 ℚ) (σ : V3 ℚ) (m : MultP ℚ) (n : ℚ) :
    ((leafCoreP E cv F d0 σ m n : ℚ) : ℝ) = leafCoreP E.cast cv.cast F.cast d0.cast σ.cast m.cast (n : ℝ) := by
  simp only [leafCoreP]; push_cast
  simp only [V4.cast_dot, lpA_cast, lpG_cast, lpQ_cast, Facet.cast_c0, Facet.cast_c1, Facet.cast_c2, V3.cast_x0,
    V3.cast_x1, V3.cast_x2]

/-! ### Offsets c_v -/

theorem qv_cast (D : ℚ) (v : Fin 11) (a b : Fin 5) : qv (D : ℝ) v a b = ((qvQ D v a b : ℚ) : ℝ) := by
  simp only [qv, qvQ]
  split_ifs <;> push_cast <;> ring

theorem defect_cast (D : ℚ) (v : Fin 11) (a : Fin 5) :
    defect (qv (D : ℝ) v) a = ((defectQ (qvQ D v) a : ℚ) : ℝ) := by
  unfold defect defectQ
  rw [Rat.cast_sum]
  refine Finset.sum_congr rfl (fun b _ => ?_)
  rw [qv_cast]
  split_ifs <;> push_cast <;> ring

theorem cvec_cast (β D : ℚ) (v : Fin 11) (j : Fin 4) :
    cvec (β : ℝ) (D : ℝ) v j = ((cvecQ β D v j : ℚ) : ℝ) := by
  unfold cvec cvecQ
  rw [defect_cast, defect_cast]
  push_cast
  ring

theorem cvec_get_cast (β D : ℚ) (v : Fin 11) : (V4.ofFn (cvecQ β D v)).cast.get = cvec (β : ℝ) (D : ℝ) v := by
  funext j
  rw [cvec_cast]
  fin_cases j <;> rfl

/-! ### The real leaf lemma -/

set_option maxRecDepth 200000 in
set_option maxHeartbeats 0 in
theorem key_identity_pow (E : M4 ℝ) (hE : ∀ j l, E.get j l = E.get l j) (cv : V4 ℝ) (F : Facet ℝ) (σ : V3 ℝ)
    (d0 : V4 ℝ) (m : MultP ℝ) (n : ℝ) (δ : Fin 3 → ℝ) :
    GbP E.get cv.get (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j))
        (fun j => m.nu1.get j - (1 - (maskV (lcRad F σ) m.nu1).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th1.get m.t1 +
      GbP E.get cv.get (fun j => -(d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)))
        (fun j => m.nu2.get j + (1 - (maskV (lcRad F σ) m.nu2).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th2.get m.t2 -
      qf E.get (fun j => d0.get j / n) (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j))
    = lpA E cv d0 m n + (δ 0 * F.c0.dot (lpG E cv F σ d0 m n) + δ 1 * F.c1.dot (lpG E cv F σ d0 m n) +
        δ 2 * F.c2.dot (lpG E cv F σ d0 m n)) +
      (δ 0 * δ 0 * F.c0.dot (lpQ E F σ m F.c0) + δ 0 * δ 1 * F.c0.dot (lpQ E F σ m F.c1) +
        δ 0 * δ 2 * F.c0.dot (lpQ E F σ m F.c2) +
       (δ 1 * δ 0 * F.c1.dot (lpQ E F σ m F.c0) + δ 1 * δ 1 * F.c1.dot (lpQ E F σ m F.c1) +
        δ 1 * δ 2 * F.c1.dot (lpQ E F σ m F.c2)) +
       (δ 2 * δ 0 * F.c2.dot (lpQ E F σ m F.c0) + δ 2 * δ 1 * F.c2.dot (lpQ E F σ m F.c1) +
        δ 2 * δ 2 * F.c2.dot (lpQ E F σ m F.c2))) := by
  have h10 := hE 1 0
  have h20 := hE 2 0
  have h30 := hE 3 0
  have h21 := hE 2 1
  have h31 := hE 3 1
  have h32 := hE 3 2
  simp only [M4.get, M4.row, V4.get] at h10 h20 h30 h21 h31 h32
  simp only [lpA, lpG, lpQ, Qmul, lpW1, lpW2, MultP.T1, MultP.T2, GbP, qf, Fin.sum_univ_four, M4.get, M4.row,
    V4.get, V4.dot, V4.sum, V4.add, V4.sub, V4.smul, V4.hmul, V4.neg, M4.mulV, M4.diag]
  rw [h10, h20, h30, h21, h31, h32]
  generalize maskV (lcRad F σ) m.nu1 = P1
  generalize maskV (lcRad F σ) m.nu2 = P2
  generalize m.th1.x0 + m.th1.x1 + m.th1.x2 + m.th1.x3 + m.t1 = S1
  generalize m.th2.x0 + m.th2.x1 + m.th2.x2 + m.th2.x3 + m.t2 = S2
  ring

/-- One vertex: if the leaf bound is negative, the Lemma D bounds with the leaf multipliers beat the
linear minorant of the E-norm on the whole patch. -/
theorem leaf_real_pow (E : M4 ℝ) (hE : ∀ j l, E.get j l = E.get l j) (cv : V4 ℝ) (F : Facet ℝ) (σ : V3 ℝ)
    (d0 : V4 ℝ) (m : MultP ℝ) (n : ℝ) (hval : leafCoreP E cv F d0 σ m n < 0)
    (δ : Fin 3 → ℝ) (hδ0 : |δ 0| ≤ σ.x0) (hδ1 : |δ 1| ≤ σ.x1) (hδ2 : |δ 2| ≤ σ.x2) :
    GbP E.get cv.get (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j))
        (fun j => m.nu1.get j - (1 - (maskV (lcRad F σ) m.nu1).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th1.get m.t1 +
      GbP E.get cv.get (fun j => -(d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)))
        (fun j => m.nu2.get j + (1 - (maskV (lcRad F σ) m.nu2).get j) *
          (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) m.th2.get m.t2 <
      qf E.get (fun j => d0.get j / n) (fun j => d0.get j + (δ 0 * F.c0.get j + δ 1 * F.c1.get j + δ 2 * F.c2.get j)) := by
  have key := key_identity_pow E hE cv F σ d0 m n δ
  have b : ∀ (d s X : ℝ), |d| ≤ s → d * X ≤ s * |X| := fun d s X h => by
    calc d * X ≤ |d * X| := le_abs_self _
      _ = |d| * |X| := abs_mul _ _
      _ ≤ s * |X| := mul_le_mul_of_nonneg_right h (abs_nonneg _)
  have b2 : ∀ (d d' s s' Y : ℝ), |d| ≤ s → |d'| ≤ s' → d * d' * Y ≤ s * s' * |Y| := fun d d' s s' Y h h' => by
    calc d * d' * Y ≤ |d * d' * Y| := le_abs_self _
      _ = |d| * |d'| * |Y| := by rw [abs_mul, abs_mul]
      _ ≤ s * s' * |Y| := by
          gcongr <;> first | exact (abs_nonneg _).trans h | exact abs_nonneg _
  have hv := hval
  simp only [leafCoreP] at hv
  have := b _ _ (F.c0.dot (lpG E cv F σ d0 m n)) hδ0
  have := b _ _ (F.c1.dot (lpG E cv F σ d0 m n)) hδ1
  have := b _ _ (F.c2.dot (lpG E cv F σ d0 m n)) hδ2
  have := b2 _ _ _ _ (F.c0.dot (lpQ E F σ m F.c0)) hδ0 hδ0
  have := b2 _ _ _ _ (F.c0.dot (lpQ E F σ m F.c1)) hδ0 hδ1
  have := b2 _ _ _ _ (F.c0.dot (lpQ E F σ m F.c2)) hδ0 hδ2
  have := b2 _ _ _ _ (F.c1.dot (lpQ E F σ m F.c0)) hδ1 hδ0
  have := b2 _ _ _ _ (F.c1.dot (lpQ E F σ m F.c1)) hδ1 hδ1
  have := b2 _ _ _ _ (F.c1.dot (lpQ E F σ m F.c2)) hδ1 hδ2
  have := b2 _ _ _ _ (F.c2.dot (lpQ E F σ m F.c0)) hδ2 hδ0
  have := b2 _ _ _ _ (F.c2.dot (lpQ E F σ m F.c1)) hδ2 hδ1
  have := b2 _ _ _ _ (F.c2.dot (lpQ E F σ m F.c2)) hδ2 hδ2
  linarith

/-! ### Leaves, trees, facets -/

theorem leafOKP_sound {β D η : ℚ} (hη : 0 < η) (F : Facet ℚ) (c σ : V3 ℚ) (m : MultP ℚ)
    (h : leafOKP (vertArrP β D) η F c σ m = true) (δ : Fin 3 → ℝ)
    (hδ0 : |δ 0| ≤ (σ.x0 : ℝ)) (hδ1 : |δ 1| ≤ (σ.x1 : ℝ)) (hδ2 : |δ 2| ≤ (σ.x2 : ℝ)) :
    DirGoodP (β : ℝ) (D : ℝ) (fun j => (Tmul (V4.ins F.k (sgn F.s) c)).cast.get j +
      (δ 0 * F.c0.cast.get j + δ 1 * F.c1.cast.get j + δ 2 * F.c2.cast.get j)) := by
  simp only [leafOKP, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨⟨⟨hν1, hθ1⟩, hν2⟩, hθ2⟩, ht1⟩, ht2⟩, hT1⟩, hT2⟩, hall⟩ := h
  set d0 := Tmul (V4.ins F.k (sgn F.s) c) with hd0
  have hv : ∀ v : Fin 11, leafValP (M4.ofFn (vertQ D v)) (V4.ofFn (cvecQ β D v)) F d0 σ m ≤ -η := fun v => by
    rw [Array.all_eq_true] at hall
    have := hall v.val (by simp [vertArrP])
    simpa [vertArrP] using this
  have hσ0 : |δ 0| ≤ σ.cast.x0 := hδ0
  have hσ1 : |δ 1| ≤ σ.cast.x1 := hδ1
  have hσ2 : |δ 2| ≤ σ.cast.x2 := hδ2
  have hT1' : (0 : ℝ) < (∑ j, m.cast.th1.get j) + m.cast.t1 := by
    have : (0 : ℝ) < ((m.T1 : ℚ) : ℝ) := by exact_mod_cast hT1
    rw [MultP.cast_th1, sum_cast_get, MultP.cast_t1]
    simpa [MultP.T1] using this
  have hT2' : (0 : ℝ) < (∑ j, m.cast.th2.get j) + m.cast.t2 := by
    have : (0 : ℝ) < ((m.T2 : ℚ) : ℝ) := by exact_mod_cast hT2
    rw [MultP.cast_th2, sum_cast_get, MultP.cast_t2]
    simpa [MultP.T2] using this
  have ht1' : (0 : ℝ) ≤ m.cast.t1 := by rw [MultP.cast_t1]; exact_mod_cast ht1
  have ht2' : (0 : ℝ) ≤ m.cast.t2 := by rw [MultP.cast_t2]; exact_mod_cast ht2
  refine ⟨fun j => m.cast.nu1.get j - (1 - (maskV (lcRad F.cast σ.cast) m.cast.nu1).get j) *
      (δ 0 * F.cast.c0.get j + δ 1 * F.cast.c1.get j + δ 2 * F.cast.c2.get j), m.cast.th1.get,
    fun j => m.cast.nu2.get j + (1 - (maskV (lcRad F.cast σ.cast) m.cast.nu2).get j) *
      (δ 0 * F.cast.c0.get j + δ 1 * F.cast.c1.get j + δ 2 * F.cast.c2.get j), m.cast.th2.get,
    m.cast.t1, m.cast.t2,
    ⟨fun j => (mult_valid F.cast σ.cast m.cast.nu1 (V4.nonneg_cast hν1) δ hσ0 hσ1 hσ2 j).1,
      V4.nonneg_cast hθ1, ht1', hT1'⟩,
    ⟨fun j => (mult_valid F.cast σ.cast m.cast.nu2 (V4.nonneg_cast hν2) δ hσ0 hσ1 hσ2 j).2,
      V4.nonneg_cast hθ2, ht2', hT2'⟩,
    fun v j => d0.cast.get j / ((sqrtUp (d0.dot ((M4.ofFn (vertQ D v)).mulV d0)) : ℚ) : ℝ), fun v => ?_⟩
  rw [← vert_get_cast D v, ← cvec_get_cast β D v]
  set E := M4.ofFn (vertQ D v)
  set cv := V4.ofFn (cvecQ β D v)
  set n : ℚ := sqrtUp (d0.dot (E.mulV d0))
  have hn : (0 : ℝ) < (n : ℝ) := by exact_mod_cast sqrtUp_pos _
  have hN : d0.cast.dot (E.cast.mulV d0.cast) ≤ (n : ℝ) ^ 2 := by
    rw [← M4.cast_mulV, ← V4.cast_dot]; exact_mod_cast le_sqrtUp_sq _
  have hval : leafCoreP E.cast cv.cast F.cast d0.cast σ.cast m.cast (n : ℝ) < 0 := by
    rw [← leafCoreP_cast]
    have := hv v
    have h2 : ((leafValP E cv F d0 σ m : ℚ) : ℝ) ≤ ((-η : ℚ) : ℝ) := by exact_mod_cast this
    have h3 : (0 : ℝ) < (η : ℝ) := by exact_mod_cast hη
    simp only [leafValP] at h2
    push_cast at h2
    linarith
  exact ⟨qf_c_le E.cast d0.cast _ hn hN,
    leaf_real_pow E.cast (vert_symm D v) cv.cast F.cast σ.cast d0.cast m.cast _ hval δ hσ0 hσ1 hσ2⟩

theorem treeOKP_sound {β D η : ℚ} (hη : 0 < η) (F : Facet ℚ) (hF : FacetAffine F) :
    ∀ (t : CTreeP) (c σ : V3 ℚ), treeOKP (vertArrP β D) η F c σ t = true →
    ∀ δ : Fin 3 → ℝ, |δ 0| ≤ (σ.x0 : ℝ) → |δ 1| ≤ (σ.x1 : ℝ) → |δ 2| ≤ (σ.x2 : ℝ) →
    DirGoodP (β : ℝ) (D : ℝ) (fun j => (Tmul (V4.ins F.k (sgn F.s) c)).cast.get j +
      (δ 0 * F.c0.cast.get j + δ 1 * F.c1.cast.get j + δ 2 * F.c2.cast.get j))
  | .leaf m, c, σ, h, δ, h0, h1, h2 => leafOKP_sound hη F c σ m h δ h0 h1 h2
  | .node ax l r, c, σ, h, δ, h0, h1, h2 => by
      simp only [treeOKP, Bool.and_eq_true] at h
      obtain ⟨hl, hr⟩ := h
      have a0 := abs_le.mp h0
      have a1 := abs_le.mp h1
      have a2 := abs_le.mp h2
      fin_cases ax
      · by_cases hs : δ 0 ≤ 0
        · have := treeOKP_sound hη F hF l (cL 0 c σ) (sH 0 σ) hl ![δ 0 + σ.x0 / 2, δ 1, δ 2]
            (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h1) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cL 0 c σ) δ _ (by simp [cL] <;> ring) (by simp [cL]) (by simp [cL])] at this
        · have := treeOKP_sound hη F hF r (cR 0 c σ) (sH 0 σ) hr ![δ 0 - σ.x0 / 2, δ 1, δ 2]
            (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h1) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cR 0 c σ) δ _ (by simp [cR] <;> ring) (by simp [cR]) (by simp [cR])] at this
      · by_cases hs : δ 1 ≤ 0
        · have := treeOKP_sound hη F hF l (cL 1 c σ) (sH 1 σ) hl ![δ 0, δ 1 + σ.x1 / 2, δ 2]
            (by simpa [sH] using h0) (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cL 1 c σ) δ _ (by simp [cL]) (by simp [cL] <;> ring) (by simp [cL])] at this
        · have := treeOKP_sound hη F hF r (cR 1 c σ) (sH 1 σ) hr ![δ 0, δ 1 - σ.x1 / 2, δ 2]
            (by simpa [sH] using h0) (by simp [sH]; rw [abs_le]; constructor <;> linarith) (by simpa [sH] using h2)
          rwa [dir_shift F hF c (cR 1 c σ) δ _ (by simp [cR]) (by simp [cR] <;> ring) (by simp [cR])] at this
      · by_cases hs : δ 2 ≤ 0
        · have := treeOKP_sound hη F hF l (cL 2 c σ) (sH 2 σ) hl ![δ 0, δ 1, δ 2 + σ.x2 / 2]
            (by simpa [sH] using h0) (by simpa [sH] using h1) (by simp [sH]; rw [abs_le]; constructor <;> linarith)
          rwa [dir_shift F hF c (cL 2 c σ) δ _ (by simp [cL]) (by simp [cL]) (by simp [cL] <;> ring)] at this
        · have := treeOKP_sound hη F hF r (cR 2 c σ) (sH 2 σ) hr ![δ 0, δ 1, δ 2 - σ.x2 / 2]
            (by simpa [sH] using h0) (by simpa [sH] using h1) (by simp [sH]; rw [abs_le]; constructor <;> linarith)
          rwa [dir_shift F hF c (cR 2 c σ) δ _ (by simp [cR]) (by simp [cR]) (by simp [cR] <;> ring)] at this


theorem certOKP_sound {β D η : ℚ} (hη : 0 < η) (ts : Fin 8 → CTreeP) (h : certOKP β D η ts = true) :
    ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) → DirGoodP (β : ℝ) (D : ℝ) (Tmat.mulVec u) := by
  intro u hu ⟨k, hk⟩
  simp only [certOKP, List.all_eq_true, List.mem_finRange, true_implies] at h
  have hb : ∀ i : Fin 3, |u (k.succAbove i)| ≤ (((1 : ℚ)) : ℝ) := fun i => by simpa using hu _
  rcases (abs_eq zero_le_one).mp hk with hp | hm
  · have hf := h ⟨2 * k.val, by omega⟩
    have hfk : facetK ⟨2 * k.val, by omega⟩ = k := by ext; simp [facetK]
    have hfs : facetS ⟨2 * k.val, by omega⟩ = true := by simp [facetS]
    rw [hfk, hfs] at hf
    have := treeOKP_sound hη (mkFacet k true) (mkFacet_affine k true) _ ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ hf
      (fun i => u (k.succAbove i)) (hb 0) (hb 1) (hb 2)
    rw [dir_eq k true u (by simpa using hp)]
    simpa using this
  · have hf := h ⟨2 * k.val + 1, by omega⟩
    have hfk : facetK ⟨2 * k.val + 1, by omega⟩ = k := by ext; simp [facetK]; omega
    have hfs : facetS ⟨2 * k.val + 1, by omega⟩ = false := by simp [facetS]
    rw [hfk, hfs] at hf
    have := treeOKP_sound hη (mkFacet k false) (mkFacet_affine k false) _ ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ hf
      (fun i => u (k.succAbove i)) (hb 0) (hb 1) (hb 2)
    rw [dir_eq k false u (by simpa using hm)]
    simpa using this

end P7Chk

#print axioms P7Chk.certOKP_sound
