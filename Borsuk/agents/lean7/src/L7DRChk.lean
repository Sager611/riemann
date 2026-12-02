import L7T4

/-! # DR5TREE checker (agent lean7): dr5's LP-method direction trees (LEAN_IFACE.md v3 §3, ref_check.py)

Computable part over ℚ. Data are parsed at run time from the certificate text (native_decide evaluates the checker);
the soundness proof (L7DRSound) is about the checker on arbitrary data. Trees: the 8-way splits of the file are
stored as binary splits on the free axes 0, 1, 2 (lean6's T4Chk conventions: V3 centre/half-widths, corner signs).
All vectors and matrices used in loops are arrays wrapped in structures (computed once; no closures re-evaluated). -/

namespace DRC
open T4Chk

/-! ## 1. Arrays -/

/-- A vector (or a row-major matrix) of rationals. -/
structure AV where
  a : Array ℚ

@[inline] def AV.g (v : AV) (i : ℕ) : ℚ := v.a.getD i 0
def AV.ofFn {n : ℕ} (f : Fin n → ℚ) : AV := ⟨Array.ofFn f⟩

/-- 4-vector access, 4×4 access, 11×4×4 access, 11×4 access. -/
@[inline] def AV.v4 (v : AV) (j : Fin 4) : ℚ := v.g j.val
@[inline] def AV.m44 (v : AV) (j l : Fin 4) : ℚ := v.g (4 * j.val + l.val)
@[inline] def AV.e (v : AV) (k : Fin 11) (j l : Fin 4) : ℚ := v.g (16 * k.val + 4 * j.val + l.val)
@[inline] def AV.c (v : AV) (k : Fin 11) (j : Fin 4) : ℚ := v.g (4 * k.val + j.val)
@[inline] def AV.v11 (v : AV) (k : Fin 11) : ℚ := v.g k.val

def mk4 (f : Fin 4 → ℚ) : AV := AV.ofFn f
def mk11 (f : Fin 11 → ℚ) : AV := AV.ofFn f
def mk44 (f : Fin 4 → Fin 4 → ℚ) : AV := AV.ofFn (fun t : Fin 16 => f ⟨t.val / 4, by omega⟩ ⟨t.val % 4, by omega⟩)
def mkE (f : Fin 11 → Fin 4 → Fin 4 → ℚ) : AV :=
  AV.ofFn (fun t : Fin 176 => f ⟨t.val / 16, by omega⟩ ⟨t.val % 16 / 4, by omega⟩ ⟨t.val % 4, by omega⟩)
def mkC (f : Fin 11 → Fin 4 → ℚ) : AV := AV.ofFn (fun t : Fin 44 => f ⟨t.val / 4, by omega⟩ ⟨t.val % 4, by omega⟩)

def qmax (a b : ℚ) : ℚ := if a ≤ b then b else a
def qmin (a b : ℚ) : ℚ := if a ≤ b then a else b
def qabs (a : ℚ) : ℚ := if a < 0 then -a else a

def sum11 {α : Type} [Add α] (f : Fin 11 → α) : α :=
  f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 + f 7 + f 8 + f 9 + f 10

def sumL {α : Type} [AddCommMonoid α] : List α → α
  | [] => 0
  | a :: l => a + sumL l

/-- Bilinear form with a 4×4 matrix M (row-major array) and 4-vectors x, y (arrays). -/
def qf4 (M x y : AV) : ℚ :=
  x.v4 0 * (M.m44 0 0 * y.v4 0 + M.m44 0 1 * y.v4 1 + M.m44 0 2 * y.v4 2 + M.m44 0 3 * y.v4 3) +
  x.v4 1 * (M.m44 1 0 * y.v4 0 + M.m44 1 1 * y.v4 1 + M.m44 1 2 * y.v4 2 + M.m44 1 3 * y.v4 3) +
  x.v4 2 * (M.m44 2 0 * y.v4 0 + M.m44 2 1 * y.v4 1 + M.m44 2 2 * y.v4 2 + M.m44 2 3 * y.v4 3) +
  x.v4 3 * (M.m44 3 0 * y.v4 0 + M.m44 3 1 * y.v4 1 + M.m44 3 2 * y.v4 2 + M.m44 3 3 * y.v4 3)

/-- The bilinear form with the k-th matrix of an 11 × 4 × 4 array. -/
def qfE (E : AV) (k : Fin 11) (x y : AV) : ℚ :=
  x.v4 0 * (E.e k 0 0 * y.v4 0 + E.e k 0 1 * y.v4 1 + E.e k 0 2 * y.v4 2 + E.e k 0 3 * y.v4 3) +
  x.v4 1 * (E.e k 1 0 * y.v4 0 + E.e k 1 1 * y.v4 1 + E.e k 1 2 * y.v4 2 + E.e k 1 3 * y.v4 3) +
  x.v4 2 * (E.e k 2 0 * y.v4 0 + E.e k 2 1 * y.v4 1 + E.e k 2 2 * y.v4 2 + E.e k 2 3 * y.v4 3) +
  x.v4 3 * (E.e k 3 0 * y.v4 0 + E.e k 3 1 * y.v4 1 + E.e k 3 2 * y.v4 2 + E.e k 3 3 * y.v4 3)

/-! ## 2. Configuration data: pairs, cell frames, Gram matrices, rules -/

/-- The ten pairs (a < b) in dr5's order PR = (01,02,03,04,12,13,14,23,24,34). -/
def pA : Fin 10 → Fin 5 := ![0, 0, 0, 0, 1, 1, 1, 2, 2, 3]
def pB : Fin 10 → Fin 5 := ![1, 2, 3, 4, 2, 3, 4, 3, 4, 4]
/-- Index of the pair {a, b} (a ≠ b). -/
def pIdx (a b : Fin 5) : Fin 10 :=
  ![![0, 0, 1, 2, 3], ![0, 0, 4, 5, 6], ![1, 4, 0, 7, 8], ![2, 5, 7, 0, 9], ![3, 6, 8, 9, 0]] a b

/-- Cell frame: 0 ↦ i, j + 1 ↦ the j-th other index (ascending). -/
def cellPerm (i : Fin 5) : Fin 5 → Fin 5 := Fin.cons i (Fin.succAbove i)

/-- Gram matrix of the cell frame from the defects s (any field). -/
def Egram {α : Type} [Field α] (i : Fin 5) (s : Fin 10 → α) (j l : Fin 4) : α :=
  if j = l then 1 - s (pIdx (cellPerm i 0) (cellPerm i j.succ))
  else ((1 - s (pIdx (cellPerm i 0) (cellPerm i j.succ))) + (1 - s (pIdx (cellPerm i 0) (cellPerm i l.succ)))
    - (1 - s (pIdx (cellPerm i j.succ) (cellPerm i l.succ)))) / 2

def unitS (k : Fin 11) : Fin 10 → ℚ := fun k' => if k'.val = k.val then 1 else 0

/-- E(y) = Ez + Σ_k y_k Ey_k for the cell i. -/
def Ez (i : Fin 5) (j l : Fin 4) : ℚ := Egram i (fun _ => 0) j l
def Ey (i : Fin 5) (k : Fin 11) (j l : Fin 4) : ℚ := Egram i (unitS k) j l - Egram i (fun _ => 0) j l

/-- The rule of a slice: W_a(y) = W0 a + Σ_k Wm a k y_k (dr5's RULE BH BL GL KAP K0, sorted labels). -/
def Dm (a : Fin 5) (k : Fin 11) : ℚ := if h : k.val < 10 then (if pA ⟨k, h⟩ = a ∨ pB ⟨k, h⟩ = a then 1 else 0) else 0
def W0 (rule : Fin 5 → ℚ) (a : Fin 5) : ℚ := if a.val ≤ 1 then rule 4 else 0
def Wm (rule : Fin 5 → ℚ) (a : Fin 5) (k : Fin 11) : ℚ :=
  if a.val ≤ 1 then rule 1 * (Dm 0 k + Dm 1 k) / 2 + rule 2 * Dm a k + (if k.val = 0 then rule 3 else 0)
  else rule 0 * Dm a k
def c0v (rule : Fin 5 → ℚ) (i : Fin 5) (j : Fin 4) : ℚ := (W0 rule (cellPerm i j.succ) - W0 rule (cellPerm i 0)) / 2
def cyv (rule : Fin 5 → ℚ) (i : Fin 5) (k : Fin 11) (j : Fin 4) : ℚ :=
  (Wm rule (cellPerm i j.succ) k - Wm rule (cellPerm i 0) k) / 2

/-! ## 3. Certificate data -/

/-- Multipliers (ν, θ, θ₀₀) of one side (integers / 2^24 in the file). -/
structure Mlt where
  n0 : ℚ
  n1 : ℚ
  n2 : ℚ
  n3 : ℚ
  h0 : ℚ
  h1 : ℚ
  h2 : ℚ
  h3 : ℚ
  t : ℚ

def Mlt.T (m : Mlt) : ℚ := m.h0 + m.h1 + m.h2 + m.h3 + m.t
def Mlt.ok (m : Mlt) : Bool :=
  decide (0 ≤ m.n0) && decide (0 ≤ m.n1) && decide (0 ≤ m.n2) && decide (0 ≤ m.n3) &&
  decide (0 ≤ m.h0) && decide (0 ≤ m.h1) && decide (0 ≤ m.h2) && decide (0 ≤ m.h3) && decide (0 ≤ m.t) &&
  decide (0 < m.T)

/-- A bound certificate (z = false) or a phase-1 emptiness certificate (z = true): pairs (row, u). -/
structure PCert where
  z : Bool
  ent : List (ℕ × ℚ)

structure Cnr where
  mp : Mlt
  mm : Mlt
  r0 : ℚ
  r1 : ℚ
  K : ℕ
  pcs : List PCert

inductive DTree where
  | leaf (cs : List Cnr)
  | node (ax : Fin 3) (l r : DTree)

/-- One row R·y ≤ H over y ∈ ℝ¹¹ (R as an 11-array). -/
structure Row where
  R : AV
  H : ℚ

def row0 : Row := ⟨⟨#[]⟩, 0⟩

/-! ## 4. Certificates -/

def entPos (ent : List (ℕ × ℚ)) : Bool := ent.all fun p => decide (0 < p.2)

/-- e = c - Σ u_i R_i as an 11-array. -/
def eVec (rowAt : ℕ → Row) (c : AV) (ent : List (ℕ × ℚ)) : AV :=
  mk11 fun k => c.v11 k - sumL (ent.map fun p => p.2 * (rowAt p.1).R.v11 k)

/-- Bound certificate value: c0 + Σ u_i H_i + Σ_k max(e_k lo_k, e_k hi_k). -/
def certVal (rowAt : ℕ → Row) (c0 : ℚ) (c : AV) (ent : List (ℕ × ℚ)) (lo hi : AV) : ℚ :=
  let e := eVec rowAt c ent
  c0 + sumL (ent.map fun p => p.2 * (rowAt p.1).H) + sum11 (fun k => qmax (e.v11 k * lo.v11 k) (e.v11 k * hi.v11 k))

/-- Phase-1 value (t ∈ [0, 1]); negative ⇒ the rows and the box have no common point. -/
def certVal1 (rowAt : ℕ → Row) (ent : List (ℕ × ℚ)) (lo hi : AV) : ℚ :=
  certVal rowAt 0 (mk11 fun _ => 0) ent lo hi + qmax 0 (-1 + sumL (ent.map Prod.snd))

/-! ## 5. Corner, leaf, tree -/

/-- Per-file context: cell i, rows (Q_j facets, Σs row, PSD rows), y-box, T, Gram data, offsets. -/
structure Ctx where
  cell : Fin 5
  rows : Array Row
  ylo : AV
  yhi : AV
  T : AV
  E0 : AV
  EY : AV
  c0 : AV
  cy : AV

def Ctx.rowAt (C : Ctx) (i : ℕ) : Row := C.rows.getD i row0

/-- G(x; m)(y) = g0 + Σ_k g_k y_k (LEAN_CERT S6 with E(y), c(y) affine), x a 4-array. -/
def gAff (C : Ctx) (x : AV) (m : Mlt) : ℚ × AV :=
  let w : AV := mk4 fun a => x.v4 a + ![m.n0, m.n1, m.n2, m.n3] a - 2 * ![m.h0, m.h1, m.h2, m.h3] a
  let T := m.T
  (qf4 C.E0 w w / (4 * T)
      + (w.v4 0 * C.E0.m44 0 0 + w.v4 1 * C.E0.m44 1 1 + w.v4 2 * C.E0.m44 2 2 + w.v4 3 * C.E0.m44 3 3) / 2
      - (m.n0 * C.c0.v4 0 + m.n1 * C.c0.v4 1 + m.n2 * C.c0.v4 2 + m.n3 * C.c0.v4 3) + T,
   mk11 fun k =>
    qfE C.EY k w w / (4 * T)
      + (w.v4 0 * C.EY.e k 0 0 + w.v4 1 * C.EY.e k 1 1 + w.v4 2 * C.EY.e k 2 2 + w.v4 3 * C.EY.e k 3 3) / 2
      - (m.n0 * C.cy.c k 0 + m.n1 * C.cy.c k 1 + m.n2 * C.cy.c k 2 + m.n3 * C.cy.c k 3))

/-- Range of an affine function over the y-box. -/
def rngLo (C : Ctx) (c0 : ℚ) (c : AV) : ℚ := c0 + sum11 (fun k => qmin (c.v11 k * C.ylo.v11 k) (c.v11 k * C.yhi.v11 k))
def rngHi (C : Ctx) (c0 : ℚ) (c : AV) : ℚ := c0 + sum11 (fun k => qmax (c.v11 k * C.ylo.v11 k) (c.v11 k * C.yhi.v11 k))

def pc0 : PCert := ⟨false, []⟩

/-- Rows of a piece: the file rows, then n(y) ≤ rb², then -n(y) ≤ -ra². -/
def pieceRow (C : Ctx) (n0 : ℚ) (nk nkm : AV) (ra rb : ℚ) (i : ℕ) : Row :=
  if i < C.rows.size then C.rowAt i
  else if i = C.rows.size then ⟨nk, rb ^ 2 - n0⟩
  else if i = C.rows.size + 1 then ⟨nkm, n0 - ra ^ 2⟩ else row0

/-- One piece claim. -/
def pieceOK (C : Ctx) (g0 : ℚ) (g : AV) (n0 : ℚ) (nk nkm : AV) (dl0 : ℚ) (dlk : AV) (dmax ra rb : ℚ)
    (pc : PCert) : Bool :=
  let io := 2 / (ra + rb)
  let cc := dmax * qmax (qabs (1 / ra - io)) (qabs (1 / rb - io))
  let l0 := ra + (n0 - ra ^ 2) / (ra + rb) + dl0 * io - cc
  let c := mk11 fun k => g.v11 k - (nk.v11 k / (ra + rb) + dlk.v11 k * io)
  entPos pc.ent &&
    (if pc.z then decide (certVal1 (pieceRow C n0 nk nkm ra rb) pc.ent C.ylo C.yhi < 0)
     else decide (certVal (pieceRow C n0 nk nkm ra rb) (g0 - l0) c pc.ent C.ylo C.yhi < 0))

/-- Corner check; x and d0 are 4-arrays. -/
def cornerOK (C : Ctx) (x d0 : AV) (cn : Cnr) : Bool :=
  cn.mp.ok && cn.mm.ok &&
  (let gp := gAff C x cn.mp
   let gm := gAff C (mk4 fun a => -x.v4 a) cn.mm
   let g := mk11 fun k => gp.2.v11 k + gm.2.v11 k
   let n0 := qf4 C.E0 d0 d0
   let nk := mk11 fun k => qfE C.EY k d0 d0
   let nkm := mk11 fun k => -nk.v11 k
   let dl := mk4 fun a => x.v4 a - d0.v4 a
   let dl0 := qf4 C.E0 d0 dl
   let dlk := mk11 fun k => qfE C.EY k d0 dl
   let nlo := rngLo C n0 nk
   let nhi := rngHi C n0 nk
   let dmax := qmax (qabs (rngLo C dl0 dlk)) (qabs (rngHi C dl0 dlk))
   decide (0 < nlo) && decide (0 < cn.r0) && decide (cn.r0 ≤ cn.r1) && decide (cn.r0 ^ 2 ≤ nlo) &&
     decide (nhi ≤ cn.r1 ^ 2) && decide (1 ≤ cn.K) &&
     (List.range cn.K).all fun i =>
       pieceOK C (gp.1 + gm.1) g n0 nk nkm dl0 dlk dmax (cn.r0 + (cn.r1 - cn.r0) * i / cn.K)
         (cn.r0 + (cn.r1 - cn.r0) * (i + 1) / cn.K) (cn.pcs.getD i pc0))

/-- T applied to a point of the cube (general 4×4 matrix, row-major array). -/
def TQ4 (T : AV) (u : U4) : AV :=
  mk4 fun a => T.m44 a 0 * u.x0 + T.m44 a 1 * u.x1 + T.m44 a 2 * u.x2 + T.m44 a 3 * u.x3

def cnr0 : Cnr := ⟨⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩, ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩, 0, 0, 0, []⟩

def leafOK (C : Ctx) (k : Fin 4) (c σ : V3) (cs : List Cnr) : Bool :=
  let d0 := TQ4 C.T (insQ k (-1) c)
  (List.finRange 8).all fun i => cornerOK C (TQ4 C.T (insQ k (-1) (corner c σ i))) d0 (cs.getD i cnr0)

def treeOK (C : Ctx) (k : Fin 4) : V3 → V3 → DTree → Bool
  | c, σ, .leaf cs => leafOK C k c σ cs
  | c, σ, .node ax l r => treeOK C k (cL ax c σ) (sH ax σ) l && treeOK C k (cR ax c σ) (sH ax σ) r

/-! ## 6. DR5Q data and the file check -/

structure SliceQ where
  t0 : ℚ
  t1 : ℚ
  beta : List ℚ
  blo : Fin 11 → ℚ
  bhi : Fin 11 → ℚ
  rule : Fin 5 → ℚ

structure QData where
  D : ℚ
  dirs : List (Fin 10 → ℚ)
  slices : List SliceQ

def slice0 : SliceQ := ⟨0, 0, [], fun _ => 0, fun _ => 0, fun _ => 0⟩

/-- Q_j rows as (coefficients, bound): 65 facets DIR_c · s ≤ BETA_c, then -Σ s ≤ -D. -/
def qRowsF (Q : QData) (j : ℕ) : List ((Fin 11 → ℚ) × ℚ) :=
  (List.zipWith (fun (c : Fin 10 → ℚ) (b : ℚ) =>
      ((fun k : Fin 11 => if h : k.val < 10 then c ⟨k, h⟩ else 0), b)) Q.dirs (Q.slices.getD j slice0).beta) ++
    [((fun k : Fin 11 => if k.val < 10 then -1 else 0), -Q.D)]

/-- PSD row of v: -Σ_k v_a v_b s_k - (Σ v)² r ≤ -Σ_k v_a v_b. -/
def psdRowF (v : Fin 5 → ℚ) : (Fin 11 → ℚ) × ℚ :=
  ((fun k : Fin 11 => if h : k.val < 10 then -(v (pA ⟨k, h⟩) * v (pB ⟨k, h⟩))
      else -((v 0 + v 1 + v 2 + v 3 + v 4) ^ 2)),
   -(v 0 * v 1 + v 0 * v 2 + v 0 * v 3 + v 0 * v 4 + v 1 * v 2 + v 1 * v 3 + v 1 * v 4 + v 2 * v 3 + v 2 * v 4
      + v 3 * v 4))

def toRow (r : (Fin 11 → ℚ) × ℚ) : Row := ⟨mk11 r.1, r.2⟩

structure TreeFile where
  slice : ℕ
  cell : ℕ
  T : Fin 4 → Fin 4 → ℚ
  ylo : Fin 11 → ℚ
  yhi : Fin 11 → ℚ
  psd : List (Fin 5 → ℚ)
  ycert : List PCert
  facets : List DTree

def TreeFile.rowsF (Q : QData) (F : TreeFile) : List ((Fin 11 → ℚ) × ℚ) := qRowsF Q F.slice ++ F.psd.map psdRowF

def TreeFile.ctx (Q : QData) (F : TreeFile) (i : Fin 5) : Ctx :=
  let rule := (Q.slices.getD F.slice slice0).rule
  ⟨i, ((F.rowsF Q).map toRow).toArray, mk11 F.ylo, mk11 F.yhi, mk44 F.T,
    mk44 (Ez i), mkE (Ey i), mk4 (c0v rule i), mkC (cyv rule i)⟩

def unitV (k : Fin 11) (s : ℚ) : AV := mk11 fun k' => if k' = k then s else 0

/-- YCERT: Q_j ∩ BOUNDS ⊆ YBOX (22 bound certificates over the file rows, box = BOUNDS). -/
def ycertOK (Q : QData) (F : TreeFile) (C : Ctx) : Bool :=
  let S := Q.slices.getD F.slice slice0
  let lo := mk11 S.blo
  let hi := mk11 S.bhi
  (List.finRange 11).all fun k =>
    (let pc := F.ycert.getD (2 * k.val) pc0
     entPos pc.ent && !pc.z && decide (certVal C.rowAt 0 (unitV k 1) pc.ent lo hi ≤ F.yhi k)) &&
    (let pc := F.ycert.getD (2 * k.val + 1) pc0
     entPos pc.ent && !pc.z && decide (certVal C.rowAt 0 (unitV k (-1)) pc.ent lo hi ≤ -F.ylo k))

/-- Inverse of a 4×4 matrix by cofactors (only the check T·T⁻¹ = 1 below matters for soundness). -/
def det3 (a b c d e f g h i : ℚ) : ℚ := a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
def minor3 (T : AV) (a b : Fin 4) : ℚ :=
  let m := fun (i j : Fin 3) => T.m44 (a.succAbove i) (b.succAbove j)
  det3 (m 0 0) (m 0 1) (m 0 2) (m 1 0) (m 1 1) (m 1 2) (m 2 0) (m 2 1) (m 2 2)
def sgn4 (a : Fin 4) : ℚ := if a.val % 2 = 0 then 1 else -1
def detT (T : AV) : ℚ := T.m44 0 0 * minor3 T 0 0 - T.m44 0 1 * minor3 T 0 1 + T.m44 0 2 * minor3 T 0 2
  - T.m44 0 3 * minor3 T 0 3
def invT (T : AV) : AV := mk44 fun b a => sgn4 a * sgn4 b * minor3 T a b / detT T
def invOK (T : AV) : Bool :=
  let Ti := invT T
  (List.finRange 4).all fun a => (List.finRange 4).all fun c =>
    decide (T.m44 a 0 * Ti.m44 0 c + T.m44 a 1 * Ti.m44 1 c + T.m44 a 2 * Ti.m44 2 c + T.m44 a 3 * Ti.m44 3 c
      = if a = c then 1 else 0)

def dtree0 : DTree := .leaf []

/-- **The file check** for slice j, cell i. -/
def treeFileOK (Q : QData) (j : ℕ) (i : Fin 5) (F : TreeFile) : Bool :=
  let C := F.ctx Q i
  decide (F.slice = j) && decide (F.cell = i.val) && ycertOK Q F C && invOK C.T &&
  (List.finRange 4).all fun k => treeOK C k ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (F.facets.getD k dtree0)


/-! ## 7. Parsers -/

def pow2 (e : ℕ) : ℚ := (2 : ℚ) ^ e

def tokI (t : String) : ℤ := t.toInt?.getD 0

def take1 : List String → Option (String × List String)
  | t :: r => some (t, r)
  | [] => none

def expect (s : String) : List String → Option (List String)
  | t :: r => if t = s then some r else none
  | [] => none

def takeN : ℕ → List String → Option (List String × List String)
  | 0, ts => some ([], ts)
  | n + 1, t :: r => do
      let (l, r') ← takeN n r
      pure (t :: l, r')
  | _ + 1, [] => none

def qsOf (l : List String) (e : ℕ) : List ℚ := l.map fun t => (tokI t : ℚ) / pow2 e

def fnOf (n : ℕ) (l : List ℚ) : Fin n → ℚ := fun k => l.getD k.val 0

def parseEnt (ms : ℕ) : ℕ → List String → Option (List (ℕ × ℚ) × List String)
  | 0, ts => some ([], ts)
  | n + 1, a :: b :: r => do
      let (l, r') ← parseEnt ms n r
      pure ((a.toNat?.getD 0, (tokI b : ℚ) / pow2 ms) :: l, r')
  | _ + 1, _ => none

def parseCert (ms : ℕ) (ts : List String) : Option (PCert × List String) := do
  let (k, r) ← take1 ts
  let (n, r) ← take1 r
  let (l, r) ← parseEnt ms (n.toNat?.getD 0) r
  if k = "U" then pure (⟨false, l⟩, r) else if k = "Z" then pure (⟨true, l⟩, r) else none

def parseCerts (ms : ℕ) : ℕ → List String → Option (List PCert × List String)
  | 0, ts => some ([], ts)
  | n + 1, ts => do
      let (c, r) ← parseCert ms ts
      let (l, r') ← parseCerts ms n r
      pure (c :: l, r')

def mltOf (l : List ℚ) : Mlt :=
  ⟨l.getD 0 0, l.getD 1 0, l.getD 2 0, l.getD 3 0, l.getD 4 0, l.getD 5 0, l.getD 6 0, l.getD 7 0, l.getD 8 0⟩

def parseCorner (ms : ℕ) (ts : List String) : Option (Cnr × List String) := do
  let r ← expect "M" ts
  let (ml, r) ← takeN 18 r
  let r ← expect "R" r
  let (r0, r) ← take1 r
  let (r1, r) ← take1 r
  let (kk, r) ← take1 r
  let K := kk.toNat?.getD 0
  let (pcs, r) ← parseCerts ms K r
  let q := qsOf ml 24
  pure (⟨mltOf q, mltOf (q.drop 9), (tokI r0 : ℚ) / pow2 20, (tokI r1 : ℚ) / pow2 20, K, pcs⟩, r)

def parseCorners (ms : ℕ) : ℕ → List String → Option (List Cnr × List String)
  | 0, ts => some ([], ts)
  | n + 1, ts => do
      let (c, r) ← parseCorner ms ts
      let (l, r') ← parseCorners ms n r
      pure (c :: l, r')

/-- 8-way node ↦ binary splits on the free axes 0, 1, 2 (child a = bits (a₀ a₁ a₂), bit q = plus side). -/
def bin8 (ch : List DTree) : DTree :=
  let g := fun i => ch.getD i dtree0
  .node 0 (.node 1 (.node 2 (g 0) (g 4)) (.node 2 (g 2) (g 6))) (.node 1 (.node 2 (g 1) (g 5)) (.node 2 (g 3) (g 7)))

mutual
def parseTree (ms : ℕ) : ℕ → List String → Option (DTree × List String)
  | 0, _ => none
  | fuel + 1, ts => do
      let (t, r) ← take1 ts
      if t = "L" then
        let (cs, r) ← parseCorners ms 8 r
        pure (.leaf cs, r)
      else if t = "N" then
        let (ch, r) ← parseKids ms fuel 8 r
        pure (bin8 ch, r)
      else none
def parseKids (ms : ℕ) : ℕ → ℕ → List String → Option (List DTree × List String)
  | _, 0, ts => some ([], ts)
  | 0, _ + 1, _ => none
  | fuel + 1, n + 1, ts => do
      let (t, r) ← parseTree ms fuel ts
      let (l, r') ← parseKids ms fuel n r
      pure (t :: l, r')
end

def parseFacets (ms : ℕ) : ℕ → ℕ → List String → Option (List DTree × List String)
  | _, 0, ts => some ([], ts)
  | fuel, n + 1, ts => do
      let r ← expect "FACET" ts
      let (_, r) ← take1 r
      let (t, r) ← parseTree ms fuel r
      let (l, r') ← parseFacets ms fuel n r
      pure (t :: l, r')

def parsePsd : ℕ → List String → Option (List (Fin 5 → ℚ) × List String)
  | 0, ts => some ([], ts)
  | n + 1, ts => do
      let r ← expect "P" ts
      let (v, r) ← takeN 5 r
      let (l, r') ← parsePsd n r
      pure (fnOf 5 (qsOf v 20) :: l, r')

def toks (s : String) : List String := ((s.replace "\n" " ").splitOn " ").filter (· ≠ "")

def parseTreeFile (s : String) : Option TreeFile := do
  let ts := toks s
  let r ← expect "DR5TREE" ts
  let r ← expect "2" r
  let r ← expect "SLICE" r
  let (j, r) ← take1 r
  let r ← expect "CELL" r
  let (ci, r) ← take1 r
  let r ← expect "T" r
  let (tl, r) ← takeN 16 r
  let r ← expect "YBOX" r
  let (yb, r) ← takeN 22 r
  let r ← expect "NPSD" r
  let (np, r) ← take1 r
  let (ps, r) ← parsePsd (np.toNat?.getD 0) r
  let r ← expect "MS" r
  let (ms, r) ← take1 r
  let msn := ms.toNat?.getD 0
  let r ← expect "YCERT" r
  let (yc, r) ← parseCerts msn 22 r
  let (fs, r) ← parseFacets msn (r.length + 1) 4 r
  let r ← expect "END" r
  if r = [] then
    let tq := qsOf tl 24
    let ybq := qsOf yb 30
    pure ⟨j.toNat?.getD 0, ci.toNat?.getD 0, fun a b => tq.getD (4 * a.val + b.val) 0,
      fun k => ybq.getD (2 * k.val) 0, fun k => ybq.getD (2 * k.val + 1) 0, ps, yc, fs⟩
  else none

def treeFile0 : TreeFile := ⟨0, 0, fun _ _ => 0, fun _ => 0, fun _ => 0, [], [], []⟩

def parseQSlices (nd : ℕ) : ℕ → List String → Option (List SliceQ × List String)
  | 0, ts => some ([], ts)
  | n + 1, ts => do
      let r ← expect "SLICE" ts
      let (_, r) ← take1 r
      let (a, r) ← take1 r
      let (b, r) ← take1 r
      let (c, r) ← take1 r
      let (d, r) ← take1 r
      let r ← expect "BETA" r
      let (bl, r) ← takeN nd r
      let r ← expect "BOUNDS" r
      let (bd, r) ← takeN 22 r
      let r ← expect "RULE" r
      let (ru, r) ← takeN 5 r
      let bq := qsOf bd 30
      let s : SliceQ := ⟨(tokI a : ℚ) / (tokI b : ℚ), (tokI c : ℚ) / (tokI d : ℚ), qsOf bl 24,
        fun k => bq.getD (2 * k.val) 0, fun k => bq.getD (2 * k.val + 1) 0, fnOf 5 (qsOf ru 12)⟩
      let (l, r') ← parseQSlices nd n r
      pure (s :: l, r')

def parseDirs : ℕ → List String → Option (List (Fin 10 → ℚ) × List String)
  | 0, ts => some ([], ts)
  | n + 1, ts => do
      let r ← expect "DIR" ts
      let (v, r) ← takeN 10 r
      let (l, r') ← parseDirs n r
      pure (fnOf 10 (qsOf v 0) :: l, r')

def parseQ (s : String) : Option QData := do
  let ts := toks s
  let r ← expect "DR5Q" ts
  let r ← expect "1" r
  let r ← expect "DNUM" r
  let (dn, r) ← take1 r
  let (de, r) ← take1 r
  let r ← expect "NDIR" r
  let (nd, r) ← take1 r
  let ndn := nd.toNat?.getD 0
  let (ds, r) ← parseDirs ndn r
  let r ← expect "NSLICE" r
  let (ns, r) ← take1 r
  let (sl, r) ← parseQSlices ndn (ns.toNat?.getD 0) r
  let r ← expect "END" r
  if r = [] then pure ⟨(tokI dn : ℚ) / pow2 (de.toNat?.getD 0), ds, sl⟩ else none

def qdata0 : QData := ⟨0, [], []⟩

end DRC

