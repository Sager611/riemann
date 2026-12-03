import KQCore

/-! # KP7Core (agent kern): kernel-friendly mirror of lean4's power-cell checker P7Chk (certOKP)

Same definitions as P7Chk in P7Pow_3795.lean (= module L7Pow) at α = ℚ, with every rational replaced by a KQ.
KP7Bridge proves that each function equals the P7Chk function after decoding. Core only. -/

namespace Kern.P7
open Kern

local infixl:65 " +' " => KQ.add
local infixl:65 " -' " => KQ.sub
local infixl:70 " *' " => KQ.mul
local infixl:70 " /' " => KQ.div

structure V3 where
  x0 : KQ
  x1 : KQ
  x2 : KQ

structure V4 where
  x0 : KQ
  x1 : KQ
  x2 : KQ
  x3 : KQ

structure M4 where
  r0 : V4
  r1 : V4
  r2 : V4
  r3 : V4

structure Facet where
  k : Fin 4
  s : Bool
  c0 : V4
  c1 : V4
  c2 : V4

structure MultP where
  nu1 : V4
  th1 : V4
  t1 : KQ
  nu2 : V4
  th2 : V4
  t2 : KQ

inductive CTreeP where
  | leaf (m : MultP)
  | node (ax : Fin 3) (l r : CTreeP)

/-- Literal (p - n) / (2^e (q + 1)). -/
def mkq (p n e q : Nat) : KQ := ⟨p, n, e, Nat.succ q, Nat.succ_pos q⟩

def two : KQ := KQ.nat 2
def four : KQ := KQ.nat 4
/-- 6/7 and -1/7. -/
def s67 : KQ := ⟨6, 0, 0, 7, by decide⟩
def m17 : KQ := ⟨0, 1, 0, 7, by decide⟩

/-- |x| -/
noncomputable def KQ.abs (x : KQ) : KQ := Bool.rec (motive := fun _ => KQ) (KQ.neg x) x (Nat.ble x.n x.p)

def V4.ofFn (f : Fin 4 → KQ) : V4 := ⟨f 0, f 1, f 2, f 3⟩
def M4.ofFn (f : Fin 4 → Fin 4 → KQ) : M4 := ⟨V4.ofFn (f 0), V4.ofFn (f 1), V4.ofFn (f 2), V4.ofFn (f 3)⟩

noncomputable def V4.dot (x y : V4) : KQ := x.x0 *' y.x0 +' x.x1 *' y.x1 +' x.x2 *' y.x2 +' x.x3 *' y.x3
noncomputable def V4.sum (x : V4) : KQ := x.x0 +' x.x1 +' x.x2 +' x.x3
noncomputable def V4.add (x y : V4) : V4 := ⟨x.x0 +' y.x0, x.x1 +' y.x1, x.x2 +' y.x2, x.x3 +' y.x3⟩
noncomputable def V4.sub (x y : V4) : V4 := ⟨x.x0 -' y.x0, x.x1 -' y.x1, x.x2 -' y.x2, x.x3 -' y.x3⟩
def V4.smul (a : KQ) (x : V4) : V4 := ⟨a *' x.x0, a *' x.x1, a *' x.x2, a *' x.x3⟩
def V4.hmul (x y : V4) : V4 := ⟨x.x0 *' y.x0, x.x1 *' y.x1, x.x2 *' y.x2, x.x3 *' y.x3⟩
noncomputable def V4.abs (x : V4) : V4 := ⟨KQ.abs x.x0, KQ.abs x.x1, KQ.abs x.x2, KQ.abs x.x3⟩
def V4.neg (x : V4) : V4 := ⟨KQ.neg x.x0, KQ.neg x.x1, KQ.neg x.x2, KQ.neg x.x3⟩
noncomputable def M4.mulV (M : M4) (x : V4) : V4 := ⟨M.r0.dot x, M.r1.dot x, M.r2.dot x, M.r3.dot x⟩
def M4.diag (M : M4) : V4 := ⟨M.r0.x0, M.r1.x1, M.r2.x2, M.r3.x3⟩

noncomputable def mask1 (r v : KQ) : KQ := Bool.rec (motive := fun _ => KQ) KQ.one KQ.zero (KQ.le r v)
noncomputable def maskV (rad ν : V4) : V4 :=
  ⟨mask1 rad.x0 ν.x0, mask1 rad.x1 ν.x1, mask1 rad.x2 ν.x2, mask1 rad.x3 ν.x3⟩

noncomputable def Qmul (E : M4) (P1 P2 : V4) (Θ1 Θ2 : KQ) (x : V4) : V4 :=
  ((P1.hmul (E.mulV (P1.hmul x))).smul (KQ.one /' (four *' Θ1))).add
    ((P2.hmul (E.mulV (P2.hmul x))).smul (KQ.one /' (four *' Θ2)))

noncomputable def lcRad (F : Facet) (σ : V3) : V4 :=
  ((F.c0.abs.smul σ.x0).add (F.c1.abs.smul σ.x1)).add (F.c2.abs.smul σ.x2)

noncomputable def MultP.T1 (m : MultP) : KQ := m.th1.sum +' m.t1
noncomputable def MultP.T2 (m : MultP) : KQ := m.th2.sum +' m.t2
noncomputable def lpW1 (d0 : V4) (m : MultP) : V4 := (d0.add m.nu1).sub (m.th1.smul two)
noncomputable def lpW2 (d0 : V4) (m : MultP) : V4 := (d0.neg.add m.nu2).sub (m.th2.smul two)

noncomputable def lpA (E : M4) (cv d0 : V4) (m : MultP) (n : KQ) : KQ :=
  (lpW1 d0 m).dot (E.mulV (lpW1 d0 m)) /' (four *' m.T1) +' (lpW1 d0 m).dot E.diag /' two -' m.nu1.dot cv +' m.T1 +'
  ((lpW2 d0 m).dot (E.mulV (lpW2 d0 m)) /' (four *' m.T2) +' (lpW2 d0 m).dot E.diag /' two -' m.nu2.dot cv +' m.T2) -'
  d0.dot (E.mulV d0) /' n

noncomputable def lpG (E : M4) (cv : V4) (F : Facet) (σ : V3) (d0 : V4) (m : MultP) (n : KQ) : V4 :=
  ((((maskV (lcRad F σ) m.nu1).hmul (((E.mulV (lpW1 d0 m)).smul (KQ.one /' (two *' m.T1))).add
      (E.diag.smul (KQ.one /' two)))).sub
    ((maskV (lcRad F σ) m.nu2).hmul (((E.mulV (lpW2 d0 m)).smul (KQ.one /' (two *' m.T2))).add
      (E.diag.smul (KQ.one /' two))))).sub
    ((E.mulV d0).smul (KQ.one /' n))).add (((maskV (lcRad F σ) m.nu2).sub (maskV (lcRad F σ) m.nu1)).hmul cv)

noncomputable def lpQ (E : M4) (F : Facet) (σ : V3) (m : MultP) (x : V4) : V4 :=
  Qmul E (maskV (lcRad F σ) m.nu1) (maskV (lcRad F σ) m.nu2) m.T1 m.T2 x

noncomputable def leafCoreP (E : M4) (cv : V4) (F : Facet) (d0 : V4) (σ : V3) (m : MultP) (n : KQ) : KQ :=
  let g := lpG E cv F σ d0 m n
  let q0 := lpQ E F σ m F.c0
  let q1 := lpQ E F σ m F.c1
  let q2 := lpQ E F σ m F.c2
  lpA E cv d0 m n +' (σ.x0 *' KQ.abs (F.c0.dot g) +' σ.x1 *' KQ.abs (F.c1.dot g) +' σ.x2 *' KQ.abs (F.c2.dot g)) +'
    (σ.x0 *' σ.x0 *' KQ.abs (F.c0.dot q0) +' σ.x0 *' σ.x1 *' KQ.abs (F.c0.dot q1) +'
        σ.x0 *' σ.x2 *' KQ.abs (F.c0.dot q2) +'
      (σ.x1 *' σ.x0 *' KQ.abs (F.c1.dot q0) +' σ.x1 *' σ.x1 *' KQ.abs (F.c1.dot q1) +'
        σ.x1 *' σ.x2 *' KQ.abs (F.c1.dot q2)) +'
      (σ.x2 *' σ.x0 *' KQ.abs (F.c2.dot q0) +' σ.x2 *' σ.x1 *' KQ.abs (F.c2.dot q1) +'
        σ.x2 *' σ.x2 *' KQ.abs (F.c2.dot q2)))

noncomputable def V4.nonneg (x : V4) : Bool :=
  KQ.le KQ.zero x.x0 && KQ.le KQ.zero x.x1 && KQ.le KQ.zero x.x2 && KQ.le KQ.zero x.x3

noncomputable def Tmul (x : V4) : V4 :=
  let s := m17 *' x.sum
  ⟨x.x0 +' s, x.x1 +' s, x.x2 +' s, x.x3 +' s⟩

def sgn (s : Bool) : KQ := if s then KQ.one else KQ.negNat 1

def V4.ins (k : Fin 4) (x : KQ) (c : V3) : V4 :=
  match k with
  | 0 => ⟨x, c.x0, c.x1, c.x2⟩
  | 1 => ⟨c.x0, x, c.x1, c.x2⟩
  | 2 => ⟨c.x0, c.x1, x, c.x2⟩
  | 3 => ⟨c.x0, c.x1, c.x2, x⟩

noncomputable def cL (ax : Fin 3) (c σ : V3) : V3 :=
  match ax with
  | 0 => ⟨c.x0 -' σ.x0 /' two, c.x1, c.x2⟩
  | 1 => ⟨c.x0, c.x1 -' σ.x1 /' two, c.x2⟩
  | 2 => ⟨c.x0, c.x1, c.x2 -' σ.x2 /' two⟩
noncomputable def cR (ax : Fin 3) (c σ : V3) : V3 :=
  match ax with
  | 0 => ⟨c.x0 +' σ.x0 /' two, c.x1, c.x2⟩
  | 1 => ⟨c.x0, c.x1 +' σ.x1 /' two, c.x2⟩
  | 2 => ⟨c.x0, c.x1, c.x2 +' σ.x2 /' two⟩
noncomputable def sH (ax : Fin 3) (σ : V3) : V3 :=
  match ax with
  | 0 => ⟨σ.x0 /' two, σ.x1, σ.x2⟩
  | 1 => ⟨σ.x0, σ.x1 /' two, σ.x2⟩
  | 2 => ⟨σ.x0, σ.x1, σ.x2 /' two⟩

def Tcol (j : Fin 4) : V4 := V4.ofFn (fun i => if i = j then s67 else m17)

/-- Fin.succAbove for Fin 4 (core has no succAbove). -/
def sa (k : Fin 4) (i : Fin 3) : Fin 4 := if i.val < k.val then ⟨i.val, by omega⟩ else ⟨i.val + 1, by omega⟩

def mkFacet (k : Fin 4) (s : Bool) : Facet := ⟨k, s, Tcol (sa k 0), Tcol (sa k 1), Tcol (sa k 2)⟩

def pa : Fin 10 → Fin 5
  | 0 => 0 | 1 => 0 | 2 => 0 | 3 => 0 | 4 => 1 | 5 => 1 | 6 => 1 | 7 => 2 | 8 => 2 | 9 => 3
def pb : Fin 10 → Fin 5
  | 0 => 1 | 1 => 2 | 2 => 3 | 3 => 4 | 4 => 2 | 5 => 3 | 6 => 4 | 7 => 3 | 8 => 4 | 9 => 4

noncomputable def qvQ (D : KQ) (v : Fin 11) (a b : Fin 5) : KQ :=
  if h : v = 0 then KQ.one else
    if (a = pa (v.pred h) ∧ b = pb (v.pred h)) ∨ (a = pb (v.pred h) ∧ b = pa (v.pred h)) then KQ.one -' D
    else KQ.one
noncomputable def gramQ (q : Fin 5 → Fin 5 → KQ) (j k : Fin 4) : KQ :=
  if j = k then q 0 j.succ else (q 0 j.succ +' q 0 k.succ -' q j.succ k.succ) /' two
noncomputable def vertQ (D : KQ) (v : Fin 11) : Fin 4 → Fin 4 → KQ := gramQ (qvQ D v)

/-- Integer square root (Newton from above, checked, Nat.sqrt fallback); equal to Nat.sqrt (KP7Bridge). -/
noncomputable def newton (n : Nat) (fuel : Nat) (x : Nat) : Nat :=
  Nat.rec (motive := fun _ => Nat → Nat) (fun x => x)
    (fun _ ih x => let y := Nat.div (Nat.add x (Nat.div n x)) 2
      Bool.rec (motive := fun _ => Nat) x (ih y) (Nat.blt y x)) fuel x
noncomputable def isqrt (n : Nat) : Nat :=
  let r := newton n 200 (Nat.shiftLeft 1 (Nat.add (Nat.div (Nat.log2 n) 2) 1))
  Bool.rec (motive := fun _ => Nat) (Nat.sqrt n) r
    (and (Nat.ble (Nat.mul r r) n) (Nat.blt n (Nat.mul (Nat.add r 1) (Nat.add r 1))))

/-- sqrtUp with p30 = 2^30, p60 = 4^30: ⌈N · 4^30⌉.toNat = ((p − n) · 4^30 + 2^e q − 1) / (2^e q). -/
noncomputable def sqrtUp (N : KQ) : KQ :=
  ⟨Nat.add (isqrt (Nat.div (Nat.add (Nat.mul (Nat.sub N.p N.n) (Nat.pow 4 30)) (Nat.sub (Nat.shiftLeft N.q N.e) 1))
    (Nat.shiftLeft N.q N.e))) 1, 0, 30, 1, Nat.one_pos⟩

noncomputable def defectQ (q : Fin 5 → Fin 5 → KQ) (a : Fin 5) : KQ :=
  (if (0 : Fin 5) = a then KQ.zero else KQ.one -' q a 0) +' (if (1 : Fin 5) = a then KQ.zero else KQ.one -' q a 1) +'
  (if (2 : Fin 5) = a then KQ.zero else KQ.one -' q a 2) +' (if (3 : Fin 5) = a then KQ.zero else KQ.one -' q a 3) +'
  (if (4 : Fin 5) = a then KQ.zero else KQ.one -' q a 4)
noncomputable def cvecQ (β D : KQ) (v : Fin 11) (j : Fin 4) : KQ :=
  β *' (defectQ (qvQ D v) j.succ -' defectQ (qvQ D v) 0) /' two

noncomputable def leafValP (E : M4) (cv : V4) (F : Facet) (d0 : V4) (σ : V3) (m : MultP) : KQ :=
  leafCoreP E cv F d0 σ m (sqrtUp (d0.dot (E.mulV d0)))

noncomputable def leafOKP (Vs : List (M4 × V4)) (η : KQ) (F : Facet) (c σ : V3) (m : MultP) : Bool :=
  let d0 := Tmul (V4.ins F.k (sgn F.s) c)
  m.nu1.nonneg && m.th1.nonneg && m.nu2.nonneg && m.th2.nonneg &&
  KQ.le KQ.zero m.t1 && KQ.le KQ.zero m.t2 && KQ.lt KQ.zero m.T1 && KQ.lt KQ.zero m.T2 &&
  Vs.all (fun Ec => KQ.le (leafValP Ec.1 Ec.2 F d0 σ m) (KQ.neg η))

noncomputable def treeOKP (Vs : List (M4 × V4)) (η : KQ) (F : Facet) : V3 → V3 → CTreeP → Bool
  | c, σ, .leaf m => leafOKP Vs η F c σ m
  | c, σ, .node ax l r => treeOKP Vs η F (cL ax c σ) (sH ax σ) l && treeOKP Vs η F (cR ax c σ) (sH ax σ) r

def facetK (f : Fin 8) : Fin 4 := ⟨f.val / 2, by omega⟩
def facetS (f : Fin 8) : Bool := f.val % 2 == 0

noncomputable def vertListP (β D : KQ) : List (M4 × V4) :=
  (List.finRange 11).map (fun v => (M4.ofFn (vertQ D v), V4.ofFn (cvecQ β D v)))

theorem treeOKP_node {Vs : List (M4 × V4)} {η : KQ} {F : Facet} {c σ : V3} {ax : Fin 3} {l r : CTreeP}
    (hl : treeOKP Vs η F (cL ax c σ) (sH ax σ) l = true) (hr : treeOKP Vs η F (cR ax c σ) (sH ax σ) r = true) :
    treeOKP Vs η F c σ (.node ax l r) = true := by
  simp only [treeOKP, hl, hr, Bool.and_self]

def root0 : V3 := ⟨KQ.zero, KQ.zero, KQ.zero⟩
def root1 : V3 := ⟨KQ.one, KQ.one, KQ.one⟩

end Kern.P7
