import KQCore

/-! # KT4Core (agent kern): kernel-friendly mirror of lean6's T4Chk and lean7's T4HC checkers

Same definitions as T4Chk (T4Cell_0369.lean) and T4HC (L7T4hChk.lean) with every rational replaced by a KQ
(Nat-pair numerator over a positive Nat denominator, no normalisation). KT4Bridge proves that each function
here equals the corresponding Rat function after toRat, so a kernel evaluation of certOKhK / certOKK
proves certOKh / certOK on the decoded data. Core only. -/

namespace Kern.T4
open Kern

local infixl:65 " +' " => KQ.add
local infixl:65 " -' " => KQ.sub
local infixl:70 " *' " => KQ.mul
local infixl:70 " /' " => KQ.div

structure V3 where
  x0 : KQ
  x1 : KQ
  x2 : KQ

structure U4 where
  x0 : KQ
  x1 : KQ
  x2 : KQ
  x3 : KQ

structure Dir where
  d0 : KQ
  d1 : KQ
  d2 : KQ
  dz : KQ

structure M3 where
  a00 : KQ
  a01 : KQ
  a02 : KQ
  a11 : KQ
  a12 : KQ
  a22 : KQ

structure Cand where
  t0 : KQ
  t1 : KQ
  t2 : KQ
  t3 : KQ
  t4 : KQ
  f0 : KQ
  k0 : KQ
  f1 : KQ
  k1 : KQ
  f2 : KQ
  k2 : KQ
  ft : KQ
  kt : KQ
  fb : KQ
  kb : KQ

inductive CTree where
  | leaf (a b : Cand)
  | node (ax : Fin 3) (l r : CTree)

structure TMat where
  t00 : KQ
  t01 : KQ
  t02 : KQ
  t11 : KQ
  t12 : KQ
  t22 : KQ

def two : KQ := KQ.nat 2
def four : KQ := KQ.nat 4

def Dir.neg (δ : Dir) : Dir := ⟨KQ.neg δ.d0, KQ.neg δ.d1, KQ.neg δ.d2, KQ.neg δ.dz⟩

def M3.ofFn (f : Fin 3 → Fin 3 → KQ) : M3 := ⟨f 0 0, f 0 1, f 0 2, f 1 1, f 1 2, f 2 2⟩

noncomputable def qfQ (M : M3) (x y : Dir) : KQ :=
  x.d0 *' (M.a00 *' y.d0 +' M.a01 *' y.d1 +' M.a02 *' y.d2) +'
  x.d1 *' (M.a01 *' y.d0 +' M.a11 *' y.d1 +' M.a12 *' y.d2) +'
  x.d2 *' (M.a02 *' y.d0 +' M.a12 *' y.d1 +' M.a22 *' y.d2)

noncomputable def GbQ (M : M3) (r zt zb : KQ) (a : Cand) (δ : Dir) : KQ :=
  let w : Dir := ⟨δ.d0 +' (a.k0 -' a.f0 *' δ.d0) -' two *' a.t2, δ.d1 +' (a.k1 -' a.f1 *' δ.d1) -' two *' a.t3,
    δ.d2 +' (a.k2 -' a.f2 *' δ.d2) -' two *' a.t4, KQ.zero⟩
  let mt := a.kt +' a.ft *' δ.dz
  let mb := a.kb -' a.fb *' δ.dz
  let tp := a.t1 +' a.t2 +' a.t3 +' a.t4
  let u := δ.dz -' mt +' mb
  (qfQ M w w +' two *' tp *' (w.d0 *' M.a00 +' w.d1 *' M.a11 +' w.d2 *' M.a22) +' four *' (tp *' tp) *' r
      +' u *' u) /' (four *' (a.t0 +' a.t1 +' a.t2 +' a.t3 +' a.t4))
    +' a.t0 *' r +' tp *' (KQ.one -' r) +' mt *' zt -' mb *' zb

noncomputable def candOK (cyl : Bool) (a : Cand) : Bool :=
  KQ.le KQ.zero a.t0 && KQ.le KQ.zero a.t1 && KQ.le KQ.zero a.t2 && KQ.le KQ.zero a.t3 && KQ.le KQ.zero a.t4 &&
  (cyl || (KQ.eq a.f0 KQ.zero && KQ.eq a.k0 KQ.zero && KQ.eq a.f1 KQ.zero && KQ.eq a.k1 KQ.zero &&
    KQ.eq a.f2 KQ.zero && KQ.eq a.k2 KQ.zero && KQ.eq a.fb KQ.zero && KQ.eq a.kb KQ.zero)) &&
  (KQ.lt KQ.zero (a.t0 +' a.t1 +' a.t2 +' a.t3 +' a.t4) ||
    (KQ.eq a.f0 KQ.one && KQ.eq a.f1 KQ.one && KQ.eq a.f2 KQ.one && KQ.eq a.k0 (two *' a.t2) &&
      KQ.eq a.k1 (two *' a.t3) && KQ.eq a.k2 (two *' a.t4) && KQ.eq (a.ft +' a.fb) KQ.one && KQ.eq a.kb a.kt))

noncomputable def ruleOK (a : Cand) (δ : Dir) : Bool :=
  KQ.le KQ.zero (a.k0 -' a.f0 *' δ.d0) && KQ.le KQ.zero (a.k1 -' a.f1 *' δ.d1) &&
  KQ.le KQ.zero (a.k2 -' a.f2 *' δ.d2) && KQ.le KQ.zero (a.kt +' a.ft *' δ.dz) && KQ.le KQ.zero (a.kb -' a.fb *' δ.dz)

def pa6 : Fin 6 → Fin 4
  | 0 => 0 | 1 => 0 | 2 => 0 | 3 => 1 | 4 => 1 | 5 => 2
def pb6 : Fin 6 → Fin 4
  | 0 => 1 | 1 => 2 | 2 => 3 | 3 => 2 | 4 => 3 | 5 => 3

noncomputable def qv4Q (D : KQ) (v : Fin 7) (a b : Fin 4) : KQ :=
  if h : v = 0 then KQ.one else
    if (a = pa6 (v.pred h) ∧ b = pb6 (v.pred h)) ∨ (a = pb6 (v.pred h) ∧ b = pa6 (v.pred h)) then KQ.one -' D
    else KQ.one
noncomputable def gram3Q (q : Fin 4 → Fin 4 → KQ) (j k : Fin 3) : KQ :=
  if j = k then q 0 j.succ else (q 0 j.succ +' q 0 k.succ -' q j.succ k.succ) /' two
noncomputable def vert3Q (D : KQ) (v : Fin 7) : Fin 3 → Fin 3 → KQ := gram3Q (qv4Q D v)
noncomputable def rvQ (D : KQ) (v : Fin 7) : KQ :=
  if v = 0 then KQ.mk1 3 0 3 else (KQ.nat 3 +' D) /' (four *' (two +' D))
def ztQ (cyl : Bool) (C : KQ) : KQ := if cyl then KQ.mk1 1 0 1 else C
def zbQ (cyl : Bool) (C : KQ) : KQ := if cyl then C else KQ.zero

/-- Integer square root: Newton from above with fuel, checked; falls back to Nat.sqrt (never taken in
practice). Equal to Nat.sqrt (KT4Bridge). -/
noncomputable def newton (n : Nat) (fuel : Nat) (x : Nat) : Nat :=
  Nat.rec (motive := fun _ => Nat → Nat) (fun x => x)
    (fun _ ih x => let y := Nat.div (Nat.add x (Nat.div n x)) 2
      Bool.rec (motive := fun _ => Nat) x (ih y) (Nat.blt y x)) fuel x
noncomputable def isqrt (n : Nat) : Nat :=
  let r := newton n 200 (Nat.shiftLeft 1 (Nat.add (Nat.div (Nat.log2 n) 2) 1))
  Bool.rec (motive := fun _ => Nat) (Nat.sqrt n) r
    (and (Nat.ble (Nat.mul r r) n) (Nat.blt n (Nat.mul (Nat.add r 1) (Nat.add r 1))))

/-- sqrtUp: ⌈N · 4^64⌉.toNat = ((p − n) · 4^64 + d − 1) / d (0 when N ≤ 0). -/
noncomputable def sqrtUp (N : KQ) : KQ :=
  ⟨Nat.add (isqrt (Nat.div (Nat.add (Nat.mul (Nat.sub N.p N.n) (Nat.pow 4 64)) (Nat.sub (Nat.shiftLeft N.q N.e) 1))
    (Nat.shiftLeft N.q N.e))) 1, 0, 64, 1, Nat.one_pos⟩

def cs0 : Fin 8 → KQ
  | 0 => KQ.negNat 1 | 1 => KQ.one | 2 => KQ.negNat 1 | 3 => KQ.one
  | 4 => KQ.negNat 1 | 5 => KQ.one | 6 => KQ.negNat 1 | 7 => KQ.one
def cs1 : Fin 8 → KQ
  | 0 => KQ.negNat 1 | 1 => KQ.negNat 1 | 2 => KQ.one | 3 => KQ.one
  | 4 => KQ.negNat 1 | 5 => KQ.negNat 1 | 6 => KQ.one | 7 => KQ.one
def cs2 : Fin 8 → KQ
  | 0 => KQ.negNat 1 | 1 => KQ.negNat 1 | 2 => KQ.negNat 1 | 3 => KQ.negNat 1
  | 4 => KQ.one | 5 => KQ.one | 6 => KQ.one | 7 => KQ.one

noncomputable def corner (c σ : V3) (i : Fin 8) : V3 :=
  ⟨c.x0 +' cs0 i *' σ.x0, c.x1 +' cs1 i *' σ.x1, c.x2 +' cs2 i *' σ.x2⟩

def insQ (k : Fin 4) (s : KQ) (c : V3) : U4 :=
  match k with
  | 0 => ⟨s, c.x0, c.x1, c.x2⟩
  | 1 => ⟨c.x0, s, c.x1, c.x2⟩
  | 2 => ⟨c.x0, c.x1, s, c.x2⟩
  | 3 => ⟨c.x0, c.x1, c.x2, s⟩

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

def facetK (f : Fin 8) : Fin 4 := ⟨f.val / 2, by omega⟩
def facetS (f : Fin 8) : KQ := if f.val % 2 = 0 then KQ.negNat 1 else KQ.one

noncomputable def TQ (T : TMat) (u : U4) : Dir :=
  ⟨T.t00 *' u.x0 +' T.t01 *' u.x1 +' T.t02 *' u.x2, T.t11 *' u.x1 +' T.t12 *' u.x2, T.t22 *' u.x2, u.x3⟩

/-! ## T4 (lean6 T4Chk) -/

noncomputable def leafVal (M : M3) (r zt zb : KQ) (a b : Cand) (δ0 δ : Dir) : KQ :=
  GbQ M r zt zb a δ +' GbQ M r zt zb b δ.neg -' (qfQ M δ0 δ +' δ0.dz *' δ.dz) /' sqrtUp (qfQ M δ0 δ0 +' δ0.dz *' δ0.dz)

noncomputable def leafOK (T : TMat) (D : KQ) (cyl : Bool) (zt zb : KQ) (k : Fin 4) (s : KQ) (c σ : V3) (a b : Cand) :
    Bool :=
  candOK cyl a && candOK cyl b &&
  (List.finRange 8).all fun i =>
    ruleOK a (TQ T (insQ k s (corner c σ i))) && ruleOK b (TQ T (insQ k s (corner c σ i))).neg &&
    (List.finRange 7).all fun v =>
      KQ.lt (leafVal (M3.ofFn (vert3Q D v)) (rvQ D v) zt zb a b (TQ T (insQ k s c))
        (TQ T (insQ k s (corner c σ i)))) KQ.zero

noncomputable def treeOK (T : TMat) (D : KQ) (cyl : Bool) (zt zb : KQ) (k : Fin 4) (s : KQ) :
    V3 → V3 → CTree → Bool
  | c, σ, .leaf a b => leafOK T D cyl zt zb k s c σ a b
  | c, σ, .node ax l r => treeOK T D cyl zt zb k s (cL ax c σ) (sH ax σ) l &&
      treeOK T D cyl zt zb k s (cR ax c σ) (sH ax σ) r

/-! ## T4h' (lean7 T4HC) -/

noncomputable def GbhQ (M : M3) (ρ h zt zb : KQ) (a : Cand) (δ : Dir) : KQ :=
  let w : Dir := ⟨δ.d0 +' (a.k0 -' a.f0 *' δ.d0) -' two *' a.t2, δ.d1 +' (a.k1 -' a.f1 *' δ.d1) -' two *' a.t3,
    δ.d2 +' (a.k2 -' a.f2 *' δ.d2) -' two *' a.t4, KQ.zero⟩
  let mt := a.kt +' a.ft *' δ.dz
  let mb := a.kb -' a.fb *' δ.dz
  let tp := a.t1 +' a.t2 +' a.t3 +' a.t4
  let u := δ.dz -' mt +' mb -' two *' h *' a.t0
  (qfQ M w w +' two *' tp *' (w.d0 *' M.a00 +' w.d1 *' M.a11 +' w.d2 *' M.a22) +' four *' (tp *' tp) *' ρ
      +' u *' u) /' (four *' (a.t0 +' a.t1 +' a.t2 +' a.t3 +' a.t4))
    +' h *' (δ.dz -' mt +' mb) +' a.t0 *' ρ +' tp *' (KQ.one -' ρ) +' mt *' zt -' mb *' zb

noncomputable def rhsQ (M : M3) (n : KQ) (δ0 δ : Dir) : KQ := (qfQ M δ0 δ +' δ0.dz *' δ.dz) /' n

noncomputable def nQ (M : M3) (δ0 : Dir) : KQ := sqrtUp (qfQ M δ0 δ0 +' δ0.dz *' δ0.dz)

noncomputable def cornerOK (M : M3) (ρ h₀ h₁ zt zb n : KQ) (a b : Cand) (δ0 δ : Dir) : Bool :=
  KQ.lt (GbhQ M ρ h₀ zt zb a δ +' GbhQ M ρ h₀ zt zb b δ.neg) (rhsQ M n δ0 δ) &&
  KQ.lt (GbhQ M ρ h₁ zt zb a δ +' GbhQ M ρ h₁ zt zb b δ.neg) (rhsQ M n δ0 δ)

noncomputable def leafOKh (T : TMat) (D h₀ h₁ : KQ) (cyl : Bool) (zt zb : KQ) (k : Fin 4) (s : KQ) (c σ : V3)
    (a b : Cand) : Bool :=
  candOK cyl a && candOK cyl b &&
  ((List.finRange 8).all fun i =>
    ruleOK a (TQ T (insQ k s (corner c σ i))) && ruleOK b (TQ T (insQ k s (corner c σ i))).neg) &&
  (List.finRange 7).all fun v =>
    (List.finRange 8).all fun i =>
      cornerOK (M3.ofFn (vert3Q D v)) (rvQ D v) h₀ h₁ zt zb (nQ (M3.ofFn (vert3Q D v)) (TQ T (insQ k s c))) a b
        (TQ T (insQ k s c)) (TQ T (insQ k s (corner c σ i)))

noncomputable def treeOKh (T : TMat) (D h₀ h₁ : KQ) (cyl : Bool) (zt zb : KQ) (k : Fin 4) (s : KQ) :
    V3 → V3 → CTree → Bool
  | c, σ, .leaf a b => leafOKh T D h₀ h₁ cyl zt zb k s c σ a b
  | c, σ, .node ax l r => treeOKh T D h₀ h₁ cyl zt zb k s (cL ax c σ) (sH ax σ) l &&
      treeOKh T D h₀ h₁ cyl zt zb k s (cR ax c σ) (sH ax σ) r

/-! ## Assembly lemmas (a node passes when both children pass) -/

theorem treeOK_node {T : TMat} {D : KQ} {cyl : Bool} {zt zb : KQ} {k : Fin 4} {s : KQ} {c σ : V3} {ax : Fin 3}
    {l r : CTree} (hl : treeOK T D cyl zt zb k s (cL ax c σ) (sH ax σ) l = true)
    (hr : treeOK T D cyl zt zb k s (cR ax c σ) (sH ax σ) r = true) :
    treeOK T D cyl zt zb k s c σ (.node ax l r) = true := by
  simp only [treeOK, hl, hr, Bool.and_self]

theorem treeOKh_node {T : TMat} {D h₀ h₁ : KQ} {cyl : Bool} {zt zb : KQ} {k : Fin 4} {s : KQ} {c σ : V3}
    {ax : Fin 3} {l r : CTree} (hl : treeOKh T D h₀ h₁ cyl zt zb k s (cL ax c σ) (sH ax σ) l = true)
    (hr : treeOKh T D h₀ h₁ cyl zt zb k s (cR ax c σ) (sH ax σ) r = true) :
    treeOKh T D h₀ h₁ cyl zt zb k s c σ (.node ax l r) = true := by
  simp only [treeOKh, hl, hr, Bool.and_self]

/-- Box of the root: centre 0, half-widths 1. -/
def root0 : V3 := ⟨KQ.zero, KQ.zero, KQ.zero⟩
def root1 : V3 := ⟨KQ.one, KQ.one, KQ.one⟩

end Kern.T4
