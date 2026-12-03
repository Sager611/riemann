import KQCore

/-! # KDRCore (agent kern): kernel-friendly mirror of lean7's DR5TREE checker (L7DRChk, L7Box)

Same definitions as DRC (L7DRChk.lean) and L7B (L7Box.lean) with every rational replaced by a KQ and every AV array
replaced by a structure with constant-time fields (V4, V11, M44, E11, C11); the file rows are a balanced tree (RT).
KDRBridge proves that each function equals the DRC function after decoding. Core only. -/

namespace Kern.DR
open Kern

local infixl:65 " +' " => KQ.add
local infixl:65 " -' " => KQ.sub
local infixl:70 " *' " => KQ.mul
local infixl:70 " /' " => KQ.div

def two : KQ := KQ.nat 2
def four : KQ := KQ.nat 4

/-! ## Vectors and matrices -/

structure V4 where
  x0 : KQ
  x1 : KQ
  x2 : KQ
  x3 : KQ

structure V5 where
  x0 : KQ
  x1 : KQ
  x2 : KQ
  x3 : KQ
  x4 : KQ

structure V10 where
  x0 : KQ
  x1 : KQ
  x2 : KQ
  x3 : KQ
  x4 : KQ
  x5 : KQ
  x6 : KQ
  x7 : KQ
  x8 : KQ
  x9 : KQ

structure V11 where
  x0 : KQ
  x1 : KQ
  x2 : KQ
  x3 : KQ
  x4 : KQ
  x5 : KQ
  x6 : KQ
  x7 : KQ
  x8 : KQ
  x9 : KQ
  x10 : KQ

structure M44 where
  r0 : V4
  r1 : V4
  r2 : V4
  r3 : V4

structure E11 where
  m0 : M44
  m1 : M44
  m2 : M44
  m3 : M44
  m4 : M44
  m5 : M44
  m6 : M44
  m7 : M44
  m8 : M44
  m9 : M44
  m10 : M44

structure C11 where
  v0 : V4
  v1 : V4
  v2 : V4
  v3 : V4
  v4 : V4
  v5 : V4
  v6 : V4
  v7 : V4
  v8 : V4
  v9 : V4
  v10 : V4

def V4.get (v : V4) : Fin 4 → KQ
  | 0 => v.x0 | 1 => v.x1 | 2 => v.x2 | 3 => v.x3
def V5.get (v : V5) : Fin 5 → KQ
  | 0 => v.x0 | 1 => v.x1 | 2 => v.x2 | 3 => v.x3 | 4 => v.x4
def V10.get (v : V10) : Fin 10 → KQ
  | 0 => v.x0 | 1 => v.x1 | 2 => v.x2 | 3 => v.x3 | 4 => v.x4 | 5 => v.x5 | 6 => v.x6 | 7 => v.x7 | 8 => v.x8
  | 9 => v.x9
def V11.get (v : V11) : Fin 11 → KQ
  | 0 => v.x0 | 1 => v.x1 | 2 => v.x2 | 3 => v.x3 | 4 => v.x4 | 5 => v.x5 | 6 => v.x6 | 7 => v.x7 | 8 => v.x8
  | 9 => v.x9 | 10 => v.x10
def M44.row (M : M44) : Fin 4 → V4
  | 0 => M.r0 | 1 => M.r1 | 2 => M.r2 | 3 => M.r3
def M44.get (M : M44) (j l : Fin 4) : KQ := (M.row j).get l
def E11.get (E : E11) : Fin 11 → M44
  | 0 => E.m0 | 1 => E.m1 | 2 => E.m2 | 3 => E.m3 | 4 => E.m4 | 5 => E.m5 | 6 => E.m6 | 7 => E.m7 | 8 => E.m8
  | 9 => E.m9 | 10 => E.m10
def C11.get (C : C11) : Fin 11 → V4
  | 0 => C.v0 | 1 => C.v1 | 2 => C.v2 | 3 => C.v3 | 4 => C.v4 | 5 => C.v5 | 6 => C.v6 | 7 => C.v7 | 8 => C.v8
  | 9 => C.v9 | 10 => C.v10

def V4.ofFn (f : Fin 4 → KQ) : V4 := ⟨f 0, f 1, f 2, f 3⟩
def V11.ofFn (f : Fin 11 → KQ) : V11 := ⟨f 0, f 1, f 2, f 3, f 4, f 5, f 6, f 7, f 8, f 9, f 10⟩
def M44.ofFn (f : Fin 4 → Fin 4 → KQ) : M44 := ⟨V4.ofFn (f 0), V4.ofFn (f 1), V4.ofFn (f 2), V4.ofFn (f 3)⟩
def E11.ofFn (f : Fin 11 → Fin 4 → Fin 4 → KQ) : E11 :=
  ⟨M44.ofFn (f 0), M44.ofFn (f 1), M44.ofFn (f 2), M44.ofFn (f 3), M44.ofFn (f 4), M44.ofFn (f 5), M44.ofFn (f 6),
    M44.ofFn (f 7), M44.ofFn (f 8), M44.ofFn (f 9), M44.ofFn (f 10)⟩
def C11.ofFn (f : Fin 11 → Fin 4 → KQ) : C11 :=
  ⟨V4.ofFn (f 0), V4.ofFn (f 1), V4.ofFn (f 2), V4.ofFn (f 3), V4.ofFn (f 4), V4.ofFn (f 5), V4.ofFn (f 6),
    V4.ofFn (f 7), V4.ofFn (f 8), V4.ofFn (f 9), V4.ofFn (f 10)⟩

noncomputable def qmax (a b : KQ) : KQ := Bool.rec (motive := fun _ => KQ) a b (KQ.le a b)
noncomputable def qmin (a b : KQ) : KQ := Bool.rec (motive := fun _ => KQ) b a (KQ.le a b)
noncomputable def qabs (a : KQ) : KQ := Bool.rec (motive := fun _ => KQ) a (KQ.neg a) (KQ.lt a KQ.zero)

noncomputable def sum11 (f : Fin 11 → KQ) : KQ :=
  f 0 +' (f 1 +' (f 2 +' (f 3 +' (f 4 +' (f 5 +' (f 6 +' (f 7 +' (f 8 +' (f 9 +' (f 10 +' KQ.zero))))))))))

noncomputable def sumL : List KQ → KQ
  | [] => KQ.zero
  | a :: l => a +' sumL l

noncomputable def qf4 (M : M44) (x y : V4) : KQ :=
  x.x0 *' (M.get 0 0 *' y.x0 +' M.get 0 1 *' y.x1 +' M.get 0 2 *' y.x2 +' M.get 0 3 *' y.x3) +'
  x.x1 *' (M.get 1 0 *' y.x0 +' M.get 1 1 *' y.x1 +' M.get 1 2 *' y.x2 +' M.get 1 3 *' y.x3) +'
  x.x2 *' (M.get 2 0 *' y.x0 +' M.get 2 1 *' y.x1 +' M.get 2 2 *' y.x2 +' M.get 2 3 *' y.x3) +'
  x.x3 *' (M.get 3 0 *' y.x0 +' M.get 3 1 *' y.x1 +' M.get 3 2 *' y.x2 +' M.get 3 3 *' y.x3)

noncomputable def qfE (E : E11) (k : Fin 11) (x y : V4) : KQ := qf4 (E.get k) x y

/-! ## Configuration data -/

def pA : Fin 10 → Fin 5
  | 0 => 0 | 1 => 0 | 2 => 0 | 3 => 0 | 4 => 1 | 5 => 1 | 6 => 1 | 7 => 2 | 8 => 2 | 9 => 3
def pB : Fin 10 → Fin 5
  | 0 => 1 | 1 => 2 | 2 => 3 | 3 => 4 | 4 => 2 | 5 => 3 | 6 => 4 | 7 => 3 | 8 => 4 | 9 => 4
def pIdx : Fin 5 → Fin 5 → Fin 10
  | 0, 0 => 0 | 0, 1 => 0 | 0, 2 => 1 | 0, 3 => 2 | 0, 4 => 3
  | 1, 0 => 0 | 1, 1 => 0 | 1, 2 => 4 | 1, 3 => 5 | 1, 4 => 6
  | 2, 0 => 1 | 2, 1 => 4 | 2, 2 => 0 | 2, 3 => 7 | 2, 4 => 8
  | 3, 0 => 2 | 3, 1 => 5 | 3, 2 => 7 | 3, 3 => 0 | 3, 4 => 9
  | 4, 0 => 3 | 4, 1 => 6 | 4, 2 => 8 | 4, 3 => 9 | 4, 4 => 0
/-- cellPerm i = Fin.cons i (Fin.succAbove i), as a table. -/
def cellPerm : Fin 5 → Fin 5 → Fin 5
  | 0, 0 => 0 | 0, 1 => 1 | 0, 2 => 2 | 0, 3 => 3 | 0, 4 => 4
  | 1, 0 => 1 | 1, 1 => 0 | 1, 2 => 2 | 1, 3 => 3 | 1, 4 => 4
  | 2, 0 => 2 | 2, 1 => 0 | 2, 2 => 1 | 2, 3 => 3 | 2, 4 => 4
  | 3, 0 => 3 | 3, 1 => 0 | 3, 2 => 1 | 3, 3 => 2 | 3, 4 => 4
  | 4, 0 => 4 | 4, 1 => 0 | 4, 2 => 1 | 4, 3 => 2 | 4, 4 => 3

noncomputable def Egram (i : Fin 5) (s : Fin 10 → KQ) (j l : Fin 4) : KQ :=
  if j = l then KQ.one -' s (pIdx (cellPerm i 0) (cellPerm i j.succ))
  else ((KQ.one -' s (pIdx (cellPerm i 0) (cellPerm i j.succ))) +' (KQ.one -' s (pIdx (cellPerm i 0) (cellPerm i l.succ)))
    -' (KQ.one -' s (pIdx (cellPerm i j.succ) (cellPerm i l.succ)))) /' two

def unitS (k : Fin 11) : Fin 10 → KQ := fun k' => if k'.val = k.val then KQ.one else KQ.zero

noncomputable def Ez (i : Fin 5) (j l : Fin 4) : KQ := Egram i (fun _ => KQ.zero) j l
noncomputable def Ey (i : Fin 5) (k : Fin 11) (j l : Fin 4) : KQ :=
  Egram i (unitS k) j l -' Egram i (fun _ => KQ.zero) j l

def Dm (a : Fin 5) (k : Fin 11) : KQ :=
  if h : k.val < 10 then (if pA ⟨k, h⟩ = a ∨ pB ⟨k, h⟩ = a then KQ.one else KQ.zero) else KQ.zero
def W0 (rule : V5) (a : Fin 5) : KQ := if a.val ≤ 1 then rule.x4 else KQ.zero
noncomputable def Wm (rule : V5) (a : Fin 5) (k : Fin 11) : KQ :=
  if a.val ≤ 1 then rule.x1 *' (Dm 0 k +' Dm 1 k) /' two +' rule.x2 *' Dm a k +' (if k.val = 0 then rule.x3 else KQ.zero)
  else rule.x0 *' Dm a k
noncomputable def c0v (rule : V5) (i : Fin 5) (j : Fin 4) : KQ :=
  (W0 rule (cellPerm i j.succ) -' W0 rule (cellPerm i 0)) /' two
noncomputable def cyv (rule : V5) (i : Fin 5) (k : Fin 11) (j : Fin 4) : KQ :=
  (Wm rule (cellPerm i j.succ) k -' Wm rule (cellPerm i 0) k) /' two

/-! ## Certificate data -/

structure Mlt where
  n0 : KQ
  n1 : KQ
  n2 : KQ
  n3 : KQ
  h0 : KQ
  h1 : KQ
  h2 : KQ
  h3 : KQ
  t : KQ

noncomputable def Mlt.T (m : Mlt) : KQ := m.h0 +' m.h1 +' m.h2 +' m.h3 +' m.t
noncomputable def Mlt.ok (m : Mlt) : Bool :=
  KQ.le KQ.zero m.n0 && KQ.le KQ.zero m.n1 && KQ.le KQ.zero m.n2 && KQ.le KQ.zero m.n3 &&
  KQ.le KQ.zero m.h0 && KQ.le KQ.zero m.h1 && KQ.le KQ.zero m.h2 && KQ.le KQ.zero m.h3 && KQ.le KQ.zero m.t &&
  KQ.lt KQ.zero m.T

structure PCert where
  z : Bool
  ent : List (Nat × KQ)

structure Cnr where
  mp : Mlt
  mm : Mlt
  r0 : KQ
  r1 : KQ
  K : Nat
  pcs : List PCert

inductive DTree where
  | leaf (cs : List Cnr)
  | node (ax : Fin 3) (l r : DTree)

structure Row where
  R : V11
  H : KQ

def zero11 : V11 := V11.ofFn fun _ => KQ.zero
def row0 : Row := ⟨zero11, KQ.zero⟩

/-- Balanced row table: node m l r holds indices < m in l and the others (shifted by m) in r. -/
inductive RT where
  | empty
  | leaf (r : Row)
  | node (m : Nat) (l r : RT)

noncomputable def RT.get : RT → Nat → Row
  | .empty, _ => row0
  | .leaf r, i => Bool.rec (motive := fun _ => Row) row0 r (Nat.beq i 0)
  | .node m l r, i => Bool.rec (motive := fun _ => Row) (RT.get r (Nat.sub i m)) (RT.get l i) (Nat.blt i m)

noncomputable def RT.ofList : Nat → List Row → RT
  | _, [] => .empty
  | _, [r] => .leaf r
  | 0, _ :: _ :: _ => .empty
  | d + 1, l@(_ :: _ :: _) => .node (l.length / 2) (RT.ofList d (l.take (l.length / 2))) (RT.ofList d (l.drop (l.length / 2)))

/-! ## Certificates -/

noncomputable def entPos (ent : List (Nat × KQ)) : Bool := ent.all fun p => KQ.lt KQ.zero p.2

noncomputable def eVec (rowAt : Nat → Row) (c : V11) (ent : List (Nat × KQ)) : V11 :=
  V11.ofFn fun k => c.get k -' sumL (ent.map fun p => p.2 *' (rowAt p.1).R.get k)

noncomputable def certVal (rowAt : Nat → Row) (c0 : KQ) (c : V11) (ent : List (Nat × KQ)) (lo hi : V11) : KQ :=
  let e := eVec rowAt c ent
  c0 +' sumL (ent.map fun p => p.2 *' (rowAt p.1).H) +' sum11 (fun k => qmax (e.get k *' lo.get k) (e.get k *' hi.get k))

noncomputable def certVal1 (rowAt : Nat → Row) (ent : List (Nat × KQ)) (lo hi : V11) : KQ :=
  certVal rowAt KQ.zero zero11 ent lo hi +' qmax KQ.zero (KQ.negNat 1 +' sumL (ent.map Prod.snd))

/-! ## Corner, leaf, tree -/

structure Ctx where
  cell : Fin 5
  rows : RT
  nrows : Nat
  ylo : V11
  yhi : V11
  T : M44
  E0 : M44
  EY : E11
  c0 : V4
  cy : C11

noncomputable def Ctx.rowAt (C : Ctx) (i : Nat) : Row := C.rows.get i

noncomputable def gAff (C : Ctx) (x : V4) (m : Mlt) : KQ × V11 :=
  let w : V4 := ⟨x.x0 +' m.n0 -' two *' m.h0, x.x1 +' m.n1 -' two *' m.h1, x.x2 +' m.n2 -' two *' m.h2,
    x.x3 +' m.n3 -' two *' m.h3⟩
  let T := m.T
  (qf4 C.E0 w w /' (four *' T)
      +' (w.x0 *' C.E0.get 0 0 +' w.x1 *' C.E0.get 1 1 +' w.x2 *' C.E0.get 2 2 +' w.x3 *' C.E0.get 3 3) /' two
      -' (m.n0 *' C.c0.x0 +' m.n1 *' C.c0.x1 +' m.n2 *' C.c0.x2 +' m.n3 *' C.c0.x3) +' T,
   V11.ofFn fun k =>
    qfE C.EY k w w /' (four *' T)
      +' (w.x0 *' (C.EY.get k).get 0 0 +' w.x1 *' (C.EY.get k).get 1 1 +' w.x2 *' (C.EY.get k).get 2 2 +'
        w.x3 *' (C.EY.get k).get 3 3) /' two
      -' (m.n0 *' (C.cy.get k).x0 +' m.n1 *' (C.cy.get k).x1 +' m.n2 *' (C.cy.get k).x2 +' m.n3 *' (C.cy.get k).x3))

noncomputable def rngLo (C : Ctx) (c0 : KQ) (c : V11) : KQ :=
  c0 +' sum11 (fun k => qmin (c.get k *' C.ylo.get k) (c.get k *' C.yhi.get k))
noncomputable def rngHi (C : Ctx) (c0 : KQ) (c : V11) : KQ :=
  c0 +' sum11 (fun k => qmax (c.get k *' C.ylo.get k) (c.get k *' C.yhi.get k))

def pc0 : PCert := ⟨false, []⟩

noncomputable def pieceRow (C : Ctx) (n0 : KQ) (nk nkm : V11) (ra rb : KQ) (i : Nat) : Row :=
  if i < C.nrows then C.rowAt i
  else if i = C.nrows then ⟨nk, rb *' rb -' n0⟩
  else if i = C.nrows + 1 then ⟨nkm, n0 -' ra *' ra⟩ else row0

noncomputable def pieceOK (C : Ctx) (g0 : KQ) (g : V11) (n0 : KQ) (nk nkm : V11) (dl0 : KQ) (dlk : V11)
    (dmax ra rb : KQ) (pc : PCert) : Bool :=
  let io := two /' (ra +' rb)
  let cc := dmax *' qmax (qabs (KQ.one /' ra -' io)) (qabs (KQ.one /' rb -' io))
  let l0 := ra +' (n0 -' ra *' ra) /' (ra +' rb) +' dl0 *' io -' cc
  let c := V11.ofFn fun k => g.get k -' (nk.get k /' (ra +' rb) +' dlk.get k *' io)
  entPos pc.ent &&
    (if pc.z then KQ.lt (certVal1 (pieceRow C n0 nk nkm ra rb) pc.ent C.ylo C.yhi) KQ.zero
     else KQ.lt (certVal (pieceRow C n0 nk nkm ra rb) (g0 -' l0) c pc.ent C.ylo C.yhi) KQ.zero)

noncomputable def cornerOK (C : Ctx) (x d0 : V4) (cn : Cnr) : Bool :=
  cn.mp.ok && cn.mm.ok &&
  (let gp := gAff C x cn.mp
   let gm := gAff C ⟨KQ.neg x.x0, KQ.neg x.x1, KQ.neg x.x2, KQ.neg x.x3⟩ cn.mm
   let g := V11.ofFn fun k => gp.2.get k +' gm.2.get k
   let n0 := qf4 C.E0 d0 d0
   let nk := V11.ofFn fun k => qfE C.EY k d0 d0
   let nkm := V11.ofFn fun k => KQ.neg (nk.get k)
   let dl : V4 := ⟨x.x0 -' d0.x0, x.x1 -' d0.x1, x.x2 -' d0.x2, x.x3 -' d0.x3⟩
   let dl0 := qf4 C.E0 d0 dl
   let dlk := V11.ofFn fun k => qfE C.EY k d0 dl
   let nlo := rngLo C n0 nk
   let nhi := rngHi C n0 nk
   let dmax := qmax (qabs (rngLo C dl0 dlk)) (qabs (rngHi C dl0 dlk))
   KQ.lt KQ.zero nlo && KQ.lt KQ.zero cn.r0 && KQ.le cn.r0 cn.r1 && KQ.le (cn.r0 *' cn.r0) nlo &&
     KQ.le nhi (cn.r1 *' cn.r1) && Nat.ble 1 cn.K &&
     (List.range cn.K).all fun i =>
       pieceOK C (gp.1 +' gm.1) g n0 nk nkm dl0 dlk dmax (cn.r0 +' (cn.r1 -' cn.r0) *' KQ.nat i /' KQ.nat cn.K)
         (cn.r0 +' (cn.r1 -' cn.r0) *' KQ.nat (i + 1) /' KQ.nat cn.K) (cn.pcs.getD i pc0))

/-! ## Box machinery (L7Box) -/

structure V3 where
  x0 : KQ
  x1 : KQ
  x2 : KQ

structure U4 where
  x0 : KQ
  x1 : KQ
  x2 : KQ
  x3 : KQ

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

noncomputable def TQ4 (T : M44) (u : U4) : V4 :=
  V4.ofFn fun a => T.get a 0 *' u.x0 +' T.get a 1 *' u.x1 +' T.get a 2 *' u.x2 +' T.get a 3 *' u.x3

def cnr0 : Cnr := ⟨⟨KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero⟩,
  ⟨KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero⟩, KQ.zero, KQ.zero, 0, []⟩

noncomputable def leafOK (C : Ctx) (k : Fin 4) (c σ : V3) (cs : List Cnr) : Bool :=
  let d0 := TQ4 C.T (insQ k (KQ.negNat 1) c)
  (List.finRange 8).all fun i => cornerOK C (TQ4 C.T (insQ k (KQ.negNat 1) (corner c σ i))) d0 (cs.getD i cnr0)

noncomputable def treeOK (C : Ctx) (k : Fin 4) : V3 → V3 → DTree → Bool
  | c, σ, .leaf cs => leafOK C k c σ cs
  | c, σ, .node ax l r => treeOK C k (cL ax c σ) (sH ax σ) l && treeOK C k (cR ax c σ) (sH ax σ) r

theorem treeOK_node {C : Ctx} {k : Fin 4} {c σ : V3} {ax : Fin 3} {l r : DTree}
    (hl : treeOK C k (cL ax c σ) (sH ax σ) l = true) (hr : treeOK C k (cR ax c σ) (sH ax σ) r = true) :
    treeOK C k c σ (.node ax l r) = true := by
  simp only [treeOK, hl, hr, Bool.and_self]

def root0 : V3 := ⟨KQ.zero, KQ.zero, KQ.zero⟩
def root1 : V3 := ⟨KQ.one, KQ.one, KQ.one⟩

/-! ## DR5Q data, file rows, context -/

structure SliceQ where
  t0 : KQ
  t1 : KQ
  beta : List KQ
  blo : V11
  bhi : V11
  rule : V5

structure QData where
  D : KQ
  dirs : List V10
  slices : List SliceQ

def slice0 : SliceQ := ⟨KQ.zero, KQ.zero, [], zero11, zero11, ⟨KQ.zero, KQ.zero, KQ.zero, KQ.zero, KQ.zero⟩⟩

def dirRow (c : V10) (b : KQ) : Row :=
  ⟨⟨c.x0, c.x1, c.x2, c.x3, c.x4, c.x5, c.x6, c.x7, c.x8, c.x9, KQ.zero⟩, b⟩

def qRows (Q : QData) (j : Nat) : List Row :=
  List.zipWith dirRow Q.dirs (Q.slices.getD j slice0).beta ++
    [⟨⟨KQ.negNat 1, KQ.negNat 1, KQ.negNat 1, KQ.negNat 1, KQ.negNat 1, KQ.negNat 1, KQ.negNat 1, KQ.negNat 1,
      KQ.negNat 1, KQ.negNat 1, KQ.zero⟩, KQ.neg Q.D⟩]

noncomputable def psdRow (v : V5) : Row :=
  ⟨⟨KQ.neg (v.x0 *' v.x1), KQ.neg (v.x0 *' v.x2), KQ.neg (v.x0 *' v.x3), KQ.neg (v.x0 *' v.x4),
    KQ.neg (v.x1 *' v.x2), KQ.neg (v.x1 *' v.x3), KQ.neg (v.x1 *' v.x4), KQ.neg (v.x2 *' v.x3),
    KQ.neg (v.x2 *' v.x4), KQ.neg (v.x3 *' v.x4),
    KQ.neg ((v.x0 +' v.x1 +' v.x2 +' v.x3 +' v.x4) *' (v.x0 +' v.x1 +' v.x2 +' v.x3 +' v.x4))⟩,
   KQ.neg (v.x0 *' v.x1 +' v.x0 *' v.x2 +' v.x0 *' v.x3 +' v.x0 *' v.x4 +' v.x1 *' v.x2 +' v.x1 *' v.x3 +'
    v.x1 *' v.x4 +' v.x2 *' v.x3 +' v.x2 *' v.x4 +' v.x3 *' v.x4)⟩

structure TreeFile where
  slice : Nat
  cell : Nat
  T : M44
  ylo : V11
  yhi : V11
  psd : List V5
  ycert : List PCert
  facets : List DTree

noncomputable def TreeFile.rows (Q : QData) (F : TreeFile) : List Row := qRows Q F.slice ++ F.psd.map psdRow

noncomputable def TreeFile.ctx (Q : QData) (F : TreeFile) (i : Fin 5) : Ctx :=
  let rule := (Q.slices.getD F.slice slice0).rule
  ⟨i, RT.ofList 20 (F.rows Q), (F.rows Q).length, F.ylo, F.yhi, F.T, M44.ofFn (Ez i), E11.ofFn (Ey i),
    V4.ofFn (c0v rule i), C11.ofFn (cyv rule i)⟩

def dtree0 : DTree := .leaf []

end Kern.DR
