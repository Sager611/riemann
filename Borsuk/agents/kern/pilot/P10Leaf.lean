set_option Elab.async false
set_option maxRecDepth 100000
set_option profiler true
set_option profiler.threshold 1

/-! Pilot P8 (agent kern): T4 leaf check mirrored over lazy fractions KQ (Int num, Nat den, no normalisation),
direct operations (no type classes). Same leaf as P1Leaf (tree 14, first leaf). Timing only, no proofs. -/

namespace KT

structure KQ where
  p : Nat
  n : Nat
  d : Nat

def KQ.add (x y : KQ) : KQ :=
  cond (Nat.beq x.d y.d) ⟨Nat.add x.p y.p, Nat.add x.n y.n, x.d⟩
    ⟨Nat.add (Nat.mul x.p y.d) (Nat.mul y.p x.d), Nat.add (Nat.mul x.n y.d) (Nat.mul y.n x.d), Nat.mul x.d y.d⟩
def KQ.neg (x : KQ) : KQ := ⟨x.n, x.p, x.d⟩
def KQ.sub (x y : KQ) : KQ := KQ.add x (KQ.neg y)
def KQ.mul (x y : KQ) : KQ :=
  ⟨Nat.add (Nat.mul x.p y.p) (Nat.mul x.n y.n), Nat.add (Nat.mul x.p y.n) (Nat.mul x.n y.p), Nat.mul x.d y.d⟩
def KQ.div (x y : KQ) : KQ :=
  cond (Nat.blt y.n y.p) ⟨Nat.mul x.p y.d, Nat.mul x.n y.d, Nat.mul x.d (Nat.sub y.p y.n)⟩
    (cond (Nat.blt y.p y.n) ⟨Nat.mul x.n y.d, Nat.mul x.p y.d, Nat.mul x.d (Nat.sub y.n y.p)⟩ ⟨0, 0, 1⟩)
def KQ.lt (x y : KQ) : Bool := Nat.blt (Nat.add (Nat.mul x.p y.d) (Nat.mul y.n x.d)) (Nat.add (Nat.mul y.p x.d) (Nat.mul x.n y.d))
def KQ.le (x y : KQ) : Bool := Nat.ble (Nat.add (Nat.mul x.p y.d) (Nat.mul y.n x.d)) (Nat.add (Nat.mul y.p x.d) (Nat.mul x.n y.d))
def KQ.eq (x y : KQ) : Bool := Nat.beq (Nat.add (Nat.mul x.p y.d) (Nat.mul y.n x.d)) (Nat.add (Nat.mul y.p x.d) (Nat.mul x.n y.d))
def KQ.z : KQ := ⟨0, 0, 1⟩
def KQ.c (z : Int) : KQ := ⟨z.toNat, (-z).toNat, 1⟩
def KQ.q (z : Int) (d : Nat) : KQ := ⟨z.toNat, (-z).toNat, d⟩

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
structure TMat where
  t00 : KQ
  t01 : KQ
  t02 : KQ
  t11 : KQ
  t12 : KQ
  t22 : KQ

def Dir.neg (δ : Dir) : Dir := ⟨KQ.neg δ.d0, KQ.neg δ.d1, KQ.neg δ.d2, KQ.neg δ.dz⟩

def qfQ (M : M3) (x y : Dir) : KQ :=
  x.d0 *' (M.a00 *' y.d0 +' M.a01 *' y.d1 +' M.a02 *' y.d2) +'
  x.d1 *' (M.a01 *' y.d0 +' M.a11 *' y.d1 +' M.a12 *' y.d2) +'
  x.d2 *' (M.a02 *' y.d0 +' M.a12 *' y.d1 +' M.a22 *' y.d2)

def GbQ (M : M3) (r zt zb : KQ) (a : Cand) (δ : Dir) : KQ :=
  let w : Dir := ⟨δ.d0 +' (a.k0 -' a.f0 *' δ.d0) -' KQ.c 2 *' a.t2, δ.d1 +' (a.k1 -' a.f1 *' δ.d1) -' KQ.c 2 *' a.t3,
    δ.d2 +' (a.k2 -' a.f2 *' δ.d2) -' KQ.c 2 *' a.t4, KQ.z⟩
  let mt := a.kt +' a.ft *' δ.dz
  let mb := a.kb -' a.fb *' δ.dz
  let tp := a.t1 +' a.t2 +' a.t3 +' a.t4
  let u := δ.dz -' mt +' mb
  (qfQ M w w +' KQ.c 2 *' tp *' (w.d0 *' M.a00 +' w.d1 *' M.a11 +' w.d2 *' M.a22) +' KQ.c 4 *' (tp *' tp) *' r
      +' u *' u) /' (KQ.c 4 *' (a.t0 +' a.t1 +' a.t2 +' a.t3 +' a.t4))
    +' a.t0 *' r +' tp *' (KQ.c 1 -' r) +' mt *' zt -' mb *' zb

def candOK (cyl : Bool) (a : Cand) : Bool :=
  KQ.le KQ.z a.t0 && KQ.le KQ.z a.t1 && KQ.le KQ.z a.t2 && KQ.le KQ.z a.t3 && KQ.le KQ.z a.t4 &&
  (cyl || (KQ.eq a.f0 KQ.z && KQ.eq a.k0 KQ.z && KQ.eq a.f1 KQ.z && KQ.eq a.k1 KQ.z && KQ.eq a.f2 KQ.z &&
    KQ.eq a.k2 KQ.z && KQ.eq a.fb KQ.z && KQ.eq a.kb KQ.z)) &&
  (KQ.lt KQ.z (a.t0 +' a.t1 +' a.t2 +' a.t3 +' a.t4) ||
    (KQ.eq a.f0 (KQ.c 1) && KQ.eq a.f1 (KQ.c 1) && KQ.eq a.f2 (KQ.c 1) && KQ.eq a.k0 (KQ.c 2 *' a.t2) &&
      KQ.eq a.k1 (KQ.c 2 *' a.t3) && KQ.eq a.k2 (KQ.c 2 *' a.t4) && KQ.eq (a.ft +' a.fb) (KQ.c 1) && KQ.eq a.kb a.kt))

def ruleOK (a : Cand) (δ : Dir) : Bool :=
  KQ.le KQ.z (a.k0 -' a.f0 *' δ.d0) && KQ.le KQ.z (a.k1 -' a.f1 *' δ.d1) && KQ.le KQ.z (a.k2 -' a.f2 *' δ.d2) &&
  KQ.le KQ.z (a.kt +' a.ft *' δ.dz) && KQ.le KQ.z (a.kb -' a.fb *' δ.dz)

def pa6 : Fin 6 → Fin 4 := fun k => match k with | 0 => 0 | 1 => 0 | 2 => 0 | 3 => 1 | 4 => 1 | 5 => 2
def pb6 : Fin 6 → Fin 4 := fun k => match k with | 0 => 1 | 1 => 2 | 2 => 3 | 3 => 2 | 4 => 3 | 5 => 3

def qv4Q (D : KQ) (v : Fin 7) (a b : Fin 4) : KQ :=
  if h : v = 0 then KQ.c 1 else
    if (a = pa6 (v.pred h) ∧ b = pb6 (v.pred h)) ∨ (a = pb6 (v.pred h) ∧ b = pa6 (v.pred h)) then KQ.c 1 -' D
    else KQ.c 1
def gram3Q (q : Fin 4 → Fin 4 → KQ) (j k : Fin 3) : KQ :=
  if j = k then q 0 j.succ else (q 0 j.succ +' q 0 k.succ -' q j.succ k.succ) /' KQ.c 2
def vert3Q (D : KQ) (v : Fin 7) : Fin 3 → Fin 3 → KQ := gram3Q (qv4Q D v)
def M3.ofFn (f : Fin 3 → Fin 3 → KQ) : M3 := ⟨f 0 0, f 0 1, f 0 2, f 1 1, f 1 2, f 2 2⟩
def rvQ (D : KQ) (v : Fin 7) : KQ := if v = 0 then KQ.q 3 8 else (KQ.c 3 +' D) /' (KQ.c 4 *' (KQ.c 2 +' D))
def ztQ (cyl : Bool) (C : KQ) : KQ := if cyl then KQ.q 1 2 else C
def zbQ (cyl : Bool) (C : KQ) : KQ := if cyl then C else KQ.z

def sqrtUp (N : KQ) : KQ :=
  ⟨Nat.add (Nat.sqrt (Nat.div (Nat.add (Nat.mul (Nat.sub N.p N.n) (Nat.pow 4 64)) (Nat.sub N.d 1)) N.d)) 1, 0, Nat.pow 2 64⟩

def cs0 : Fin 8 → KQ := fun i => if i.val % 2 = 0 then KQ.c (-1) else KQ.c 1
def cs1 : Fin 8 → KQ := fun i => if i.val / 2 % 2 = 0 then KQ.c (-1) else KQ.c 1
def cs2 : Fin 8 → KQ := fun i => if i.val / 4 = 0 then KQ.c (-1) else KQ.c 1
def corner (c σ : V3) (i : Fin 8) : V3 :=
  ⟨c.x0 +' cs0 i *' σ.x0, c.x1 +' cs1 i *' σ.x1, c.x2 +' cs2 i *' σ.x2⟩
def insQ (k : Fin 4) (s : KQ) (c : V3) : U4 :=
  match k with
  | 0 => ⟨s, c.x0, c.x1, c.x2⟩
  | 1 => ⟨c.x0, s, c.x1, c.x2⟩
  | 2 => ⟨c.x0, c.x1, s, c.x2⟩
  | 3 => ⟨c.x0, c.x1, c.x2, s⟩
def TQ (T : TMat) (u : U4) : Dir :=
  ⟨T.t00 *' u.x0 +' T.t01 *' u.x1 +' T.t02 *' u.x2, T.t11 *' u.x1 +' T.t12 *' u.x2, T.t22 *' u.x2, u.x3⟩

def leafVal (M : M3) (r zt zb : KQ) (a b : Cand) (δ0 δ : Dir) : KQ :=
  GbQ M r zt zb a δ +' GbQ M r zt zb b δ.neg -' (qfQ M δ0 δ +' δ0.dz *' δ.dz) /' sqrtUp (qfQ M δ0 δ0 +' δ0.dz *' δ0.dz)

def leafOK (T : TMat) (D : KQ) (cyl : Bool) (zt zb : KQ) (k : Fin 4) (s : KQ) (c σ : V3) (a b : Cand) : Bool :=
  candOK cyl a && candOK cyl b &&
  (List.finRange 8).all fun i =>
    ruleOK a (TQ T (insQ k s (corner c σ i))) && ruleOK b (TQ T (insQ k s (corner c σ i))).neg &&
    (List.finRange 7).all fun v =>
      KQ.lt (leafVal (M3.ofFn (vert3Q D v)) (rvQ D v) zt zb a b (TQ T (insQ k s c))
        (TQ T (insQ k s (corner c σ i)))) KQ.z

def T3c : TMat := ⟨KQ.c 1, KQ.q (-5200308914369309) 9007199254740992, KQ.q (-3677173697615391) 9007199254740992,
  KQ.q 5200308914369309 4503599627370496, KQ.q (-114911678050481) 281474976710656, KQ.q 2757880273211543 2251799813685248⟩

#eval "MARK leaf0"
theorem leaf0 : leafOK T3c (KQ.q 1653 16384) false (ztQ false (KQ.q (-7) 32)) (zbQ false (KQ.q (-7) 32)) 3 (KQ.c (-1)) ⟨(KQ.q (-3) 4), (KQ.q (-3) 4), (KQ.q (-3) 4)⟩ ⟨(KQ.q (1) 4), (KQ.q (1) 4), (KQ.q (1) 4)⟩ ⟨(KQ.q (92107133) 268435456), (KQ.q (168160276) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456)⟩ ⟨(KQ.q (149989171) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 268435456), (KQ.q (35842405) 268435456), (KQ.q (63823031) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (1) 1), (KQ.q (109226620) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456)⟩ = true := by decide +kernel
#eval "MARK leaf1"
theorem leaf1 : leafOK T3c (KQ.q 1653 16384) false (ztQ false (KQ.q (-7) 32)) (zbQ false (KQ.q (-7) 32)) 3 (KQ.c (-1)) ⟨(KQ.q (-3) 4), (KQ.q (-3) 4), (KQ.q (-1) 4)⟩ ⟨(KQ.q (1) 4), (KQ.q (1) 4), (KQ.q (1) 4)⟩ ⟨(KQ.q (93126302) 268435456), (KQ.q (149204737) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456)⟩ ⟨(KQ.q (171211272) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 268435456), (KQ.q (57679310) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (1) 1), (KQ.q (100138314) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456)⟩ = true := by decide +kernel
#eval "MARK leaf2"
theorem leaf2 : leafOK T3c (KQ.q 1653 16384) false (ztQ false (KQ.q (-7) 32)) (zbQ false (KQ.q (-7) 32)) 3 (KQ.c (-1)) ⟨(KQ.q (-3) 4), (KQ.q (-1) 4), (KQ.q (-3) 4)⟩ ⟨(KQ.q (1) 4), (KQ.q (1) 4), (KQ.q (1) 4)⟩ ⟨(KQ.q (138110606) 268435456), (KQ.q (124942993) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456)⟩ ⟨(KQ.q (105188989) 268435456), (KQ.q (0) 268435456), (KQ.q (12635050) 268435456), (KQ.q (0) 268435456), (KQ.q (79470944) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456), (KQ.q (1) 1), (KQ.q (86318864) 268435456), (KQ.q (0) 1), (KQ.q (0) 268435456)⟩ = true := by decide +kernel
#eval "MARK end"
end KT
