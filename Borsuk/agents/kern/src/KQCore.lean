/-! # KQCore (agent kern): kernel-friendly exact rationals for certificate checking

A value is (p - n) / (2^e * q) with p n e q : Nat and q > 0 (no normalisation; exponents aligned on addition).
All operations are direct Nat operations (GMP-accelerated in the kernel) and Bool recursors: no type classes,
no Int, no well-founded recursion. Core only (no Mathlib), so certificate chunk modules load fast.
KQBridge proves the homomorphism lemmas for KQ.toRat. -/

namespace Kern

theorem pos_mul {a b : Nat} (ha : 0 < a) (hb : 0 < b) : 0 < Nat.mul a b := Nat.mul_pos ha hb
theorem pos_sub {a b : Nat} (h : Nat.blt a b = true) : 0 < Nat.sub b a :=
  Nat.sub_pos_of_lt (Nat.le_of_ble_eq_true h)

structure KQ where
  p : Nat
  n : Nat
  e : Nat
  q : Nat
  hq : 0 < q

/-- Dyadic literal (p - n) / 2^e. -/
def KQ.mk1 (p n e : Nat) : KQ := ⟨p, n, e, 1, Nat.one_pos⟩
def KQ.zero : KQ := ⟨0, 0, 0, 1, Nat.one_pos⟩
def KQ.one : KQ := ⟨1, 0, 0, 1, Nat.one_pos⟩
def KQ.nat (m : Nat) : KQ := ⟨m, 0, 0, 1, Nat.one_pos⟩
def KQ.negNat (m : Nat) : KQ := ⟨0, m, 0, 1, Nat.one_pos⟩

/-- Sum of (xp - xn)/(2^xe q) and (yp - yn)/(2^ye q): align the exponents. -/
noncomputable def KQ.addq (xp xn xe yp yn ye q : Nat) (hq : 0 < q) : KQ :=
  Bool.rec (motive := fun _ => KQ)
    ⟨Nat.add xp (Nat.shiftLeft yp (Nat.sub xe ye)), Nat.add xn (Nat.shiftLeft yn (Nat.sub xe ye)), xe, q, hq⟩
    ⟨Nat.add (Nat.shiftLeft xp (Nat.sub ye xe)) yp, Nat.add (Nat.shiftLeft xn (Nat.sub ye xe)) yn, ye, q, hq⟩
    (Nat.ble xe ye)

noncomputable def KQ.add (x y : KQ) : KQ :=
  Bool.rec (motive := fun _ => KQ)
    (KQ.addq (Nat.mul x.p y.q) (Nat.mul x.n y.q) x.e (Nat.mul y.p x.q) (Nat.mul y.n x.q) y.e (Nat.mul x.q y.q)
      (pos_mul x.hq y.hq))
    (KQ.addq x.p x.n x.e y.p y.n y.e x.q x.hq) (Nat.beq x.q y.q)

def KQ.neg (x : KQ) : KQ := ⟨x.n, x.p, x.e, x.q, x.hq⟩

noncomputable def KQ.sub (x y : KQ) : KQ := KQ.add x (KQ.neg y)

def KQ.mul (x y : KQ) : KQ :=
  ⟨Nat.add (Nat.mul x.p y.p) (Nat.mul x.n y.n), Nat.add (Nat.mul x.p y.n) (Nat.mul x.n y.p), Nat.add x.e y.e,
    Nat.mul x.q y.q, pos_mul x.hq y.hq⟩

/-- Division with the convention x / 0 = 0 (as in Rat). -/
noncomputable def KQ.div (x y : KQ) : KQ :=
  if h : Nat.blt y.n y.p = true then
    ⟨Nat.shiftLeft (Nat.mul x.p y.q) y.e, Nat.shiftLeft (Nat.mul x.n y.q) y.e, x.e,
      Nat.mul x.q (Nat.sub y.p y.n), pos_mul x.hq (pos_sub h)⟩
  else if h' : Nat.blt y.p y.n = true then
    ⟨Nat.shiftLeft (Nat.mul x.n y.q) y.e, Nat.shiftLeft (Nat.mul x.p y.q) y.e, x.e,
      Nat.mul x.q (Nat.sub y.n y.p), pos_mul x.hq (pos_sub h')⟩
  else KQ.zero

/-- Cross-multiplied sides of x ? y after exponent alignment: x ? y iff L ? R. -/
noncomputable def KQ.cl (x y : KQ) : Nat :=
  Bool.rec (motive := fun _ => Nat)
    (Nat.add (Nat.mul x.p y.q) (Nat.shiftLeft (Nat.mul y.n x.q) (Nat.sub x.e y.e)))
    (Nat.add (Nat.shiftLeft (Nat.mul x.p y.q) (Nat.sub y.e x.e)) (Nat.mul y.n x.q))
    (Nat.ble x.e y.e)
noncomputable def KQ.cr (x y : KQ) : Nat :=
  Bool.rec (motive := fun _ => Nat)
    (Nat.add (Nat.shiftLeft (Nat.mul y.p x.q) (Nat.sub x.e y.e)) (Nat.mul x.n y.q))
    (Nat.add (Nat.mul y.p x.q) (Nat.shiftLeft (Nat.mul x.n y.q) (Nat.sub y.e x.e)))
    (Nat.ble x.e y.e)
noncomputable def KQ.lt (x y : KQ) : Bool := Nat.blt (KQ.cl x y) (KQ.cr x y)
noncomputable def KQ.le (x y : KQ) : Bool := Nat.ble (KQ.cl x y) (KQ.cr x y)
noncomputable def KQ.eq (x y : KQ) : Bool := Nat.beq (KQ.cl x y) (KQ.cr x y)

end Kern
