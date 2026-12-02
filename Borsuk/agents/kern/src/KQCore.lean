/-! # KQCore (agent kern): kernel-friendly exact rationals for certificate checking

A value is (p - n)/d with p n d : Nat and d > 0 (no normalisation). All operations are direct Nat operations
(GMP-accelerated in the kernel) and Bool recursors; no type classes, no Int, no well-founded recursion.
Core only (no Mathlib): certificate chunk modules import only this and the K-checkers.
The correspondence with Rat (toRat and the homomorphism lemmas) is in KQBridge. -/

namespace Kern

theorem pos_mul {a b : Nat} (ha : 0 < a) (hb : 0 < b) : 0 < Nat.mul a b := Nat.mul_pos ha hb
theorem pos_sub {a b : Nat} (h : Nat.blt a b = true) : 0 < Nat.sub b a :=
  Nat.sub_pos_of_lt (Nat.le_of_ble_eq_true h)

structure KQ where
  p : Nat
  n : Nat
  d : Nat
  hd : 0 < d

/-- Literal (p - n)/(d + 1). -/
def KQ.mk1 (p n d : Nat) : KQ := ⟨p, n, Nat.succ d, Nat.succ_pos d⟩
def KQ.zero : KQ := ⟨0, 0, 1, Nat.one_pos⟩
def KQ.one : KQ := ⟨1, 0, 1, Nat.one_pos⟩
def KQ.nat (m : Nat) : KQ := ⟨m, 0, 1, Nat.one_pos⟩
def KQ.negNat (m : Nat) : KQ := ⟨0, m, 1, Nat.one_pos⟩

noncomputable def KQ.add (x y : KQ) : KQ :=
  Bool.rec (motive := fun _ => KQ)
    ⟨Nat.add (Nat.mul x.p y.d) (Nat.mul y.p x.d), Nat.add (Nat.mul x.n y.d) (Nat.mul y.n x.d), Nat.mul x.d y.d,
      pos_mul x.hd y.hd⟩
    ⟨Nat.add x.p y.p, Nat.add x.n y.n, x.d, x.hd⟩ (Nat.beq x.d y.d)

def KQ.neg (x : KQ) : KQ := ⟨x.n, x.p, x.d, x.hd⟩

noncomputable def KQ.sub (x y : KQ) : KQ :=
  Bool.rec (motive := fun _ => KQ)
    ⟨Nat.add (Nat.mul x.p y.d) (Nat.mul y.n x.d), Nat.add (Nat.mul x.n y.d) (Nat.mul y.p x.d), Nat.mul x.d y.d,
      pos_mul x.hd y.hd⟩
    ⟨Nat.add x.p y.n, Nat.add x.n y.p, x.d, x.hd⟩ (Nat.beq x.d y.d)

def KQ.mul (x y : KQ) : KQ :=
  ⟨Nat.add (Nat.mul x.p y.p) (Nat.mul x.n y.n), Nat.add (Nat.mul x.p y.n) (Nat.mul x.n y.p), Nat.mul x.d y.d,
    pos_mul x.hd y.hd⟩

/-- Division with the convention x / 0 = 0 (as in Rat). -/
noncomputable def KQ.div (x y : KQ) : KQ :=
  (Bool.rec (motive := fun b => Nat.blt y.n y.p = b → KQ)
    (fun _ => (Bool.rec (motive := fun b => Nat.blt y.p y.n = b → KQ)
      (fun _ => KQ.zero)
      (fun h => ⟨Nat.mul x.n y.d, Nat.mul x.p y.d, Nat.mul x.d (Nat.sub y.n y.p), pos_mul x.hd (pos_sub h)⟩)
      (Nat.blt y.p y.n)) rfl)
    (fun h => ⟨Nat.mul x.p y.d, Nat.mul x.n y.d, Nat.mul x.d (Nat.sub y.p y.n), pos_mul x.hd (pos_sub h)⟩)
    (Nat.blt y.n y.p)) rfl

def KQ.lt (x y : KQ) : Bool :=
  Nat.blt (Nat.add (Nat.mul x.p y.d) (Nat.mul y.n x.d)) (Nat.add (Nat.mul y.p x.d) (Nat.mul x.n y.d))
def KQ.le (x y : KQ) : Bool :=
  Nat.ble (Nat.add (Nat.mul x.p y.d) (Nat.mul y.n x.d)) (Nat.add (Nat.mul y.p x.d) (Nat.mul x.n y.d))
def KQ.eq (x y : KQ) : Bool :=
  Nat.beq (Nat.add (Nat.mul x.p y.d) (Nat.mul y.n x.d)) (Nat.add (Nat.mul y.p x.d) (Nat.mul x.n y.d))

/-- Boolean connectives as recursors. -/
noncomputable def band (a b : Bool) : Bool := Bool.rec (motive := fun _ => Bool) false b a
noncomputable def bor (a b : Bool) : Bool := Bool.rec (motive := fun _ => Bool) b true a

end Kern
