/-! # KQ2Core (agent kern, pilot): exact rationals (p − n) / (2^e · q) with exponent alignment. -/

namespace Kern2

theorem pos_mul {a b : Nat} (ha : 0 < a) (hb : 0 < b) : 0 < Nat.mul a b := Nat.mul_pos ha hb
theorem pos_sub {a b : Nat} (h : Nat.blt a b = true) : 0 < Nat.sub b a :=
  Nat.sub_pos_of_lt (Nat.le_of_ble_eq_true h)

structure KQ where
  p : Nat
  n : Nat
  e : Nat
  q : Nat
  hq : 0 < q

def KQ.mk1 (p n e : Nat) : KQ := ⟨p, n, e, 1, Nat.one_pos⟩
def KQ.zero : KQ := ⟨0, 0, 0, 1, Nat.one_pos⟩
def KQ.one : KQ := ⟨1, 0, 0, 1, Nat.one_pos⟩
def KQ.nat (m : Nat) : KQ := ⟨m, 0, 0, 1, Nat.one_pos⟩
def KQ.negNat (m : Nat) : KQ := ⟨0, m, 0, 1, Nat.one_pos⟩
def KQ.frac (p n e q : Nat) : KQ := ⟨p, n, e, Nat.succ q, Nat.succ_pos q⟩

/-- Same q: align exponents. -/
noncomputable def KQ.addq (xp xn xe yp yn ye q : Nat) (hq : 0 < q) : KQ :=
  Bool.rec (motive := fun _ => KQ)
    ⟨Nat.add xp (Nat.shiftLeft yp (Nat.sub xe ye)), Nat.add xn (Nat.shiftLeft yn (Nat.sub xe ye)), xe, q, hq⟩
    ⟨Nat.add (Nat.shiftLeft xp (Nat.sub ye xe)) yp, Nat.add (Nat.shiftLeft xn (Nat.sub ye xe)) yn, ye, q, hq⟩
    (Nat.ble xe ye)

noncomputable def KQ.add0 (x y : KQ) : KQ :=
  Bool.rec (motive := fun _ => KQ)
    (KQ.addq (Nat.mul x.p y.q) (Nat.mul x.n y.q) x.e (Nat.mul y.p x.q) (Nat.mul y.n x.q) y.e (Nat.mul x.q y.q)
      (pos_mul x.hq y.hq))
    (KQ.addq x.p x.n x.e y.p y.n y.e x.q x.hq) (Nat.beq x.q y.q)

noncomputable def KQ.add (x y : KQ) : KQ :=
  Bool.rec (motive := fun _ => KQ) (Bool.rec (motive := fun _ => KQ) (KQ.add0 x y) x (Nat.beq y.p y.n)) y
    (Nat.beq x.p x.n)

def KQ.neg (x : KQ) : KQ := ⟨x.n, x.p, x.e, x.q, x.hq⟩
noncomputable def KQ.sub (x y : KQ) : KQ := KQ.add x (KQ.neg y)

noncomputable def KQ.mul (x y : KQ) : KQ :=
  Bool.rec (motive := fun _ => KQ)
    (Bool.rec (motive := fun _ => KQ)
      ⟨Nat.add (Nat.mul x.p y.p) (Nat.mul x.n y.n), Nat.add (Nat.mul x.p y.n) (Nat.mul x.n y.p), Nat.add x.e y.e,
        Nat.mul x.q y.q, pos_mul x.hq y.hq⟩ KQ.zero (Nat.beq y.p y.n))
    KQ.zero (Nat.beq x.p x.n)

noncomputable def KQ.div (x y : KQ) : KQ :=
  (Bool.rec (motive := fun b => Nat.blt y.n y.p = b → KQ)
    (fun _ => (Bool.rec (motive := fun b => Nat.blt y.p y.n = b → KQ)
      (fun _ => KQ.zero)
      (fun h => ⟨Nat.shiftLeft (Nat.mul x.n y.q) y.e, Nat.shiftLeft (Nat.mul x.p y.q) y.e, x.e,
        Nat.mul x.q (Nat.sub y.n y.p), pos_mul x.hq (pos_sub h)⟩)
      (Nat.blt y.p y.n)) rfl)
    (fun h => ⟨Nat.shiftLeft (Nat.mul x.p y.q) y.e, Nat.shiftLeft (Nat.mul x.n y.q) y.e, x.e,
        Nat.mul x.q (Nat.sub y.p y.n), pos_mul x.hq (pos_sub h)⟩)
    (Nat.blt y.n y.p)) rfl

/-- x < y: (xp − xn)·2^ye·yq < (yp − yn)·2^xe·xq, aligned by the exponent difference. -/
noncomputable def KQ.cmpL (x y : KQ) : Nat × Nat :=
  Bool.rec (motive := fun _ => Nat × Nat)
    (Nat.add (Nat.mul x.p y.q) (Nat.shiftLeft (Nat.mul y.n x.q) (Nat.sub x.e y.e)),
     Nat.add (Nat.shiftLeft (Nat.mul y.p x.q) (Nat.sub x.e y.e)) (Nat.mul x.n y.q))
    (Nat.add (Nat.shiftLeft (Nat.mul x.p y.q) (Nat.sub y.e x.e)) (Nat.mul y.n x.q),
     Nat.add (Nat.mul y.p x.q) (Nat.shiftLeft (Nat.mul x.n y.q) (Nat.sub y.e x.e)))
    (Nat.ble x.e y.e)
noncomputable def KQ.lt (x y : KQ) : Bool := Nat.blt (KQ.cmpL x y).1 (KQ.cmpL x y).2
noncomputable def KQ.le (x y : KQ) : Bool := Nat.ble (KQ.cmpL x y).1 (KQ.cmpL x y).2
noncomputable def KQ.eq (x y : KQ) : Bool := Nat.beq (KQ.cmpL x y).1 (KQ.cmpL x y).2

end Kern2
