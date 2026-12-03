import Mathlib.Data.Rat.Floor
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Tactic.LinearCombination
import KQCore

/-! # KQBridge (agent kern): KQ.toRat is a homomorphism for every KQ operation -/

namespace Kern

/-- decide / BEq with an arbitrary (possibly differently elaborated) instance. -/
@[simp] theorem dec_true {p : Prop} (h : Decidable p) : (@decide p h = true) = p := by
  cases h <;> simp [*]

@[simp] theorem beq_dec {α : Type} (h : DecidableEq α) (a b : α) :
    (@BEq.beq α (@instBEqOfDecidableEq α h) a b = true) = (a = b) := by
  show (@decide (a = b) (h a b) = true) = (a = b)
  exact dec_true _

/-- The rational value of a KQ. -/
def KQ.toRat (x : KQ) : ℚ := ((x.p : ℚ) - x.n) / (2 ^ x.e * x.q)

theorem KQ.den_pos (x : KQ) : (0 : ℚ) < 2 ^ x.e * x.q := by
  have := x.hq
  positivity

theorem nat_shiftLeft (a k : ℕ) : Nat.shiftLeft a k = a * 2 ^ k := Nat.shiftLeft_eq a k

@[simp] theorem KQ.toRat_mk (p n e q : ℕ) (hq : 0 < q) :
    (KQ.mk p n e q hq).toRat = ((p : ℚ) - n) / (2 ^ e * q) := rfl

@[simp] theorem KQ.toRat_zero : KQ.zero.toRat = 0 := by simp [KQ.toRat, KQ.zero]
@[simp] theorem KQ.toRat_one : KQ.one.toRat = 1 := by simp [KQ.toRat, KQ.one]
@[simp] theorem KQ.toRat_nat (m : ℕ) : (KQ.nat m).toRat = m := by simp [KQ.toRat, KQ.nat]
@[simp] theorem KQ.toRat_negNat (m : ℕ) : (KQ.negNat m).toRat = -m := by simp [KQ.toRat, KQ.negNat]
@[simp] theorem KQ.toRat_mk1 (p n e : ℕ) : (KQ.mk1 p n e).toRat = ((p : ℚ) - n) / 2 ^ e := by
  simp [KQ.toRat, KQ.mk1]

theorem KQ.toRat_addq (xp xn xe yp yn ye q : ℕ) (hq : 0 < q) :
    (KQ.addq xp xn xe yp yn ye q hq).toRat = ((xp : ℚ) - xn) / (2 ^ xe * q) + ((yp : ℚ) - yn) / (2 ^ ye * q) := by
  have hq' : (0 : ℚ) < q := by exact_mod_cast hq
  unfold KQ.addq
  cases h : Nat.ble xe ye
  · have hle : ye ≤ xe := by
      have := Nat.not_le_of_not_ble_eq_true (by rw [h]; decide)
      omega
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hle
    simp only [KQ.toRat, Nat.add_eq, nat_shiftLeft, Nat.sub_eq, Nat.add_sub_cancel_left]
    push_cast
    rw [pow_add]
    field_simp
    ring
  · have hle : xe ≤ ye := Nat.le_of_ble_eq_true h
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hle
    simp only [KQ.toRat, Nat.add_eq, nat_shiftLeft, Nat.sub_eq, Nat.add_sub_cancel_left]
    push_cast
    rw [pow_add]
    field_simp
    ring

@[simp] theorem KQ.toRat_add (x y : KQ) : (KQ.add x y).toRat = x.toRat + y.toRat := by
  have hx := x.hq
  have hy := y.hq
  have hx' : (0 : ℚ) < x.q := by exact_mod_cast hx
  have hy' : (0 : ℚ) < y.q := by exact_mod_cast hy
  unfold KQ.add
  cases h : Nat.beq x.q y.q
  · rw [KQ.toRat_addq]
    simp only [KQ.toRat, Nat.mul_eq]
    push_cast
    field_simp
  · have he : x.q = y.q := Nat.eq_of_beq_eq_true h
    rw [KQ.toRat_addq]
    simp only [KQ.toRat]
    rw [he]

@[simp] theorem KQ.toRat_neg (x : KQ) : (KQ.neg x).toRat = -x.toRat := by
  simp only [KQ.toRat, KQ.neg]
  ring

@[simp] theorem KQ.toRat_sub (x y : KQ) : (KQ.sub x y).toRat = x.toRat - y.toRat := by
  simp only [KQ.sub, KQ.toRat_add, KQ.toRat_neg]
  ring

@[simp] theorem KQ.toRat_mul (x y : KQ) : (KQ.mul x y).toRat = x.toRat * y.toRat := by
  have hx' : (0 : ℚ) < x.q := by exact_mod_cast x.hq
  have hy' : (0 : ℚ) < y.q := by exact_mod_cast y.hq
  simp only [KQ.toRat, KQ.mul, Nat.add_eq, Nat.mul_eq]
  push_cast
  rw [pow_add]
  field_simp
  ring

@[simp] theorem KQ.toRat_div (x y : KQ) : (KQ.div x y).toRat = x.toRat / y.toRat := by
  have hx' : (0 : ℚ) < x.q := by exact_mod_cast x.hq
  have hy' : (0 : ℚ) < y.q := by exact_mod_cast y.hq
  unfold KQ.div
  split_ifs with h1 h2
  · have hlt : y.n < y.p := by simpa [Nat.blt_eq] using h1
    have hs : ((y.p - y.n : ℕ) : ℚ) = (y.p : ℚ) - y.n := by push_cast [hlt.le]; ring
    have hne : (y.p : ℚ) - y.n ≠ 0 := by
      have : (y.n : ℚ) < y.p := by exact_mod_cast hlt
      linarith
    simp only [KQ.toRat, nat_shiftLeft, Nat.mul_eq, Nat.sub_eq]
    push_cast
    rw [hs]
    field_simp
  · have hlt : y.p < y.n := by simpa [Nat.blt_eq] using h2
    have hs : ((y.n - y.p : ℕ) : ℚ) = (y.n : ℚ) - y.p := by push_cast [hlt.le]; ring
    have hne : (y.p : ℚ) - y.n ≠ 0 := by
      have : (y.p : ℚ) < y.n := by exact_mod_cast hlt
      linarith
    have hne' : (y.n : ℚ) - y.p ≠ 0 := by
      have : (y.p : ℚ) < y.n := by exact_mod_cast hlt
      linarith
    simp only [KQ.toRat, nat_shiftLeft, Nat.mul_eq, Nat.sub_eq]
    push_cast
    rw [hs]
    field_simp
    ring
  · have e : y.p = y.n := by
      have a : ¬ y.n < y.p := by simpa [Nat.blt_eq] using h1
      have b : ¬ y.p < y.n := by simpa [Nat.blt_eq] using h2
      omega
    rw [KQ.toRat_zero]
    simp [KQ.toRat, e]

/-- Key identity for comparisons: (cl − cr) has the sign of x − y. -/
theorem KQ.cl_cr (x y : KQ) : ∃ c : ℚ, 0 < c ∧ ((KQ.cl x y : ℚ) - KQ.cr x y) = c * (x.toRat - y.toRat) := by
  have hx' : (0 : ℚ) < x.q := by exact_mod_cast x.hq
  have hy' : (0 : ℚ) < y.q := by exact_mod_cast y.hq
  unfold KQ.cl KQ.cr
  cases h : Nat.ble x.e y.e
  · have hle : y.e ≤ x.e := by
      have := Nat.not_le_of_not_ble_eq_true (by rw [h]; decide)
      omega
    obtain ⟨k, hk⟩ := Nat.exists_eq_add_of_le hle
    refine ⟨(x.q : ℚ) * y.q * 2 ^ x.e, by positivity, ?_⟩
    simp only [KQ.toRat, nat_shiftLeft, Nat.add_eq, Nat.mul_eq, Nat.sub_eq]
    rw [hk, Nat.add_sub_cancel_left]
    push_cast
    rw [pow_add]
    field_simp
    ring
  · have hle : x.e ≤ y.e := Nat.le_of_ble_eq_true h
    obtain ⟨k, hk⟩ := Nat.exists_eq_add_of_le hle
    refine ⟨(x.q : ℚ) * y.q * 2 ^ y.e, by positivity, ?_⟩
    simp only [KQ.toRat, nat_shiftLeft, Nat.add_eq, Nat.mul_eq, Nat.sub_eq]
    rw [hk, Nat.add_sub_cancel_left]
    push_cast
    rw [pow_add]
    field_simp
    ring

theorem KQ.lt_eq (x y : KQ) : KQ.lt x y = decide (x.toRat < y.toRat) := by
  obtain ⟨c, hc, he⟩ := KQ.cl_cr x y
  rw [Bool.eq_iff_iff, decide_eq_true_eq]
  unfold KQ.lt
  rw [Nat.blt_eq, ← Nat.cast_lt (α := ℚ), ← sub_neg, he, ← sub_neg (a := x.toRat)]
  constructor
  · intro h
    by_contra h'
    push_neg at h'
    nlinarith [mul_nonneg hc.le h']
  · intro h
    nlinarith [mul_pos hc (neg_pos.mpr h)]

theorem KQ.le_eq (x y : KQ) : KQ.le x y = decide (x.toRat ≤ y.toRat) := by
  obtain ⟨c, hc, he⟩ := KQ.cl_cr x y
  rw [Bool.eq_iff_iff, decide_eq_true_eq]
  unfold KQ.le
  rw [Nat.ble_eq, ← Nat.cast_le (α := ℚ), ← sub_nonpos, he, ← sub_nonpos (a := x.toRat)]
  constructor
  · intro h
    by_contra h'
    push_neg at h'
    nlinarith [mul_pos hc h']
  · intro h
    nlinarith [mul_nonneg hc.le (neg_nonneg.mpr h)]

theorem KQ.eq_eq (x y : KQ) : KQ.eq x y = (x.toRat == y.toRat) := by
  obtain ⟨c, hc, he⟩ := KQ.cl_cr x y
  rw [Bool.eq_iff_iff, beq_iff_eq]
  unfold KQ.eq
  rw [Nat.beq_eq, ← Nat.cast_inj (R := ℚ), ← sub_eq_zero, he, mul_eq_zero, sub_eq_zero]
  constructor
  · rintro (h | h)
    · exact absurd h hc.ne'
    · exact h
  · intro h
    exact Or.inr h

end Kern
