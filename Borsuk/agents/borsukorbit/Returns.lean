import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace Open3Returns

lemma split_bound (f g : ℝ → ℝ) (hf : Monotone f) (hg : Monotone g)
    (hs : ∀ t, f t + g t ≤ t) (x y : ℝ) :
    f x + g y ≤ max x y := by
  rcases le_total x y with h | h
  · rw [max_eq_right h]
    have hfx := hf h
    linarith [hs y]
  · rw [max_eq_left h]
    have hgy := hg h
    linarith [hs x]

lemma directed_gap (L x y a b m : ℝ) (hx : -a ≤ x) (hy : y ≤ L + b)
    (h : -a < x ∨ y < L + b) (hab : a + b ≤ m) :
    y - x < L + m := by
  rcases h with h | h <;> linarith

lemma depth_slack (c k a d : ℝ) (hc : 0 ≤ c) (hk : 0 ≤ k) (ha : 0 ≤ a)
    (hd : 0 ≤ d) :
    a ^ 2 * min c k ≤ c * (a - d) ^ 2 + 2 * a * d * k := by
  rcases le_total c k with h | h
  · rw [min_eq_left h]
    have hd' := mul_nonneg hc (sq_nonneg d)
    have h' := mul_nonneg (mul_nonneg ha hd) (sub_nonneg.mpr h)
    nlinarith
  · rw [min_eq_right h]
    have hd' := mul_nonneg hk (sq_nonneg d)
    have h' := mul_nonneg (sub_nonneg.mpr h) (sq_nonneg (a - d))
    nlinarith

lemma own_union {X : Type} (bad : X → X → Prop) (C D : Set X)
    (hs : ∀ {x y}, bad x y → bad y x)
    (hc : ∀ x ∈ C, ∀ y ∈ C, ¬bad x y)
    (hd : ∀ x ∈ D, ∀ y ∈ C ∪ D, ¬bad x y) :
    ∀ x ∈ C ∪ D, ∀ y ∈ C ∪ D, ¬bad x y := by
  intro x hx y hy hxy
  rcases hx with hx | hx
  · rcases hy with hy | hy
    · exact hc x hx y hy hxy
    · exact hd y hy x (Or.inl hx) (hs hxy)
  · exact hd x hx y hy hxy

lemma reserve_subtract {X : Type} (bad : X → X → Prop) (C D : Set X)
    (hit : ∀ x ∈ C, ∀ y ∈ C, bad x y → x ∈ D ∨ y ∈ D) :
    ∀ x ∈ C \ D, ∀ y ∈ C \ D, ¬bad x y := by
  intro x hx y hy hb
  rcases hit x hx.1 y hy.1 hb with h | h
  · exact hx.2 h
  · exact hy.2 h

#print axioms split_bound
#print axioms directed_gap
#print axioms depth_slack
#print axioms own_union
#print axioms reserve_subtract

end Open3Returns
