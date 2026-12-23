import Mathlib.Basic.Real.Basic

namespace Q10Borrow

def colour {X : Type*} (old : X → Fin 3) (core : X → Prop) [DecidablePred core]
    (inner outer : X → Fin 3) (x : X) : Option (Fin 3) :=
  if old x = 0 then none else some (if core x then inner x else outer x)

theorem glueGuarded {X : Type*} (D : X → X → ℝ) (T : ℝ) (old : X → Fin 3)
    (core : X → Prop) [DecidablePred core] (inner outer : X → Fin 3)
    (ho : ∀ x y, old x = old y → D x y ≤ T)
    (hii : ∀ x y, old x ≠ 0 → old y ≠ 0 →
      core x → core y → inner x = inner y → D x y ≤ T)
    (hoo : ∀ x y, old x ≠ 0 → old y ≠ 0 →
      ¬core x → ¬core y → outer x = outer y → D x y ≤ T)
    (hio : ∀ x y, old x ≠ 0 → old y ≠ 0 →
      core x → ¬core y → inner x = outer y → D x y ≤ T)
    (hoi : ∀ x y, old x ≠ 0 → old y ≠ 0 →
      ¬core x → core y → outer x = inner y → D x y ≤ T)
    {x y : X} (heq : colour old core inner outer x = colour old core inner outer y) :
    D x y ≤ T := by
  by_cases hx : old x = 0
  · by_cases hy : old y = 0
    · exact ho x y (hx.trans hy.symm)
    · simp [colour, hx, hy] at heq
  · by_cases hy : old y = 0
    · simp [colour, hx, hy] at heq
    · by_cases hcx : core x <;> by_cases hcy : core y
      · exact hii x y hx hy hcx hcy (by simpa [colour, hx, hy, hcx, hcy] using heq)
      · exact hio x y hx hy hcx hcy (by simpa [colour, hx, hy, hcx, hcy] using heq)
      · exact hoi x y hx hy hcx hcy (by simpa [colour, hx, hy, hcx, hcy] using heq)
      · exact hoo x y hx hy hcx hcy (by simpa [colour, hx, hy, hcx, hcy] using heq)

private def sign (p : Fin 2) : ℤ := if p = 0 then 1 else -1

private def axis (i : Fin 3) (p : Fin 2) : ℤ × ℤ × ℤ :=
  if i = 0 then (1, sign p, 0) else if i = 1 then (1, 0, sign p) else (0, 1, sign p)

private def dot (x y : ℤ × ℤ × ℤ) : ℤ :=
  x.1*y.1 + x.2.1*y.2.1 + x.2.2*y.2.2

theorem zeroHeightDistances :
    (∀ i : Fin 3, ∀ p : Fin 2, dot (axis i p) (axis i p) = 2) ∧
    (∀ i : Fin 3, dot (axis i 0) (axis i 1) = 0) ∧
    (∀ i j : Fin 3, ∀ p q : Fin 2, i ≠ j →
      dot (axis i p) (axis j q) = 1 ∨ dot (axis i p) (axis j q) = -1) := by
  decide

private def negTriangle (row : Fin 3 → Fin 2) : Prop :=
  dot (axis 0 (row 0)) (axis 1 (row 1)) *
  dot (axis 1 (row 1)) (axis 2 (row 2)) *
  dot (axis 2 (row 2)) (axis 0 (row 0)) = -1

private def row (x y z : Fin 2) (i : Fin 3) : Fin 2 :=
  if i = 0 then x else if i = 1 then y else z

theorem zeroHeightNoPivot :
    ∀ i : Fin 3, ∀ p : Fin 2, ∃ x y z : Fin 2,
      negTriangle (row x y z) ∧ row x y z i ≠ p := by
  unfold negTriangle
  decide

#print axioms glueGuarded
#print axioms zeroHeightDistances
#print axioms zeroHeightNoPivot

end Q10Borrow
