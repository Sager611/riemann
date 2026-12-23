import Mathlib.Data.Fintype.BigOperators
import Mathlib.Logic.Equiv.Basic
import Mathlib.Tactic.NormNum

namespace Q12Mixed

/-- Relative recolourings on separate blocks can omit different free colours.
Permute each block to omit the same colour without changing the boundary. -/
theorem glueEscape {V I C : Type*} [DecidableEq C]
    (E : V → V → Prop) (Z N : V → Prop) (part : V → I) (c : V → C) (a : C)
    (proper : ∀ u v, E u v → c u ≠ c v)
    (apart : ∀ u v, E u v → ¬Z u → ¬Z v → part u = part v)
    (free : ∀ v, Z v → c v ≠ a)
    (localEscape : ∀ i, ∃ d : V → C, ∃ b : C,
      (∀ v, Z v → d v = c v) ∧ (∀ v, Z v → c v ≠ b) ∧
      (∀ u v, E u v → (Z u ∨ part u = i) → (Z v ∨ part v = i) → d u ≠ d v) ∧
      (∀ v, ¬Z v → part v = i → N v → d v ≠ b)) :
    ∃ g : V → C, (∀ u v, E u v → g u ≠ g v) ∧ (∀ v, Z v → g v = c v) ∧
      (∀ v, N v → g v ≠ a) := by
  classical
  choose d b pin fresh localProper avoid using localEscape
  let f (i : I) := Equiv.swap (b i) a
  let g (v : V) := if Z v then c v else f (part v) (d (part v) v)
  have read (i : I) (v : V) (hv : Z v ∨ part v = i) : g v = f i (d i v) := by
    by_cases hz : Z v
    · simp only [g, ite_eq_left hz, pin i v hz, f]
      exact (Equiv.swap_apply_of_ne_of_ne (fresh i v hz) (free v hz)).symm
    · have hp := hv.resolve_left hz
      simp only [g, ite_eq_right hz, hp]
  have patch (i : I) (u v : V) (h : E u v)
      (hu : Z u ∨ part u = i) (hv : Z v ∨ part v = i) : g u ≠ g v := by
    rw [read i u hu, read i v hv]
    exact fun eq => localProper i u v h hu hv ((f i).injective eq)
  refine ⟨g, ?_, ?_, ?_⟩
  · intro u v h
    by_cases hu : Z u
    · by_cases hv : Z v
      · simpa only [g, ite_eq_left hu, ite_eq_left hv] using proper u v h
      · exact patch (part v) u v h (Or.inl hu) (Or.inr rfl)
    · by_cases hv : Z v
      · exact patch (part u) u v h (Or.inr rfl) (Or.inl hv)
      · exact patch (part v) u v h (Or.inr (apart u v h hu hv)) (Or.inr rfl)
  · intro v hz
    simp only [g, ite_eq_left hz]
  · intro v hn
    by_cases hz : Z v
    · simpa only [g, ite_eq_left hz] using free v hz
    · rw [read (part v) v (Or.inr rfl)]
      intro he
      have hb : f (part v) (b (part v)) = a := Equiv.swap_apply_left _ _
      exact avoid (part v) v hz rfl hn ((f (part v)).injective (he.trans hb.symm))

/-- If each deleted vertex or complete gate can spoil at most one selected path,
an all-path certificate injects the paths into its vertices and gates. -/
theorem sevenLaneBound (z m : ℕ) (pick : Fin 7 → Fin z ⊕ Fin m)
    (inj : Function.Injective pick) : 8 ≤ z + 2 ^ m := by
  have count : 7 ≤ z + m := by
    simpa using Fintype.card_le_of_injective pick inj
  have step (n : ℕ) : n + 1 ≤ 2 ^ n := by
    induction n with
    | zero => decide
    | succ i ih =>
      rw [pow_succ]
      omega
  have hm := step m
  omega

theorem twoGateBoundary : (∀ z : Fin 5, ¬7 ≤ z.val + 2) ∧ 7 ≤ 5 + 2 := by decide

theorem matchedSquared : 2 * (6 / 25 : ℚ) * (1 - (-17 / 25)) + 4 * (1 / 100) =
    (23 / 25 : ℚ) ^ 2 := by norm_num

#print axioms glueEscape
#print axioms sevenLaneBound
#print axioms twoGateBoundary
#print axioms matchedSquared

end Q12Mixed
