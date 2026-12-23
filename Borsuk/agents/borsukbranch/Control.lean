import Mathlib.Basic.Real.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 800000

namespace Open5Control

abbrev P := ℤ × ℤ × ℤ × ℤ

/-- Entries scale the four physical axes by √5/160, √11/640, 1/80, 1/80. -/
abbrev sites : Fin 11 → P :=
  ![(40, 0, 0, 0), (-20, 40, 35, 0), (-20, 40, -35, 0),
    (-20, -40, 0, 35), (-20, -40, 21, -28),
    (0, 0, -40, 0), (0, 0, 40, 0), (0, 0, 0, -40), (0, 0, -24, 32),
    (0, 0, 0, 40), (0, 0, 24, -32)]

/-- Squared distance multiplied by 409600 (=256·40²). -/
abbrev d2Num (x y : P) : ℤ :=
  80 * (x.1 - y.1)^2 + 11 * (x.2.1 - y.2.1)^2 +
    64 * ((x.2.2.1 - y.2.2.1)^2 + (x.2.2.2 - y.2.2.2)^2)

abbrev unitEdges : List (Fin 11 × Fin 11) :=
  [(1, 5), (2, 6), (3, 7), (4, 8), (5, 6), (7, 9), (8, 10)]

theorem unit_edges_exact : ∀ i j : Fin 11,
    d2Num (sites i) (sites j) = 409600 ↔ (i, j) ∈ unitEdges ∨ (j, i) ∈ unitEdges := by decide +kernel

theorem all_compatible : ∀ i j : Fin 11, d2Num (sites i) (sites j) ≤ 409600 := by decide +kernel

theorem contact_diameter : ∀ i j : Fin 5,
    d2Num (sites (Fin.castLE (by decide) i)) (sites (Fin.castLE (by decide) j)) ≤ 384000 :=
  by decide +kernel

theorem contact_norms : ∀ i : Fin 5,
    d2Num (sites (Fin.castLE (by decide) i)) (0, 0, 0, 0) = 128000 := by decide +kernel

/-- The only affine representation of 0 using the five orthogonal-coordinate contacts. -/
theorem weights {a b c d e : ℝ} (hs : a + b + c + d + e = 1)
    (h1 : a - (b + c + d + e) / 2 = 0) (h2 : b + c - d - e = 0)
    (h3 : (7/8) * (b-c) + (21/40) * e = 0) (h4 : (7/8) * d - (7/10) * e = 0) :
    a = 1/3 ∧ b = 1/9 ∧ c = 2/9 ∧ d = 4/27 ∧ e = 5/27 := by
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem exact_branches : ∀ i : Fin 11,
    (∃ j k : Fin 11, j ≠ k ∧ d2Num (sites i) (sites j) = 409600 ∧ d2Num (sites i) (sites k) = 409600)
      ↔ i = 5 ∨ i = 6 ∨ i = 7 ∨ i = 8 := by decide +kernel

theorem witness_separation :
    d2Num (sites 1) (sites 6) = 51200 ∧ d2Num (sites 2) (sites 5) = 51200 ∧
    d2Num (sites 3) (sites 9) = 51200 ∧ d2Num (sites 4) (sites 10) = 51200 := by decide +kernel

theorem control_radius_in_external_residual {R e : ℝ} (hR : 0 < R) (hR2 : R^2 = 5/16)
    (he0 : 0 ≤ e) (he : e ≤ 1/64) :
    15461/50000 < ((R + e) / (1 + 2 * e))^2 ∧
      ((R + e) / (1 + 2 * e))^2 < 7327/20000 := by
  have hRl : 559/1000 < R := by nlinarith
  have hRu : R < 14/25 := by nlinarith
  have hd : 0 < 1 + 2 * e := by linarith
  have hx : 557/1000 < (R + e) / (1 + 2 * e) := by
    rw [lt_div_iff₀ hd]
    linarith
  have hy : (R + e) / (1 + 2 * e) < 14/25 := by
    rw [div_lt_iff₀ hd]
    linarith
  exact ⟨by nlinarith, by nlinarith⟩

#print axioms Open5Control.unit_edges_exact
#print axioms Open5Control.exact_branches
#print axioms Open5Control.control_radius_in_external_residual

end Open5Control
