import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

namespace Q10BeltFree

theorem relaxedCone : Real.sqrt (1 / 2) ≤ 99 / 140 := by
  by_contra! h
  have ha := mul_lt_mul_of_pos_right h (by norm_num : (0 : ℝ) < 99 / 140)
  have hb := mul_lt_mul_of_pos_left h (Real.sqrt_pos.2 (by norm_num : (0 : ℝ) < 1 / 2))
  have hs := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 1 / 2)
  nlinarith [lt_trans ha hb]

theorem productCap {s t T : ℝ} (h : s^2+t^2 = 6-T) :
    s*t ≤ 3-T/2 := by
  nlinarith [sq_nonneg (s-t)]

/-- T: sum of squared support radii; B: sum of squared partner displacements.
G: independent mean cross slack; E: four deficits and the centroid term. -/
theorem coupledGap {T B G E s t : ℝ} (hB : B ≤ T)
    (hfour : 2*T+B = 4-E+G) (hnorm : s^2+t^2 = 6-T)
    (hcone : -(99/140)*(s*t) ≤ -3+(T+B+G)/2) :
    14+181*E ≤ 601*G := by
  have hcap := mul_le_mul_of_nonneg_left (productCap hnorm)
    (by norm_num : (0 : ℝ) ≤ 99/140)
  linarith

theorem rationalGap {G E : ℝ} (hE : 0 ≤ E) (h : 14+181*E ≤ 601*G) :
    1/43+(3/10)*E < G := by
  linarith

theorem crossActiveExcluded {T B E s t : ℝ} (hE : 0 ≤ E) (hB : B ≤ T)
    (hfour : 2*T+B = 4-E) (hnorm : s^2+t^2 = 6-T) :
    -3+(T+B)/2 < -(99/140)*(s*t) := by
  by_contra! h
  have hg := coupledGap (G := 0) hB (by simpa using hfour) hnorm (by simpa using h)
  linarith

theorem trianglesControl :
    -(99/140 : ℝ)*((3/2)*(3/2)) ≤ -9/8 ∧
    14+181*(1/4 : ℝ) ≤ 601*(3/4) := by
  norm_num

theorem crossCycleControl :
    (-2 : ℝ) < -(99/140)*(5/2) ∧ (0 : ℝ) < 14+181 := by
  norm_num

theorem pathControl :
    (∃ (a b : Fin 6), a = 0 ∧ (b = 0 ∨ b = 1) ∧ a ≠ b) ∧
    (∃ (a b : Fin 6), a = 1 ∧ (b = 0 ∨ b = 1) ∧ a ≠ b) ∧
    ¬∃ (a b c : Fin 6), a = 0 ∧ b = 1 ∧ (c = 0 ∨ c = 1) ∧ a ≠ c ∧ b ≠ c := by
  refine ⟨⟨0, 1, rfl, Or.inr rfl, by decide⟩, ⟨1, 0, rfl, Or.inl rfl, by decide⟩, ?_⟩
  rintro ⟨a, b, c, ha, hb, hc, hac, hbc⟩
  rcases hc with h0 | h1
  · exact hac (ha.trans h0.symm)
  · exact hbc (hb.trans h1.symm)

theorem liftPath {H L M N C : ℝ}
    (hL : L^2 = 3-5*H^2) (hM : M^2 = 3-(5+C^2)*H^2)
    (hN : N^2 = 3-(1+C^2)*H^2) :
    L^2+H^2+(2*H)^2 = 3 ∧
    M^2+(2*H)^2+(C*H)^2+H^2 = 3 ∧
    M^2+(C*H)^2+H^2 = 3-4*H^2 ∧
    N^2+(C*H)^2+H^2 = 3 := by
  constructor
  · nlinarith
  constructor
  · nlinarith
  constructor <;> nlinarith

#print axioms relaxedCone
#print axioms productCap
#print axioms coupledGap
#print axioms rationalGap
#print axioms crossActiveExcluded
#print axioms trianglesControl
#print axioms crossCycleControl
#print axioms pathControl
#print axioms liftPath

end Q10BeltFree
