import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/- The two endpoint rectangles in PROOF.md §2 and the last algebra in §3. -/
namespace PhaseFive

noncomputable def lower (k d z w : ℝ) : ℝ :=
  let x := 0.98275 - 0.152*z
  let y := 0.98275 - 0.055*w
  k*(x*y - 2*z*w) + d*(x*w + y*z + 2*z*w) -
    (0.185 - 4.98*z)*1.733*w - 2.829*z*(0.185 - 5.2*w)

theorem endpoints {z w : ℝ}
    (za : 0 ≤ z) (zb : z ≤ 0.01852) (wa : 0 ≤ w) (wb : w ≤ 0.01765) :
    0.6954 < lower 0.7313 0.0493 z w ∧ 0.6954 < lower 0.725 1.4 z w := by
  have p := mul_nonneg za wa
  have q := mul_nonneg za (sub_nonneg.mpr wb)
  have r := mul_nonneg (sub_nonneg.mpr zb) wa
  have s := mul_nonneg (sub_nonneg.mpr zb) (sub_nonneg.mpr wb)
  unfold lower
  constructor <;> linarith only [p,q,r,s]

theorem cross {a b v w j : ℝ}
    (ha : 0.999999^2 / 0.295 ≤ a^2 + 1 + 2*a*v)
    (hb : 0.999999^2 / 0.295 ≤ b^2 + 1 + 2*b*w)
    (hj : a*v + b*w - (0.999999^2 / (2*0.295) - 1) +
        (1 - 0.999999^2) / (2*0.295) < a*b*j) :
    1 < 0.295*(a^2 + b^2 + 2*a*b*j) := by
  linarith

theorem lengths : 60*3*(0.0349 : ℝ) < 2*3.14159 ∧
    60*(2*(3.14160 : ℝ) - 4*1.545) < 2*3.14159 := by norm_num

#print axioms endpoints
#print axioms cross
#print axioms lengths
end PhaseFive
