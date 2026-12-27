import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Independent check of the four scalar rows of PROOF.md §B2.
   After multiplying f − F(q) by 128 c² N⁴ Z², the gap is a quartic.
   Its expansion in u = q − left, v = 1.8 − q has positive coefficients. -/
namespace ContactBands

noncomputable def gap (N c t f q : ℝ) : ℝ :=
  let Z := (1 + 1/N - q/2)/2
  64*N^2 * (2*c^2*N^2*Z^2 * (f - (1 - 2/N)*q - 2*(N-1)*Z^2) + (t-q)^2)

theorem six {q : ℝ} (l : 1.034 ≤ q) (r : q ≤ 1.8) :
    0 < gap 7 0.75 1.81 1.81 q := by
  let u := q - 1.034
  let v := 1.8 - q
  have hu : 0 ≤ u := sub_nonneg.mpr l
  have hv : 0 ≤ v := sub_nonneg.mpr r
  have h : 0 < (1.8 - 1.034 : ℝ) := by linarith
  have hp : 0 < (1.8 - 1.034)^4 * gap 7 0.75 1.81 1.81 q := by
    calc
      0 < 0.1 * (1.8 - 1.034)^4 + 133.479905716266 * v^4 +
          14038.0107278048 * u * v^3 + 16584.20611966 * u^2 * v^2 +
          6355.12034 * u^3 * v + 885.594 * u^4 := by positivity
      _ = _ := by unfold gap; dsimp [u, v]; ring
  exact pos_of_mul_pos_right hp (by positivity)

theorem seven {q : ℝ} (l : 1.076 ≤ q) (r : q ≤ 1.8) :
    0 < gap 8 0.775 1.91 1.91 q := by
  let u := q - 1.076
  let v := 1.8 - q
  have hu : 0 ≤ u := sub_nonneg.mpr l
  have hv : 0 ≤ v := sub_nonneg.mpr r
  have h : 0 < (1.8 - 1.076 : ℝ) := by linarith
  have hp : 0 < (1.8 - 1.076)^4 * gap 8 0.775 1.91 1.91 q := by
    calc
      0 < 0.1 * (1.8 - 1.076)^4 + 55.12565405708288 * v^4 +
          24339.442861920256 * u * v^3 + 29731.58607488 * u^2 * v^2 +
          11754.09724672 * u^3 * v + 1575.1452 * u^4 := by positivity
      _ = _ := by unfold gap; dsimp [u, v]; ring
  exact pos_of_mul_pos_right hp (by positivity)

theorem eightWindow {q : ℝ} (l : 1.1113 ≤ q) (r : q ≤ 1.8) :
    0 < gap 9 0.8 1.9999 1.9998 q := by
  let u := q - 1.1113
  let v := 1.8 - q
  have hu : 0 ≤ u := sub_nonneg.mpr l
  have hv : 0 ≤ v := sub_nonneg.mpr r
  have h : 0 < (1.8 - 1.1113 : ℝ) := by linarith
  have hp : 0 < (1.8 - 1.1113)^4 * gap 9 0.8 1.9999 1.9998 q := by
    calc
      0 < 0.1 * (1.8 - 1.1113)^4 + 1.648848103949557248 * v^4 +
          39965.713511386371072 * u * v^3 + 49988.57616024873984 * u^2 * v^2 +
          20313.10074190848 * u^3 * v + 2731.39942848 * u^4 := by positivity
      _ = _ := by unfold gap; dsimp [u, v]; ring
  exact pos_of_mul_pos_right hp (by positivity)

theorem eightSlack {q : ℝ} (l : 1.111 ≤ q) (r : q ≤ 1.8) :
    0 < gap 9 0.8 1.9999 2.0002 q := by
  let u := q - 1.111
  let v := 1.8 - q
  have hu : 0 ≤ u := sub_nonneg.mpr l
  have hv : 0 ≤ v := sub_nonneg.mpr r
  have h : 0 < (1.8 - 1.111 : ℝ) := by linarith
  have hp : 0 < (1.8 - 1.111)^4 * gap 9 0.8 1.9999 2.0002 q := by
    calc
      0 < 0.1 * (1.8 - 1.111)^4 + 0.82137527397888 * v^4 +
          40020.180080354304 * u * v^3 + 50049.787246930944 * u^2 * v^2 +
          20334.5895634944 * u^3 * v + 2733.7948512 * u^4 := by positivity
      _ = _ := by unfold gap; dsimp [u, v]; ring
  exact pos_of_mul_pos_right hp (by positivity)

def FrameRow (N r s K D d : ℝ) : Prop :=
  (N-2)/(2*N-2) < r ∧ r ≤ (N-1)/(2*N) ∧
  1-2*r ≤ (1+d)/(N+(N-2)*d) ∧
  (2-2*s)^2 ≤ (2*N*s/(N-1))*(K*(1+1/N))^2 ∧
  1/(N-2*d) ≤ 0.15 ∧ 2/(N*(N-2*d)) ≤ 0.044 ∧
  (0.044+2*0.59)/(1+1/N) ≤ 1.125 ∧ 1+1.125*d ≤ K ∧ K^2*D < 2*(1-1/10^29)^2

theorem frame :
    FrameRow 7 (77/180) 0.412 1.05 1.81 0.04 ∧
    FrameRow 8 (355/812) 0.43 1.023 1.91 0.02 ∧
    FrameRow 9 (4/9-9/10^32) (4/9-3/10^30) (1+1/10^29) (2-1/10^28) (8/10^30) := by
  norm_num [FrameRow]

#print axioms frame
#print axioms six
#print axioms seven
#print axioms eightWindow
#print axioms eightSlack
end ContactBands
