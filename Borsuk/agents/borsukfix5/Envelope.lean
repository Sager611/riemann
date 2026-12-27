import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Second certificate: polynomial positivity, not subdivision.
   D is squared distance after scaling by √2, q = u+v, p = uv,
   B is the product of the two positive coordinate offsets. -/
namespace ContactFive

private noncomputable def gap (q t b : ℝ) :=
  36 * b^2 * (t - 2*q/3 - 10*b^2) + (t-q)^2

private theorem band_gap {q : ℝ} (l : 1.17 ≤ q) (r : q ≤ 5/3) :
    0 < gap q 1.999 (0.61955 - 0.215*q) := by
  let h := q - 1.17
  have hh : 0 ≤ h := by dsimp [h]; linarith
  have hc : 0 ≤ 0.5 - h := by dsimp [h]; linarith
  calc
    0 < 0.02791029664 + h * (3.6 * (h - 0.93)^2 + 0.4632153472 +
        0.000753196 * h + (0.1725285675 + 0.769230225 * (0.5 - h)) * h^2) := by
          positivity
    _ = _ := by unfold gap; dsimp [h]; ring

private theorem jung_gap {q : ℝ} (l : 0.983 ≤ q) (r : q ≤ 5/3) :
    0 < gap q 1.678112 (7/12 - q/4) := by
  let h := q - 0.983
  have hh : 0 ≤ h := by dsimp [h]; linarith
  have hc : 0 ≤ 0.684 - h := by dsimp [h]; linarith
  calc
    0 < 0.0038007 + h * (5 * (h - 0.81)^2 +
        0.229124734291 + 0.0673135625 * h +
        (0.13375 + 1.40625 * (0.684 - h)) * h^2) := by positivity
    _ ≤ _ := by
      unfold gap
      dsimp [h]
      linarith only [l]

private theorem finish {q p B D t b : ℝ} (qt : q ≤ t)
    (pos : 0 < B) (size : B ≤ b^2)
    (angle : q ≤ D → (D-q)^2 ≤ 2*p)
    (moment : 18*B*(D - 2*q/3 - 10*B) ≤ -p)
    (hg : 0 < gap q t b) : D < t := by
  by_contra! h
  have h1 := angle (qt.trans h)
  have h2 : (t-q)^2 ≤ (D-q)^2 := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr qt), sq_nonneg (D-t)]
  have nonneg : 0 ≤ 2*q/3 + 10*B - D := by
    by_contra! hn
    have hl := mul_pos (show 0 < 18*B by positivity)
      (show 0 < D - 2*q/3 - 10*B by linarith)
    linarith only [hl, moment, h1, sq_nonneg (D-q)]
  have h3 := mul_le_mul size
    (show 2*q/3 + 10*B - D ≤ 2*q/3 + 10*b^2 - t by linarith)
    nonneg (sq_nonneg b)
  unfold gap at hg
  linarith only [h1,h2,h3,moment,hg]

theorem band {q p B D : ℝ} (r : q ≤ 5/3) (pos : 0 < B)
    (angle : q ≤ D → (D-q)^2 ≤ 2*p)
    (cone : D ≤ 1.707107*q)
    (moment : 18*B*(D - 2*q/3 - 10*B) ≤ -p)
    (size : 1.17 ≤ q → B ≤ (0.61955 - 0.215*q)^2) :
    D < 1.999 := by
  by_cases l : 1.17 ≤ q
  · exact finish (by linarith) pos (size l) angle moment (band_gap l r)
  · linarith

theorem jung {q p B D : ℝ} (r : q ≤ 5/3) (pos : 0 < B)
    (angle : q ≤ D → (D-q)^2 ≤ 2*p)
    (cone : D ≤ 1.707107*q)
    (moment : 18*B*(D - 2*q/3 - 10*B) ≤ -p)
    (size : B ≤ (7/12 - q/4)^2) :
    D < 1.678112 := by
  by_cases l : 0.983 ≤ q
  · exact finish (by linarith) pos size angle moment (jung_gap l r)
  · linarith

#print axioms band
#print axioms jung
end ContactFive
