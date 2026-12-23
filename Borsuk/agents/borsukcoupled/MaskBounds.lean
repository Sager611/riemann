import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

set_option autoImplicit false

namespace Q8Mask

private theorem sq_le_sq_of_bounds {x y : ℝ} (hx : 0 ≤ x) (h : x ≤ y) :
    x ^ 2 ≤ y ^ 2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ y + x by linarith)]

private theorem le_of_sq_le_sq_of_nonneg {x y : ℝ} (hy : 0 ≤ y) (h : x ^ 2 ≤ y ^ 2) :
    x ≤ y := by
  by_contra! hxy
  nlinarith [mul_pos (sub_pos.mpr hxy) (show 0 < x + y by linarith)]

theorem sq_sum_cap {x y m t : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hxm : x ≤ m) (hym : y ≤ m) (hs : x + y ≤ 2 * t) :
    x ^ 2 + y ^ 2 ≤ m ^ 2 + (2 * t - m) ^ 2 := by
  have one (u v : ℝ) (hv : 0 ≤ v) (hum : u ≤ m) (hu : t < u)
      (hs' : u + v ≤ 2 * t) : u ^ 2 + v ^ 2 ≤ m ^ 2 + (2 * t - m) ^ 2 := by
    have hv' := sq_le_sq_of_bounds hv (show v ≤ 2 * t - u by linarith)
    have hu' := sq_le_sq_of_bounds (show 0 ≤ u - t by linarith)
      (show u - t ≤ m - t by linarith)
    nlinarith only [hv', hu']
  by_cases hxt : x ≤ t
  · by_cases hyt : y ≤ t
    · nlinarith only [sq_le_sq_of_bounds hx hxt, sq_le_sq_of_bounds hy hyt,
        sq_nonneg (m - t)]
    · simpa only [add_comm (y ^ 2) (x ^ 2)] using
        one y x hx hym (lt_of_not_ge hyt) (by linarith)
  · exact one x y hy hxm (lt_of_not_ge hxt) hs

/-- Contact feasibility and an exact compatible maximum exclude a common planar
120 degree sector. The final premise is the scalar consequence of capture. -/
theorem no_capture {x y b k : ℝ}
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hxm : x ≤ 49 / 125) (hym : y ≤ 49 / 125)
    (hbs : b ^ 2 = (1 / 4 - x ^ 2) * (1 / 4 - y ^ 2))
    (hk : -(5 / 8) + (559 / 250) * ((x + y) / 2) ≤ k)
    (hcap : k ^ 2 + b ^ 2 - b * k ≤ (x * y) ^ 2) : False := by
  let a := (x + y) / 2
  let p := x * y
  change -(5 / 8) + (559 / 250) * a ≤ k at hk
  change k ^ 2 + b ^ 2 - b * k ≤ p ^ 2 at hcap
  have ha : 0 ≤ a := by dsimp [a]; linarith
  have ham : a ≤ 49 / 125 := by dsimp [a]; linarith
  have hp : 0 ≤ p := mul_nonneg hx hy
  have hpa : p ≤ a ^ 2 := by
    dsimp [p, a]
    nlinarith only [sq_nonneg (x - y)]
  have hpbs : b ^ 2 - p ^ 2 = 1 / 16 - (x ^ 2 + y ^ 2) / 4 := by
    dsimp [p]
    rw [hbs]
    ring
  have hb₁ : b ≤ 1 / 4 - a ^ 2 := by
    have tpos : 0 ≤ (1 : ℝ) / 4 - (x ^ 2 + y ^ 2) / 2 := by
      nlinarith only [sq_le_sq_of_bounds hx hxm, sq_le_sq_of_bounds hy hym]
    have bs' : b ^ 2 ≤ (1 / 4 - (x ^ 2 + y ^ 2) / 2) ^ 2 := by
      rw [hbs]
      nlinarith only [sq_nonneg ((x ^ 2 - y ^ 2) / 2)]
    have h := le_of_sq_le_sq_of_nonneg tpos bs'
    dsimp [a]
    nlinarith only [h, sq_nonneg (x - y)]
  by_cases hlo : a ≤ 33 / 100
  · have hxy := sq_sum_cap hx hy hxm hym (show x + y ≤ 2 * (33 / 100) by
      dsimp [a] at hlo
      linarith)
    have hps := sq_le_sq_of_bounds hp
      (hpa.trans (sq_le_sq_of_bounds ha hlo))
    nlinarith only [hxy, hps, hpbs, hcap, sq_nonneg (k - b / 2)]
  by_cases hmid : a ≤ 17 / 50
  · have hxy := sq_sum_cap hx hy hxm hym (show x + y ≤ 2 * (17 / 50) by
      dsimp [a] at hmid
      linarith)
    have kb : (1411 / 10000 : ℝ) ≥ b := by
      have hs := sq_le_sq_of_bounds (by norm_num : 0 ≤ (33 / 100 : ℝ)) (le_of_not_ge hlo)
      linarith
    have kl : (1411 / 12500 : ℝ) ≤ k := by linarith
    have hprod := mul_nonneg (sub_nonneg.mpr kl)
      (show 0 ≤ k + (1411 / 12500 : ℝ) - 1411 / 10000 by linarith)
    have hprod' := mul_nonneg (show 0 ≤ k by linarith) (sub_nonneg.mpr kb)
    nlinarith only [hxy, hpbs, hcap, hprod, hprod']
  · have hincr := mul_nonneg (sub_nonneg.mpr (le_of_not_ge hmid))
      (show 0 ≤ (559 / 250 : ℝ) - (7 / 6) * (a + 17 / 50) by linarith)
    have hka : (7 / 6) * p < k := by nlinarith only [hincr, hk, hpa]
    have hks := sq_le_sq_of_bounds (show 0 ≤ (7 / 6) * p by positivity) (le_of_lt hka)
    have kh : k > 0 := lt_of_le_of_lt (by positivity) hka
    by_cases hz : p = 0
    · have h' := sq_pos_of_pos kh
      nlinarith only [hcap, hz, h', sq_nonneg (b - k / 2)]
    · have h' := sq_pos_of_pos (lt_of_le_of_ne hp (Ne.symm hz))
      nlinarith only [hcap, hks, h', sq_nonneg (b - k / 2)]

/-- For axial slopes at most 1/6, the centre diameter is at most 1/3
and the common-sector squared-distance loss is at least 1/9. -/
theorem small_slope_gaps {a b k d : ℝ}
    (ha : a ≤ 1 / 36) (hb : 2 / 9 ≤ b) (hk : b - a ≤ k)
    (hd : d + 1 / 2 + 2 * k ≤ 1) :
    d ≤ 1 / 9 ∧ (1 / 9 : ℝ) ≤ b - 4 * a := by
  constructor <;> linarith

/-- The recycled mask at the endpoint can hold only at a seam and maximal height. -/
theorem endpoint_seam {q beta m s : ℝ}
    (hq : 0 ≤ q) (hqmax : q ≤ 1 / 6) (hb : 0 ≤ beta) (hbs : 2 / 9 ≤ beta ^ 2)
    (hm : beta / 2 ≤ m) (hss : s ^ 2 = 2) (hr : m ≤ s * q) :
    q = 1 / 6 ∧ m = beta / 2 := by
  have hmq := sq_le_sq_of_bounds (show 0 ≤ m by linarith) hr
  rw [mul_pow, hss] at hmq
  have hmb := sq_le_sq_of_bounds (show 0 ≤ beta / 2 by linarith) hm
  have hqq := sq_le_sq_of_bounds hq hqmax
  constructor
  · exact le_antisymm hqmax (le_of_sq_le_sq_of_nonneg hq (by nlinarith only [hbs, hmq, hmb]))
  · exact le_antisymm (le_of_sq_le_sq_of_nonneg (by linarith) (by
      nlinarith only [hmq, hqq, hbs])) hm

#print axioms no_capture
#print axioms small_slope_gaps
#print axioms endpoint_seam

end Q8Mask
