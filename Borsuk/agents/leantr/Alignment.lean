import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Module

/-! Algebraic bisection of a contact chord. No angular coordinates or limiting arguments. -/

namespace Open3Transfer

open scoped BigOperators

/-- Reciprocal of the contraction factor; `r` is the squared radius. -/
def scale (r : ℝ) : ℝ := 1 + (11 / 2) * (1 / 3 - r)

private theorem circle_dot_strict {a b c d u v : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 0 ≤ d) (h : a ^ 2 + b ^ 2 = c ^ 2 + d ^ 2) (hac : a < c)
    (hu : 0 ≤ u) (hv : 0 < v) (horient : u * b ≤ v * a) :
    u * c + v * d < u * a + v * b := by
  have hc := ha.trans hac.le
  have hdb : d < b := (sq_lt_sq₀ hd hb).mp (by nlinarith [(sq_lt_sq₀ ha hc).mpr hac])
  have hcross : u * (b + d) < v * (a + c) := by
    linarith [mul_le_mul_of_nonneg_left hdb.le hu, mul_lt_mul_of_pos_left hac hv]
  have hsum : 0 < b + d := by linarith
  have hid : (a + c) * (c - a) = (b - d) * (b + d) := by linarith only [h]
  have hmul : u * (c - a) * (b + d) < v * (b - d) * (b + d) := calc
    _ = u * (b + d) * (c - a) := by ring
    _ < v * (a + c) * (c - a) := mul_lt_mul_of_pos_right hcross (sub_pos.mpr hac)
    _ = _ := by rw [mul_assoc, hid]; ring
  linarith [lt_of_mul_lt_mul_right hmul hsum.le]

private theorem circle_dot_le {a b c d u v : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 0 ≤ d) (h : a ^ 2 + b ^ 2 = c ^ 2 + d ^ 2) (hac : a ≤ c)
    (hu : 0 ≤ u) (hv : 0 < v) (horient : u * b ≤ v * a) :
    u * c + v * d ≤ u * a + v * b := by
  rcases lt_or_eq_of_le hac with hlt | rfl
  · exact (circle_dot_strict ha hb hd h hlt hu hv horient).le
  · have : d ≤ b := (sq_le_sq₀ hd hb).mp (by linarith)
    exact add_le_add_left (mul_le_mul_of_nonneg_left this hv.le) _

private theorem circle_sector {s a b m : ℝ} (hs : 0 ≤ s) (ha : s / 2 ≤ a) (hb : 0 ≤ b)
    (hm : 0 ≤ m) (hm2 : m ^ 2 = 3) (h : a ^ 2 + b ^ 2 = s ^ 2) : b ≤ m * a := by
  have ha0 : 0 ≤ a := by linarith
  apply (sq_le_sq₀ hb (mul_nonneg hm ha0)).mp
  rw [mul_pow, hm2]
  nlinarith [(sq_le_sq₀ (by positivity : 0 ≤ s / 2) ha0).mpr ha]

/-- In bisector coordinates the contacts are `(a,±b),(-c,±x)` with `a x ≤ b c`.
`(A,B)` is the extremal first contact, multiplied by `s`. -/
private theorem contact_coordinates {s a b c x m B : ℝ} (hs : 0 < s)
    (ha : s / 2 ≤ a) (hb : 0 < b) (hc : 0 < c) (hx : 0 ≤ x)
    (hm : 0 < m) (hm2 : m ^ 2 = 3) (hB : 0 ≤ B) (hB2 : B ^ 2 = s ^ 2 - 1 / 4)
    (hab : a ^ 2 + b ^ 2 = s ^ 2) (hcx : c ^ 2 + x ^ 2 = s ^ 2)
    (hcone : a * x ≤ b * c) (hmixed : a * c + b * x ≤ 1 / 2 - s ^ 2)
    (hhi : s ^ 2 ≤ 1 / 3) :
    let A := 1 / 2 - s ^ 2
    (A + m * B) / 2 ≤ s * (a + m * b) / 2 ∧ (A + m * B) / 2 ≤ s * c := by
  let A : ℝ := 1 / 2 - s ^ 2
  change (A + m * B) / 2 ≤ s * (a + m * b) / 2 ∧ (A + m * B) / 2 ≤ s * c
  have ha0 : 0 < a := by linarith
  have hA : s ^ 2 / 2 ≤ A := by dsimp [A]; linarith
  have hAB : A ^ 2 + B ^ 2 = (s ^ 2) ^ 2 := by dsimp [A]; linear_combination hB2
  have hSA : s * a ≤ A := by
    have hcs : c ≤ s := (sq_le_sq₀ hc.le hs.le).mp (by nlinarith)
    have h := circle_dot_le hc.le hx (by norm_num : (0 : ℝ) ≤ 0)
      (by simpa using hcx) hcs ha0.le hb hcone
    linarith
  have hfirst : (A + m * B) / 2 ≤ s * (a + m * b) / 2 := by
    have horient : 1 * (s * b) ≤ m * (s * a) := by
      rw [one_mul, mul_left_comm]
      exact mul_le_mul_of_nonneg_left (circle_sector hs.le ha hb.le hm.le hm2 hab) hs.le
    have heq : (s * a) ^ 2 + (s * b) ^ 2 = A ^ 2 + B ^ 2 := by
      linear_combination s ^ 2 * hab - hAB
    have h := circle_dot_le (mul_nonneg hs.le ha0.le) (mul_nonneg hs.le hb.le) hB
      heq hSA zero_le_one hm horient
    linear_combination (norm := linarith) h / 2
  refine ⟨hfirst, ?_⟩
  have hac : a ≤ c := by
    by_contra! h
    have hbx : b < x := (sq_lt_sq₀ hb.le hx).mp (by nlinarith [(sq_lt_sq₀ hc.le ha0.le).mpr h])
    have h' := mul_lt_mul_of_pos_left hbx ha0
    have h'' := mul_lt_mul_of_pos_left h hb
    linarith
  have hxb : x ≤ b := (sq_le_sq₀ hx hb.le).mp (by nlinarith [(sq_le_sq₀ ha0.le hc.le).mpr hac])
  have hb0 : b ≤ m * s / 2 := (sq_le_sq₀ hb.le (by positivity)).mp (by
    rw [div_pow, mul_pow, hm2]
    nlinarith [(sq_le_sq₀ (by positivity : 0 ≤ s / 2) ha0.le).mpr ha])
  have heq : b ^ 2 + a ^ 2 = (m * s / 2) ^ 2 + (s / 2) ^ 2 := by
    rw [div_pow, mul_pow, hm2]; linarith
  have hmin := circle_dot_le hb.le ha0.le (by positivity : 0 ≤ s / 2) heq hb0 hx hc hcone
  have hbound : (s * c + m * (s * x)) / 2 ≤ A := by
    linarith only [hmixed, hmin]
  let C := (A + m * B) / 2
  let D := (m * A - B) / 2
  have hD : 0 ≤ D := by
    dsimp [D]
    linarith [circle_sector (sq_nonneg s) hA hB hm.le hm2 hAB]
  have hCD : C ^ 2 + D ^ 2 = (s ^ 2) ^ 2 := by
    dsimp [C, D]
    linear_combination hAB + (A ^ 2 + B ^ 2) / 4 * hm2
  have hCD' : (C + m * D) / 2 = A := by
    dsimp [C, D]; linear_combination A / 4 * hm2
  by_contra! hlt
  have horient : 1 * (s * x) ≤ m * (s * c) := by
    rw [one_mul, mul_left_comm]
    apply mul_le_mul_of_nonneg_left _ hs.le
    exact circle_sector hs.le (ha.trans hac) hx hm.le hm2 hcx
  have heq' : (s * c) ^ 2 + (s * x) ^ 2 = C ^ 2 + D ^ 2 := by
    linear_combination s ^ 2 * hcx - hCD
  have h' := circle_dot_strict (mul_nonneg hs.le hc.le) (mul_nonneg hs.le hx) hD heq'
    (show s * c < C from hlt) zero_le_one hm horient
  linarith only [h', hbound, hCD']

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

private theorem repair_norm {s m B : ℝ} (hs : 0 < s)
    (hlo : (1521 / 5000 : ℝ) ≤ s ^ 2) (hhi : s ^ 2 ≤ 1 / 3)
    (hm : 0 ≤ m) (hm2 : m ^ 2 = 3) (hB : 0 ≤ B) (hB2 : B ^ 2 = s ^ 2 - 1 / 4)
    {q p : V} (hq : ‖q‖ = √(1 / 3 : ℝ)) (hp : ‖p‖ = s)
    (hdot : √(1 / 3 : ℝ) * ((1 / 2 - s ^ 2 + m * B) / 2) ≤ s * inner ℝ q p) :
    ‖scale (s ^ 2) • q - p‖ ≤ scale (s ^ 2) - 1 := by
  let R := √(1 / 3 : ℝ)
  let e := (1 / 3 : ℝ) - s ^ 2
  let w := (11 / 2 : ℝ) * e
  let t := 2 * (m * B)
  let C := (1 / 2 - s ^ 2 + m * B) / 2
  have hR0 : 0 ≤ R := Real.sqrt_nonneg _
  have hR2 : R ^ 2 = (1 / 3 : ℝ) := Real.sq_sqrt (by norm_num)
  have he : 0 ≤ e := sub_nonneg.mpr hhi
  have he' : e ≤ 3 / 100 := by dsimp [e]; linarith
  have hw : 0 ≤ w := by dsimp [w]; positivity
  have ht0 : 0 ≤ t := by dsimp [t]; positivity
  have ht2 : t ^ 2 = 12 * s ^ 2 - 3 := by
    dsimp [t]; rw [mul_pow, mul_pow, hm2, hB2]; ring
  have htmin : (4 / 5 : ℝ) ≤ t := (sq_le_sq₀ (by norm_num) ht0).mp (by linarith)
  have htmax : t ≤ 1 := (sq_le_sq₀ ht0 zero_le_one).mp (by linarith)
  have hsurplus : s ^ 2 - C = (1 - t) ^ 2 / 8 := by
    dsimp [C]; have htdef : t = 2 * (m * B) := rfl
    nlinarith only [ht2, htdef]
  have htlim : 1 - t ≤ (20 / 3) * e := by
    have h := mul_le_mul_of_nonneg_left (show (9 / 5 : ℝ) ≤ 1 + t by linarith) (sub_nonneg.mpr htmax)
    dsimp [e]; nlinarith only [h, ht2]
  have hClim : s ^ 2 - C ≤ (50 / 9) * e ^ 2 := by
    have h := (sq_le_sq₀ (sub_nonneg.mpr htmax) (by positivity : 0 ≤ (20 / 3) * e)).mpr htlim
    rw [mul_pow] at h
    linarith only [hsurplus, h]
  have hRs : s ≤ R := (sq_le_sq₀ hs.le hR0).mp (by rwa [hR2])
  have hsum : (9 / 8 : ℝ) ≤ R + s := by
    have hR' : (23 / 40 : ℝ) ≤ R := (sq_le_sq₀ (by norm_num) hR0).mp (by rw [hR2]; norm_num)
    have hs' : (11 / 20 : ℝ) ≤ s := (sq_le_sq₀ (by norm_num) hs.le).mp (by linarith)
    linarith
  have hratio : R ≤ (21 / 20) * s := (sq_le_sq₀ hR0 (by positivity)).mp (by
    rw [hR2, mul_pow]; linarith)
  have heprod : (R - s) * (R + s) = e := by dsimp [e]; nlinarith only [hR2]
  have hdiff : R - s ≤ (8 / 9) * e := by
    linarith only [heprod, mul_le_mul_of_nonneg_left hsum (sub_nonneg.mpr hRs)]
  have hrad : R * (R - s) ≤ (21 / 41) * e := by
    have hr' : R ≤ (21 / 41) * (R + s) := by linarith
    nlinarith only [heprod, mul_le_mul_of_nonneg_right hr' (sub_nonneg.mpr hRs)]
  let δ := R * s - inner ℝ q p
  have hδ : δ ≤ (35 / 6) * e ^ 2 := by
    apply (mul_le_mul_left₀ hs).mp
    calc
      s * δ ≤ R * (s ^ 2 - C) := by dsimp [δ]; nlinarith only [show R * C ≤ s * inner ℝ q p from hdot]
      _ ≤ R * ((50 / 9) * e ^ 2) := mul_le_mul_of_nonneg_left hClim hR0
      _ ≤ ((21 / 20) * s) * ((50 / 9) * e ^ 2) := mul_le_mul_of_nonneg_right hratio (by positivity)
      _ = s * ((35 / 6) * e ^ 2) := by ring
  have hD : (R - s) ^ 2 + 2 * δ ≤ (64 / 81 + 35 / 3) * e ^ 2 := by
    have h := (sq_le_sq₀ (sub_nonneg.mpr hRs) (by positivity : 0 ≤ (8 / 9) * e)).mpr hdiff
    rw [mul_pow] at h; linarith only [h, hδ]
  have hA : R * (R - s) + δ ≤ (21 / 41 + 7 / 40) * e := by
    nlinarith only [hrad, hδ, mul_le_mul_of_nonneg_right he' he]
  have hg : scale (s ^ 2) = 1 + w := rfl
  rw [hg, add_sub_cancel_left]
  apply (sq_le_sq₀ (norm_nonneg _) hw).mp
  calc
    ‖(1 + w) • q - p‖ ^ 2 = (R - s) ^ 2 + 2 * δ + 2 * w * (R * (R - s) + δ) + w ^ 2 * (1 / 3) := by
      rw [norm_sub_sq_real, real_inner_smul_left, norm_smul, Real.norm_eq_abs,
        abs_of_nonneg (by positivity : 0 ≤ 1 + w), hq, hp, mul_pow]
      change (1 + w) ^ 2 * R ^ 2 + s ^ 2 - 2 * ((1 + w) * inner ℝ q p) = _
      dsimp [δ]; linear_combination (1 + w) ^ 2 * hR2 - (1 + 2 * w) * hR2
    _ ≤ (64 / 81 + 35 / 3) * e ^ 2 + 2 * w * ((21 / 41 + 7 / 40) * e) + w ^ 2 * (1 / 3) := by
      gcongr
    _ ≤ w ^ 2 := by dsimp [w]; nlinarith only [sq_nonneg e]
