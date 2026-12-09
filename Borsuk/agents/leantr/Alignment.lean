import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Module

/-! Algebraic bisection of a contact chord. No angular coordinates or limiting arguments. -/

namespace Open3Transfer

open scoped BigOperators

/-- Reciprocal of the contraction factor; `r` is the squared radius. -/
noncomputable def scale (r : ℝ) : ℝ := 1 + (11 / 2) * (1 / 3 - r)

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
    exact add_le_add (le_refl _) (mul_le_mul_of_nonneg_left this hv.le)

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
    dsimp [A]; linarith only [h, hmixed]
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
  have hb0 : b ≤ m * s / 2 := (sq_le_sq₀ hb.le (by positivity)).mp (by
    rw [div_pow, mul_pow, hm2]
    nlinarith [(sq_le_sq₀ (by positivity : 0 ≤ s / 2) ha0.le).mpr ha])
  have heq : b ^ 2 + a ^ 2 = (m * s / 2) ^ 2 + (s / 2) ^ 2 := by
    rw [div_pow, mul_pow, hm2]; linarith
  have hmin := circle_dot_le hb.le ha0.le (by positivity : 0 ≤ s / 2) heq hb0 hx hc
    (by simpa only [mul_comm x a, mul_comm c b] using hcone)
  have hbound : (s * c + m * (s * x)) / 2 ≤ A := by
    dsimp [A]; linarith only [hmixed, hmin]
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
    refine le_of_mul_le_mul_left ?_ hs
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
      change (1 + w) ^ 2 * R ^ 2 - 2 * ((1 + w) * inner ℝ q p) + s ^ 2 = _
      dsimp [δ]; linear_combination (1 + w) ^ 2 * hR2 - (1 + 2 * w) * hR2
    _ ≤ (64 / 81 + 35 / 3) * e ^ 2 + 2 * w * ((21 / 41 + 7 / 40) * e) + w ^ 2 * (1 / 3) := by
      gcongr
    _ ≤ w ^ 2 := by dsimp [w]; nlinarith only [sq_nonneg e]

private theorem inner_frame {u v : V} (hu : ‖u‖ = 1) (hv : ‖v‖ = 1)
    (huv : inner ℝ u v = 0) (a b c d : ℝ) :
    inner ℝ (a • u + b • v) (c • u + d • v) = a * c + b * d := by
  have hvu : inner ℝ v u = 0 := by rwa [real_inner_comm]
  simp [inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right,
    hu, hv, huv, hvu]; ring

private theorem inner_lower {p q : V} {s : ℝ} (hp : ‖p‖ = s) (hq : ‖q‖ = s)
    (h : dist p q ≤ 1) : s ^ 2 - 1 / 2 ≤ inner ℝ p q := by
  have h' := (sq_le_sq₀ dist_nonneg zero_le_one).mpr h
  rw [dist_eq_norm, norm_sub_sq_real, hp, hq] at h'
  linarith only [h']

private theorem align_ordered {S : Set V} {p₀ p₁ p₂ : V} {s w₀ w₁ w₂ : ℝ}
    (hlo : (1521 / 5000 : ℝ) ≤ s ^ 2) (hhi : s ^ 2 ≤ 1 / 3) (hs : 0 < s)
    (hp₀ : p₀ ∈ S) (hp₁ : p₁ ∈ S) (hp₂ : p₂ ∈ S)
    (hn₀ : ‖p₀‖ = s) (hn₁ : ‖p₁‖ = s) (hn₂ : ‖p₂‖ = s)
    (h₀₂ : dist p₀ p₂ ≤ 1) (h₁₂ : dist p₁ p₂ ≤ 1) (hne : p₀ ≠ p₁)
    (hdot : -(s ^ 2) / 2 ≤ inner ℝ p₀ p₁)
    (hw₀ : 0 < w₀) (hw₁ : 0 < w₁) (hw₂ : 0 < w₂)
    (hcenter : w₀ • p₀ + w₁ • p₁ + w₂ • p₂ = 0) :
    ∃ q : Fin 3 → V, (∀ i, ‖q i‖ = √(1 / 3 : ℝ)) ∧ (∑ i, q i) = 0 ∧
      Pairwise (fun i j => dist (q i) (q j) = 1) ∧
      ∀ i, ∃ p ∈ S, ‖scale (s ^ 2) • q i - p‖ ≤ scale (s ^ 2) - 1 := by
  let u₀ := (1 / 2 : ℝ) • (p₀ + p₁)
  let v₀ := (1 / 2 : ℝ) • (p₀ - p₁)
  let a := ‖u₀‖
  let b := ‖v₀‖
  have ha2 : a ^ 2 = (s ^ 2 + inner ℝ p₀ p₁) / 2 := by
    dsimp [a, u₀]
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by norm_num : 0 ≤ (1 / 2 : ℝ)),
      mul_pow, norm_add_sq_real, hn₀, hn₁]
    ring
  have hb2 : b ^ 2 = (s ^ 2 - inner ℝ p₀ p₁) / 2 := by
    dsimp [b, v₀]
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by norm_num : 0 ≤ (1 / 2 : ℝ)),
      mul_pow, norm_sub_sq_real, hn₀, hn₁]
    ring
  have ha : s / 2 ≤ a := (sq_le_sq₀ (by positivity) (norm_nonneg _)).mp (by
    rw [ha2]; linarith only [hdot])
  have ha0 : 0 < a := by linarith
  have hb0 : 0 < b := by
    dsimp [b, v₀]
    rw [norm_smul, Real.norm_eq_abs]
    exact mul_pos (by norm_num) (norm_pos_iff.mpr (sub_ne_zero.mpr hne))
  let u := a⁻¹ • u₀
  let v := b⁻¹ • v₀
  have hu : ‖u‖ = 1 := by dsimp [u]; rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr ha0)]; exact inv_mul_cancel₀ ha0.ne'
  have hv : ‖v‖ = 1 := by dsimp [v]; rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hb0)]; exact inv_mul_cancel₀ hb0.ne'
  have huv : inner ℝ u v = 0 := by
    have hsym : inner ℝ p₁ p₀ = inner ℝ p₀ p₁ := real_inner_comm ..
    simp [u, v, u₀, v₀, real_inner_smul_left, real_inner_smul_right, inner_add_left,
      inner_sub_right, hsym, hn₀, hn₁]
    ring
  let f (x y : ℝ) := x • u + y • v
  have hinner (x y z t : ℝ) : inner ℝ (f x y) (f z t) = x * z + y * t := inner_frame hu hv huv ..
  have hnorm (x y : ℝ) : ‖f x y‖ ^ 2 = x ^ 2 + y ^ 2 := by
    rw [← real_inner_self_eq_norm_sq, hinner]; ring
  have hfsub (x y z t : ℝ) : f x y - f z t = f (x - z) (y - t) := by dsimp [f]; module
  have hsu : a • u = u₀ := smul_inv_smul₀ ha0.ne' _
  have hsv : b • v = v₀ := smul_inv_smul₀ hb0.ne' _
  have h₀ : p₀ = f a b := by dsimp [f]; rw [hsu, hsv]; dsimp [u₀, v₀]; module
  have h₁ : p₁ = f a (-b) := by
    dsimp [f]; rw [hsu, neg_smul, hsv]; dsimp [u₀, v₀]; module
  let c := ((w₀ + w₁) / w₂) * a
  let d := ((w₁ - w₀) / w₂) * b
  have hc : 0 < c := by dsimp [c]; positivity
  have h₂ : p₂ = f (-c) d := calc
    p₂ = w₂⁻¹ • (w₂ • p₂) := (inv_smul_smul₀ hw₂.ne' _).symm
    _ = w₂⁻¹ • (-(w₀ • p₀ + w₁ • p₁)) := by
      rw [← eq_neg_of_add_eq_zero_right hcenter]
    _ = f (-c) d := by rw [h₀, h₁]; dsimp [f, c, d]; simp only [div_eq_mul_inv]; module
  have hcone : a * |d| ≤ b * c := by
    have habs : |w₁ - w₀| ≤ w₀ + w₁ := abs_le.2 ⟨by linarith, by linarith⟩
    dsimp [d, c]
    rw [abs_mul, abs_div, abs_of_pos hb0, abs_of_pos hw₂]
    have h := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right
      (div_le_div_of_nonneg_right habs hw₂.le) hb0.le) ha0.le
    linarith only [h]
  have hdsq : c ^ 2 + |d| ^ 2 = s ^ 2 := by
    rw [sq_abs, ← neg_sq c, ← hnorm, ← h₂, hn₂]
  have hbnd₀ := inner_lower hn₀ hn₂ h₀₂
  have hbnd₁ := inner_lower hn₁ hn₂ h₁₂
  rw [h₀, h₂, hinner] at hbnd₀
  rw [h₁, h₂, hinner] at hbnd₁
  have hbound : a * c + b * |d| ≤ 1 / 2 - s ^ 2 := by
    rcases le_total 0 d with hd | hd
    · rw [abs_of_nonneg hd]; linarith only [hbnd₁]
    · rw [abs_of_nonpos hd]; linarith only [hbnd₀]
  let m := √(3 : ℝ)
  let B := √(s ^ 2 - 1 / 4)
  let R := √(1 / 3 : ℝ)
  have hm : 0 < m := Real.sqrt_pos.2 (by norm_num)
  have hm2 : m ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hB : 0 ≤ B := Real.sqrt_nonneg _
  have hB2 : B ^ 2 = s ^ 2 - 1 / 4 := Real.sq_sqrt (by linarith)
  have hR : 0 ≤ R := Real.sqrt_nonneg _
  have hR2 : R ^ 2 = (1 / 3 : ℝ) := Real.sq_sqrt (by norm_num)
  obtain ⟨hfirst, hthird⟩ := contact_coordinates hs ha hb0 hc (abs_nonneg d) hm hm2 hB hB2
    (by linarith only [ha2, hb2]) hdsq hcone hbound hhi
  let q : Fin 3 → V := ![f (R / 2) (m * R / 2), f (R / 2) (-(m * R / 2)), f (-R) 0]
  have hq0 : q 0 = f (R / 2) (m * R / 2) := rfl
  have hq1 : q 1 = f (R / 2) (-(m * R / 2)) := rfl
  have hq2 : q 2 = f (-R) 0 := rfl
  have hall : ∀ i : Fin 3, i = 0 ∨ i = 1 ∨ i = 2 := by decide
  have hqnorm (i : Fin 3) : ‖q i‖ = R := by
    have hsq : ‖q i‖ ^ 2 = 1 / 3 := by
      rcases hall i with rfl | rfl | rfl <;> simp only [hq0, hq1, hq2, hnorm]
      all_goals first | linear_combination (m ^ 2 + 1) / 4 * hR2 + (1 / 12) * hm2 | linarith only [hR2]
    rw [← Real.sqrt_sq (norm_nonneg _), hsq]
  refine ⟨q, hqnorm, ?_, ?_, ?_⟩
  · rw [Fin.sum_univ_three, hq0, hq1, hq2]; dsimp [f]; module
  · intro i j hij
    rw [dist_eq_norm, ← Real.sqrt_sq (norm_nonneg (q i - q j)), ← Real.sqrt_one]
    congr 1
    rcases hall i with rfl | rfl | rfl <;> rcases hall j with rfl | rfl | rfl
    all_goals first | exact (hij rfl).elim | skip
    all_goals
      simp only [hq0, hq1, hq2, hfsub, hnorm]
      first | linear_combination m ^ 2 * hR2 + hm2 / 3 | linear_combination (m ^ 2 + 9) / 4 * hR2 + hm2 / 12
  · intro i
    rcases hall i with rfl | rfl | rfl
    · refine ⟨p₀, hp₀, repair_norm hs hlo hhi hm.le hm2 hB hB2 (hqnorm _) hn₀ ?_⟩
      rw [h₀, hq0, hinner]; linarith only [mul_le_mul_of_nonneg_left hfirst hR]
    · refine ⟨p₁, hp₁, repair_norm hs hlo hhi hm.le hm2 hB hB2 (hqnorm _) hn₁ ?_⟩
      rw [h₁, hq1, hinner]; linarith only [mul_le_mul_of_nonneg_left hfirst hR]
    · refine ⟨p₂, hp₂, repair_norm hs hlo hhi hm.le hm2 hB hB2 (hqnorm _) hn₂ ?_⟩
      rw [h₂, hq2, hinner]; linarith only [mul_le_mul_of_nonneg_left hthird hR]

/-- A unit equilateral triangle can be adjoined after the uniform contraction.
Each added vertex pairs with one original contact to within `scale (s^2) - 1` before contraction. -/
theorem exists_aligned_triangle {S : Set V} {s : ℝ} (hs : 0 < s)
    (hlo : (1521 / 5000 : ℝ) ≤ s ^ 2) (hhi : s ^ 2 ≤ 1 / 3)
    (p : Fin 3 → V) (w : Fin 3 → ℝ) (hp : ∀ i, p i ∈ S) (hn : ∀ i, ‖p i‖ = s)
    (hd : ∀ i j, dist (p i) (p j) ≤ 1) (hinj : Function.Injective p)
    (hw : ∀ i, 0 < w i) (hcenter : ∑ i, w i • p i = 0) :
    ∃ q : Fin 3 → V, (∀ i, ‖q i‖ = √(1 / 3 : ℝ)) ∧ (∑ i, q i) = 0 ∧
      Pairwise (fun i j => dist (q i) (q j) = 1) ∧
      ∀ i, ∃ z ∈ S, ‖scale (s ^ 2) • q i - z‖ ≤ scale (s ^ 2) - 1 := by
  rw [Fin.sum_univ_three] at hcenter
  have hc₁ : w 1 • p 1 + w 2 • p 2 + w 0 • p 0 = 0 := by rw [← hcenter]; abel
  have hc₂ : w 2 • p 2 + w 0 • p 0 + w 1 • p 1 = 0 := by rw [← hcenter]; abel
  by_cases h01 : -(s ^ 2) / 2 ≤ inner ℝ (p 0) (p 1)
  · exact align_ordered hlo hhi hs (hp 0) (hp 1) (hp 2) (hn 0) (hn 1) (hn 2)
      (hd 0 2) (hd 1 2) (hinj.ne (by decide)) h01 (hw 0) (hw 1) (hw 2) hcenter
  by_cases h12 : -(s ^ 2) / 2 ≤ inner ℝ (p 1) (p 2)
  · exact align_ordered hlo hhi hs (hp 1) (hp 2) (hp 0) (hn 1) (hn 2) (hn 0)
      (hd 1 0) (hd 2 0) (hinj.ne (by decide)) h12 (hw 1) (hw 2) (hw 0) hc₁
  have h20 : -(s ^ 2) / 2 ≤ inner ℝ (p 2) (p 0) := by
    have h := sq_nonneg ‖p 0 + p 1 + p 2‖
    rw [norm_add_sq_real, norm_add_sq_real, inner_add_left, real_inner_comm (p 2) (p 0), hn, hn, hn] at h
    linarith only [h, lt_of_not_ge h01, lt_of_not_ge h12]
  exact align_ordered hlo hhi hs (hp 2) (hp 0) (hp 1) (hn 2) (hn 0) (hn 1)
    (hd 2 1) (hd 0 1) (hinj.ne (by decide)) h20 (hw 2) (hw 0) (hw 1) hc₂

end Open3Transfer

#print axioms Open3Transfer.exists_aligned_triangle
