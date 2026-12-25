import Mathlib.Basic.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
Finite and algebraic parts of PROOF.md (three contacts, 0.30922 ≤ r ≤ 0.32).
Checked here: the contact region (K), the cap condition, the cover of the bearings in one cell (Lemma 1),
Lemma 2 (radius), Lemma 3 (monotone in the cosine), Lemma 4 for colour 3, Lemma 6 (seminorm) with the
error estimate used by certificate 2, and the last step of Proposition 5.
Not formalised: the geometry of the twelve patches, Lemmas 7 and 8, and the certified inequality (★).
-/

noncomputable section

namespace ContactFan

/-! ### Section 1 and 3 -/

/-- Two contacts on the sphere of squared radius ρ with cosine c have squared distance ≤ 3 iff c ≥ (2ρ - 3)/(2ρ). -/
theorem side_iff (ρ c : ℝ) (hρ : 0 < ρ) : 2 * ρ * (1 - c) ≤ 3 ↔ (2 * ρ - 3) / (2 * ρ) ≤ c := by
  rw [div_le_iff₀ (by positivity)]
  constructor <;> intro h <;> linarith

/-- The region (K): angles t₁, t₂ at the vertex contact, the third angle 360 - t₁ - t₂ is the largest, t₂ ≤ t₁. -/
theorem region (t₁ t₂ θmax : ℝ) (h₁₂ : t₂ ≤ t₁) (hbig : t₁ ≤ 360 - (t₁ + t₂)) (hmax : 360 - (t₁ + t₂) ≤ θmax) :
    360 - θmax ≤ t₁ + t₂ ∧ t₁ + t₂ ≤ 240 ∧ 0 ≤ t₁ - t₂ ∧ t₁ - t₂ ≤ 720 - 3 * (t₁ + t₂) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

/-- The cap: |√ρ n - p|² = 2ρ(1 + C) ≥ 3 iff C ≥ 3/(2ρ) - 1, where C = cos η. -/
theorem cap_iff (ρ C : ℝ) (hρ : 0 < ρ) : 3 ≤ 2 * ρ * (1 + C) ↔ 3 / (2 * ρ) - 1 ≤ C := by
  rw [sub_le_iff_le_add, div_le_iff₀ (by positivity)]
  constructor <;> intro h <;> linarith

/-! ### Section 4: the colours of one cell cover every reduced bearing -/

/-- Lemma 1, one cell. f, g are -1 (absent) or ≥ 0; τ is the reduced bearing. -/
theorem cell_cover (f g τ : ℝ) (hf : f = -1 ∨ 0 ≤ f) (hg : g = -1 ∨ 0 ≤ g) (hfg : max f 0 + max g 0 ≤ 90)
    (h0 : 0 ≤ τ) (h1 : τ ≤ 90) :
    (0 ≤ f ∧ τ ≤ f) ∨ (0 ≤ g ∧ 90 - g ≤ τ) ∨
      (max f 0 + max g 0 < 90 ∧ max f 0 ≤ τ ∧ τ ≤ 90 - max g 0) := by
  rcases hf with hf | hf <;> rcases hg with hg | hg
  · right; right
    subst hf; subst hg
    norm_num
    exact ⟨h0, h1⟩
  · subst hf
    rw [max_eq_right (by norm_num : (-1 : ℝ) ≤ 0), max_eq_left hg] at *
    by_cases h : 90 - g ≤ τ
    · exact Or.inr (Or.inl ⟨hg, h⟩)
    · exact Or.inr (Or.inr ⟨by linarith [not_le.mp h], h0, by linarith [not_le.mp h]⟩)
  · subst hg
    rw [max_eq_right (by norm_num : (-1 : ℝ) ≤ 0), max_eq_left hf] at *
    by_cases h : τ ≤ f
    · exact Or.inl ⟨hf, h⟩
    · exact Or.inr (Or.inr ⟨by linarith [not_le.mp h], by linarith [not_le.mp h], by linarith⟩)
  · rw [max_eq_left hf, max_eq_left hg] at *
    by_cases h : τ ≤ f
    · exact Or.inl ⟨hf, h⟩
    · by_cases h' : 90 - g ≤ τ
      · exact Or.inr (Or.inl ⟨hg, h'⟩)
      · exact Or.inr (Or.inr ⟨by linarith [not_le.mp h, not_le.mp h'], by linarith [not_le.mp h], by linarith [not_le.mp h']⟩)

/-! ### Section 5 -/

/-- Lemma 2: the squared distance is largest at the outer radii, or it is at most ρ. -/
theorem radius (R R' κ ρ t t' : ℝ) (ht : 0 ≤ t) (htR : t ≤ R) (ht' : 0 ≤ t') (htR' : t' ≤ R')
    (hR : R ^ 2 ≤ ρ) (hR' : R' ^ 2 ≤ ρ) :
    t ^ 2 + t' ^ 2 - 2 * t * t' * κ ≤ max ρ (R ^ 2 + R' ^ 2 - 2 * R * R' * κ) := by
  by_cases h1 : t ≤ 2 * t' * κ
  · refine le_max_of_le_left ?_
    nlinarith [mul_nonneg ht (sub_nonneg.mpr h1), mul_nonneg ht' (sub_nonneg.mpr htR'), mul_nonneg (ht'.trans htR') (sub_nonneg.mpr htR')]
  · have h1' := not_le.mp h1
    have s1 : t ^ 2 + t' ^ 2 - 2 * t * t' * κ ≤ R ^ 2 + t' ^ 2 - 2 * R * t' * κ := by
      nlinarith [mul_nonneg (sub_nonneg.mpr htR) (by linarith : 0 ≤ t + R - 2 * t' * κ)]
    by_cases h2 : t' ≤ 2 * R * κ
    · refine le_max_of_le_left (s1.trans ?_)
      nlinarith [mul_nonneg ht' (sub_nonneg.mpr h2)]
    · have h2' := not_le.mp h2
      refine le_max_of_le_right (s1.trans ?_)
      nlinarith [mul_nonneg (sub_nonneg.mpr htR') (by linarith : 0 ≤ t' + R' - 2 * R * κ)]

/-- The form D(X, X'; φ) with c = cos φ. -/
def D (c x y z x' y' z' : ℝ) : ℝ := x ^ 2 + y ^ 2 + z ^ 2 + (x' ^ 2 + y' ^ 2 + z' ^ 2) - 2 * (x * x' + y * y' + c * (z * z'))

/-- Lemma 3: D does not decrease when the cosine decreases, for heights z, z' ≥ 0; it is constant if a height is 0. -/
theorem D_mono (c c' x y z x' y' z' : ℝ) (hz : 0 ≤ z) (hz' : 0 ≤ z') (hc : c' ≤ c) :
    D c x y z x' y' z' ≤ D c' x y z x' y' z' := by
  unfold D
  nlinarith [mul_nonneg (mul_nonneg hz hz') (sub_nonneg.mpr hc)]

/-- Lemma 4, colour 3: with reduced bearings τ ∈ [a, b], τ' ∈ [a', b'] in [0, 90] every possible bearing difference is
at most 180 - max(0, a' - b, a - b'). -/
theorem bearing (a b a' b' τ τ' : ℝ) (h0 : 0 ≤ a) (h0' : 0 ≤ a') (h1 : b ≤ 90) (h1' : b' ≤ 90)
    (ha : a ≤ τ) (hb : τ ≤ b) (ha' : a' ≤ τ') (hb' : τ' ≤ b') :
    max (max |τ - τ'| (τ + τ')) (max (180 - (τ + τ')) (180 - |τ - τ'|)) ≤ 180 - max 0 (max (a' - b) (a - b')) := by
  have gap : max 0 (max (a' - b) (a - b')) ≤ |τ - τ'| := by
    refine max_le (abs_nonneg _) (max_le ?_ ?_)
    · have := neg_abs_le (τ - τ')
      linarith
    · have := le_abs_self (τ - τ')
      linarith
  have big : ∀ s, s ≤ 180 - |τ - τ'| → s ≤ 180 - max 0 (max (a' - b) (a - b')) := fun s hs => by linarith
  refine max_le (max_le (big _ ?_) (big _ ?_)) (max_le (big _ ?_) (big _ le_rfl)) <;>
    rcases abs_cases (τ - τ') with ⟨h, _⟩ | ⟨h, _⟩ <;> rw [h] <;> linarith

/-! ### Section 7, Lemma 6: the root of D is a seminorm -/

theorem D_nonneg (c x y z x' y' z' : ℝ) (hc : c ^ 2 ≤ 1) : 0 ≤ D c x y z x' y' z' := by
  have : D c x y z x' y' z' = (x - x') ^ 2 + (y - y') ^ 2 + (z - c * z') ^ 2 + (1 - c ^ 2) * z' ^ 2 := by
    unfold D; ring
  rw [this]
  have := mul_nonneg (sub_nonneg.mpr hc) (sq_nonneg z')
  positivity

/-- A nonnegative quadratic polynomial has nonpositive discriminant. -/
theorem disc (A B C : ℝ) (hA : 0 ≤ A) (h : ∀ t : ℝ, 0 ≤ A * t ^ 2 + 2 * B * t + C) : B ^ 2 ≤ A * C := by
  rcases hA.eq_or_lt with hA | hA
  · have hB : B = 0 := by
      by_contra hB
      have := h (-(C + 1) / (2 * B))
      rw [← hA] at this
      have e : 2 * B * (-(C + 1) / (2 * B)) = -(C + 1) := by field_simp
      nlinarith
    rw [← hA, hB]; norm_num
  · have := h (-B / A)
    have e : A * (-B / A) ^ 2 + 2 * B * (-B / A) + C = C - B ^ 2 / A := by field_simp; ring
    rw [e] at this
    have h2 : B ^ 2 / A ≤ C := by linarith
    rw [div_le_iff₀ hA] at h2
    linarith

/-- The triangle inequality for √D. -/
theorem sqrt_D_add (c x y z x' y' z' p q r p' q' r' : ℝ) (hc : c ^ 2 ≤ 1) :
    √(D c (x + p) (y + q) (z + r) (x' + p') (y' + q') (z' + r')) ≤ √(D c x y z x' y' z') + √(D c p q r p' q' r') := by
  set B := x * p + y * q + z * r + (x' * p' + y' * q' + z' * r')
    - (x * p' + p * x' + (y * q' + q * y') + c * (z * r' + r * z')) with hB
  have hX := D_nonneg c x y z x' y' z' hc
  have hE := D_nonneg c p q r p' q' r' hc
  have cs : B ^ 2 ≤ D c p q r p' q' r' * D c x y z x' y' z' := by
    refine disc _ _ _ hE fun t => ?_
    have := D_nonneg c (x + t * p) (y + t * q) (z + t * r) (x' + t * p') (y' + t * q') (z' + t * r') hc
    have e : D c (x + t * p) (y + t * q) (z + t * r) (x' + t * p') (y' + t * q') (z' + t * r')
        = D c p q r p' q' r' * t ^ 2 + 2 * B * t + D c x y z x' y' z' := by
      rw [hB]; unfold D; ring
    linarith
  have hsum : D c (x + p) (y + q) (z + r) (x' + p') (y' + q') (z' + r')
      = D c x y z x' y' z' + 2 * B + D c p q r p' q' r' := by
    rw [hB]; unfold D; ring
  have hBs : B ≤ √(D c x y z x' y' z') * √(D c p q r p' q' r') := by
    rw [← Real.sqrt_mul hX]
    refine Real.le_sqrt_of_sq_le ?_
    linarith
  refine Real.sqrt_le_iff.mpr ⟨by positivity, ?_⟩
  rw [hsum]
  nlinarith [Real.sq_sqrt hX, Real.sq_sqrt hE]

/-- Certificate 2: errors e = (p, q, r), e' = (p', q', r') of the two positions change √D by at most |e| + |e'|. -/
theorem sqrt_D_error (c x y z x' y' z' p q r p' q' r' : ℝ) (hc : c ^ 2 ≤ 1) :
    √(D c (x + p) (y + q) (z + r) (x' + p') (y' + q') (z' + r'))
      ≤ √(D c x y z x' y' z') + (√(p ^ 2 + q ^ 2 + r ^ 2) + √(p' ^ 2 + q' ^ 2 + r' ^ 2)) := by
  have h1 := sqrt_D_add c x y z x' y' z' p q r p' q' r' hc
  have h2 := sqrt_D_add c p q r 0 0 0 0 0 0 p' q' r' hc
  simp only [add_zero, zero_add] at h2
  have e1 : D c p q r 0 0 0 = p ^ 2 + q ^ 2 + r ^ 2 := by unfold D; ring
  have e2 : D c 0 0 0 p' q' r' = p' ^ 2 + q' ^ 2 + r' ^ 2 := by unfold D; ring
  rw [e1, e2] at h2
  linarith

/-! ### Proposition 5, last step -/

/-- Two points with radii t ≤ R, t' ≤ R' in directions (x, y, z), (x', y', z'), bearing cosine c ≥ C (C the cosine of the
largest bearing difference Φ of their colour): if D at the outer points with cosine C is at most L ≥ ρ, so is the squared distance. -/
theorem same_colour (R R' ρ L t t' c C x y z x' y' z' : ℝ) (ht : 0 ≤ t) (htR : t ≤ R) (ht' : 0 ≤ t') (htR' : t' ≤ R')
    (hR : R ^ 2 ≤ ρ) (hR' : R' ^ 2 ≤ ρ) (hL : ρ ≤ L) (hz : 0 ≤ z) (hz' : 0 ≤ z') (hn : x ^ 2 + y ^ 2 + z ^ 2 = 1)
    (hn' : x' ^ 2 + y' ^ 2 + z' ^ 2 = 1) (hc : C ≤ c)
    (star : D C (R * x) (R * y) (R * z) (R' * x') (R' * y') (R' * z') ≤ L) :
    D c (t * x) (t * y) (t * z) (t' * x') (t' * y') (t' * z') ≤ L := by
  have hR0 := ht.trans htR
  have hR0' := ht'.trans htR'
  have form : ∀ u v k : ℝ, D k (u * x) (u * y) (u * z) (v * x') (v * y') (v * z')
      = u ^ 2 + v ^ 2 - 2 * u * v * (x * x' + y * y' + k * (z * z')) := fun u v k => by
    unfold D
    linear_combination u ^ 2 * hn + v ^ 2 * hn'
  rw [form]
  refine (radius R R' _ ρ t t' ht htR ht' htR' hR hR').trans (max_le hL ?_)
  rw [← form]
  exact (D_mono c C _ _ _ _ _ _ (mul_nonneg hR0 hz) (mul_nonneg hR0' hz') hc).trans star

end ContactFan

open ContactFan in
#print axioms same_colour
#print axioms ContactFan.sqrt_D_error
#print axioms ContactFan.bearing
#print axioms ContactFan.cell_cover
#print axioms ContactFan.region
#print axioms ContactFan.side_iff
#print axioms ContactFan.cap_iff
