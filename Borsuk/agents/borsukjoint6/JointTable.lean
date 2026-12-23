import Mathlib.Analysis.InnerProductSpace.Basic

open scoped RealInnerProductSpace
open Set

namespace Borsuk.JointTable

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Two real cross distances control the change of the support endpoint. -/
theorem firm_pair_endpoint {q u v : E} (hu : ‖u‖ = 1) (hv : ‖v‖ = 1)
    (h₁ : ‖q + v‖ ≤ 1) (h₂ : ‖q - u‖ ≤ 1) :
    ‖q‖ ^ 2 ≤ ⟪q, u - v⟫ := by
  have a := pow_le_pow_left₀ (norm_nonneg (q + v)) h₁ 2
  have b := pow_le_pow_left₀ (norm_nonneg (q - u)) h₂ 2
  rw [norm_add_sq_real, hv] at a
  rw [norm_sub_sq_real, hu] at b
  rw [inner_sub_right]
  linarith

theorem pair_endpoint_dist {q u v : E} (hu : ‖u‖ = 1) (hv : ‖v‖ = 1)
    (h₁ : ‖q + v‖ ≤ 1) (h₂ : ‖q - u‖ ≤ 1) : ‖q‖ ≤ ‖u - v‖ := by
  refine le_of_not_gt fun ht => ?_
  have hq : 0 < ‖q‖ := lt_of_le_of_lt (norm_nonneg (u - v)) ht
  have hle : ‖q‖ * ‖q‖ ≤ ‖q‖ * ‖u - v‖ := by
    simpa only [pow_two] using
      (firm_pair_endpoint hu hv h₁ h₂).trans (real_inner_le_norm q (u - v))
  exact (not_lt_of_ge hle) (mul_lt_mul_of_pos_left ht hq)

theorem pair_midpoint_dist {q u v : E} (hu : ‖u‖ = 1) (hv : ‖v‖ = 1)
    (h₁ : ‖q + v‖ ≤ 1) (h₂ : ‖q - u‖ ≤ 1) :
    ‖q - (1 / 2 : ℝ) • (u - v)‖ ≤ ‖u - v‖ / 2 := by
  have he : ‖(1 / 2 : ℝ) • (u - v)‖ = ‖u - v‖ / 2 := by
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by norm_num : 0 ≤ (1 / 2 : ℝ))]
    ring
  have hf := firm_pair_endpoint hu hv h₁ h₂
  refine le_of_not_gt fun hgt => ?_
  have hb : 0 ≤ ‖u - v‖ / 2 := by positivity
  have hgt' := pow_lt_pow_left₀ hgt hb (by decide : 2 ≠ 0)
  rw [norm_sub_sq_real, real_inner_smul_right, he] at hgt'
  linarith

private theorem two_squared_errors {a b e A B : ℝ} (h₁ : e ≤ 1)
    (hab : a + b = e) (ha : A ≤ 2 * a) (hb : B ≤ 2 * b)
    (h : B - A = e * (b - a)) : A ≤ e ∧ B ≤ e := by
  rcases le_total a b with hl | hl
  · constructor
    · linarith
    · have hm := mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr hl)
      linarith
  · constructor
    · have hm := mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr hl)
      linarith
    · linarith

/-- Near-unit endpoints stay within the square root of the length deficit
of their actual, oriented support endpoints. -/
theorem near_pair_sq {u v w : E} {e : ℝ} (h₀ : 0 ≤ e) (h₁ : e ≤ 1)
    (hu : ‖u‖ = 1) (hw : w = v + e • u) (hplus : ‖v + u‖ ≤ 1)
    (hminus : ‖w - u‖ ≤ 1) : ‖v‖ ^ 2 ≤ e ∧ ‖w‖ ^ 2 ≤ e := by
  have hself : ⟪u, u⟫ = 1 := by rw [real_inner_self_eq_norm_sq, hu, one_pow]
  have a := pow_le_pow_left₀ (norm_nonneg (v + u)) hplus 2
  have b := pow_le_pow_left₀ (norm_nonneg (w - u)) hminus 2
  rw [norm_add_sq_real, hu] at a
  rw [norm_sub_sq_real, hu] at b
  have hat : ⟪w, u⟫ = ⟪v, u⟫ + e := by
    rw [hw, inner_add_left, real_inner_smul_left, hself, mul_one]
  have hd : ‖w‖ ^ 2 - ‖v‖ ^ 2 = e * (⟪w, u⟫ - -⟪v, u⟫) := by
    nth_rw 1 [hw]
    rw [norm_add_sq_real, real_inner_smul_right, norm_smul, Real.norm_eq_abs,
      abs_of_nonneg h₀, hu, mul_one, hat]
    ring
  exact two_squared_errors h₁ (by linarith [hat]) (by linarith) (by linarith) hd

section Metric

variable {Y : Type*} [MetricSpace Y]

/-- The joint table test lifts with closed sign parts, not merely independently
chosen labels. Relations and pins may already include widened comparisons. -/
theorem compact_tube_lift {X Z J Q₀ Q₁ : Set Y} {C₀ D₀ C₁ D₁ : Set (Y × Y)}
    {r : ℝ} (hX : IsCompact X) (hJ : J.Finite) (hJZ : J ⊆ Z)
    (testC : ∀ x ∈ Z \ J, ∀ y ∈ Z \ J, (x, y) ∉ C₁)
    (testD : ∀ x ∈ J, ∀ y ∈ J, (x, y) ∉ D₁)
    (testQ : ∀ x ∈ J, x ∉ Q₁)
    (reprC : ∀ x ∈ X, ∀ y ∈ X, (x, y) ∈ C₀ →
      ∃ a ∈ Z, ∃ b ∈ Z, dist x a < r ∧ dist y b < r ∧ (a, b) ∈ C₁)
    (reprD : ∀ x ∈ X, ∀ y ∈ X, (x, y) ∈ D₀ →
      ∀ a ∈ Z, ∀ b ∈ Z, dist x a ≤ r → dist y b ≤ r → (a, b) ∈ D₁)
    (reprQ : ∀ x ∈ X, x ∈ Q₀ → ∀ a ∈ Z, dist x a ≤ r → a ∈ Q₁) :
    ∃ C D : Set Y, IsCompact C ∧ IsCompact D ∧ C ∪ D = X ∧
      (∀ x ∈ C, ∀ y ∈ C, (x, y) ∉ C₀) ∧
      (∀ x ∈ D, ∀ y ∈ D, (x, y) ∉ D₀) ∧ Disjoint D Q₀ := by
  let U : Set Y := ⋃ a ∈ J, Metric.ball a r
  let V : Set Y := ⋃ a ∈ J, Metric.closedBall a r
  have hU : IsOpen U := isOpen_biUnion fun _ _ => Metric.isOpen_ball
  have hV : IsClosed V := hJ.isClosed_biUnion fun _ _ => Metric.isClosed_closedBall
  have hsub : U ⊆ V := by
    intro x hx
    obtain ⟨a, ha, hxa⟩ := mem_iUnion₂.mp hx
    exact mem_iUnion₂.mpr ⟨a, ha, Metric.ball_subset_closedBall hxa⟩
  refine ⟨X ∩ Uᶜ, X ∩ V, hX.inter_right hU.isClosed_compl, hX.inter_right hV,
    ?_, ?_, ?_, ?_⟩
  · ext x
    constructor
    · rintro (hx | hx) <;> exact hx.1
    · intro hx
      by_cases h : x ∈ U
      · exact Or.inr ⟨hx, hsub h⟩
      · exact Or.inl ⟨hx, h⟩
  · intro x hx y hy hxy
    obtain ⟨a, ha, b, hb, hxa, hyb, hab⟩ := reprC x hx.1 y hy.1 hxy
    have ha' : a ∉ J := fun haj => hx.2 (mem_iUnion₂.mpr ⟨a, haj, hxa⟩)
    have hb' : b ∉ J := fun hbj => hy.2 (mem_iUnion₂.mpr ⟨b, hbj, hyb⟩)
    exact testC a ⟨ha, ha'⟩ b ⟨hb, hb'⟩ hab
  · intro x hx y hy hxy
    obtain ⟨a, ha, hxa⟩ := mem_iUnion₂.mp hx.2
    obtain ⟨b, hb, hyb⟩ := mem_iUnion₂.mp hy.2
    exact testD a ha b hb (reprD x hx.1 y hy.1 hxy a (hJZ ha) b (hJZ hb) hxa hyb)
  · rw [Set.disjoint_left]
    intro x hx hq
    obtain ⟨a, ha, hxa⟩ := mem_iUnion₂.mp hx.2
    exact testQ a ha (reprQ x hx.1 hq a (hJZ ha) hxa)


/-- Fixed-frame score deficits; the same bounds are used at all sample sites. -/
structure Scores (Y : Type*) [MetricSpace Y] where
  contact : Fin 4 → Fin 4 → Y → ℝ
  fan : Fin 4 → Fin 4 → Y → ℝ
  height : Y → ℝ
  guard : ℝ
  contact_le : ∀ i j x y, contact i j y ≤ contact i j x + 2 * dist x y
  fan_le : ∀ i j x y, fan i j y ≤ fan i j x + 2 * dist x y
  height_le : ∀ x y, height y ≤ height x + dist x y

def contactTest (M : Scores Y) (η t : ℝ) : Set (Y × Y) :=
  {p | t ≤ dist p.1 p.2 ∧ ∃ i, ∀ j, M.contact i j p.1 ≤ η ∧ M.contact i j p.2 ≤ η}

def dedicatedTest (M : Scores Y) (η t : ℝ) : Set (Y × Y) :=
  {p | t ≤ dist p.1 p.2 ∧ M.guard - η ≤ M.height p.1 ∧
    M.guard - η ≤ M.height p.2 ∧ ∃ i ≠ 0, ∀ j, M.fan i j p.1 ≤ η ∧ M.fan i j p.2 ≤ η}

def pinTest (M : Scores Y) (η : ℝ) : Set Y :=
  {x | M.height x ≤ M.guard + η ∨ ∀ j, M.fan 0 j x ≤ η}

private theorem dist_two_moves {x y a b : Y} :
    dist x y ≤ dist x a + dist a b + dist y b := by
  have h₁ := dist_triangle x a y
  have h₂ := dist_triangle a b y
  rw [dist_comm b y] at h₂
  linarith

/-- An explicit padded table gives a compact cover of the clip with
comparison enlargement ρ and length cutoff 1 - ρ². -/
theorem buffered_table_lift {X Z J : Set Y} (M : Scores Y) {ρ : ℝ}
    (hr : 0 < ρ) (hρ : ρ ≤ 1) (hX : IsCompact X) (hJ : J.Finite) (hJZ : J ⊆ Z)
    (samples : ∀ x ∈ X, ∀ y ∈ X, 1 - ρ ^ 2 ≤ dist x y →
      ∃ a ∈ Z, ∃ b ∈ Z, dist x a ≤ 2 * ρ ∧ dist y b ≤ 2 * ρ)
    (testC : ∀ x ∈ Z \ J, ∀ y ∈ Z \ J, (x, y) ∉ contactTest M (7 * ρ) (1 - 7 * ρ))
    (testD : ∀ x ∈ J, ∀ y ∈ J, (x, y) ∉ dedicatedTest M (7 * ρ) (1 - 7 * ρ))
    (testQ : ∀ x ∈ J, x ∉ pinTest M (7 * ρ)) :
    ∃ C D : Set Y, IsCompact C ∧ IsCompact D ∧ C ∪ D = X ∧
      (∀ x ∈ C, ∀ y ∈ C, (x, y) ∉ contactTest M ρ (1 - ρ ^ 2)) ∧
      (∀ x ∈ D, ∀ y ∈ D, (x, y) ∉ dedicatedTest M ρ (1 - ρ ^ 2)) ∧
      Disjoint D (pinTest M ρ) := by
  have hs : ρ ^ 2 ≤ ρ := by nlinarith [mul_nonneg hr.le (sub_nonneg.mpr hρ)]
  apply compact_tube_lift (r := 3 * ρ) hX hJ hJZ testC testD testQ
  · intro x hx y hy h
    rcases h with ⟨hd, i, hi⟩
    obtain ⟨a, ha, b, hb, hxa, hyb⟩ := samples x hx y hy hd
    refine ⟨a, ha, b, hb, by linarith, by linarith, ?_, i, ?_⟩
    · linarith [dist_two_moves (x := x) (y := y) (a := a) (b := b)]
    · intro j
      obtain ⟨hjx, hjy⟩ := hi j
      exact ⟨by linarith [M.contact_le i j x a], by linarith [M.contact_le i j y b]⟩
  · intro x _ y _ h a _ b _ hxa hyb
    rcases h with ⟨hd, hxh, hyh, i, hi, hf⟩
    refine ⟨?_, ?_, ?_, i, hi, ?_⟩
    · linarith [dist_two_moves (x := x) (y := y) (a := a) (b := b)]
    · linarith [M.height_le a x, dist_comm a x]
    · linarith [M.height_le b y, dist_comm b y]
    · intro j
      obtain ⟨hjx, hjy⟩ := hf j
      exact ⟨by linarith [M.fan_le i j x a], by linarith [M.fan_le i j y b]⟩
  · intro x _ h a _ hxa
    rcases h with h | h
    · exact Or.inl (by linarith [M.height_le x a])
    · exact Or.inr fun j => by linarith [h j, M.fan_le 0 j x a]

end Metric

end Borsuk.JointTable

#print axioms Borsuk.JointTable.firm_pair_endpoint
#print axioms Borsuk.JointTable.pair_endpoint_dist
#print axioms Borsuk.JointTable.pair_midpoint_dist
#print axioms Borsuk.JointTable.near_pair_sq
#print axioms Borsuk.JointTable.compact_tube_lift
#print axioms Borsuk.JointTable.buffered_table_lift
