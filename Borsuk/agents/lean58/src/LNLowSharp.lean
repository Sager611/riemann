import LNLowOdd
import LNThmB

/-! # Central-cone low regime at the optimal constant (agent lean58; rows58 LOW.md §2–3, Theorem LR)

Scope: sufficiency at LOW.md's optimal cone constant c_n. Optimality of c_n (LR's extremisers, failure of the fixed
fan at r₀) is NOT formalised; "sharp" below names the constant, not a proved optimality statement.

For c ≥ 0 with k l ≤ c² (k+1)(l+1) whenever k + l ≤ n (copos, LNLowOdd), points x, y of one central simplex cone
with apex c₀ satisfy c (|x - c₀|² + |y - c₀|²) + 2⟪x - c₀, y - c₀⟫ ≥ 0 (cone coordinates p_a = ξ_i - ξ_a ≥ 0 turn
the frame sums into Q(p, q)), so |x - y|² ≤ 2(1 + c) ρ² and every set in a ball of radius² < 1/(2(1 + c)) splits.
The best c is c_n = √(max_{k+l=n} kl/((k+1)(l+1))): n/(n+2) for even n (= LNCone), √((n-1)/(n+3)) for odd n.
Results: low_regime_c; low5_sharp (r₀(5) = (2 - √2)/2), low7_sharp (r₀(7) = (5 - √15)/4);
borsuk5_iff_rowsB_sharp, borsuk7_iff_rowsB_sharp (rows from the sharp r₀, top row half-open by Theorem B). -/

open scoped InnerProductSpace

namespace Borsuk58
namespace LowOdd

variable {n : ℕ}

/-- Σ_j ξ_j η_j = Q(p, q) with p_a = ξ_i - ξ_{i.succAbove a}, q_a = η_i - η_{i.succAbove a}, when Σ ξ = Σ η = 0. -/
theorem sum_mul_eq_Qf (ξ η : Fin (n + 1) → ℝ) (i : Fin (n + 1)) (hξ : ∑ j, ξ j = 0) (hη : ∑ j, η j = 0) :
    ∑ j, ξ j * η j = Qf n (fun a => ξ i - ξ (i.succAbove a)) (fun a => η i - η (i.succAbove a)) := by
  simp only [Qf]
  rw [Fin.sum_univ_succAbove _ i] at hξ hη ⊢
  have e1 : ∑ a : Fin n, (ξ i - ξ (i.succAbove a)) * (η i - η (i.succAbove a))
      = n * (ξ i * η i) - ξ i * ∑ a, η (i.succAbove a) - η i * ∑ a, ξ (i.succAbove a)
        + ∑ a, ξ (i.succAbove a) * η (i.succAbove a) := by
    have e : ∀ a : Fin n, (ξ i - ξ (i.succAbove a)) * (η i - η (i.succAbove a))
        = ξ i * η i - ξ i * η (i.succAbove a) - η i * ξ (i.succAbove a) + ξ (i.succAbove a) * η (i.succAbove a) :=
      fun a => by ring
    rw [Finset.sum_congr rfl (fun a _ => e a)]
    simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
      nsmul_eq_mul, ← Finset.mul_sum] <;> ring
  have e2 : ∑ a : Fin n, (ξ i - ξ (i.succAbove a)) = n * ξ i - ∑ a, ξ (i.succAbove a) := by
    rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  have e3 : ∑ a : Fin n, (η i - η (i.succAbove a)) = n * η i - ∑ a, η (i.succAbove a) := by
    rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  rw [e1, e2, e3]
  have hA : ∑ a, ξ (i.succAbove a) = -ξ i := by linarith
  have hB : ∑ a, η (i.succAbove a) = -η i := by linarith
  rw [hA, hB]
  have hN : ((n : ℝ) + 1) ≠ 0 := by positivity
  have h4 : ((n : ℝ) * ξ i - -ξ i) * ((n : ℝ) * η i - -η i) / ((n : ℝ) + 1) = ((n : ℝ) + 1) * (ξ i * η i) := by
    rw [div_eq_iff hN]; ring
  linear_combination h4

/-- **Sharp algebraic core.** Σ ξ = Σ η = 0, both maximal at i ⇒ c (Σ ξ² + Σ η²) + 2 Σ ξ η ≥ 0. -/
theorem alg_ineq_c (c : ℝ) (hc : 0 ≤ c)
    (hcn : ∀ k l : ℕ, k + l ≤ n → (k : ℝ) * l ≤ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1))
    (ξ η : Fin (n + 1) → ℝ) (i : Fin (n + 1)) (hξ : ∑ j, ξ j = 0) (hη : ∑ j, η j = 0)
    (hξi : ∀ j, ξ j ≤ ξ i) (hηi : ∀ j, η j ≤ η i) :
    0 ≤ c * (∑ j, ξ j ^ 2 + ∑ j, η j ^ 2) + 2 * ∑ j, ξ j * η j := by
  have h := copos c hc hcn (fun a => ξ i - ξ (i.succAbove a)) (fun a => η i - η (i.succAbove a))
    (fun a => sub_nonneg.mpr (hξi _)) (fun a => sub_nonneg.mpr (hηi _))
  have e1 : ∑ j, ξ j ^ 2 = Qf n (fun a => ξ i - ξ (i.succAbove a)) (fun a => ξ i - ξ (i.succAbove a)) := by
    rw [← sum_mul_eq_Qf ξ ξ i hξ hξ]; exact Finset.sum_congr rfl fun j _ => sq (ξ j)
  have e2 : ∑ j, η j ^ 2 = Qf n (fun a => η i - η (i.succAbove a)) (fun a => η i - η (i.succAbove a)) := by
    rw [← sum_mul_eq_Qf η η i hη hη]; exact Finset.sum_congr rfl fun j _ => sq (η j)
  rw [e1, e2, sum_mul_eq_Qf ξ η i hξ hη]
  simp only [G] at h
  exact h

/-- **Sharp cone inequality.** -/
theorem cone_ineq_c {u : Fin (n + 1) → E n} (hn : 0 < n) (hu : Cone.IsFrame u) (c₀ : E n) (i : Fin (n + 1))
    (x y : E n) (hx : x ∈ Cone.cone u c₀ i) (hy : y ∈ Cone.cone u c₀ i) (c : ℝ) (hc : 0 ≤ c)
    (hcn : ∀ k l : ℕ, k + l ≤ n → (k : ℝ) * l ≤ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1)) :
    0 ≤ c * (dist x c₀ ^ 2 + dist y c₀ ^ 2) + 2 * ⟪x - c₀, y - c₀⟫_ℝ := by
  have hnr : (0 : ℝ) < n := by exact_mod_cast hn
  set ξ : Fin (n + 1) → ℝ := fun j => ⟪x - c₀, u j⟫_ℝ with hξ
  set η : Fin (n + 1) → ℝ := fun j => ⟪y - c₀, u j⟫_ℝ with hη
  have hs : ∀ z : E n, ∑ j, ⟪z, u j⟫_ℝ = 0 := fun z => by
    rw [← inner_sum, Cone.frame_sum hn hu, inner_zero_right]
  have hfi := Cone.frame_inner hn hu
  have hxx : ∑ j, ξ j ^ 2 = ((n + 1) / n : ℝ) * dist x c₀ ^ 2 := by
    rw [dist_eq_norm, ← real_inner_self_eq_norm_sq, ← hfi]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [hξ, real_inner_comm (u j)]; ring
  have hyy : ∑ j, η j ^ 2 = ((n + 1) / n : ℝ) * dist y c₀ ^ 2 := by
    rw [dist_eq_norm, ← real_inner_self_eq_norm_sq, ← hfi]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [hη, real_inner_comm (u j)]; ring
  have hxy : ∑ j, ξ j * η j = ((n + 1) / n : ℝ) * ⟪x - c₀, y - c₀⟫_ℝ := by
    rw [← hfi]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [hξ, hη, real_inner_comm (u j)]
  have h := alg_ineq_c c hc hcn ξ η i (hs (x - c₀)) (hs (y - c₀)) hx hy
  rw [hxx, hyy, hxy] at h
  have hk : (0 : ℝ) < (n + 1) / n := by positivity
  have e : c * ((n + 1) / n * dist x c₀ ^ 2 + (n + 1) / n * dist y c₀ ^ 2)
      + 2 * ((n + 1) / n * ⟪x - c₀, y - c₀⟫_ℝ)
      = (n + 1) / n * (c * (dist x c₀ ^ 2 + dist y c₀ ^ 2) + 2 * ⟪x - c₀, y - c₀⟫_ℝ) := by ring
  rw [e] at h
  exact nonneg_of_mul_nonneg_right (by linarith) hk

/-- **Low regime, sharp cone form.** -/
theorem low_regime_c (hn : 0 < n) (c : ℝ) (hc : 0 ≤ c)
    (hcn : ∀ k l : ℕ, k + l ≤ n → (k : ℝ) * l ≤ c ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1)) :
    LowRegime n (1 / (2 * (1 + c))) := by
  intro K c₀ ρ hK hρ
  obtain ⟨u, hu⟩ := Cone.exists_frame hn
  set D2 : ℝ := 2 * (1 + c) * ρ ^ 2 with hD2
  have h1 : 0 < 2 * (1 + c) := by positivity
  have hD2lt : D2 < 1 := by
    rw [hD2]
    rw [lt_div_iff₀ h1] at hρ
    linarith
  refine ⟨Cone.cone u c₀, fun x _ => Set.mem_iUnion.mpr (Cone.cone_cover u c₀ x), fun i => ?_⟩
  refine lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le (Real.sqrt_nonneg D2) ?_)
    ((Real.sqrt_lt' one_pos).mpr (by rw [one_pow]; exact hD2lt))
  rintro x ⟨hx, hxK⟩ y ⟨hy, hyK⟩
  apply Real.le_sqrt_of_sq_le
  have hxc : dist x c₀ ≤ ρ := Metric.mem_closedBall.mp (hK hxK)
  have hyc : dist y c₀ ≤ ρ := Metric.mem_closedBall.mp (hK hyK)
  have hx2 : dist x c₀ ^ 2 ≤ ρ ^ 2 := pow_le_pow_left₀ dist_nonneg hxc 2
  have hy2 : dist y c₀ ^ 2 ≤ ρ ^ 2 := pow_le_pow_left₀ dist_nonneg hyc 2
  have h := cone_ineq_c hn hu c₀ i x y hx hy c hc hcn
  have hxy : dist x y ^ 2 = dist x c₀ ^ 2 + dist y c₀ ^ 2 - 2 * ⟪x - c₀, y - c₀⟫_ℝ := by
    rw [dist_eq_norm, dist_eq_norm, dist_eq_norm, show x - y = (x - c₀) - (y - c₀) by abel, norm_sub_sq_real]
    ring
  have h3 := mul_le_mul_of_nonneg_left hx2 hc
  have h4 := mul_le_mul_of_nonneg_left hy2 hc
  rw [hD2, hxy]
  nlinarith

theorem cond5 : ∀ k l : ℕ, k + l ≤ 5 → (k : ℝ) * l ≤ (√2 / 2) ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1) := by
  have h2 : (√2 / 2) ^ 2 = 1 / 2 := by
    rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]; norm_num
  intro k l hkl
  rw [h2]
  have hk : k ≤ 5 := by omega
  have hl : l ≤ 5 := by omega
  interval_cases k <;> interval_cases l <;> first | (exfalso; omega) | norm_num

theorem cond7 : ∀ k l : ℕ, k + l ≤ 7 → (k : ℝ) * l ≤ (√15 / 5) ^ 2 * ((k : ℝ) + 1) * ((l : ℝ) + 1) := by
  have h2 : (√15 / 5) ^ 2 = 3 / 5 := by
    rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 15)]; norm_num
  intro k l hkl
  rw [h2]
  have hk : k ≤ 7 := by omega
  have hl : l ≤ 7 := by omega
  interval_cases k <;> interval_cases l <;> first | (exfalso; omega) | norm_num

theorem r5_eq : (2 - √2) / 2 = 1 / (2 * (1 + √2 / 2)) := by
  have h2 : √2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hpos : 0 < 2 * (1 + √2 / 2) := by positivity
  rw [eq_div_iff hpos.ne']
  linear_combination (-1 / 2 : ℝ) * h2

theorem r7_eq : (5 - √15) / 4 = 1 / (2 * (1 + √15 / 5)) := by
  have h2 : √15 ^ 2 = 15 := Real.sq_sqrt (by norm_num)
  have hpos : 0 < 2 * (1 + √15 / 5) := by positivity
  rw [eq_div_iff hpos.ne']
  linear_combination (-1 / 10 : ℝ) * h2

/-- **Low regime below r₀(5) = (2 - √2)/2 ≈ 0.29289** (LOW.md's optimal central-cone value; sufficiency only). -/
theorem low5_sharp : LowRegime 5 ((2 - √2) / 2) := by
  rw [r5_eq]; exact low_regime_c (by norm_num) _ (by positivity) cond5

/-- **Low regime below r₀(7) = (5 - √15)/4 ≈ 0.28175** (LOW.md's optimal central-cone value; sufficiency only). -/
theorem low7_sharp : LowRegime 7 ((5 - √15) / 4) := by
  rw [r7_eq]; exact low_regime_c (by norm_num) _ (by positivity) cond7

theorem quarter5 : (1 : ℝ) / 4 < (2 - √2) / 2 := by
  have : √2 < 3 / 2 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  linarith

theorem quarter7 : (1 : ℝ) / 4 < (5 - √15) / 4 := by
  have : √15 < 4 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  linarith

end LowOdd

open LowOdd in
/-- **n = 5, sharp low regime + Theorem B.** Borsuk(5) ⟺ rows m = 3, 4, 5 on [(2-√2)/2, (m-1)/(2m)] and m = 6 on
[(2-√2)/2, 5/12). -/
theorem borsuk5_iff_rowsB_sharp : BorsukN 5 ↔
    RowOn 5 3 (Set.Icc ((2 - √2) / 2) (1/3)) ∧ RowOn 5 4 (Set.Icc ((2 - √2) / 2) (3/8)) ∧
    RowOn 5 5 (Set.Icc ((2 - √2) / 2) (2/5)) ∧ RowOn 5 6 (Set.Ico ((2 - √2) / 2) (5/12)) := by
  rw [borsukN_iff_rowsB_of_low _ quarter5 low5_sharp Reg.reg5]
  constructor
  · rintro ⟨H, H6⟩
    refine ⟨?_, ?_, ?_, ?_⟩
    · simpa [rowTop_3] using H 3 (by norm_num) (by norm_num)
    · simpa [rowTop_4] using H 4 (by norm_num) (by norm_num)
    · simpa [rowTop_5] using H 5 (by norm_num) (by norm_num)
    · simpa [rowTop_6] using H6
  · rintro ⟨h3, h4, h5, h6⟩
    refine ⟨fun m hm3 hm5 => ?_, by simpa [rowTop_6] using h6⟩
    interval_cases m
    · simpa [rowTop_3] using h3
    · simpa [rowTop_4] using h4
    · simpa [rowTop_5] using h5

open LowOdd in
/-- **n = 7, sharp low regime + Theorem B.** -/
theorem borsuk7_iff_rowsB_sharp : BorsukN 7 ↔
    RowOn 7 3 (Set.Icc ((5 - √15) / 4) (1/3)) ∧ RowOn 7 4 (Set.Icc ((5 - √15) / 4) (3/8)) ∧
    RowOn 7 5 (Set.Icc ((5 - √15) / 4) (2/5)) ∧ RowOn 7 6 (Set.Icc ((5 - √15) / 4) (5/12)) ∧
    RowOn 7 7 (Set.Icc ((5 - √15) / 4) (3/7)) ∧ RowOn 7 8 (Set.Ico ((5 - √15) / 4) (7/16)) := by
  rw [borsukN_iff_rowsB_of_low _ quarter7 low7_sharp Reg.reg7]
  constructor
  · rintro ⟨H, H8⟩
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    · simpa [rowTop_3] using H 3 (by norm_num) (by norm_num)
    · simpa [rowTop_4] using H 4 (by norm_num) (by norm_num)
    · simpa [rowTop_5] using H 5 (by norm_num) (by norm_num)
    · simpa [rowTop_6] using H 6 (by norm_num) (by norm_num)
    · simpa [rowTop_7] using H 7 (by norm_num) (by norm_num)
    · simpa [rowTop_8] using H8
  · rintro ⟨h3, h4, h5, h6, h7, h8⟩
    refine ⟨fun m hm3 hm7 => ?_, by simpa [rowTop_8] using h8⟩
    interval_cases m
    · simpa [rowTop_3] using h3
    · simpa [rowTop_4] using h4
    · simpa [rowTop_5] using h5
    · simpa [rowTop_6] using h6
    · simpa [rowTop_7] using h7

end Borsuk58

#print axioms Borsuk58.LowOdd.low_regime_c
#print axioms Borsuk58.LowOdd.low5_sharp
#print axioms Borsuk58.LowOdd.low7_sharp
#print axioms Borsuk58.borsuk5_iff_rowsB_sharp
#print axioms Borsuk58.borsuk7_iff_rowsB_sharp
