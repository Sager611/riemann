import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.LinearCombination

/-! # Lemma REG and its corollary (Borsuk, n = 4)

Let v₀, …, v₄ ∈ ℝ⁴ be pairwise at distance 1. For x in the nearest-vertex cell of v₀ (|x - v₀| ≤ |x - v_j| ∀ j)
with |x - v_j| ≤ 1 ∀ j, and y likewise, |x - y|² ≤ 41/50 (Borsuk/agents/p7cert/regular_cell.md).
Corollary: a bounded K ⊂ ℝ⁴ with diam K = 1 containing a unit regular simplex splits into 5 parts of diameter < 1.

Proof (coordinate-free). e_k = v_{k+1} - v₀ (k < 4) has Gram matrix 1 on the diagonal, 1/2 off it, so the e_k are
linearly independent, hence a basis (finrank = 4). Write x - v₀ = Σ c_k e_k, C = Σ c_k. Then
|x - v₀|² = (Σ c_k² + C²)/2, ⟪x - v₀, e_j⟫ = (c_j + C)/2, |x - v_{j+1}|² = |x - v₀|² - (c_j + C) + 1;
cell: c_j + C ≤ 1; ball: (Σ c_k² + C²)/2 ≤ c_j + C. Polynomial certificates: reg_cert.py (sympy). -/

namespace BorsukREG

/-! ## Polynomial part -/

/-- `Φ(c) = Σ c_j² - C²/4 + 5/4 (C - 11/25)²`; equals 4π² + (σ - 9/10)²/5 in the notation of regular_cell.md. -/
noncomputable def Phi (c₁ c₂ c₃ c₄ : ℝ) : ℝ :=
  c₁^2 + c₂^2 + c₃^2 + c₄^2 - (c₁+c₂+c₃+c₄)^2/4 + 5/4*((c₁+c₂+c₃+c₄) - 11/25)^2

/-- Per-point bound when c₁ is the smallest coordinate (a₁ = max a_j in regular_cell.md).
Certificate: (1+σ)(41/100 - Φ) = P(σ)/5 + 2σB₁ + 4Σ_j a_j(a₁ - a_j), σ = 2 - 5C/2, a_j = (1 - c_j - C)/2,
B₁ = c₁ + C - (Σ c_k² + C²)/2 ≥ 0, P(σ) = 9/5 σ² - 74/25 σ + 31/25 = 9/5 (σ - 37/45)² + 26/1125. -/
theorem point_bound₁ (c₁ c₂ c₃ c₄ : ℝ)
    (h₁ : c₁ + (c₁+c₂+c₃+c₄) ≤ 1) (h₂ : c₂ + (c₁+c₂+c₃+c₄) ≤ 1) (h₃ : c₃ + (c₁+c₂+c₃+c₄) ≤ 1) (h₄ : c₄ + (c₁+c₂+c₃+c₄) ≤ 1)
    (m₂ : c₁ ≤ c₂) (m₃ : c₁ ≤ c₃) (m₄ : c₁ ≤ c₄)
    (hb : (c₁^2+c₂^2+c₃^2+c₄^2 + (c₁+c₂+c₃+c₄)^2)/2 ≤ c₁ + (c₁+c₂+c₃+c₄)) :
    Phi c₁ c₂ c₃ c₄ < 41/100 := by
  have hσ : 0 ≤ (2 - 5/2*(c₁+c₂+c₃+c₄)) := by linarith
  have hP : 0 < 9/5*(2 - 5/2*(c₁+c₂+c₃+c₄))^2 - 74/25*(2 - 5/2*(c₁+c₂+c₃+c₄)) + 31/25 := by
    nlinarith [sq_nonneg ((2 - 5/2*(c₁+c₂+c₃+c₄)) - 37/45)]
  have hB : 0 ≤ (2 - 5/2*(c₁+c₂+c₃+c₄)) * (c₁ + (c₁+c₂+c₃+c₄) - (c₁^2+c₂^2+c₃^2+c₄^2 + (c₁+c₂+c₃+c₄)^2)/2) := mul_nonneg hσ (by linarith)
  have p₂ : 0 ≤ ((1 - c₂ - (c₁+c₂+c₃+c₄))/2) * ((c₂ - c₁)/2) := mul_nonneg (by linarith) (by linarith)
  have p₃ : 0 ≤ ((1 - c₃ - (c₁+c₂+c₃+c₄))/2) * ((c₃ - c₁)/2) := mul_nonneg (by linarith) (by linarith)
  have p₄ : 0 ≤ ((1 - c₄ - (c₁+c₂+c₃+c₄))/2) * ((c₄ - c₁)/2) := mul_nonneg (by linarith) (by linarith)
  have key : 0 < (1 + (2 - 5/2*(c₁+c₂+c₃+c₄))) * (41/100 - Phi c₁ c₂ c₃ c₄) := by
    unfold Phi
    linear_combination (1/5) * hP + 2 * hB + 4 * p₂ + 4 * p₃ + 4 * p₄
  have h1σ : 0 ≤ 1 + (2 - 5/2*(c₁+c₂+c₃+c₄)) := by linarith
  have := pos_of_mul_pos_right key h1σ
  linarith

/-- Per-point bound: cell (c_j + C ≤ 1) and the four balls B(v_{j+1}, 1) give Φ(c) < 41/100. -/
theorem point_bound (c₁ c₂ c₃ c₄ : ℝ)
    (h₁ : c₁ + (c₁+c₂+c₃+c₄) ≤ 1) (h₂ : c₂ + (c₁+c₂+c₃+c₄) ≤ 1) (h₃ : c₃ + (c₁+c₂+c₃+c₄) ≤ 1) (h₄ : c₄ + (c₁+c₂+c₃+c₄) ≤ 1)
    (b₁ : (c₁^2+c₂^2+c₃^2+c₄^2 + (c₁+c₂+c₃+c₄)^2)/2 ≤ c₁ + (c₁+c₂+c₃+c₄)) (b₂ : (c₁^2+c₂^2+c₃^2+c₄^2 + (c₁+c₂+c₃+c₄)^2)/2 ≤ c₂ + (c₁+c₂+c₃+c₄))
    (b₃ : (c₁^2+c₂^2+c₃^2+c₄^2 + (c₁+c₂+c₃+c₄)^2)/2 ≤ c₃ + (c₁+c₂+c₃+c₄)) (b₄ : (c₁^2+c₂^2+c₃^2+c₄^2 + (c₁+c₂+c₃+c₄)^2)/2 ≤ c₄ + (c₁+c₂+c₃+c₄)) :
    Phi c₁ c₂ c₃ c₄ < 41/100 := by
  obtain ⟨j, hj⟩ := Finite.exists_min (![c₁, c₂, c₃, c₄] : Fin 4 → ℝ)
  have e0 := hj 0
  have e1 := hj 1
  have e2 := hj 2
  have e3 := hj 3
  fin_cases j <;> simp at e0 e1 e2 e3
  · exact point_bound₁ c₁ c₂ c₃ c₄ h₁ h₂ h₃ h₄ e1 e2 e3 b₁
  · have h := point_bound₁ c₂ c₁ c₃ c₄ (by linarith) (by linarith) (by linarith) (by linarith) e0 e2 e3
      (by linarith)
    have e : Phi c₂ c₁ c₃ c₄ = Phi c₁ c₂ c₃ c₄ := by unfold Phi; ring
    linarith
  · have h := point_bound₁ c₃ c₂ c₁ c₄ (by linarith) (by linarith) (by linarith) (by linarith) e1 e0 e3
      (by linarith)
    have e : Phi c₃ c₂ c₁ c₄ = Phi c₁ c₂ c₃ c₄ := by unfold Phi; ring
    linarith
  · have h := point_bound₁ c₄ c₂ c₃ c₁ (by linarith) (by linarith) (by linarith) (by linarith) e1 e2 e0
      (by linarith)
    have e : Phi c₄ c₂ c₃ c₁ = Phi c₁ c₂ c₃ c₄ := by unfold Phi; ring
    linarith

/-- Two points: |x - y|² ≤ Φ(c) + Φ(d). Identity: Φ(c) + Φ(d) - |x - y|² = ½ Σ_j (w_j - W/4)² + 5/8 (W - 22/25)²,
w = c + d, W = Σ w_j. -/
theorem two_point (c₁ c₂ c₃ c₄ d₁ d₂ d₃ d₄ : ℝ) :
    ((c₁-d₁)^2 + (c₂-d₂)^2 + (c₃-d₃)^2 + (c₄-d₄)^2 + ((c₁+c₂+c₃+c₄) - (d₁+d₂+d₃+d₄))^2)/2
      ≤ Phi c₁ c₂ c₃ c₄ + Phi d₁ d₂ d₃ d₄ := by
  unfold Phi
  linear_combination (1/2) * sq_nonneg (c₁+d₁ - ((c₁+c₂+c₃+c₄)+(d₁+d₂+d₃+d₄))/4)
    + (1/2) * sq_nonneg (c₂+d₂ - ((c₁+c₂+c₃+c₄)+(d₁+d₂+d₃+d₄))/4)
    + (1/2) * sq_nonneg (c₃+d₃ - ((c₁+c₂+c₃+c₄)+(d₁+d₂+d₃+d₄))/4)
    + (1/2) * sq_nonneg (c₄+d₄ - ((c₁+c₂+c₃+c₄)+(d₁+d₂+d₃+d₄))/4)
    + (5/8) * sq_nonneg ((c₁+c₂+c₃+c₄)+(d₁+d₂+d₃+d₄) - 22/25)

end BorsukREG

/-! ## Geometric part -/

open scoped InnerProductSpace

namespace BorsukREG

/-- The ambient space ℝ⁴. -/
abbrev E := EuclideanSpace ℝ (Fin 4)

section Simplex

variable (w : Fin 5 → E) (hw : ∀ i j, i ≠ j → dist (w i) (w j) = 1)
include hw

/-- Gram matrix of e_k = w (k+1) - w 0: 1 on the diagonal, 1/2 off it. -/
theorem gram (j k : Fin 4) :
    ⟪w j.succ - w 0, w k.succ - w 0⟫_ℝ = if j = k then 1 else 1/2 := by
  have hn : ∀ i : Fin 4, ‖w i.succ - w 0‖ = 1 := fun i => by
    rw [← dist_eq_norm]; exact hw _ _ (Fin.succ_ne_zero i)
  split_ifs with h
  · subst h; rw [real_inner_self_eq_norm_sq, hn]; norm_num
  · have hjk : ‖(w j.succ - w 0) - (w k.succ - w 0)‖ = 1 := by
      rw [sub_sub_sub_cancel_right, ← dist_eq_norm]
      exact hw _ _ (fun h' => h (Fin.succ_injective _ h'))
    have := norm_sub_sq_real (w j.succ - w 0) (w k.succ - w 0)
    rw [hjk, hn, hn] at this
    linarith

/-- ⟪Σ c_k e_k, e_j⟫ = (c_j + Σ c_k)/2. -/
theorem inner_comb (c : Fin 4 → ℝ) (j : Fin 4) :
    ⟪∑ k, c k • (w k.succ - w 0), w j.succ - w 0⟫_ℝ = (c j + ∑ k, c k) / 2 := by
  rw [sum_inner]
  simp only [real_inner_smul_left, gram w hw]
  simp only [Fin.sum_univ_four]
  fin_cases j <;> simp <;> ring

/-- ‖Σ c_k e_k‖² = (Σ c_k² + (Σ c_k)²)/2. -/
theorem norm_comb (c : Fin 4 → ℝ) :
    ‖∑ k, c k • (w k.succ - w 0)‖ ^ 2 = ((∑ k, c k ^ 2) + (∑ k, c k) ^ 2) / 2 := by
  rw [← real_inner_self_eq_norm_sq, sum_inner]
  simp only [real_inner_smul_left]
  have h : ∀ k : Fin 4, ⟪w k.succ - w 0, ∑ i, c i • (w i.succ - w 0)⟫_ℝ = (c k + ∑ i, c i) / 2 := fun k => by
    rw [real_inner_comm]; exact inner_comb w hw c k
  simp only [h]
  simp only [Fin.sum_univ_four]
  ring

/-- The e_k are linearly independent (their Gram matrix is nonsingular). -/
theorem linIndep : LinearIndependent ℝ (fun k : Fin 4 => w k.succ - w 0) := by
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  have h : ∀ j : Fin 4, (g j + ∑ k, g k) / 2 = 0 := fun j => by
    rw [← inner_comb w hw g j, hg, inner_zero_left]
  have h0 := h 0
  have h1 := h 1
  have h2 := h 2
  have h3 := h 3
  simp only [Fin.sum_univ_four] at h0 h1 h2 h3
  fin_cases i <;> simp <;> linarith

/-- Every point is v₀ + Σ c_k e_k (the e_k span ℝ⁴). -/
theorem coords (x : E) : ∃ c : Fin 4 → ℝ, ∑ k, c k • (w k.succ - w 0) = x - w 0 := by
  have hspan := (linIndep w hw).span_eq_top_of_card_eq_finrank (by simp)
  have hx : x - w 0 ∈ Submodule.span ℝ (Set.range (fun k : Fin 4 => w k.succ - w 0)) := by
    rw [hspan]; exact Submodule.mem_top
  exact (Submodule.mem_span_range_iff_exists_fun ℝ).mp hx

/-- Constraints of a point z = v₀ + Σ c_k e_k of the cell of v₀ inside all balls B(v_j, 1): Φ(c) < 41/100. -/
theorem point_Phi (c : Fin 4 → ℝ) (z : E) (hcz : ∑ k, c k • (w k.succ - w 0) = z - w 0)
    (hz : ∀ j, dist z (w j) ≤ 1) (hcell : ∀ j, dist z (w 0) ≤ dist z (w j)) :
    Phi (c 0) (c 1) (c 2) (c 3) < 41/100 := by
  have hd0 : dist z (w 0) ^ 2 = ((∑ k, c k ^ 2) + (∑ k, c k) ^ 2) / 2 := by
    rw [dist_eq_norm, ← hcz, norm_comb w hw c]
  have hdj : ∀ j : Fin 4, dist z (w j.succ) ^ 2
      = ((∑ k, c k ^ 2) + (∑ k, c k) ^ 2) / 2 - (c j + ∑ k, c k) + 1 := fun j => by
    have hsub : z - w j.succ = (z - w 0) - (w j.succ - w 0) := by abel
    have hn : ‖w j.succ - w 0‖ = 1 := by rw [← dist_eq_norm]; exact hw _ _ (Fin.succ_ne_zero j)
    rw [dist_eq_norm, hsub, norm_sub_sq_real, ← hcz, norm_comb w hw c, inner_comb w hw c j, hn]
    ring
  have cell : ∀ j : Fin 4, c j + ∑ k, c k ≤ 1 := fun j => by
    have h1 := pow_le_pow_left₀ dist_nonneg (hcell j.succ) 2
    rw [hd0, hdj j] at h1
    linarith
  have ball : ∀ j : Fin 4, ((∑ k, c k ^ 2) + (∑ k, c k) ^ 2) / 2 ≤ c j + ∑ k, c k := fun j => by
    have h1 := pow_le_one₀ (n := 2) dist_nonneg (hz j.succ)
    rw [hdj j] at h1
    linarith
  have c0 := cell 0
  have c1 := cell 1
  have c2 := cell 2
  have c3 := cell 3
  have b0 := ball 0
  have b1 := ball 1
  have b2 := ball 2
  have b3 := ball 3
  simp only [Fin.sum_univ_four] at c0 c1 c2 c3 b0 b1 b2 b3
  exact point_bound _ _ _ _ c0 c1 c2 c3 b0 b1 b2 b3

/-- **Lemma REG.** Two points of the cell of v₀ inside all balls B(v_j, 1) are at squared distance ≤ 41/50. -/
theorem cell_sq (x y : E) (hx : ∀ j, dist x (w j) ≤ 1) (hy : ∀ j, dist y (w j) ≤ 1)
    (hcx : ∀ j, dist x (w 0) ≤ dist x (w j)) (hcy : ∀ j, dist y (w 0) ≤ dist y (w j)) :
    dist x y ^ 2 ≤ 41/50 := by
  obtain ⟨c, hc⟩ := coords w hw x
  obtain ⟨d, hd⟩ := coords w hw y
  have Pc := point_Phi w hw c x hc hx hcx
  have Pd := point_Phi w hw d y hd hy hcy
  have hxy : dist x y ^ 2 = ((∑ k, (c k - d k) ^ 2) + (∑ k, (c k - d k)) ^ 2) / 2 := by
    have hsub : x - y = ∑ k, (c k - d k) • (w k.succ - w 0) := by
      simp only [sub_smul, Finset.sum_sub_distrib, hc, hd]; abel
    rw [dist_eq_norm, hsub, norm_comb w hw]
  have h2 := two_point (c 0) (c 1) (c 2) (c 3) (d 0) (d 1) (d 2) (d 3)
  rw [hxy]
  simp only [Fin.sum_univ_four] at h2 ⊢
  linarith

end Simplex

/-- **Corollary (Borsuk, n = 4, K contains a unit regular simplex).** Nearest-vertex cells give 5 parts of
diameter ≤ 91/100 < 1. -/
theorem reg_corollary : ∀ K : Set E, Bornology.IsBounded K → Metric.diam K = 1 →
    (∃ v : Fin 5 → E, (∀ i, v i ∈ K) ∧ ∀ i j, i ≠ j → dist (v i) (v j) = 1) →
    ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1 := by
  rintro K hK hdiam ⟨v, hvK, hv⟩
  refine ⟨fun i => {x | ∀ j, dist x (v i) ≤ dist x (v j)}, ?_, ?_⟩
  · intro x _
    obtain ⟨i, hi⟩ := Finite.exists_min (fun i => dist x (v i))
    exact Set.mem_iUnion.mpr ⟨i, hi⟩
  · intro i
    have hball : ∀ x ∈ K, ∀ j, dist x (v j) ≤ 1 := fun x hx j => by
      rw [← hdiam]; exact Metric.dist_le_diam_of_mem hK hx (hvK j)
    have hw : ∀ a b : Fin 5, a ≠ b → dist (v (Equiv.swap 0 i a)) (v (Equiv.swap 0 i b)) = 1 :=
      fun a b hab => hv _ _ ((Equiv.swap 0 i).injective.ne hab)
    refine lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le (C := 91/100) (by norm_num) ?_) (by norm_num)
    rintro x ⟨hxA, hxK⟩ y ⟨hyA, hyK⟩
    have h := cell_sq (fun j => v (Equiv.swap 0 i j)) hw x y (fun j => hball x hxK _) (fun j => hball y hyK _)
      (fun j => by simp only [Equiv.swap_apply_left]; exact hxA _)
      (fun j => by simp only [Equiv.swap_apply_left]; exact hyA _)
    nlinarith [dist_nonneg (x := x) (y := y)]

end BorsukREG

#print axioms BorsukREG.cell_sq
#print axioms BorsukREG.reg_corollary
