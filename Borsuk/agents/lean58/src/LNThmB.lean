import LNPhiCert
import LNMain

/-! # Theorem B for n = 5, 6, 7 (agent lean58; simplex8 proof.md)

A compact K ⊂ ℝⁿ of diameter 1 containing a unit regular simplex v₀, …, v_n splits into the n + 1 nearest-vertex
cells. For x, y in the cell of v₀ inside ⋂_j B(v_j, 1), with x - v₀ = Σ c_k (v_{k+1} - v₀) (Gram matrix (I + J)/2),
the barycentric vector λ = (1 - Σc, c) lies in P (InP) and |x - y|² = |λ - μ|²/2; Theorem A (LNThmA with Lemma Φ
from LNPhiCert) gives |x - y|² ≤ 1 - η/(2(n+1)), η = 1/1000.
Main results: reg5, reg6, reg7 : RegSplit n; borsuk{5,6,7}_iff_rowsB (top row without the Jung point). -/

open scoped InnerProductSpace

namespace Borsuk58
namespace Reg

variable {n : ℕ}

section Simplex

variable (v : Fin (n + 1) → E n) (hv : ∀ i j, i ≠ j → dist (v i) (v j) = 1)
include hv

/-- Gram matrix of e_k = v_{k+1} - v₀: 1 on the diagonal, 1/2 off it. -/
theorem gram (j k : Fin n) :
    ⟪v j.succ - v 0, v k.succ - v 0⟫_ℝ = if j = k then 1 else 1/2 := by
  have hn : ∀ i : Fin n, ‖v i.succ - v 0‖ = 1 := fun i => by
    rw [← dist_eq_norm]; exact hv _ _ (Fin.succ_ne_zero i)
  split_ifs with h
  · subst h; rw [real_inner_self_eq_norm_sq, hn]; norm_num
  · have hjk : ‖(v j.succ - v 0) - (v k.succ - v 0)‖ = 1 := by
      rw [sub_sub_sub_cancel_right, ← dist_eq_norm]
      exact hv _ _ (fun h' => h (Fin.succ_injective _ h'))
    have := norm_sub_sq_real (v j.succ - v 0) (v k.succ - v 0)
    rw [hjk, hn, hn] at this
    linarith

/-- ⟪Σ c_k e_k, e_j⟫ = (c_j + Σ c)/2. -/
theorem inner_comb (c : Fin n → ℝ) (j : Fin n) :
    ⟪∑ k, c k • (v k.succ - v 0), v j.succ - v 0⟫_ℝ = (c j + ∑ k, c k) / 2 := by
  rw [sum_inner]
  have h : ∀ k, ⟪c k • (v k.succ - v 0), v j.succ - v 0⟫_ℝ = c k / 2 + if k = j then c k / 2 else 0 := by
    intro k; rw [real_inner_smul_left, gram v hv]; split_ifs <;> ring
  rw [Finset.sum_congr rfl (fun k _ => h k), Finset.sum_add_distrib, Finset.sum_ite_eq', ← Finset.sum_div]
  simp only [Finset.mem_univ, ite_true]
  ring

/-- ‖Σ c_k e_k‖² = (Σ c_k² + (Σ c_k)²)/2. -/
theorem norm_comb (c : Fin n → ℝ) :
    ‖∑ k, c k • (v k.succ - v 0)‖ ^ 2 = ((∑ k, c k ^ 2) + (∑ k, c k) ^ 2) / 2 := by
  rw [← real_inner_self_eq_norm_sq]
  conv_lhs => rw [sum_inner]
  simp only [real_inner_smul_left]
  have h : ∀ k : Fin n, ⟪v k.succ - v 0, ∑ i, c i • (v i.succ - v 0)⟫_ℝ = (c k + ∑ i, c i) / 2 := fun k => by
    rw [real_inner_comm]; exact inner_comb v hv c k
  simp only [h]
  have e : ∀ k, c k * ((c k + ∑ i, c i) / 2) = c k ^ 2 / 2 + (∑ i, c i) / 2 * c k := fun k => by ring
  rw [Finset.sum_congr rfl (fun k _ => e k), Finset.sum_add_distrib, ← Finset.sum_div, ← Finset.mul_sum]
  ring

/-- The e_k are linearly independent. -/
theorem linIndep : LinearIndependent ℝ (fun k : Fin n => v k.succ - v 0) := by
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  have h : ∀ j : Fin n, g j + ∑ k, g k = 0 := fun j => by
    have := inner_comb v hv g j
    rw [hg, inner_zero_left] at this
    linarith
  have hs : (∑ j, g j) * ((n : ℝ) + 1) = 0 := by
    have : ∑ j, (g j + ∑ k, g k) = 0 := Finset.sum_eq_zero fun j _ => h j
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at this
    linarith
  have hG : ∑ j, g j = 0 := by
    rcases mul_eq_zero.mp hs with h' | h'
    · exact h'
    · exfalso; have : (0 : ℝ) < n + 1 := by positivity
      linarith
  have := h i
  rw [hG] at this
  linarith

/-- Every point is v₀ + Σ c_k e_k. -/
theorem coords (hn : 0 < n) (x : E n) : ∃ c : Fin n → ℝ, ∑ k, c k • (v k.succ - v 0) = x - v 0 := by
  haveI : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  have hspan := (linIndep v hv).span_eq_top_of_card_eq_finrank (by simp)
  have hx : x - v 0 ∈ Submodule.span ℝ (Set.range (fun k : Fin n => v k.succ - v 0)) := by
    rw [hspan]; exact Submodule.mem_top
  exact (Submodule.mem_span_range_iff_exists_fun ℝ).mp hx

/-- Barycentric coordinates (1 - Σ c, c). -/
def lam (c : Fin n → ℝ) : Fin (n + 1) → ℝ := Fin.cons (1 - ∑ k, c k) c

/-- A point of the cell of v₀ inside all balls B(v_j, 1) has barycentric vector in P. -/
theorem lam_inP (c : Fin n → ℝ) (z : E n) (hcz : ∑ k, c k • (v k.succ - v 0) = z - v 0)
    (hz : ∀ j, dist z (v j) ≤ 1) (hcell : ∀ j, dist z (v 0) ≤ dist z (v j)) : ThmA.InP n (lam c) := by
  have hd0 : dist z (v 0) ^ 2 = ((∑ k, c k ^ 2) + (∑ k, c k) ^ 2) / 2 := by
    rw [dist_eq_norm, ← hcz, norm_comb v hv c]
  have hdj : ∀ j : Fin n, dist z (v j.succ) ^ 2
      = ((∑ k, c k ^ 2) + (∑ k, c k) ^ 2) / 2 - (c j + ∑ k, c k) + 1 := fun j => by
    have hsub : z - v j.succ = (z - v 0) - (v j.succ - v 0) := by abel
    have hn1 : ‖v j.succ - v 0‖ = 1 := by rw [← dist_eq_norm]; exact hv _ _ (Fin.succ_ne_zero j)
    rw [dist_eq_norm, hsub, norm_sub_sq_real, ← hcz, norm_comb v hv c, inner_comb v hv c j, hn1]
    ring
  have hsq : ∑ i, lam c i ^ 2 = (1 - ∑ k, c k) ^ 2 + ∑ k, c k ^ 2 := by
    rw [Fin.sum_univ_succ]; simp [lam]
  refine ⟨?_, ?_, ?_⟩
  · rw [Fin.sum_univ_succ]; simp [lam]
  · intro j
    refine Fin.cases ?_ (fun k => ?_) j
    · exact le_refl _
    · simp only [lam, Fin.cons_succ, Fin.cons_zero]
      have h1 := pow_le_pow_left₀ dist_nonneg (hcell k.succ) 2
      rw [hd0, hdj k] at h1
      linarith
  · intro j
    rw [hsq]
    refine Fin.cases ?_ (fun k => ?_) j
    · simp only [lam, Fin.cons_zero]
      have h1 := pow_le_one₀ (n := 2) dist_nonneg (hz 0)
      rw [hd0] at h1
      nlinarith
    · simp only [lam, Fin.cons_succ]
      have h1 := pow_le_one₀ (n := 2) dist_nonneg (hz k.succ)
      rw [hdj k] at h1
      nlinarith

/-- Squared distance = |λ - μ|²/2. -/
theorem dist_sq_lam (c d : Fin n → ℝ) (x y : E n) (hc : ∑ k, c k • (v k.succ - v 0) = x - v 0)
    (hd : ∑ k, d k • (v k.succ - v 0) = y - v 0) :
    2 * dist x y ^ 2 = ∑ i, (lam c i - lam d i) ^ 2 := by
  have hsub : x - y = ∑ k, (c k - d k) • (v k.succ - v 0) := by
    simp only [sub_smul, Finset.sum_sub_distrib, hc, hd]; abel
  rw [dist_eq_norm, hsub, norm_comb v hv, Fin.sum_univ_succ]
  simp only [lam, Fin.cons_zero, Fin.cons_succ, Finset.sum_sub_distrib]
  ring

/-- **Cell bound.** Under Lemma Φ(n) with margin η, two points of the cell of v₀ inside all balls B(v_j, 1) are at
squared distance ≤ 1 - η/(2(n+1)). -/
theorem cell_sq (hn : 0 < n) (η : ℝ) (hη2 : η ≤ 2)
    (hPhi : ∀ t δ W t' δ' W', ThmA.Dom n t δ W → ThmA.Dom n t' δ' W' → ThmA.Phi n t δ W t' δ' W' ≤ -η)
    (x y : E n) (hx : ∀ j, dist x (v j) ≤ 1) (hy : ∀ j, dist y (v j) ≤ 1)
    (hcx : ∀ j, dist x (v 0) ≤ dist x (v j)) (hcy : ∀ j, dist y (v 0) ≤ dist y (v j)) :
    2 * ((n : ℝ) + 1) * dist x y ^ 2 ≤ 2 * ((n : ℝ) + 1) - η := by
  obtain ⟨c, hc⟩ := coords v hv hn x
  obtain ⟨d, hd⟩ := coords v hv hn y
  have hA := ThmA.thmA hn η hη2 hPhi (lam_inP v hv c x hc hx hcx) (lam_inP v hv d y hd hy hcy)
  have hD := dist_sq_lam v hv c d x y hc hd
  rw [← hD] at hA
  linarith

end Simplex

/-- **Theorem B from Lemma Φ(n).** If Φ_n ≤ -η (0 < η ≤ 2) on Dom × Dom, then every compact K ⊂ ℝⁿ of diameter 1
containing a unit regular simplex splits into its n + 1 nearest-vertex cells. -/
theorem regSplit_of_phi (hn : 0 < n) (η : ℝ) (hη0 : 0 < η) (hη2 : η ≤ 2)
    (hPhi : ∀ t δ W t' δ' W', ThmA.Dom n t δ W → ThmA.Dom n t' δ' W' → ThmA.Phi n t δ W t' δ' W' ≤ -η) :
    RegSplit n := by
  rintro K hK hdiam ⟨v, hvK, hv⟩
  have hN : (0 : ℝ) < n + 1 := by positivity
  set D2 : ℝ := 1 - η / (2 * ((n : ℝ) + 1)) with hD2
  have hD2lt : D2 < 1 := by
    rw [hD2]; have : 0 < η / (2 * ((n : ℝ) + 1)) := by positivity
    linarith
  refine ⟨fun i => {x | ∀ j, dist x (v i) ≤ dist x (v j)}, ?_, ?_⟩
  · intro x _
    obtain ⟨i, hi⟩ := Finite.exists_min (fun i => dist x (v i))
    exact Set.mem_iUnion.mpr ⟨i, hi⟩
  · intro i
    have hball : ∀ x ∈ K, ∀ j, dist x (v j) ≤ 1 := fun x hx j => by
      rw [← hdiam]; exact Metric.dist_le_diam_of_mem hK.isBounded hx (hvK j)
    have hw : ∀ a b : Fin (n + 1), a ≠ b → dist (v (Equiv.swap 0 i a)) (v (Equiv.swap 0 i b)) = 1 :=
      fun a b hab => hv _ _ ((Equiv.swap 0 i).injective.ne hab)
    refine lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le (Real.sqrt_nonneg D2) ?_)
      ((Real.sqrt_lt' one_pos).mpr (by rw [one_pow]; exact hD2lt))
    rintro x ⟨hxA, hxK⟩ y ⟨hyA, hyK⟩
    have h := cell_sq (fun j => v (Equiv.swap 0 i j)) hw hn η hη2 hPhi x y
      (fun j => hball x hxK _) (fun j => hball y hyK _)
      (fun j => by simp only [Equiv.swap_apply_left]; exact hxA _)
      (fun j => by simp only [Equiv.swap_apply_left]; exact hyA _)
    apply Real.le_sqrt_of_sq_le
    rw [hD2]
    have e : 2 * ((n : ℝ) + 1) * (1 - η / (2 * ((n : ℝ) + 1))) = 2 * ((n : ℝ) + 1) - η := by
      field_simp
    have h2 : 2 * ((n : ℝ) + 1) * dist x y ^ 2 ≤ 2 * ((n : ℝ) + 1) * (1 - η / (2 * ((n : ℝ) + 1))) := by
      rw [e]; exact h
    exact le_of_mul_le_mul_left h2 (by positivity)

/-- **Theorem B, n = 5.** -/
theorem reg5 : RegSplit 5 := regSplit_of_phi (by norm_num) _ (by norm_num) (by norm_num) ThmA.phi5
/-- **Theorem B, n = 6.** -/
theorem reg6 : RegSplit 6 := regSplit_of_phi (by norm_num) _ (by norm_num) (by norm_num) ThmA.phi6
/-- **Theorem B, n = 7.** -/
theorem reg7 : RegSplit 7 := regSplit_of_phi (by norm_num) _ (by norm_num) (by norm_num) ThmA.phi7

end Reg

/-- **n = 5 with Theorem B.** Borsuk(5) ⟺ rows m = 3, 4, 5 on [7/24, (m-1)/(2m)] and the top row m = 6 on [7/24, 5/12). -/
theorem borsuk5_iff_rowsB : BorsukN 5 ↔
    RowOn 5 3 (Set.Icc (7/24) (1/3)) ∧ RowOn 5 4 (Set.Icc (7/24) (3/8)) ∧ RowOn 5 5 (Set.Icc (7/24) (2/5)) ∧
    RowOn 5 6 (Set.Ico (7/24) (5/12)) := by
  rw [borsukN_iff_rowsB (by norm_num : 0 < 5) Reg.reg5]
  have hr : (((5 : ℕ) : ℝ) + 2) / (4 * (((5 : ℕ) : ℝ) + 1)) = 7 / 24 := by norm_num
  rw [hr]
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

/-- **n = 6 with Theorem B.** -/
theorem borsuk6_iff_rowsB : BorsukN 6 ↔
    RowOn 6 3 (Set.Icc (2/7) (1/3)) ∧ RowOn 6 4 (Set.Icc (2/7) (3/8)) ∧ RowOn 6 5 (Set.Icc (2/7) (2/5)) ∧
    RowOn 6 6 (Set.Icc (2/7) (5/12)) ∧ RowOn 6 7 (Set.Ico (2/7) (3/7)) := by
  rw [borsukN_iff_rowsB (by norm_num : 0 < 6) Reg.reg6]
  have hr : (((6 : ℕ) : ℝ) + 2) / (4 * (((6 : ℕ) : ℝ) + 1)) = 2 / 7 := by norm_num
  rw [hr]
  constructor
  · rintro ⟨H, H7⟩
    refine ⟨?_, ?_, ?_, ?_, ?_⟩
    · simpa [rowTop_3] using H 3 (by norm_num) (by norm_num)
    · simpa [rowTop_4] using H 4 (by norm_num) (by norm_num)
    · simpa [rowTop_5] using H 5 (by norm_num) (by norm_num)
    · simpa [rowTop_6] using H 6 (by norm_num) (by norm_num)
    · simpa [rowTop_7] using H7
  · rintro ⟨h3, h4, h5, h6, h7⟩
    refine ⟨fun m hm3 hm6 => ?_, by simpa [rowTop_7] using h7⟩
    interval_cases m
    · simpa [rowTop_3] using h3
    · simpa [rowTop_4] using h4
    · simpa [rowTop_5] using h5
    · simpa [rowTop_6] using h6

/-- **n = 7 with Theorem B.** -/
theorem borsuk7_iff_rowsB : BorsukN 7 ↔
    RowOn 7 3 (Set.Icc (9/32) (1/3)) ∧ RowOn 7 4 (Set.Icc (9/32) (3/8)) ∧ RowOn 7 5 (Set.Icc (9/32) (2/5)) ∧
    RowOn 7 6 (Set.Icc (9/32) (5/12)) ∧ RowOn 7 7 (Set.Icc (9/32) (3/7)) ∧ RowOn 7 8 (Set.Ico (9/32) (7/16)) := by
  rw [borsukN_iff_rowsB (by norm_num : 0 < 7) Reg.reg7]
  have hr : (((7 : ℕ) : ℝ) + 2) / (4 * (((7 : ℕ) : ℝ) + 1)) = 9 / 32 := by norm_num
  rw [hr]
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

#print axioms Borsuk58.Reg.regSplit_of_phi
#print axioms Borsuk58.Reg.reg5
#print axioms Borsuk58.Reg.reg6
#print axioms Borsuk58.Reg.reg7
#print axioms Borsuk58.borsuk5_iff_rowsB
#print axioms Borsuk58.borsuk6_iff_rowsB
#print axioms Borsuk58.borsuk7_iff_rowsB
