import L7Route

/-! # Five contacts, 3/8 ≤ r < 759/2000 (agent lean7): Lemma R(i), Lemma P, Lemma Δ and the deep rest

p7cert's Corollary M5 (R5_reduction.md) with dr5's split of the deep rest (COVERAGE.md), as a Lean theorem
from three named inputs that are discharged elsewhere:
* T4hAll: crux's T4h' with D = 529/8192 for |h| ≤ 9/128 (ten certified pieces, L7T4hC_P01..P10);
* PowDelta5: Lemma Δ, the β = 1/4 power cells for total defect ≤ 205/277 (L7Delta, lean4's certificate);
* DRObl: the deep rest with total defect > 205/277 (dr5's cover + trees; open in Lean).
Case split for a five-contact K (weights w, centre c, r = R²):
  A. some w_m ≤ 183/2000 (Lemma R(i)): |h| ≤ w_m √r/(1 - w_m) < 9/128, g4 ≥ r(1 - 2w_m)/(1 - w_m)² ≥ ρ₀;
  B. some m, y ∈ conv{p_b : b ≠ m} with η² = w_m²|p_m - y|² ≤ min((9/128)², r - ρ₀) (Lemma P: |h| ≤ η, g4 ≥ r - η²);
  C. otherwise: all w > 183/2000 and all η² > 1/256; total defect ≤ 205/277 → Lemma Δ, else DRObl.
ρ₀ = 25105/67652, so (3 - 8ρ₀)/(4ρ₀ - 1) = 529/8192 (Lemma S4). -/

open scoped InnerProductSpace

namespace Settle4

/-! ## 0. Statements -/

/-- Pairs of four indices (same text as T4Red.pa6/pb6). -/
def pa4 : Fin 6 → Fin 4 := ![0, 0, 0, 1, 1, 2]
def pb4 : Fin 6 → Fin 4 := ![1, 2, 3, 2, 3, 3]
/-- Pairs of five indices (same text as P7Red.pa/pb). -/
def pa5 : Fin 10 → Fin 5 := ![0, 0, 0, 0, 1, 1, 1, 2, 2, 3]
def pb5 : Fin 10 → Fin 5 := ![1, 2, 3, 4, 2, 3, 4, 3, 4, 4]

/-- Total defect Σ (1 - |q_a - q_b|²) of four points. -/
noncomputable def totDef4 (q : Fin 4 → E) : ℝ := ∑ k, (1 - dist (q (pa4 k)) (q (pb4 k)) ^ 2)
/-- Total defect of five points. -/
noncomputable def totDef5 (p : Fin 5 → E) : ℝ := ∑ k, (1 - dist (p (pa5 k)) (p (pb5 k)) ^ 2)

/-- **T4h'** for |h| ≤ 9/128 and total defect ≤ 529/8192 (some depth C per piece). -/
def T4hAll : Prop := ∀ (q : Fin 4 → E) (o n : E) (r h : ℝ), (∀ a, dist (q a) o ^ 2 = r) →
  (∀ a b, dist (q a) (q b) ≤ 1) → ‖n‖ = 1 → (∀ a, ⟪q a - o, n⟫_ℝ = h) → |h| ≤ 9/128 → totDef4 q ≤ 529/8192 →
  ∃ C, Metric.diam (capBody q o n r C) < 1 ∧ ∀ i, Metric.diam (cylBody q o n r C i) < 1

/-- **Lemma Δ**: five points at pairwise distance ≤ 1 with total defect ≤ 205/277: power cells (β = 1/4). -/
def PowDelta5 : Prop := ∀ (p : Fin 5 → E), (∀ a b, dist (p a) (p b) ≤ 1) → totDef5 p ≤ 205/277 →
  ∀ i, Metric.diam (powerCell (1/4) p i) < 1

/-- **The deep rest** (dr5's ExPowDR region with total defect > 205/277), the remaining obligation: a five-contact K
with 3/8 ≤ r < 759/2000, all weights > 183/2000, every η_m > 1/16 and total defect > 205/277 splits. -/
def DRObl : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/8 ≤ R ^ 2 → R ^ 2 < 759/2000 → ∀ (p : Fin 5 → E) (w : Fin 5 → ℝ), AffineIndependent ℝ p →
  (∀ a, p a ∈ K) → (∀ a, dist (p a) c = R) → (∀ a, 183/2000 < w a) → ∑ a, w a = 1 → ∑ a, w a • p a = c →
  (∀ (m : Fin 5) (μ : Fin 5 → ℝ), (∀ b, 0 ≤ μ b) → μ m = 0 → ∑ b, μ b = 1 →
    1 < 256 * w m ^ 2 * dist (p m) (∑ b, μ b • p b) ^ 2) →
  205/277 < totDef5 p → Splits K

/-- **Band5**: five contacts with 3/8 ≤ r < 759/2000 split. -/
def Band5 : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/8 ≤ R ^ 2 → R ^ 2 < 759/2000 → ContactRep K c R 5 → Splits K

namespace L7M

/-! ## 1. Four points: pair sums, Lemma S4 -/

theorem sum_pairs4 (f : Fin 4 → Fin 4 → ℝ) (hs : ∀ a b, f a b = f b a) (h0 : ∀ a, f a a = 0) :
    ∑ b, ∑ a, f a b = 2 * ∑ k, f (pa4 k) (pb4 k) := by
  have e10 := hs 1 0
  have e20 := hs 2 0
  have e30 := hs 3 0
  have e21 := hs 2 1
  have e31 := hs 3 1
  have e32 := hs 3 2
  simp [Fin.sum_univ_succ, pa4, pb4, h0]
  linarith

theorem csum4' (w : Fin 4 → ℝ) (hw1 : ∑ a, w a = 1) :
    ∑ k, w (pa4 k) * w (pb4 k) = (1 - ∑ a, w a ^ 2) / 2 := by
  simp only [Fin.sum_univ_four] at hw1 ⊢
  simp [Fin.sum_univ_succ, pa4, pb4]
  linear_combination ((w 0 + w 1 + w 2 + w 3 + 1) / 2) * hw1

theorem poly4' (wa wb wc wd T : ℝ) (hs : wa + wb + wc + wd = 1) (hT0 : 0 ≤ T) (hT1 : T ≤ 1) :
    ((1 - (wa ^ 2 + wb ^ 2 + wc ^ 2 + wd ^ 2)) / 2 - T * (wa * wb)) * (4 * (2 + T)) ≤ 3 + T := by
  have key : 3 + T - ((1 - (wa ^ 2 + wb ^ 2 + wc ^ 2 + wd ^ 2)) / 2 - T * (wa * wb)) * (4 * (2 + T))
      = ((2 + T) * (wa + wb) - 1) ^ 2 + (2 + T) * (1 - T) * (wa - wb) ^ 2 + (2 + T) * (wc - wd) ^ 2 := by
    linear_combination (-(T + 2) * (wa + wb - wc - wd - 1)) * hs
  have h1 : 0 ≤ (2 + T) * (1 - T) := mul_nonneg (by linarith) (by linarith)
  have hnn : 0 ≤ ((2 + T) * (wa + wb) - 1) ^ 2 + (2 + T) * (1 - T) * (wa - wb) ^ 2
      + (2 + T) * (wc - wd) ^ 2 :=
    add_nonneg (add_nonneg (sq_nonneg _) (mul_nonneg h1 (sq_nonneg _))) (mul_nonneg (by linarith) (sq_nonneg _))
  linarith

theorem poly_pair4' (w : Fin 4 → ℝ) (hw1 : ∑ a, w a = 1) (k : Fin 6) (T : ℝ) (h0 : 0 ≤ T) (h1 : T ≤ 1) :
    ((1 - ∑ a, w a ^ 2) / 2 - T * (w (pa4 k) * w (pb4 k))) * (4 * (2 + T)) ≤ 3 + T := by
  have key : ∀ a b c d : Fin 4, w a + w b + w c + w d = 1 →
      w a ^ 2 + w b ^ 2 + w c ^ 2 + w d ^ 2 = ∑ i, w i ^ 2 →
      ((1 - ∑ i, w i ^ 2) / 2 - T * (w a * w b)) * (4 * (2 + T)) ≤ 3 + T := by
    intro a b c d hs' hq
    rw [← hq]
    exact poly4' _ _ _ _ T hs' h0 h1
  have hs : w 0 + w 1 + w 2 + w 3 = 1 := by simpa [Fin.sum_univ_four] using hw1
  fin_cases k
  · exact key 0 1 2 3 (by linarith) (by simp [Fin.sum_univ_four])
  · exact key 0 2 1 3 (by linarith) (by simp [Fin.sum_univ_four]; ring)
  · exact key 0 3 1 2 (by linarith) (by simp [Fin.sum_univ_four]; ring)
  · exact key 1 2 0 3 (by linarith) (by simp [Fin.sum_univ_four]; ring)
  · exact key 1 3 0 2 (by linarith) (by simp [Fin.sum_univ_four]; ring)
  · exact key 2 3 0 1 (by linarith) (by simp [Fin.sum_univ_four]; ring)

/-- **Lemma S4** (crux T4_note (e), weights form): Σ_{pairs} v_a v_b |q_a - q_b|² ≥ ρ₀ > 1/3 ⇒ total defect ≤ D. -/
theorem s4_four (q : Fin 4 → E) (v : Fin 4 → ℝ) (hv : ∀ a, 0 ≤ v a) (hv1 : ∑ a, v a = 1)
    (hd : ∀ a b, dist (q a) (q b) ≤ 1) (ρ₀ D : ℝ) (h13 : 1/3 < ρ₀) (hD : 3 - 8 * ρ₀ ≤ D * (4 * ρ₀ - 1))
    (hρ : ρ₀ ≤ ∑ k, v (pa4 k) * v (pb4 k) * dist (q (pa4 k)) (q (pb4 k)) ^ 2) : totDef4 q ≤ D := by
  set s : Fin 6 → ℝ := fun k => 1 - dist (q (pa4 k)) (q (pb4 k)) ^ 2 with hsdef
  have hs0 : ∀ k, 0 ≤ s k := fun k => sub_nonneg.mpr (pow_le_one₀ dist_nonneg (hd _ _))
  have hC := csum4' v hv1
  have hrc : ∑ k, v (pa4 k) * v (pb4 k) * dist (q (pa4 k)) (q (pb4 k)) ^ 2
      = ∑ k, v (pa4 k) * v (pb4 k) - ∑ k, v (pa4 k) * v (pb4 k) * s k := by
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun k _ => by simp only [hsdef]; ring
  obtain ⟨k₀, -, hk₀⟩ := Finset.exists_min_image Finset.univ (fun k => v (pa4 k) * v (pb4 k))
    Finset.univ_nonempty
  have hlow : v (pa4 k₀) * v (pb4 k₀) * ∑ k, s k ≤ ∑ k, v (pa4 k) * v (pb4 k) * s k := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum fun k _ => mul_le_mul_of_nonneg_right (hk₀ k (Finset.mem_univ k)) (hs0 k)
  have hc0 : 0 ≤ v (pa4 k₀) * v (pb4 k₀) := mul_nonneg (hv _) (hv _)
  have hT0 : 0 ≤ ∑ k, s k := Finset.sum_nonneg fun k _ => hs0 k
  set r := ∑ k, v (pa4 k) * v (pb4 k) * dist (q (pa4 k)) (q (pb4 k)) ^ 2 with hr
  have hrle : r ≤ (1 - ∑ a, v a ^ 2) / 2 - (∑ k, s k) * (v (pa4 k₀) * v (pb4 k₀)) := by
    rw [hrc, hC]; linarith
  have htd : totDef4 q = ∑ k, s k := rfl
  rw [htd]
  by_cases hT1 : ∑ k, s k ≤ 1
  · have h1 := poly_pair4' v hv1 k₀ (∑ k, s k) hT0 hT1
    have h8 : (0:ℝ) ≤ 4 * (2 + ∑ k, s k) := by linarith
    have h3 : r * (4 * (2 + ∑ k, s k)) ≤ 3 + ∑ k, s k :=
      le_trans (mul_le_mul_of_nonneg_right hrle h8) h1
    have h5 := mul_le_mul_of_nonneg_right hρ h8
    have h4 : (∑ k, s k) * (4 * ρ₀ - 1) ≤ D * (4 * ρ₀ - 1) := by nlinarith
    exact le_of_mul_le_mul_right h4 (by linarith)
  · have hT1' := not_le.mp hT1
    have h1 := poly_pair4' v hv1 k₀ 1 zero_le_one le_rfl
    have h2 : r ≤ (1 - ∑ a, v a ^ 2) / 2 - 1 * (v (pa4 k₀) * v (pb4 k₀)) := by nlinarith
    nlinarith

end L7M
end Settle4


namespace Settle4
namespace L7M

/-! ## 2. Five points: variance identity, the height relation -/

/-- The four contacts other than m. -/
def four (p : Fin 5 → E) (m : Fin 5) : Fin 4 → E := fun j => p (m.succAbove j)

theorem wsum_zero (p : Fin 5 → E) (w : Fin 5 → ℝ) (c : E) (hw1 : ∑ a, w a = 1) (hpc : ∑ a, w a • p a = c) :
    ∑ a, w a • (p a - c) = 0 := by
  simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hw1, one_smul, hpc, sub_self]

theorem dist_sq_via (p : Fin 5 → E) (c : E) (r : ℝ) (hr : ∀ a, dist (p a) c ^ 2 = r) (a b : Fin 5) :
    dist (p a) (p b) ^ 2 = 2 * r - 2 * ⟪p a - c, p b - c⟫_ℝ := by
  have e : p a - p b = (p a - c) - (p b - c) := by abel
  rw [dist_eq_norm, e, norm_sub_sq_real, ← dist_eq_norm, ← dist_eq_norm, hr, hr]
  ring

theorem norm_wsum_sq (P : Fin 5 → E) (ν : Fin 5 → ℝ) :
    ‖∑ a, ν a • P a‖ ^ 2 = ∑ a, ∑ b, ν a * ν b * ⟪P a, P b⟫_ℝ := by
  rw [← real_inner_self_eq_norm_sq, sum_inner]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [inner_sum]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [real_inner_smul_left, real_inner_smul_right]
  ring

/-- **Variance identity** (Lemma P2): for ν with ν_m = 0, Σ ν = 1, the ν-weighted pair sum of the four contacts
other than m equals r - ‖Σ ν_a (p_a - c)‖². -/
theorem var_four (p : Fin 5 → E) (c : E) (r : ℝ) (hr : ∀ a, dist (p a) c ^ 2 = r) (m : Fin 5)
    (ν : Fin 5 → ℝ) (hνm : ν m = 0) (hν1 : ∑ a, ν a = 1) :
    ∑ k, ν (m.succAbove (pa4 k)) * ν (m.succAbove (pb4 k)) * dist (four p m (pa4 k)) (four p m (pb4 k)) ^ 2
      = r - ‖∑ a, ν a • (p a - c)‖ ^ 2 := by
  have h1 : ∀ a b, ν a * ν b * dist (p a) (p b) ^ 2
      = 2 * r * (ν a * ν b) - 2 * (ν a * ν b * ⟪p a - c, p b - c⟫_ℝ) := fun a b => by
    rw [dist_sq_via p c r hr a b]; ring
  have hall : ∑ a, ∑ b, ν a * ν b * dist (p a) (p b) ^ 2 = 2 * r - 2 * ‖∑ a, ν a • (p a - c)‖ ^ 2 := by
    simp only [h1, Finset.sum_sub_distrib]
    rw [norm_wsum_sq]
    have e1 : ∑ a, ∑ b, 2 * r * (ν a * ν b) = 2 * r * ((∑ a, ν a) * (∑ b, ν b)) := by
      rw [Finset.sum_mul_sum, Finset.mul_sum]
      exact Finset.sum_congr rfl fun a _ => by rw [Finset.mul_sum]
    have e2 : ∑ a, ∑ b, 2 * (ν a * ν b * ⟪p a - c, p b - c⟫_ℝ)
        = 2 * ∑ a, ∑ b, ν a * ν b * ⟪p a - c, p b - c⟫_ℝ := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun a _ => by rw [Finset.mul_sum]
    rw [e1, e2, hν1]
    ring
  -- restrict to the four contacts other than m (ν m = 0)
  have hres : ∑ a, ∑ b, ν a * ν b * dist (p a) (p b) ^ 2
      = ∑ i, ∑ j, ν (m.succAbove i) * ν (m.succAbove j) * dist (four p m i) (four p m j) ^ 2 := by
    rw [Fin.sum_univ_succAbove _ m]
    simp only [hνm, zero_mul, Finset.sum_const_zero, zero_add]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Fin.sum_univ_succAbove _ m]
    simp only [hνm, mul_zero, zero_mul, zero_add]
    rfl
  have hp := sum_pairs4 (fun i j => ν (m.succAbove i) * ν (m.succAbove j) * dist (four p m i) (four p m j) ^ 2)
    (fun a b => by rw [dist_comm]; ring) (fun a => by simp)
  have hsw : ∑ b, ∑ a, ν (m.succAbove a) * ν (m.succAbove b) * dist (four p m a) (four p m b) ^ 2
      = ∑ i, ∑ j, ν (m.succAbove i) * ν (m.succAbove j) * dist (four p m i) (four p m j) ^ 2 := by
    refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun a _ => ?_
    rw [dist_comm]; ring
  rw [hsw, ← hres, hall] at hp
  linarith

/-- The four contacts other than m and the unit normal n of their affine hull: the common height
h = ⟨p_j - c, n⟩ (j ≠ m) satisfies (1 - w_m) h + w_m ⟨p_m - c, n⟩ = 0. -/
theorem h_rel (p : Fin 5 → E) (w : Fin 5 → ℝ) (c : E) (hw1 : ∑ a, w a = 1) (hpc : ∑ a, w a • p a = c)
    (m : Fin 5) (n : E) (hperp : ∀ j, ⟪four p m j - four p m 0, n⟫_ℝ = 0) :
    (1 - w m) * ⟪four p m 0 - c, n⟫_ℝ + w m * ⟪p m - c, n⟫_ℝ = 0 := by
  have h0 := congrArg (fun z => ⟪z, n⟫_ℝ) (wsum_zero p w c hw1 hpc)
  simp only [sum_inner, real_inner_smul_left, inner_zero_left] at h0
  rw [Fin.sum_univ_succAbove _ m] at h0
  have hj : ∀ j, ⟪p (m.succAbove j) - c, n⟫_ℝ = ⟪four p m 0 - c, n⟫_ℝ := fun j => by
    have e : p (m.succAbove j) - c = (four p m j - four p m 0) + (four p m 0 - c) := by
      simp only [four]; abel
    rw [e, inner_add_left, hperp j, zero_add]
  simp only [hj] at h0
  have hw' : ∑ j : Fin 4, w (m.succAbove j) = 1 - w m := by
    rw [Fin.sum_univ_succAbove _ m] at hw1; linarith
  rw [← Finset.sum_mul, hw'] at h0
  linarith

/-! ## 3. A unit normal of four points, oriented by the width of K -/

theorem exists_normal4 (q : Fin 4 → E) : ∃ n : E, ‖n‖ = 1 ∧ ∀ j, ⟪q j - q 0, n⟫_ℝ = 0 := by
  set V : Submodule ℝ E := Submodule.span ℝ (Set.range (fun j : Fin 3 => q j.succ - q 0)) with hV
  have hdim : Module.finrank ℝ V ≤ 3 := by
    have h := finrank_range_le_card (R := ℝ) (fun j : Fin 3 => q j.succ - q 0)
    rw [Fintype.card_fin] at h
    exact h
  have hVt : V ≠ ⊤ := by
    intro htop
    have h4 : Module.finrank ℝ V = 4 := by
      rw [htop, finrank_top, finrank_euclideanSpace_fin]
    omega
  have hperp : Vᗮ ≠ ⊥ := fun h => hVt ((Submodule.orthogonal_eq_bot_iff).mp h)
  obtain ⟨v, hvV, hv0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hperp
  refine ⟨‖v‖⁻¹ • v, ?_, fun j => ?_⟩
  · rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ (norm_ne_zero_iff.mpr hv0)]
  · refine Fin.cases ?_ (fun i => ?_) j
    · simp
    · have hm : q i.succ - q 0 ∈ V := Submodule.subset_span ⟨i, rfl⟩
      rw [inner_smul_right, Submodule.inner_right_of_mem_orthogonal hm hvV, mul_zero]

/-! ## 4. T4h' splits K -/

/-- If T4h' applies to the four contacts other than m (|h| ≤ 9/128 for every unit normal, total defect
≤ 529/8192), the deep cap and four cylinders split K. -/
theorem split_T4h (hT : T4hAll) (K : Set E) (hK : IsCompact K) (hd : Metric.diam K = 1) (c : E) (R : ℝ)
    (hmin : IsMinBall K c R) (p : Fin 5 → E) (hpK : ∀ a, p a ∈ K) (hpR : ∀ a, dist (p a) c = R) (m : Fin 5)
    (hh : ∀ n : E, ‖n‖ = 1 → (∀ j, ⟪four p m j - four p m 0, n⟫_ℝ = 0) → |⟪four p m 0 - c, n⟫_ℝ| ≤ 9/128)
    (hS : totDef4 (four p m) ≤ 529/8192) : Splits K := by
  set q := four p m with hq
  obtain ⟨n₀, hn₀, hn₀p⟩ := exists_normal4 q
  obtain ⟨n, hn, hnp, hKn⟩ := orient K hK.isBounded hd.le c n₀ hn₀
  have hperp : ∀ j, ⟪q j - q 0, n⟫_ℝ = 0 := fun j => hnp _ (hn₀p j)
  set h := ⟪q 0 - c, n⟫_ℝ with hhdef
  have hpn : ∀ a, ⟪q a - c, n⟫_ℝ = h := fun a => by
    have e : q a - c = (q a - q 0) + (q 0 - c) := by abel
    rw [e, inner_add_left, hperp a, zero_add]
  have hqK : ∀ a, q a ∈ K := fun a => hpK _
  have hpd : ∀ x ∈ K, ∀ a, dist x (q a) ≤ 1 := fun x hx a =>
    (Metric.dist_le_diam_of_mem hK.isBounded hx (hqK a)).trans hd.le
  obtain ⟨C, hcap, hcyl⟩ := hT q c n (R ^ 2) h (fun a => by simp only [hq, four, hpR]) (fun a b => hpd _ (hqK a) b) hn hpn
    (hh n hn hperp) hS
  have hxK : ∀ x ∈ K, dist x c ^ 2 ≤ R ^ 2 := fun x hx =>
    pow_le_pow_left₀ dist_nonneg (Metric.mem_closedBall.mp (hmin.1 hx)) 2
  refine ⟨Fin.cons {x | ⟪x - c, n⟫_ℝ ≤ C} (fun i => {x | C ≤ ⟪x - c, n⟫_ℝ ∧ ∀ j, 0 ≤ ⟪x - c, q i - q j⟫_ℝ}),
    fun x _ => ?_, fun i => ?_⟩
  · by_cases hz : ⟪x - c, n⟫_ℝ ≤ C
    · exact Set.mem_iUnion.mpr ⟨0, by simpa using hz⟩
    · obtain ⟨i, hi⟩ := Finite.exists_max (fun i => ⟪x - c, q i⟫_ℝ)
      refine Set.mem_iUnion.mpr ⟨i.succ, ?_⟩
      simp only [Fin.cons_succ, Set.mem_ofPred_eq]
      exact ⟨(not_le.mp hz).le, fun j => by rw [inner_sub_right]; linarith [hi j]⟩
  · refine Fin.cases ?_ (fun k => ?_) i
    · refine lt_of_le_of_lt (Metric.diam_mono ?_ (capBody_bounded q c n (R ^ 2) C)) hcap
      rintro x ⟨hxA, hxK'⟩
      exact ⟨hxK x hxK', hpd x hxK', by simpa using hxA⟩
    · refine lt_of_le_of_lt (Metric.diam_mono ?_ (cylBody_bounded q c n (R ^ 2) C k)) (hcyl k)
      rintro x ⟨hxA, hxK'⟩
      simp only [Fin.cons_succ, Set.mem_ofPred_eq] at hxA
      exact ⟨hxK x hxK', hpd x hxK', hxA.1, hKn x hxK', hxA.2⟩

end L7M
end Settle4


namespace Settle4
namespace L7M

/-! ## 5. The three cases -/

theorem succAbove_ne' (m : Fin 5) (j : Fin 4) : m.succAbove j ≠ m := Fin.succAbove_ne m j

/-- Σ over Fin 5 split at m. -/
theorem sum_split (m : Fin 5) (f : Fin 5 → E) : ∑ a, f a = f m + ∑ j : Fin 4, f (m.succAbove j) :=
  Fin.sum_univ_succAbove f m

theorem sum_splitR (m : Fin 5) (f : Fin 5 → ℝ) : ∑ a, f a = f m + ∑ j : Fin 4, f (m.succAbove j) :=
  Fin.sum_univ_succAbove f m

/-- Unit-normal estimate |⟨p_m - c, n⟩| ≤ R. -/
theorem z_le (p : Fin 5 → E) (c : E) (R : ℝ) (hpR : ∀ a, dist (p a) c = R) (m : Fin 5) (n : E) (hn : ‖n‖ = 1) :
    ⟪p m - c, n⟫_ℝ ^ 2 ≤ R ^ 2 := by
  have h1 := abs_real_inner_le_norm (p m - c) n
  rw [hn, mul_one, ← dist_eq_norm, hpR] at h1
  have hR : 0 ≤ R := by rw [← hpR m]; exact dist_nonneg
  have := sq_le_sq.mpr (show |⟪p m - c, n⟫_ℝ| ≤ |R| by rw [abs_of_nonneg hR]; exact h1)
  exact this

/-- **Case A (Lemma R(i))**: a light contact, w_m ≤ 183/2000. -/
theorem caseA (hT : T4hAll) (K : Set E) (hK : IsCompact K) (hd : Metric.diam K = 1) (c : E) (R : ℝ)
    (hmin : IsMinBall K c R) (h38 : 3/8 ≤ R ^ 2) (h3795 : R ^ 2 < 759/2000) (p : Fin 5 → E) (w : Fin 5 → ℝ)
    (hpK : ∀ a, p a ∈ K) (hpR : ∀ a, dist (p a) c = R) (hw : ∀ a, 0 < w a) (hw1 : ∑ a, w a = 1)
    (hpc : ∑ a, w a • p a = c) (m : Fin 5) (hm : w m ≤ 183/2000) : Splits K := by
  have hwm := hw m
  have hr : ∀ a, dist (p a) c ^ 2 = R ^ 2 := fun a => by rw [hpR]
  have hpd : ∀ a b, dist (p a) (p b) ≤ 1 := fun a b =>
    (Metric.dist_le_diam_of_mem hK.isBounded (hpK a) (hpK b)).trans hd.le
  apply split_T4h hT K hK hd c R hmin p hpK hpR m
  · intro n hn hperp
    have hrel := h_rel p w c hw1 hpc m n hperp
    have hz := z_le p c R hpR m n hn
    set h := ⟪four p m 0 - c, n⟫_ℝ with hh
    set z := ⟪p m - c, n⟫_ℝ with hzdef
    have e : (1 - w m) * h = -(w m * z) := by linarith
    have h2 : ((1 - w m) * h) ^ 2 ≤ (w m) ^ 2 * R ^ 2 := by
      rw [e, neg_sq, mul_pow]; exact mul_le_mul_of_nonneg_left hz (sq_nonneg _)
    have hA : (1817/2000 : ℝ) ^ 2 ≤ (1 - w m) ^ 2 := by nlinarith
    have hw2 : (w m) ^ 2 ≤ (183/2000 : ℝ) ^ 2 := by nlinarith
    have hB : (w m) ^ 2 * R ^ 2 ≤ (183/2000 : ℝ) ^ 2 * (759/2000) :=
      mul_le_mul hw2 h3795.le (sq_nonneg R) (by norm_num)
    have h3 : (1817/2000 : ℝ) ^ 2 * h ^ 2 ≤ (1 - w m) ^ 2 * h ^ 2 := mul_le_mul_of_nonneg_right hA (sq_nonneg h)
    have h4 : (1817/2000 : ℝ) ^ 2 * h ^ 2 ≤ (183/2000 : ℝ) ^ 2 * (759/2000) := by
      have : ((1 - w m) * h) ^ 2 = (1 - w m) ^ 2 * h ^ 2 := by ring
      linarith
    have h5 : h ^ 2 ≤ (9/128 : ℝ) ^ 2 := by nlinarith
    have := sq_le_sq.mp h5
    rwa [abs_of_nonneg (by norm_num : (0:ℝ) ≤ 9/128)] at this
  · -- Lemma S4 with weights w_a / (1 - w_m) on the other four
    set ν : Fin 5 → ℝ := fun a => if a = m then 0 else w a / (1 - w m) with hν
    have hνm : ν m = 0 := by simp [hν]
    have hνs : ∀ j, ν (m.succAbove j) = w (m.succAbove j) / (1 - w m) := fun j => by
      simp [hν, succAbove_ne' m j]
    have h1w : 0 < 1 - w m := by linarith
    have hws : ∑ j : Fin 4, w (m.succAbove j) = 1 - w m := by rw [sum_splitR m w] at hw1; linarith
    have hν1 : ∑ a, ν a = 1 := by
      rw [sum_splitR m ν, hνm, zero_add]
      simp only [hνs]
      rw [← Finset.sum_div, hws, div_self h1w.ne']
    have hvec : ∑ a, ν a • (p a - c) = -(w m / (1 - w m)) • (p m - c) := by
      have h0 := wsum_zero p w c hw1 hpc
      rw [sum_split m (fun a => w a • (p a - c))] at h0
      rw [sum_split m (fun a => ν a • (p a - c)), hνm, zero_smul, zero_add]
      simp only [hνs]
      have e1 : ∑ j : Fin 4, (w (m.succAbove j) / (1 - w m)) • (p (m.succAbove j) - c)
          = (1 - w m)⁻¹ • ∑ j : Fin 4, w (m.succAbove j) • (p (m.succAbove j) - c) := by
        rw [Finset.smul_sum]
        exact Finset.sum_congr rfl fun j _ => by rw [smul_smul, div_eq_inv_mul]
      rw [e1, eq_neg_of_add_eq_zero_right h0, smul_neg, smul_smul, neg_smul, div_eq_inv_mul]
    have hvar := var_four p c (R ^ 2) hr m ν hνm hν1
    rw [hvec, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, ← dist_eq_norm, hr m] at hvar
    have hrho : (25105/67652 : ℝ) ≤ R ^ 2 - (-(w m / (1 - w m))) ^ 2 * R ^ 2 := by
      have e2 : R ^ 2 - (-(w m / (1 - w m))) ^ 2 * R ^ 2 = R ^ 2 * (1 - 2 * w m) / (1 - w m) ^ 2 := by
        field_simp
        ring
      rw [e2, le_div_iff₀ (by positivity)]
      nlinarith
    refine s4_four (four p m) (fun j => ν (m.succAbove j)) (fun j => ?_) ?_ (fun a b => hpd _ _)
      (25105/67652) (529/8192) (by norm_num) (by norm_num) ?_
    · rw [hνs]; exact div_nonneg (hw _).le h1w.le
    · rw [sum_splitR m ν, hνm, zero_add] at hν1; exact hν1
    · rw [hvar]; exact hrho

/-- **Case B (Lemma P, instance (d))**: some η_m² ≤ min((9/128)², r - 25105/67652). -/
theorem caseB (hT : T4hAll) (K : Set E) (hK : IsCompact K) (hd : Metric.diam K = 1) (c : E) (R : ℝ)
    (hmin : IsMinBall K c R) (p : Fin 5 → E) (w : Fin 5 → ℝ)
    (hpK : ∀ a, p a ∈ K) (hpR : ∀ a, dist (p a) c = R) (hw : ∀ a, 0 < w a) (hw1 : ∑ a, w a = 1)
    (hpc : ∑ a, w a • p a = c) (m : Fin 5) (μ : Fin 5 → ℝ) (hμ0 : ∀ b, 0 ≤ μ b) (hμm : μ m = 0)
    (hμ1 : ∑ b, μ b = 1) (hη1 : w m ^ 2 * dist (p m) (∑ b, μ b • p b) ^ 2 ≤ (9/128) ^ 2)
    (hη2 : w m ^ 2 * dist (p m) (∑ b, μ b • p b) ^ 2 ≤ R ^ 2 - 25105/67652) : Splits K := by
  have hr : ∀ a, dist (p a) c ^ 2 = R ^ 2 := fun a => by rw [hpR]
  have hpd : ∀ a b, dist (p a) (p b) ≤ 1 := fun a b =>
    (Metric.dist_le_diam_of_mem hK.isBounded (hpK a) (hpK b)).trans hd.le
  set y : E := ∑ b, μ b • p b with hy
  have hyc : y - c = ∑ b, μ b • (p b - c) := by
    simp only [hy, smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hμ1, one_smul]
  have hμs : ∑ j : Fin 4, μ (m.succAbove j) = 1 := by rw [sum_splitR m μ, hμm, zero_add] at hμ1; exact hμ1
  apply split_T4h hT K hK hd c R hmin p hpK hpR m
  · intro n hn hperp
    have hrel := h_rel p w c hw1 hpc m n hperp
    set h := ⟪four p m 0 - c, n⟫_ℝ with hh
    have hj : ∀ j, ⟪p (m.succAbove j) - c, n⟫_ℝ = h := fun j => by
      have e : p (m.succAbove j) - c = (four p m j - four p m 0) + (four p m 0 - c) := by
        simp only [four]; abel
      rw [e, inner_add_left, hperp j, zero_add]
    have hyn : ⟪y - c, n⟫_ℝ = h := by
      rw [hyc, sum_inner, sum_splitR m (fun b => ⟪μ b • (p b - c), n⟫_ℝ)]
      simp only [real_inner_smul_left, hμm, zero_mul, zero_add, hj]
      rw [← Finset.sum_mul, hμs, one_mul]
    have hkey : h = -(w m * ⟪p m - y, n⟫_ℝ) := by
      have e : ⟪p m - y, n⟫_ℝ = ⟪p m - c, n⟫_ℝ - ⟪y - c, n⟫_ℝ := by
        rw [← inner_sub_left]; congr 1; abel
      rw [e, hyn]
      linarith
    have hcs : ⟪p m - y, n⟫_ℝ ^ 2 ≤ dist (p m) y ^ 2 := by
      have h1 := abs_real_inner_le_norm (p m - y) n
      rw [hn, mul_one, ← dist_eq_norm] at h1
      exact sq_le_sq.mpr (by rw [abs_of_nonneg dist_nonneg]; exact h1)
    have h2 : h ^ 2 ≤ (9/128 : ℝ) ^ 2 := by
      rw [hkey, neg_sq, mul_pow]
      exact le_trans (mul_le_mul_of_nonneg_left hcs (sq_nonneg _)) hη1
    have := sq_le_sq.mp h2
    rwa [abs_of_nonneg (by norm_num : (0:ℝ) ≤ 9/128)] at this
  · set ν : Fin 5 → ℝ := fun a => if a = m then 0 else w a + w m * μ a with hν
    have hνm : ν m = 0 := by simp [hν]
    have hνs : ∀ j, ν (m.succAbove j) = w (m.succAbove j) + w m * μ (m.succAbove j) := fun j => by
      simp [hν, succAbove_ne' m j]
    have hws : ∑ j : Fin 4, w (m.succAbove j) = 1 - w m := by rw [sum_splitR m w] at hw1; linarith
    have hν1 : ∑ a, ν a = 1 := by
      rw [sum_splitR m ν, hνm, zero_add]
      simp only [hνs]
      rw [Finset.sum_add_distrib, ← Finset.mul_sum, hws, hμs]
      ring
    have hvec : ∑ a, ν a • (p a - c) = w m • (y - p m) := by
      have h0 := wsum_zero p w c hw1 hpc
      rw [sum_split m (fun a => w a • (p a - c))] at h0
      have hS : ∑ j : Fin 4, w (m.succAbove j) • (p (m.succAbove j) - c) = -(w m • (p m - c)) :=
        eq_neg_of_add_eq_zero_right h0
      have e1 : ∑ j : Fin 4, (w m * μ (m.succAbove j)) • (p (m.succAbove j) - c) = w m • (y - c) := by
        rw [hyc, sum_split m (fun b => μ b • (p b - c)), hμm, zero_smul, zero_add, Finset.smul_sum]
        exact Finset.sum_congr rfl fun j _ => by rw [smul_smul]
      rw [sum_split m (fun a => ν a • (p a - c)), hνm, zero_smul, zero_add]
      simp only [hνs, add_smul]
      rw [Finset.sum_add_distrib, hS, e1, ← smul_neg, ← smul_add]
      congr 1
      abel
    have hvar := var_four p c (R ^ 2) hr m ν hνm hν1
    rw [hvec, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, ← dist_eq_norm, dist_comm] at hvar
    refine s4_four (four p m) (fun j => ν (m.succAbove j)) (fun j => ?_) ?_ (fun a b => hpd _ _)
      (25105/67652) (529/8192) (by norm_num) (by norm_num) ?_
    · rw [hνs]; exact add_nonneg (hw _).le (mul_nonneg (hw m).le (hμ0 _))
    · rw [sum_splitR m ν, hνm, zero_add] at hν1; exact hν1
    · rw [hvar]; linarith

/-- **Case C1 (Lemma Δ)**: total defect ≤ 205/277, the β = 1/4 power cells split K. -/
theorem caseDelta (hΔ : PowDelta5) (K : Set E) (hK : IsCompact K) (hd : Metric.diam K = 1) (p : Fin 5 → E)
    (hpK : ∀ a, p a ∈ K) (hT : totDef5 p ≤ 205/277) : Splits K := by
  have hpd : ∀ x ∈ K, ∀ j, dist x (p j) ≤ 1 := fun x hx j =>
    (Metric.dist_le_diam_of_mem hK.isBounded hx (hpK j)).trans hd.le
  have hcell := hΔ p (fun a b => hpd _ (hpK a) b) hT
  refine ⟨fun i => {x | ∀ j, dist x (p i) ^ 2 - 1/4 * Dp p i ≤ dist x (p j) ^ 2 - 1/4 * Dp p j},
    fun x _ => ?_, fun i => ?_⟩
  · obtain ⟨i, hi⟩ := Finite.exists_min (fun i => dist x (p i) ^ 2 - 1/4 * Dp p i)
    exact Set.mem_iUnion.mpr ⟨i, hi⟩
  · refine lt_of_le_of_lt (Metric.diam_mono ?_ (powerCell_bounded (1/4) p i)) (hcell i)
    rintro x ⟨hxA, hxK⟩ j
    exact ⟨hxA j, hpd x hxK j⟩

end L7M

open L7M

/-! ## 6. Band5 and the route -/

/-- **Band5 from T4h', Lemma Δ and the deep rest.** -/
theorem band5_of (hT : T4hAll) (hΔ : PowDelta5) (hDR : DRObl) : Band5 := by
  rintro K hK hd c R hmin h38 h3795 ⟨p, w, hai, hpK, hpR, hw, hw1, hpc⟩
  by_cases hA : ∃ m, w m ≤ 183/2000
  · obtain ⟨m, hm⟩ := hA
    exact caseA hT K hK hd c R hmin h38 h3795 p w hpK hpR hw hw1 hpc m hm
  push_neg at hA
  by_cases hB : ∃ (m : Fin 5) (μ : Fin 5 → ℝ), (∀ b, 0 ≤ μ b) ∧ μ m = 0 ∧ ∑ b, μ b = 1 ∧
      w m ^ 2 * dist (p m) (∑ b, μ b • p b) ^ 2 ≤ (9/128) ^ 2 ∧
      w m ^ 2 * dist (p m) (∑ b, μ b • p b) ^ 2 ≤ R ^ 2 - 25105/67652
  · obtain ⟨m, μ, h1, h2, h3, h4, h5⟩ := hB
    exact caseB hT K hK hd c R hmin p w hpK hpR hw hw1 hpc m μ h1 h2 h3 h4 h5
  have hη : ∀ (m : Fin 5) (μ : Fin 5 → ℝ), (∀ b, 0 ≤ μ b) → μ m = 0 → ∑ b, μ b = 1 →
      1 < 256 * w m ^ 2 * dist (p m) (∑ b, μ b • p b) ^ 2 := by
    intro m μ h1 h2 h3
    by_contra hcon
    push_neg at hcon
    exact hB ⟨m, μ, h1, h2, h3, by nlinarith, by nlinarith⟩
  by_cases hC : totDef5 p ≤ 205/277
  · exact caseDelta hΔ K hK hd p hpK hC
  · exact hDR K hK hd c R hmin h38 h3795 p w hai hpK hpR hA hw1 hpc hη (not_le.mp hC)

/-- Given Band5, the five-contact obligation shrinks from r < 759/2000 to r < 3/8. -/
theorem open5_of_band5 (hB : Band5) (h5 : Open5 (3/8)) : Open5 (759/2000) := by
  intro K hK hd c R hmin h310 hR hc5 hc3 hc4
  by_cases h : R ^ 2 < 3/8
  · exact h5 K hK hd c R hmin h310 h hc5 hc3 hc4
  · exact hB K hK hd c R hmin (not_lt.mp h) hR hc5

theorem open5_mono (h5 : Open5 (759/2000)) : Open5 (3/8) :=
  fun K hK hd c R hmin h1 h2 => h5 K hK hd c R hmin h1 (by linarith)

/-- **Route with the upper five-contact band closed**: given the two rules and Band5, Borsuk(4) is equivalent to
Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8). -/
theorem borsuk4_iff_open_38 (hT4 : T4Rule (369/1000)) (hP7 : P7Rule (759/2000)) (hB : Band5) :
    Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) := by
  rw [borsuk4_iff_open _ _ hT4 hP7]
  exact ⟨fun ⟨h3, h4, h5⟩ => ⟨h3, h4, open5_mono h5⟩, fun ⟨h3, h4, h5⟩ => ⟨h3, h4, open5_of_band5 hB h5⟩⟩

/-- Borsuk(4) implies the deep-rest obligation (it is a statement about splitting specific K). -/
theorem drObl_of_borsuk4 (h : Borsuk4) : DRObl := by
  intro K hK hd c R _ _ _ _ _ _ _ _ _ _ _ _ _
  obtain ⟨A, hA, hAd⟩ := h K hK.isBounded (by rw [hd]; exact one_pos)
  exact ⟨A, hA, fun i => by rw [← hd]; exact hAd i⟩

/-- **Route with the deep rest as the only extra obligation**: Borsuk(4) ⟺ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8)
∧ DRObl, given the two rules, T4h' and Lemma Δ. -/
theorem borsuk4_iff_open_dr (hT4 : T4Rule (369/1000)) (hP7 : P7Rule (759/2000)) (hT : T4hAll)
    (hΔ : PowDelta5) : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) ∧ DRObl := by
  constructor
  · intro h
    have h' := (borsuk4_iff_open _ _ hT4 hP7).mp h
    exact ⟨h'.1, h'.2.1, open5_mono h'.2.2, drObl_of_borsuk4 h⟩
  · rintro ⟨h3, h4, h5, hdr⟩
    exact (borsuk4_iff_open_38 hT4 hP7 (band5_of hT hΔ hdr)).mpr ⟨h3, h4, h5⟩

end Settle4

#print axioms Settle4.band5_of
#print axioms Settle4.borsuk4_iff_open_dr

