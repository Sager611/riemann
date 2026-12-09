import Alignment
import FiniteMargin

/-! Finite endpoint transfer and the compact-band consequence in the Open3 predicates. -/

namespace Open3Transfer

open CruxFin Metric

/-- The finite hypotheses of `Open3Fin`, apart from its squared-radius interval. -/
def Admissible (F : Finset E) (c : E) (R : ℝ) : Prop :=
  Metric.diam (↑F : Set E) ≤ 1 ∧ IsMinBall (↑F : Set E) c R ∧ ContactRep (↑F : Set E) c R 3

/-- Strict cutoff for all pairs of the same colour, including the diagonal. -/
def StrictCol (F : Finset E) (T : ℝ) : Prop :=
  ∃ col : E → Fin 5, ∀ x ∈ F, ∀ y ∈ F, col x = col y → dist x y < T

/-- Only the finite, three-contact endpoint problem. -/
def EndpointCol (T : ℝ) : Prop :=
  ∀ (F : Finset E) (c : E) (R : ℝ), Admissible F c R → R ^ 2 = 1 / 3 → StrictCol F T

/-- Translate the old centre to zero, then contract. -/
noncomputable def contract (c : E) (r : ℝ) (x : E) : E := (scale r)⁻¹ • (x - c)

private theorem one_le_scale {r : ℝ} (hi : r ≤ 1 / 3) : 1 ≤ scale r := by
  unfold scale; linarith

private theorem dist_contract {r : ℝ} (h : r ≤ 1 / 3) (c x y : E) :
    dist (contract c r x) (contract c r y) = dist x y / scale r := by
  have hg : 0 < scale r := zero_lt_one.trans_le (one_le_scale h)
  simp [contract, dist_smul₀, abs_of_nonneg hg.le, div_eq_mul_inv, mul_comm]

private theorem equilateral_independent {q : Fin 3 → E} (hn : ∀ i, ‖q i‖ = √(1 / 3 : ℝ))
    (hd : Pairwise fun i j => dist (q i) (q j) = 1) : AffineIndependent ℝ q := by
  have hs (i : Fin 3) : ‖q i‖ ^ 2 = (1 / 3 : ℝ) := by rw [hn, Real.sq_sqrt (by norm_num)]
  have hinner (i j : Fin 3) : inner ℝ (q i) (q j) = if i = j then 1 / 3 else -(1 / 6) := by
    split_ifs with hij
    · subst j; rw [real_inner_self_eq_norm_sq, hs]
    · have h := congrArg (fun t : ℝ => t ^ 2) (hd hij)
      change dist (q i) (q j) ^ 2 = (1 : ℝ) ^ 2 at h
      rw [dist_eq_norm, norm_sub_sq_real, hs, hs] at h
      linarith only [h]
  refine affineIndependent_iff.2 (fun S w hw hws i hi => ?_)
  have hdw := congrArg (fun x : E => inner ℝ x (q i)) hws
  simp only [sum_inner, real_inner_smul_left, hinner, inner_zero_left] at hdw
  have hsingle : ∑ j ∈ S, (if j = i then w j / 2 else 0) = 0 := calc
    _ = (∑ j ∈ S, w j * (if j = i then (1 / 3 : ℝ) else -(1 / 6))) + ∑ j ∈ S, w j / 6 := by
      rw [← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl (fun j _ => by split_ifs <;> ring)
    _ = 0 := by rw [hdw, ← Finset.sum_div, hw]; norm_num
  simpa [hi] using hsingle

/-- The enlarged finite set is an admissible endpoint input. Every original pair has exactly the
same scale, and the enlarged diameter bound includes every mixed pair. -/
theorem endpoint_extension (F : Finset E) (c : E) (R : ℝ) (hF : Admissible F c R)
    (lo : (1521 / 5000 : ℝ) ≤ R ^ 2) (hi : R ^ 2 ≤ 1 / 3) :
    ∃ q : Fin 3 → E, Pairwise (fun i j => dist (q i) (q j) = 1) ∧
      Admissible (F.image (contract c (R ^ 2)) ∪ Finset.univ.image q) 0 (√(1 / 3 : ℝ)) ∧
      ∀ x y, dist (contract c (R ^ 2) x) (contract c (R ^ 2) y) = dist x y / scale (R ^ 2) := by
  classical
  obtain ⟨hdiam, hmin, p, w, hai, hp, hpR, hw, hw1, hpc⟩ := hF
  let p' (i : Fin 3) := p i - c
  have hnorm (i : Fin 3) : ‖p' i‖ = R := by rw [← hpR i, dist_eq_norm]
  have hR : 0 < R := by have := norm_nonneg (p' 0); rw [hnorm] at this; nlinarith only [this, lo]
  have hpc' : ∑ i, w i • p' i = 0 := by
    simp only [p', smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hw1, one_smul, hpc, sub_self]
  have hdist (x y : E) (hx : x ∈ F) (hy : y ∈ F) : dist x y ≤ 1 :=
    (Metric.dist_le_diam_of_mem F.finite_toSet.isBounded hx hy).trans hdiam
  obtain ⟨q, hq, hqsum, hqd, hclose⟩ := exists_aligned_triangle hR lo hi p' w
    (S := p' '' Set.univ) (fun i => ⟨i, trivial, rfl⟩) hnorm
    (fun i j => by simpa [p'] using hdist _ _ (hp i) (hp j))
    (fun _ _ h => hai.injective (sub_left_injective h)) hw hpc'
  let g := scale (R ^ 2)
  let f := contract c (R ^ 2)
  let R₀ := √(1 / 3 : ℝ)
  let Y : Finset E := F.image f ∪ Finset.univ.image q
  have hg1 : 1 ≤ g := one_le_scale hi
  have hg : 0 < g := zero_lt_one.trans_le hg1
  have hinv : g⁻¹ ≤ 1 := inv_le_one_of_one_le₀ hg1
  have hR₀ : R ≤ R₀ := (sq_le_sq₀ hR.le (Real.sqrt_nonneg _)).mp (by
    simpa [R₀, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 1 / 3)] using hi)
  have hdist' (x y : E) (hx : x ∈ F) (hy : y ∈ F) : dist (f x) (f y) ≤ 1 := by
    rw [dist_contract hi]
    exact (div_le_iff₀ hg).2 (by simpa using (hdist x y hx hy).trans hg1)
  have hmix (x : E) (hx : x ∈ F) (i : Fin 3) : dist (f x) (q i) ≤ 1 := by
    obtain ⟨_, ⟨j, -, rfl⟩, hj⟩ := hclose i
    have hq' : g⁻¹ • (g • q i) = q i := inv_smul_smul₀ hg.ne' _
    have hp' : dist (p' j) (g • q i) ≤ g - 1 := by
      rw [dist_comm, dist_eq_norm]; exact hj
    have hsum : dist (x - c) (g • q i) ≤ g := by
      calc
        _ ≤ dist (x - c) (p' j) + dist (p' j) (g • q i) := dist_triangle ..
        _ ≤ 1 + (g - 1) := add_le_add (by simpa [p'] using hdist x _ hx (hp j)) hp'
        _ = g := by ring
    change dist (g⁻¹ • (x - c)) (q i) ≤ 1
    rw [← hq', dist_smul₀, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hg)]
    exact (mul_le_mul_of_nonneg_left hsum (inv_nonneg.mpr hg.le)).trans (inv_mul_cancel₀ hg.ne').le
  have hrep : ContactRep (↑Y : Set E) 0 R₀ 3 :=
    ⟨q, fun _ => 1 / 3, equilateral_independent hq hqd, fun i => by simp [Y],
      fun i => by rw [dist_zero_right]; exact hq i, fun _ => by norm_num,
      by norm_num [Fin.sum_univ_three], by rw [← Finset.smul_sum, hqsum, smul_zero]⟩
  refine ⟨q, hqd, ⟨?_, ?_, hrep⟩, dist_contract hi c⟩
  · refine Metric.diam_le_of_forall_dist_le zero_le_one (fun x hx y hy => ?_)
    rcases Finset.mem_union.1 (Finset.mem_coe.1 hx) with h | h <;>
      obtain ⟨u, hu, rfl⟩ := Finset.mem_image.1 h <;>
      rcases Finset.mem_union.1 (Finset.mem_coe.1 hy) with h' | h' <;>
      obtain ⟨v, hv, rfl⟩ := Finset.mem_image.1 h'
    · exact hdist' u v hu hv
    · exact hmix u hu v
    · rw [dist_comm]; exact hmix v hv u
    · by_cases h : u = v
      · simp [h]
      · exact (hqd h).le
  · refine isMinBall_of_contactRep (by decide) ?_ hrep
    · intro x hx
      rcases Finset.mem_union.1 (Finset.mem_coe.1 hx) with hx | hx
      · obtain ⟨y, hy, rfl⟩ := Finset.mem_image.1 hx
        have hy' := mem_closedBall.1 (hmin.1 hy)
        rw [dist_eq_norm] at hy'
        rw [mem_closedBall, dist_zero_right]
        change ‖g⁻¹ • (y - c)‖ ≤ R₀
        rw [norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hg)]
        exact ((mul_le_mul_of_nonneg_right hinv (norm_nonneg _)).trans (by simpa using hy')).trans hR₀
      · obtain ⟨i, -, rfl⟩ := Finset.mem_image.1 hx
        rw [mem_closedBall, dist_zero_right, hq]

/-- Pointwise strict transfer. The bound need not yet be subunit for the pullback itself. -/
theorem finite_transfer (T₀ : ℝ) (_hT₀ : T₀ < 1) (endpoint : EndpointCol T₀)
    (F : Finset E) (c : E) (R : ℝ) (hF : Admissible F c R)
    (lo : (1521 / 5000 : ℝ) ≤ R ^ 2) (hi : R ^ 2 ≤ 1 / 3) :
    StrictCol F (T₀ * scale (R ^ 2)) := by
  classical
  obtain ⟨q, -, hY, hdist⟩ := endpoint_extension F c R hF lo hi
  have hR₀ : (√(1 / 3 : ℝ)) ^ 2 = 1 / 3 := Real.sq_sqrt (by norm_num)
  obtain ⟨col, hcol⟩ := endpoint _ _ _ hY hR₀
  let f := contract c (R ^ 2)
  refine ⟨col ∘ f, fun x hx y hy hxy => ?_⟩
  have hmem (x : E) (hx : x ∈ F) : f x ∈ F.image f ∪ Finset.univ.image q :=
    Finset.mem_union_left _ (Finset.mem_image_of_mem f hx)
  have h := hcol (f x) (hmem x hx) (f y) (hmem y hy) hxy
  change dist (contract c (R ^ 2) x) (contract c (R ^ 2) y) < T₀ at h
  rw [hdist] at h
  exact (div_lt_iff₀ (zero_lt_one.trans_le (one_le_scale hi))).1 h

/-- For each compact input in the band the squared radius is fixed, so the transferred cutoff
is uniform over all finite tests for that input. This is the Open3 conclusion on that band. -/
theorem compact_transfer (T₀ : ℝ) (hT₀ : T₀ < 1) (endpoint : EndpointCol T₀)
    (K : Set E) (hK : IsCompact K) (hd : Metric.diam K = 1) (c : E) (R : ℝ)
    (hmin : IsMinBall K c R) (rep : ContactRep K c R 3)
    (lo : (1521 / 5000 : ℝ) ≤ R ^ 2) (hi : R ^ 2 ≤ 1 / 3)
    (hcut : T₀ * scale (R ^ 2) < 1) : Splits K := by
  classical
  refine splits_of_finite_margin K hK (1 - T₀ * scale (R ^ 2)) (sub_pos.mpr hcut) (fun F hF => ?_)
  obtain ⟨p, w, hai, hp, hpR, hw, hw1, hpc⟩ := rep
  let G : Finset E := F ∪ Finset.univ.image p
  have hGK : (↑G : Set E) ⊆ K := by
    intro x hx
    rcases Finset.mem_union.1 (Finset.mem_coe.1 hx) with hx | hx
    · exact hF hx
    · obtain ⟨i, -, rfl⟩ := Finset.mem_image.1 hx; exact hp i
  have hrep : ContactRep (↑G : Set E) c R 3 := ⟨p, w, hai, fun i => by simp [G], hpR, hw, hw1, hpc⟩
  have hG : Admissible G c R := ⟨(Metric.diam_mono hGK hK.isBounded).trans hd.le,
    isMinBall_of_contactRep (by decide) (hGK.trans hmin.1) hrep, hrep⟩
  obtain ⟨col, hcol⟩ := finite_transfer T₀ hT₀ endpoint G c R hG lo hi
  refine ⟨col, fun x hx y hy hxy => ?_⟩
  have h := hcol x (by simp [G, hx]) y (by simp [G, hy]) hxy
  linarith only [h]

end Open3Transfer

#check Open3Transfer.endpoint_extension
#check Open3Transfer.finite_transfer
#check Open3Transfer.compact_transfer
#print axioms Open3Transfer.endpoint_extension
#print axioms Open3Transfer.finite_transfer
#print axioms Open3Transfer.compact_transfer
