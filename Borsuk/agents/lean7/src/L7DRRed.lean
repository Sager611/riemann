import L7Pow

/-! # DR trees, real side (agent lean7): power cells with arbitrary weights and one Gram matrix

dr5's LP-method trees (LEAN_IFACE.md §3) certify, for the actual configuration y = (s, r), at every direction d ≠ 0:
G(E(y), c(y); d, m⁺) + G(E(y), c(y); -d, m⁻) < ⟨c', d⟩_E with ‖c'‖_E ≤ 1 (here DirGoodE). This file proves that
DirGoodE for all d ≠ 0 bounds the diameter of the power cell of p 0 (lean4's pcell0_dist_lt with one matrix
instead of the vertex average), for any weights W. -/

open scoped InnerProductSpace

namespace P7Red
namespace DRT
open L5 L4P

/-- Power cell of p i for arbitrary weights W, cut by the unit balls around the contacts. -/
def powerCellW (W : Fin 5 → ℝ) (p : Fin 5 → E) (i : Fin 5) : Set E :=
  {x | ∀ j, dist x (p i) ^ 2 - W i ≤ dist x (p j) ^ 2 - W j ∧ dist x (p j) ≤ 1}

/-- Offsets of the power cell of p 0: a_j(x) ≥ (W_{j+1} - W_0)/2. -/
noncomputable def cW (W : Fin 5 → ℝ) (j : Fin 4) : ℝ := (W j.succ - W 0) / 2

/-- A good direction for the Gram matrix E and offsets c. -/
def DirGoodE (E : Fin 4 → Fin 4 → ℝ) (c : Fin 4 → ℝ) (d : Fin 4 → ℝ) : Prop :=
  ∃ (ν₁ θ₁ ν₂ θ₂ : Fin 4 → ℝ) (t₁ t₂ : ℝ), ValidP ν₁ θ₁ t₁ ∧ ValidP ν₂ θ₂ t₂ ∧ ∃ c' : Fin 4 → ℝ,
    qf E c' c' ≤ 1 ∧ GbP E c d ν₁ θ₁ t₁ + GbP E c (fun j => -d j) ν₂ θ₂ t₂ < qf E c' d

theorem mem_wcell0 {W : Fin 5 → ℝ} {p : Fin 5 → E} {x : E} (hx : x ∈ powerCellW W p 0) (j : Fin 4) :
    cW W j ≤ aco p x j ∧ ‖x - p 0‖ ^ 2 - 2 * ⟪x - p 0, ev p j⟫_ℝ + ‖ev p j‖ ^ 2 ≤ 1 := by
  have hx' : ∀ i, dist x (p 0) ^ 2 - W 0 ≤ dist x (p i) ^ 2 - W i ∧ dist x (p i) ≤ 1 := hx
  obtain ⟨h1, h2⟩ := hx' j.succ
  constructor
  · unfold aco cW
    linarith
  · have h : x - p j.succ = (x - p 0) - ev p j := by simp only [ev]; abel
    have h3 : dist x (p j.succ) ^ 2 ≤ 1 := pow_le_one₀ dist_nonneg h2
    rw [dist_eq_norm, h, norm_sub_sq_real] at h3
    linarith

theorem mem_wcell0_self {W : Fin 5 → ℝ} {p : Fin 5 → E} {x : E} (hx : x ∈ powerCellW W p 0) :
    ‖x - p 0‖ ^ 2 ≤ 1 := by
  have hx' : ∀ i, dist x (p 0) ^ 2 - W 0 ≤ dist x (p i) ^ 2 - W i ∧ dist x (p i) ≤ 1 := hx
  have h2 := (hx' 0).2
  rw [dist_eq_norm] at h2
  exact pow_le_one₀ (norm_nonneg _) h2

/-- **Lemma D for power cells with weights W** (weak duality). -/
theorem lemmaDW (W : Fin 5 → ℝ) (p : Fin 5 → E) (x : E) (hx : x ∈ powerCellW W p 0) (d ν θ : Fin 4 → ℝ) (t : ℝ)
    (hv : ValidP ν θ t) : ∑ j, d j * aco p x j ≤ GbP (Gm p) (cW W) d ν θ t := by
  obtain ⟨hν, hθ, ht, hΘ⟩ := hv
  have hc := fun j => mem_wcell0 hx j
  have h0 := mem_wcell0_self hx
  have s1 : ∑ j, d j * aco p x j ≤ ∑ j, (d j * aco p x j + ν j * (aco p x j - cW W j)
      + θ j * (1 - (‖x - p 0‖ ^ 2 - 2 * ⟪x - p 0, ev p j⟫_ℝ + ‖ev p j‖ ^ 2))) + t * (1 - ‖x - p 0‖ ^ 2) := by
    have hs : ∑ j, d j * aco p x j ≤ ∑ j, (d j * aco p x j + ν j * (aco p x j - cW W j)
        + θ j * (1 - (‖x - p 0‖ ^ 2 - 2 * ⟪x - p 0, ev p j⟫_ℝ + ‖ev p j‖ ^ 2))) := by
      apply Finset.sum_le_sum
      intro j _
      have h1 := mul_nonneg (hν j) (sub_nonneg.mpr (hc j).1)
      have h2 := mul_nonneg (hθ j) (sub_nonneg.mpr (hc j).2)
      linarith
    have ht' := mul_nonneg ht (sub_nonneg.mpr h0)
    linarith
  have s2 : ∑ j, (d j * aco p x j + ν j * (aco p x j - cW W j)
      + θ j * (1 - (‖x - p 0‖ ^ 2 - 2 * ⟪x - p 0, ev p j⟫_ℝ + ‖ev p j‖ ^ 2))) + t * (1 - ‖x - p 0‖ ^ 2)
      = (∑ j, (d j + ν j - 2 * θ j) * ‖ev p j‖ ^ 2) / 2
        - ⟪x - p 0, ∑ j, (d j + ν j - 2 * θ j) • ev p j⟫_ℝ - (∑ j, ν j * cW W j) + ((∑ j, θ j) + t)
        - ((∑ j, θ j) + t) * ‖x - p 0‖ ^ 2 := by
    simp only [aco_eq, inner_sum, real_inner_smul_right]
    simp only [Fin.sum_univ_four]
    ring
  have s3 : -⟪x - p 0, ∑ j, (d j + ν j - 2 * θ j) • ev p j⟫_ℝ - ((∑ j, θ j) + t) * ‖x - p 0‖ ^ 2
      ≤ ‖∑ j, (d j + ν j - 2 * θ j) • ev p j‖ ^ 2 / (4 * ((∑ j, θ j) + t)) := by
    have h := norm_add_sq_real ((2 * ((∑ j, θ j) + t)) • (x - p 0)) (∑ j, (d j + ν j - 2 * θ j) • ev p j)
    rw [norm_smul, real_inner_smul_left, Real.norm_eq_abs, abs_of_pos (by linarith)] at h
    have h0 : 0 ≤ ‖(2 * ((∑ j, θ j) + t)) • (x - p 0) + ∑ j, (d j + ν j - 2 * θ j) • ev p j‖ ^ 2 :=
      sq_nonneg _
    rw [le_div_iff₀ (by linarith)]
    nlinarith
  have s4 : ‖∑ j, (d j + ν j - 2 * θ j) • ev p j‖ ^ 2 = qf (Gm p) (fun j => d j + ν j - 2 * θ j)
      (fun j => d j + ν j - 2 * θ j) := norm_comb_sq p _
  have s5 : ∑ j, (d j + ν j - 2 * θ j) * ‖ev p j‖ ^ 2 = ∑ j, (d j + ν j - 2 * θ j) * Gm p j j :=
    Finset.sum_congr rfl fun j _ => by rw [Gm, real_inner_self_eq_norm_sq]
  unfold GbP
  rw [← s4, ← s5]
  linarith

theorem Gm_symm' (p : Fin 5 → E) (j k : Fin 4) : Gm p j k = Gm p k j := by
  unfold Gm; exact real_inner_comm _ _

theorem Gm_psd (p : Fin 5 → E) (g : Fin 4 → ℝ) : 0 ≤ qf (Gm p) g g := by
  rw [← norm_comb_sq]; exact sq_nonneg _

/-- **Cell 0, one Gram matrix.** If every direction is good for (Gm p, cW W), two points of the cell are at
distance < 1. -/
theorem wcell0_dist_lt (W : Fin 5 → ℝ) (p : Fin 5 → E) (hli : LinearIndependent ℝ (ev p))
    (hdir : ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGoodE (Gm p) (cW W) d)
    (x y : E) (hx : x ∈ powerCellW W p 0) (hy : y ∈ powerCellW W p 0) : dist x y < 1 := by
  obtain ⟨d, hdxy⟩ := coords p hli (y - x)
  by_cases hxy : x = y
  · rw [hxy, dist_self]; norm_num
  have hd0 : d ≠ 0 := by
    rintro rfl
    apply hxy
    simp only [Pi.zero_apply, zero_smul, Finset.sum_const_zero] at hdxy
    exact (sub_eq_zero.mp hdxy.symm).symm
  obtain ⟨ν₁, θ₁, ν₂, θ₂, t₁, t₂, hv1, hv2, c, hc1, hc2⟩ := hdir d hd0
  have hDx := lemmaDW W p x hx d ν₁ θ₁ t₁ hv1
  have hDy := lemmaDW W p y hy (fun j => -d j) ν₂ θ₂ t₂ hv2
  have hid := dist_identity p x y d hdxy
  have h1 : dist x y ^ 2 < qf (Gm p) c d := by rw [hid]; linarith
  have hcs := cs_lite (Gm p) (Gm_symm' p) (Gm_psd p) c d hc1
  have hn : qf (Gm p) d d = dist x y ^ 2 := by
    rw [← norm_comb_sq, hdxy, dist_comm, dist_eq_norm]
  have hδ := dist_nonneg (x := x) (y := y)
  have hM : 0 < qf (Gm p) c d := lt_of_le_of_lt (sq_nonneg _) h1
  have h2 : qf (Gm p) c d ≤ dist x y := by
    rw [hn] at hcs
    exact (pow_le_pow_iff_left₀ hM.le hδ two_ne_zero).mp hcs
  nlinarith

theorem wcell_isCompact (W : Fin 5 → ℝ) (p : Fin 5 → E) (i : Fin 5) : IsCompact (powerCellW W p i) := by
  apply Metric.isCompact_of_isClosed_isBounded
  · have : powerCellW W p i = ⋂ j, ({x | dist x (p i) ^ 2 - W i ≤ dist x (p j) ^ 2 - W j} ∩
        {x | dist x (p j) ≤ 1}) := by
      ext x
      simp only [powerCellW, Set.mem_ofPred_eq, Set.mem_iInter, Set.mem_inter_iff]
    rw [this]
    exact isClosed_iInter fun j =>
      (isClosed_le (by fun_prop) (by fun_prop)).inter (isClosed_le (by fun_prop) (by fun_prop))
  · exact Metric.isBounded_closedBall.subset fun x hx => Metric.mem_closedBall.mpr (hx i).2

/-- **The cell of p 0 has diameter < 1.** -/
theorem wcell0_diam_lt (W : Fin 5 → ℝ) (p : Fin 5 → E) (hli : LinearIndependent ℝ (ev p))
    (hdir : ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGoodE (Gm p) (cW W) d) : Metric.diam (powerCellW W p 0) < 1 :=
  diam_lt_one_of _ (wcell_isCompact W p 0) fun x hx y hy => wcell0_dist_lt W p hli hdir x y hx hy

/-- Relabelling: the cell of p i is contained in the cell of p ∘ σ at 0 when σ 0 = i. -/
theorem wcell_sub_perm (W : Fin 5 → ℝ) (p : Fin 5 → E) (σ : Fin 5 → Fin 5) (i : Fin 5) (hσ : σ 0 = i) :
    powerCellW W p i ⊆ powerCellW (fun a => W (σ a)) (fun a => p (σ a)) 0 := by
  intro x hx j
  simp only [hσ]
  exact hx (σ j)

/-! ## Directions: homogeneity and symmetry of DirGoodE -/

theorem GbP_smul' (M : Fin 4 → Fin 4 → ℝ) (c d ν θ : Fin 4 → ℝ) (t s : ℝ) (hs : 0 < s)
    (hΘ : 0 < (∑ j, θ j) + t) :
    GbP M c (fun j => s * d j) (fun j => s * ν j) (fun j => s * θ j) (s * t) = s * GbP M c d ν θ t :=
  GbP_smul M c d ν θ t s hs hΘ

theorem dirGoodE_smul (E' : Fin 4 → Fin 4 → ℝ) (c d : Fin 4 → ℝ) (s : ℝ) (hs : 0 < s) (h : DirGoodE E' c d) :
    DirGoodE E' c (fun j => s * d j) := by
  obtain ⟨ν₁, θ₁, ν₂, θ₂, t₁, t₂, hv1, hv2, c', hc1, hc2⟩ := h
  exact ⟨fun j => s * ν₁ j, fun j => s * θ₁ j, fun j => s * ν₂ j, fun j => s * θ₂ j, s * t₁, s * t₂,
    validP_smul ν₁ θ₁ t₁ s hs hv1, validP_smul ν₂ θ₂ t₂ s hs hv2, c', hc1,
    ineqP_smul E' c d ν₁ θ₁ ν₂ θ₂ c' t₁ t₂ s hs hv1.2.2.2 hv2.2.2.2 hc2⟩

theorem dirGoodE_neg (E' : Fin 4 → Fin 4 → ℝ) (hE : ∀ j k, E' j k = E' k j) (c d : Fin 4 → ℝ)
    (h : DirGoodE E' c (fun j => -d j)) : DirGoodE E' c d := by
  obtain ⟨ν₁, θ₁, ν₂, θ₂, t₁, t₂, hv1, hv2, c', hc1, hc2⟩ := h
  refine ⟨ν₂, θ₂, ν₁, θ₁, t₂, t₁, hv2, hv1, fun j => -c' j, ?_, ?_⟩
  · have : qf E' (fun j => -c' j) (fun j => -c' j) = qf E' c' c' := by
      simp only [qf, Fin.sum_univ_four]; ring
    rw [this]; exact hc1
  · have e1 : (fun j => -(fun j => -d j) j) = d := by funext j; simp
    rw [e1] at hc2
    have e2 : qf E' (fun j => -c' j) d = qf E' c' (fun j => -d j) := by
      simp only [qf, Fin.sum_univ_four]; ring
    rw [e2]
    linarith

end DRT
end P7Red

#print axioms P7Red.DRT.wcell0_diam_lt

