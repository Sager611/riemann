import L7T4

/-! # T4h': the four-contact cap rule with the contact 3-space at height h (agent lean7)

crux's T4h (Borsuk/agents/crux/T4h_note.md) without "o' ∈ conv" and "r ≥ 3/8" (p7cert's T4h', R5_reduction.md):
four contacts p_a with |p_a - o|² = r, ⟨p_a - o, n⟩ = h (‖n‖ = 1), pairwise ≤ 1, total defect Σ s ≤ D, h ∈ [h₀, h₁]
⇒ the deep cap {⟨x - o, n⟩ ≤ C} and the four Voronoi cylinders (C ≤ ⟨x - o, n⟩ ≤ 1/2) of the outer body have
diameter < 1. Reduction to a direction certificate, reusing lean6's T4Red (T4Cell_0369.lean) verbatim:
* Lemma D4h (weak duality around o' = o + h n): the bound Gbh = lean6's Gb with ρ = r - h² and ζ ↦ ζ - 2hθ₀, + hζ;
* circumradius convexity: 4ρ = φ(2γ, Gram) with φ(γ, M) = 2Σγ_j M_jj - γᵀMγ affine in M and φ(·, E_v) ≤ 4 r_v
  (r_v = rvert = exact circumradius² of the vertex tetrahedra), so ρ ≤ Σ_v β_v r_v;
* Gbh is affine in (Gram, ρ), increasing in ρ (coefficient θ₀²/Θ), convex in h: the certificate checks h₀ and h₁. -/

open scoped InnerProductSpace

namespace T4H
open T4Red T4Red.L6

/-- The T4h' statement: total defect ≤ D and height h ∈ [h₀, h₁]. -/
def T4hCell (D h₀ h₁ C : ℝ) : Prop := ∀ (p : Fin 4 → E) (o n : E) (r h : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → ‖n‖ = 1 → (∀ a, ⟪p a - o, n⟫_ℝ = h) →
  h₀ ≤ h → h ≤ h₁ → ∑ k, sv p k ≤ D →
  Metric.diam (capBody p o n r C) < 1 ∧ ∀ i, Metric.diam (cylBody p o n r C i) < 1

/-- Lemma D4h bound (crux's T4h bound in lean6's coordinate-free form). -/
noncomputable def Gbh (M : Fin 3 → Fin 3 → ℝ) (ρ h zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
    (ν : Fin 3 → ℝ) (μt μb : ℝ) : ℝ :=
  (qf3 M (wv d ν θ) (wv d ν θ) + 2 * th' θ * ∑ j, wv d ν θ j * M j j + 4 * th' θ ^ 2 * ρ
      + (dz - μt + μb - 2 * h * θ 0) ^ 2) / (4 * ∑ k, θ k)
    + h * (dz - μt + μb) + θ 0 * ρ + th' θ * (1 - ρ) + μt * zt - μb * zb

/-- A good direction: shared multipliers for ±(d, d_z), unit vectors c_v, the vertex inequality at both h₀ and h₁. -/
def DirGood4h (D h₀ h₁ C : ℝ) (cyl : Bool) (d : Fin 3 → ℝ) (dz : ℝ) : Prop :=
  ∃ (θ₁ : Fin 5 → ℝ) (ν₁ : Fin 3 → ℝ) (μt₁ μb₁ : ℝ) (θ₂ : Fin 5 → ℝ) (ν₂ : Fin 3 → ℝ) (μt₂ μb₂ : ℝ),
    Valid cyl d dz θ₁ ν₁ μt₁ μb₁ ∧ Valid cyl (fun j => -d j) (-dz) θ₂ ν₂ μt₂ μb₂ ∧
    ∃ (c : Fin 7 → Fin 3 → ℝ) (cz : Fin 7 → ℝ), ∀ v,
      qf3 (vert3 D v) (c v) (c v) + cz v ^ 2 ≤ 1 ∧
      (Gbh (vert3 D v) (rvert D v) h₀ (zT cyl C) (zB cyl C) d dz θ₁ ν₁ μt₁ μb₁
        + Gbh (vert3 D v) (rvert D v) h₀ (zT cyl C) (zB cyl C) (fun j => -d j) (-dz) θ₂ ν₂ μt₂ μb₂
        < qf3 (vert3 D v) (c v) d + cz v * dz) ∧
      (Gbh (vert3 D v) (rvert D v) h₁ (zT cyl C) (zB cyl C) d dz θ₁ ν₁ μt₁ μb₁
        + Gbh (vert3 D v) (rvert D v) h₁ (zT cyl C) (zB cyl C) (fun j => -d j) (-dz) θ₂ ν₂ μt₂ μb₂
        < qf3 (vert3 D v) (c v) d + cz v * dz)

namespace L7

/-! ## 1. The shifted centre o' = o + h n -/

theorem shift_facts (p : Fin 4 → E) (o n : E) (r h : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hn : ‖n‖ = 1) (hpn : ∀ a, ⟪p a - o, n⟫_ℝ = h) :
    (∀ a, ⟪p a - (o + h • n), n⟫_ℝ = 0) ∧ (∀ a, ‖p a - (o + h • n)‖ ^ 2 = r - h ^ 2) := by
  have hnn1 : ⟪n, n⟫_ℝ = 1 := by rw [real_inner_self_eq_norm_sq, hn, one_pow]
  have e : ∀ a, p a - (o + h • n) = (p a - o) - h • n := fun a => by abel
  refine ⟨fun a => ?_, fun a => ?_⟩
  · rw [e a, inner_sub_left, hpn a, real_inner_smul_left, hnn1]; ring
  · rw [e a, norm_sub_sq_real, ← dist_eq_norm, hr a, real_inner_smul_right, hpn a, norm_smul,
      Real.norm_eq_abs, mul_pow, sq_abs, hn]
    ring

/-! ## 2. Lemma D4h -/

/-- **Lemma D4h.** For x in the body and valid multipliers: ⟨d, a(x)⟩ + d_z z(x) ≤ Gbh(Gram; r - h², h). -/
theorem lemmaD4h (p : Fin 4 → E) (o n x : E) (r h zt zb : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hn : ‖n‖ = 1) (hpn : ∀ a, ⟪p a - o, n⟫_ℝ = h)
    (hxo : dist x o ^ 2 ≤ r) (hxp : ∀ a, dist x (p a) ≤ 1)
    (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ) (ν : Fin 3 → ℝ) (μt μb : ℝ) (hθ : ∀ k, 0 ≤ θ k)
    (hν : ∀ j, 0 ≤ ν j * aco p o x j) (ht : 0 ≤ μt * (zt - ⟪x - o, n⟫_ℝ))
    (hb : 0 ≤ μb * (⟪x - o, n⟫_ℝ - zb))
    (hΘ : 0 < ∑ k, θ k ∨ ((∀ j, wv d ν θ j = 0) ∧ dz - μt + μb = 0)) :
    ∑ j, d j * aco p o x j + dz * ⟪x - o, n⟫_ℝ ≤ Gbh (Gm p) (r - h ^ 2) h zt zb d dz θ ν μt μb := by
  obtain ⟨hPn, hPr⟩ := shift_facts p o n r h hr hn hpn
  set o' : E := o + h • n with ho'
  set ρ : ℝ := r - h ^ 2 with hρ
  have hnn1 : ⟪n, n⟫_ℝ = 1 := by rw [real_inner_self_eq_norm_sq, hn, one_pow]
  have hnP : ∀ a, ⟪n, p a - o'⟫_ℝ = 0 := fun a => by rw [real_inner_comm]; exact hPn a
  have hxo_e : x - o = (x - o') + h • n := by rw [ho']; abel
  have hXo : ‖x - o‖ ^ 2 = ‖x - o'‖ ^ 2 + 2 * h * ⟪x - o', n⟫_ℝ + h ^ 2 := by
    rw [hxo_e, norm_add_sq_real, real_inner_smul_right, norm_smul, Real.norm_eq_abs, mul_pow, sq_abs, hn]
    ring
  have hXn : ⟪x - o, n⟫_ℝ = ⟪x - o', n⟫_ℝ + h := by
    rw [hxo_e, inner_add_left, real_inner_smul_left, hnn1]; ring
  have hexp : ∀ a, ‖x - p a‖ ^ 2 = ‖x - o'‖ ^ 2 - 2 * ⟪x - o', p a - o'⟫_ℝ + ρ := fun a => by
    have e : x - p a = (x - o') - (p a - o') := by abel
    rw [e, norm_sub_sq_real, hPr a]
  have hXr : ‖x - o‖ ^ 2 ≤ r := by rw [← dist_eq_norm]; exact hxo
  have hXP : ∀ a, ‖x - p a‖ ^ 2 ≤ 1 := fun a => by
    rw [← dist_eq_norm]; exact pow_le_one₀ dist_nonneg (hxp a)
  have hev : ∀ j, ev p j = (p j.succ - o') - (p 0 - o') := fun j => by simp only [ev]; abel
  have haco : ∀ j, aco p o x j = ⟪x - o', p 0 - o'⟫_ℝ - ⟪x - o', p j.succ - o'⟫_ℝ := fun j => by
    unfold aco
    have e1 : p 0 - p j.succ = (p 0 - o') - (p j.succ - o') := by abel
    have hz : ⟪n, (p 0 - o') - (p j.succ - o')⟫_ℝ = 0 := by
      rw [inner_sub_right n (p 0 - o') (p j.succ - o'), hnP, hnP, sub_self]
    rw [hxo_e, e1, inner_add_left, real_inner_smul_left, hz, mul_zero, add_zero,
      inner_sub_right (x - o') (p 0 - o') (p j.succ - o')]
  have hevP : ∀ j, ⟪ev p j, p 0 - o'⟫_ℝ = -(Gm p j j) / 2 := fun j => by
    have h1 : Gm p j j = ‖p j.succ - o'‖ ^ 2 - 2 * ⟪p j.succ - o', p 0 - o'⟫_ℝ + ‖p 0 - o'‖ ^ 2 := by
      rw [Gm, real_inner_self_eq_norm_sq, hev, norm_sub_sq_real]
    have h2 : ⟪ev p j, p 0 - o'⟫_ℝ = ⟪p j.succ - o', p 0 - o'⟫_ℝ - ‖p 0 - o'‖ ^ 2 := by
      rw [hev, inner_sub_left, real_inner_self_eq_norm_sq]
    rw [hPr, hPr] at h1
    rw [h2, hPr]
    linarith
  have hevn : ∀ j, ⟪ev p j, n⟫_ℝ = 0 := fun j => by rw [hev, inner_sub_left, hPn, hPn, sub_zero]
  have hevx : ∀ j, ⟪x - o', ev p j⟫_ℝ = ⟪x - o', p j.succ - o'⟫_ℝ - ⟪x - o', p 0 - o'⟫_ℝ := fun j => by
    rw [hev, inner_sub_right]
  have hθ0 : 0 ≤ ∑ k, θ k := Finset.sum_nonneg fun k _ => hθ k
  set ζ : ℝ := dz - μt + μb with hζ
  set U : E := -(∑ j, wv d ν θ j • ev p j) + (2 * th' θ) • (p 0 - o') + (ζ - 2 * h * θ 0) • n with hU
  have hXU : ⟪x - o', U⟫_ℝ = -(∑ j, wv d ν θ j * (⟪x - o', p j.succ - o'⟫_ℝ - ⟪x - o', p 0 - o'⟫_ℝ))
      + 2 * th' θ * ⟪x - o', p 0 - o'⟫_ℝ + (ζ - 2 * h * θ 0) * ⟪x - o', n⟫_ℝ := by
    simp only [hU, inner_add_right, inner_neg_right, inner_sum, real_inner_smul_right, hevx]
  have hkey : ∑ j, d j * aco p o x j + dz * ⟪x - o, n⟫_ℝ
      + (∑ j, ν j * aco p o x j + θ 0 * (r - ‖x - o‖ ^ 2) + θ 1 * (1 - ‖x - p 0‖ ^ 2)
        + θ 2 * (1 - ‖x - p 1‖ ^ 2) + θ 3 * (1 - ‖x - p 2‖ ^ 2) + θ 4 * (1 - ‖x - p 3‖ ^ 2)
        + μt * (zt - ⟪x - o, n⟫_ℝ) + μb * (⟪x - o, n⟫_ℝ - zb))
      = -(∑ k, θ k) * ‖x - o'‖ ^ 2 + ⟪x - o', U⟫_ℝ
        + (h * ζ + θ 0 * ρ + th' θ * (1 - ρ) + μt * zt - μb * zb) := by
    rw [hXU, hexp 0, hexp 1, hexp 2, hexp 3, hXo, hXn, hρ, hζ]
    simp only [haco, Fin.sum_univ_three, Fin.sum_univ_five, wv, th', ss0, ss1, ss2, s30, s31, s32, t41, t42,
      t43]
    ring
  have hnn : 0 ≤ ∑ j, ν j * aco p o x j + θ 0 * (r - ‖x - o‖ ^ 2) + θ 1 * (1 - ‖x - p 0‖ ^ 2)
        + θ 2 * (1 - ‖x - p 1‖ ^ 2) + θ 3 * (1 - ‖x - p 2‖ ^ 2) + θ 4 * (1 - ‖x - p 3‖ ^ 2)
        + μt * (zt - ⟪x - o, n⟫_ℝ) + μb * (⟪x - o, n⟫_ℝ - zb) := by
    have h1 : 0 ≤ ∑ j, ν j * aco p o x j := Finset.sum_nonneg fun j _ => hν j
    have h2 := mul_nonneg (hθ 0) (sub_nonneg.mpr hXr)
    have h3 := mul_nonneg (hθ 1) (sub_nonneg.mpr (hXP 0))
    have h4 := mul_nonneg (hθ 2) (sub_nonneg.mpr (hXP 1))
    have h5 := mul_nonneg (hθ 3) (sub_nonneg.mpr (hXP 2))
    have h6 := mul_nonneg (hθ 4) (sub_nonneg.mpr (hXP 3))
    linarith
  have hsq : -(∑ k, θ k) * ‖x - o'‖ ^ 2 + ⟪x - o', U⟫_ℝ ≤ ‖U‖ ^ 2 / (4 * ∑ k, θ k) := by
    by_cases hpos : 0 < ∑ k, θ k
    · have h := norm_sub_sq_real ((2 * ∑ k, θ k) • (x - o')) U
      rw [norm_smul, real_inner_smul_left, Real.norm_eq_abs, abs_of_pos (by linarith)] at h
      have h0 : 0 ≤ ‖(2 * ∑ k, θ k) • (x - o') - U‖ ^ 2 := sq_nonneg _
      rw [le_div_iff₀ (by linarith)]
      nlinarith
    · have hz : ∑ k, θ k = 0 := le_antisymm (not_lt.mp hpos) hθ0
      have hθz : ∀ k, θ k = 0 := fun k =>
        (Finset.sum_eq_zero_iff_of_nonneg (fun k _ => hθ k)).mp hz k (Finset.mem_univ k)
      obtain ⟨hw0, hζ0⟩ := hΘ.resolve_left hpos
      have hU0 : U = 0 := by
        rw [hU]
        simp [hw0, hζ0, th', hθz]
      rw [hU0, hz]
      simp
  have hA : ⟪∑ j, wv d ν θ j • ev p j, p 0 - o'⟫_ℝ = -(∑ j, wv d ν θ j * Gm p j j) / 2 := by
    rw [sum_inner]
    simp only [real_inner_smul_left, hevP, Fin.sum_univ_three]
    ring
  have hAn : ⟪∑ j, wv d ν θ j • ev p j, n⟫_ℝ = 0 := by
    rw [sum_inner]
    simp only [real_inner_smul_left, hevn, mul_zero, Finset.sum_const_zero]
  have n1 : ‖-(∑ j, wv d ν θ j • ev p j)‖ ^ 2 = qf3 (Gm p) (wv d ν θ) (wv d ν θ) := by
    rw [norm_neg, norm_comb_sq]
  have n2 : ‖(2 * th' θ) • (p 0 - o')‖ ^ 2 = 4 * th' θ ^ 2 * ρ := by
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, hPr 0]; ring
  have n3 : ‖(ζ - 2 * h * θ 0) • n‖ ^ 2 = (ζ - 2 * h * θ 0) ^ 2 := by
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, hn, one_pow, mul_one]
  have i1 : ⟪-(∑ j, wv d ν θ j • ev p j), (2 * th' θ) • (p 0 - o')⟫_ℝ
      = th' θ * ∑ j, wv d ν θ j * Gm p j j := by
    rw [inner_neg_left, real_inner_smul_right, hA]; ring
  have i2 : ⟪-(∑ j, wv d ν θ j • ev p j), (ζ - 2 * h * θ 0) • n⟫_ℝ = 0 := by
    rw [inner_neg_left, real_inner_smul_right, hAn]; ring
  have i3 : ⟪(2 * th' θ) • (p 0 - o'), (ζ - 2 * h * θ 0) • n⟫_ℝ = 0 := by
    rw [real_inner_smul_left, real_inner_smul_right, hPn 0]; ring
  have hU2 : ‖U‖ ^ 2 = qf3 (Gm p) (wv d ν θ) (wv d ν θ) + 2 * th' θ * ∑ j, wv d ν θ j * Gm p j j
      + 4 * th' θ ^ 2 * ρ + (ζ - 2 * h * θ 0) ^ 2 := by
    rw [hU, norm_add3, n1, n2, n3, i1, i2, i3]
    ring
  have hGb : Gbh (Gm p) ρ h zt zb d dz θ ν μt μb = ‖U‖ ^ 2 / (4 * ∑ k, θ k)
      + (h * ζ + θ 0 * ρ + th' θ * (1 - ρ) + μt * zt - μb * zb) := by
    rw [hU2]; unfold Gbh; rw [hζ]; ring
  linarith [hkey, hnn, hsq, hGb]

end L7
end T4H


namespace T4H
open T4Red T4Red.L6

namespace L7

/-! ## 3. Circumradius convexity: r - h² ≤ Σ_v β_v r_v -/

/-- φ(γ, M) = 2 Σ γ_j M_jj - γᵀ M γ (linear in M). -/
noncomputable def phi3 (M : Fin 3 → Fin 3 → ℝ) (γ : Fin 3 → ℝ) : ℝ := 2 * ∑ j, γ j * M j j - qf3 M γ γ

theorem phi3_sum (β : Fin 7 → ℝ) (Ev : Fin 7 → Fin 3 → Fin 3 → ℝ) (γ : Fin 3 → ℝ) :
    phi3 (fun j l => ∑ v, β v * Ev v j l) γ = ∑ v, β v * phi3 (Ev v) γ := by
  unfold phi3
  rw [qf3_sum]
  simp only [Fin.sum_univ_three, Finset.mul_sum, Finset.sum_mul, ← Finset.sum_sub_distrib,
    ← Finset.sum_add_distrib, mul_sub]
  refine Finset.sum_congr rfl fun v _ => ?_
  ring

/-- If M g = diag M and gᵀ diag M = 4R (g = M⁻¹ε, R = circumradius²), then φ(γ, M) ≤ 4R for PSD M. -/
theorem phi3_le_of (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ j k, M j k = M k j) (hpsd : ∀ x, 0 ≤ qf3 M x x)
    (g : Fin 3 → ℝ) (R : ℝ) (hMg : ∀ j, ∑ l, M j l * g l = M j j) (hgR : ∑ j, g j * M j j = 4 * R)
    (γ : Fin 3 → ℝ) : phi3 M γ ≤ 4 * R := by
  have h := hpsd (fun j => γ j - g j)
  have e0 := hMg 0
  have e1 := hMg 1
  have e2 := hMg 2
  simp only [Fin.sum_univ_three] at e0 e1 e2 hgR
  have f0 : M 0 0 * g 0 + M 1 0 * g 1 + M 2 0 * g 2 = M 0 0 := by rw [hM 1 0, hM 2 0]; linarith
  have f1 : M 0 1 * g 0 + M 1 1 * g 1 + M 2 1 * g 2 = M 1 1 := by rw [← hM 1 0, hM 2 1]; linarith
  have f2 : M 0 2 * g 0 + M 1 2 * g 1 + M 2 2 * g 2 = M 2 2 := by rw [← hM 2 0, ← hM 2 1]; linarith
  have key : 4 * R - phi3 M γ = qf3 M (fun j => γ j - g j) (fun j => γ j - g j) := by
    unfold phi3
    simp only [qf3, Fin.sum_univ_three]
    linear_combination (γ 0 - g 0) * e0 + (γ 1 - g 1) * e1 + (γ 2 - g 2) * e2 + γ 0 * f0 + γ 1 * f1
      + γ 2 * f2 - hgR
  linarith

theorem two_add_pos (D : ℝ) (h0 : 0 ≤ D) : (0:ℝ) < 2 + D := by linarith

/-- **Vertex lemma**: φ(γ, E_v) ≤ 4 r_v (r_v = rvert = circumradius² of the vertex tetrahedron). -/
theorem phi3_vert (D : ℝ) (h0 : 0 ≤ D) (h1 : D ≤ 1) (v : Fin 7) (γ : Fin 3 → ℝ) :
    phi3 (vert3 D v) γ ≤ 4 * rvert D v := by
  have hp : (2 + D) ≠ 0 := (two_add_pos D h0).ne'
  refine Fin.cases ?_ (fun k => ?_) v
  · refine phi3_le_of _ (vert3_symm D 0) (vert3_psd D h0 h1 0) (fun _ => 1/2) (3/8) (fun j => ?_) ?_ γ
      |>.trans (le_of_eq (by simp [rvert]))
    · fin_cases j <;> simp [vert3, gram3, Fin.sum_univ_three] <;> norm_num
    · simp [vert3, gram3, Fin.sum_univ_three]; norm_num
  · have hr : rvert D k.succ = (3 + D) / (4 * (2 + D)) := by simp [rvert, Fin.succ_ne_zero]
    have hv : vert3 D k.succ = gram3 (fun a b => if (a = pa6 k ∧ b = pb6 k) ∨ (a = pb6 k ∧ b = pa6 k)
        then 1 - D else 1) := by
      have hq : qv4 D k.succ = fun a b => if (a = pa6 k ∧ b = pb6 k) ∨ (a = pb6 k ∧ b = pa6 k)
          then 1 - D else 1 := by
        funext a b; exact qv4_succ D k a b
      show gram3 (qv4 D k.succ) = _
      rw [hq]
    rw [hr]
    refine phi3_le_of _ (vert3_symm D k.succ) (vert3_psd D h0 h1 k.succ)
      (fun j => if j.succ = pa6 k ∨ j.succ = pb6 k then 1 / (2 + D) else (1 + D) / (2 + D)) _
      (fun j => ?_) ?_ γ
    · rw [hv]
      fin_cases k <;> fin_cases j <;> simp [gram3, pa6, pb6, Fin.sum_univ_three] <;> field_simp <;> ring
    · rw [hv]
      fin_cases k <;> simp [gram3, pa6, pb6, Fin.sum_univ_three] <;> field_simp <;> ring

/-- Uniform positive definiteness of the configuration Gram matrix (as in lean6's cell_dist_lt). -/
theorem Gm_pd (p : Fin 4 → E) (D : ℝ) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hD0 : 0 < D) (hD1 : D < 1)
    (hT : ∑ k, sv p k ≤ D) (g : Fin 3 → ℝ) : (1 - D) / 2 * ∑ j, g j ^ 2 ≤ qf3 (Gm p) g g := by
  have hβ1 : ∑ v, bary p D v = 1 := bary_sum p D
  have hβ0 : ∀ v, 0 ≤ bary p D v := bary_nonneg p D hd hD0 hT
  have hG : Gm p = fun j l => ∑ v, bary p D v * vert3 D v j l := by
    funext j l; exact Gm_decomp p D hD0.ne' j l
  rw [hG, qf3_sum]
  calc (1 - D) / 2 * ∑ j, g j ^ 2 = ∑ v, bary p D v * ((1 - D) / 2 * ∑ j, g j ^ 2) := by
        rw [← Finset.sum_mul, hβ1, one_mul]
    _ ≤ ∑ v, bary p D v * qf3 (vert3 D v) g g :=
        Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (vert3_pd D hD0.le hD1.le v g) (hβ0 v)

/-- **Circumradius bound.** r - h² ≤ Σ_v β_v r_v. -/
theorem rho_le_bary (p : Fin 4 → E) (o n : E) (r h D : ℝ) (hr : ∀ a, dist (p a) o ^ 2 = r)
    (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hn : ‖n‖ = 1) (hpn : ∀ a, ⟪p a - o, n⟫_ℝ = h)
    (hD0 : 0 < D) (hD1 : D < 1) (hT : ∑ k, sv p k ≤ D) :
    r - h ^ 2 ≤ ∑ v, bary p D v * rvert D v := by
  obtain ⟨hPn, hPr⟩ := shift_facts p o n r h hr hn hpn
  set o' : E := o + h • n with ho'
  have hev : ∀ j, ev p j = (p j.succ - o') - (p 0 - o') := fun j => by simp only [ev]; abel
  have hevn : ∀ j, ⟪ev p j, n⟫_ℝ = 0 := fun j => by rw [hev, inner_sub_left, hPn, hPn, sub_zero]
  have hevP : ∀ j, ⟪ev p j, p 0 - o'⟫_ℝ = -(Gm p j j) / 2 := fun j => by
    have h1 : Gm p j j = ‖p j.succ - o'‖ ^ 2 - 2 * ⟪p j.succ - o', p 0 - o'⟫_ℝ + ‖p 0 - o'‖ ^ 2 := by
      rw [Gm, real_inner_self_eq_norm_sq, hev, norm_sub_sq_real]
    have h2 : ⟪ev p j, p 0 - o'⟫_ℝ = ⟪p j.succ - o', p 0 - o'⟫_ℝ - ‖p 0 - o'‖ ^ 2 := by
      rw [hev, inner_sub_left, real_inner_self_eq_norm_sq]
    rw [hPr, hPr] at h1
    rw [h2, hPr]
    linarith
  obtain ⟨γ, gz, hγ⟩ := coords4 p n hn hevn ((1 - D) / 2) (by linarith)
    (Gm_pd p D hd hD0 hD1 hT) (o' - p 0)
  have hgz : gz = 0 := by
    have h1 := congrArg (fun z => ⟪z, n⟫_ℝ) hγ
    simp only [inner_add_left, sum_inner, real_inner_smul_left, hevn, mul_zero, Finset.sum_const_zero,
      zero_add, real_inner_self_eq_norm_sq, hn, one_pow, mul_one] at h1
    have h2 : ⟪o' - p 0, n⟫_ℝ = 0 := by
      have e : o' - p 0 = -(p 0 - o') := by abel
      rw [e, inner_neg_left, hPn 0, neg_zero]
    rw [h2] at h1
    exact h1
  rw [hgz, zero_smul, add_zero] at hγ
  -- ρ = γᵀ G γ
  have hρ : r - h ^ 2 = qf3 (Gm p) γ γ := by
    rw [← hPr 0, ← norm_comb_sq, hγ, norm_sub_rev]
  -- (G γ)_j = G_jj / 2
  have hGγ : ∀ j, ∑ l, Gm p j l * γ l = Gm p j j / 2 := fun j => by
    have h1 : ⟪ev p j, ∑ l, γ l • ev p l⟫_ℝ = ∑ l, Gm p j l * γ l := by
      rw [inner_sum]
      refine Finset.sum_congr rfl fun l _ => ?_
      rw [real_inner_smul_right, Gm]; ring
    have h2 : ⟪ev p j, ∑ l, γ l • ev p l⟫_ℝ = Gm p j j / 2 := by
      rw [hγ]
      have e : o' - p 0 = -(p 0 - o') := by abel
      rw [e, inner_neg_right, hevP]; ring
    rw [← h1, h2]
  have hφ : phi3 (Gm p) (fun j => 2 * γ j) = 4 * (r - h ^ 2) := by
    rw [hρ]
    unfold phi3
    rw [qf3_smul_smul]
    have hq : qf3 (Gm p) γ γ = ∑ j, γ j * (Gm p j j / 2) := by
      unfold qf3
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [← hGγ j, Finset.mul_sum]
      exact Finset.sum_congr rfl fun l _ => by ring
    rw [hq]
    simp only [Fin.sum_univ_three]
    ring
  have hβ1 : ∑ v, bary p D v = 1 := bary_sum p D
  have hβ0 : ∀ v, 0 ≤ bary p D v := bary_nonneg p D hd hD0 hT
  have hG : Gm p = fun j l => ∑ v, bary p D v * vert3 D v j l := by
    funext j l; exact Gm_decomp p D hD0.ne' j l
  have h4 : 4 * (r - h ^ 2) ≤ ∑ v, bary p D v * (4 * rvert D v) := by
    rw [← hφ, hG, phi3_sum]
    exact Finset.sum_le_sum fun v _ =>
      mul_le_mul_of_nonneg_left (phi3_vert D hD0.le hD1.le v _) (hβ0 v)
  have e : ∑ v, bary p D v * (4 * rvert D v) = 4 * ∑ v, bary p D v * rvert D v := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun v _ => by ring
  linarith

/-! ## 4. Gbh: affine in (Gram, ρ), monotone in ρ, convex in h, homogeneous -/

theorem Gbh_bary (β : Fin 7 → ℝ) (hβ : ∑ v, β v = 1) (M : Fin 7 → Fin 3 → Fin 3 → ℝ) (rv : Fin 7 → ℝ)
    (h zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ) (ν : Fin 3 → ℝ) (μt μb : ℝ) :
    Gbh (fun j l => ∑ v, β v * M v j l) (∑ v, β v * rv v) h zt zb d dz θ ν μt μb
      = ∑ v, β v * Gbh (M v) (rv v) h zt zb d dz θ ν μt μb := by
  unfold Gbh
  rw [qf3_sum]
  simp only [div_eq_mul_inv, Fin.sum_univ_seven, Fin.sum_univ_three] at hβ ⊢
  linear_combination (-((dz - μt + μb - 2 * h * θ 0) ^ 2 * (4 * ∑ k, θ k)⁻¹ + h * (dz - μt + μb) + th' θ
    + μt * zt - μb * zb)) * hβ

theorem Gbh_mono (M : Fin 3 → Fin 3 → ℝ) (ρ ρ' h zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
    (ν : Fin 3 → ℝ) (μt μb : ℝ) (hθ : ∀ k, 0 ≤ θ k) (hρ : ρ ≤ ρ') :
    Gbh M ρ h zt zb d dz θ ν μt μb ≤ Gbh M ρ' h zt zb d dz θ ν μt μb := by
  have hdiff : Gbh M ρ' h zt zb d dz θ ν μt μb - Gbh M ρ h zt zb d dz θ ν μt μb
      = (ρ' - ρ) * (4 * th' θ ^ 2 / (4 * ∑ k, θ k) + θ 0 - th' θ) := by
    unfold Gbh; ring
  have hsum : ∑ k, θ k = θ 0 + th' θ := by simp [Fin.sum_univ_five, th']; ring
  have hcoef : 0 ≤ 4 * th' θ ^ 2 / (4 * ∑ k, θ k) + θ 0 - th' θ := by
    rcases (Finset.sum_nonneg fun k _ => hθ k : 0 ≤ ∑ k, θ k).lt_or_eq with hpos | hz
    · rw [hsum] at hpos ⊢
      have hne : θ 0 + th' θ ≠ 0 := hpos.ne'
      have e : 4 * th' θ ^ 2 / (4 * (θ 0 + th' θ)) + θ 0 - th' θ = θ 0 ^ 2 / (θ 0 + th' θ) := by
        field_simp
        ring
      rw [e]
      exact div_nonneg (sq_nonneg _) hpos.le
    · have hθz : ∀ k, θ k = 0 := fun k =>
        (Finset.sum_eq_zero_iff_of_nonneg (fun k _ => hθ k)).mp hz.symm k (Finset.mem_univ k)
      simp [th', hθz]
  nlinarith [mul_nonneg (sub_nonneg.mpr hρ) hcoef]

/-- Convexity in h along the segment [h₀, h₁]. -/
theorem Gbh_convex (M : Fin 3 → Fin 3 → ℝ) (ρ h₀ h₁ t zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
    (ν : Fin 3 → ℝ) (μt μb : ℝ) (hθ : ∀ k, 0 ≤ θ k) (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    Gbh M ρ ((1 - t) * h₀ + t * h₁) zt zb d dz θ ν μt μb
      ≤ (1 - t) * Gbh M ρ h₀ zt zb d dz θ ν μt μb + t * Gbh M ρ h₁ zt zb d dz θ ν μt μb := by
  have hΘ : 0 ≤ ∑ k, θ k := Finset.sum_nonneg fun k _ => hθ k
  have e : (1 - t) * Gbh M ρ h₀ zt zb d dz θ ν μt μb + t * Gbh M ρ h₁ zt zb d dz θ ν μt μb
      - Gbh M ρ ((1 - t) * h₀ + t * h₁) zt zb d dz θ ν μt μb
      = (4 * θ 0 ^ 2 * (t * (1 - t)) * (h₁ - h₀) ^ 2) / (4 * ∑ k, θ k) := by
    unfold Gbh
    ring
  have hnn : 0 ≤ (4 * θ 0 ^ 2 * (t * (1 - t)) * (h₁ - h₀) ^ 2) / (4 * ∑ k, θ k) := by
    apply div_nonneg _ (by linarith)
    have : 0 ≤ t * (1 - t) := mul_nonneg ht0 (by linarith)
    positivity
  linarith

theorem Gbh_smul (M : Fin 3 → Fin 3 → ℝ) (ρ h zt zb : ℝ) (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ)
    (ν : Fin 3 → ℝ) (μt μb t : ℝ) (ht : 0 < t) :
    Gbh M ρ h zt zb (fun j => t * d j) (t * dz) (fun k => t * θ k) (fun j => t * ν j) (t * μt) (t * μb)
      = t * Gbh M ρ h zt zb d dz θ ν μt μb := by
  have ht0 : t ≠ 0 := ht.ne'
  by_cases hz : ∑ k, θ k = 0
  · have hz' : ∑ k, t * θ k = 0 := by rw [← Finset.mul_sum, hz, mul_zero]
    simp only [Gbh, hz, hz', mul_zero, div_zero, zero_add, wv, th', Fin.sum_univ_three, qf3]
    ring
  · have hz' : ∑ k, t * θ k = t * ∑ k, θ k := by rw [Finset.mul_sum]
    simp only [Gbh, hz', wv, th', Fin.sum_univ_three, qf3]
    field_simp
    try ring

end L7
end T4H


namespace T4H
open T4Red T4Red.L6

namespace L7

/-! ## 5. The main lemma for one cell -/

theorem sv_sum_eq (q : Fin 4 → E) : ∑ k, sv q k = 6 - (∑ b, ∑ a, dist (q a) (q b) ^ 2) / 2 := by
  have h := sum_pairs6 (fun a b => dist (q a) (q b) ^ 2) (fun a b => by rw [dist_comm]) (fun a => by simp)
  have e : ∑ k, sv q k = ∑ k : Fin 6, (1 : ℝ) - ∑ k, dist (q (pa6 k)) (q (pb6 k)) ^ 2 := by
    rw [← Finset.sum_sub_distrib]; rfl
  rw [e]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one] at h ⊢
  norm_num
  linarith

theorem sv_sum_perm (p : Fin 4 → E) (σ : Equiv.Perm (Fin 4)) :
    ∑ k, sv (fun a => p (σ a)) k = ∑ k, sv p k := by
  rw [sv_sum_eq, sv_sum_eq]
  congr 2
  have h1 : ∀ b, ∑ a, dist (p (σ a)) (p (σ b)) ^ 2 = ∑ a, dist (p a) (p (σ b)) ^ 2 := fun b =>
    Equiv.sum_comp σ (fun a => dist (p a) (p (σ b)) ^ 2)
  simp only [h1]
  exact Equiv.sum_comp σ (fun b => ∑ a, dist (p a) (p b) ^ 2)

theorem conv_lt (A₀ A₁ R t : ℝ) (ht0 : 0 ≤ t) (ht1 : t ≤ 1) (h0 : A₀ < R) (h1 : A₁ < R) :
    (1 - t) * A₀ + t * A₁ < R := by
  rcases ht1.lt_or_eq with hlt | heq
  · have := mul_pos (sub_pos.mpr hlt) (sub_pos.mpr h0)
    have := mul_nonneg ht0 (sub_pos.mpr h1).le
    nlinarith
  · subst heq; simpa using h1

theorem t_of_mem (h₀ h₁ h : ℝ) (hh0 : h₀ ≤ h) (hh1 : h ≤ h₁) :
    ∃ t : ℝ, 0 ≤ t ∧ t ≤ 1 ∧ h = (1 - t) * h₀ + t * h₁ := by
  by_cases hc : h₀ = h₁
  · exact ⟨0, le_rfl, zero_le_one, by rw [hc] at hh0 ⊢; linarith⟩
  · have hlt : h₀ < h₁ := lt_of_le_of_ne (hh0.trans hh1) hc
    refine ⟨(h - h₀) / (h₁ - h₀), div_nonneg (by linarith) (by linarith),
      (div_le_one (by linarith)).mpr (by linarith), ?_⟩
    field_simp
    ring

/-- **Main lemma.** Two points of one cell (cylinder of p 0 or deep cap) are at distance < 1. -/
theorem cell_dist_lt_h (D h₀ h₁ C : ℝ) (hD0 : 0 < D) (hD1 : D < 1) (cyl : Bool)
    (hdir : ∀ (d : Fin 3 → ℝ) (dz : ℝ), (d ≠ 0 ∨ dz ≠ 0) → DirGood4h D h₀ h₁ C cyl d dz)
    (p : Fin 4 → E) (o n : E) (r h : ℝ)
    (hr : ∀ a, dist (p a) o ^ 2 = r) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hn : ‖n‖ = 1)
    (hpn : ∀ a, ⟪p a - o, n⟫_ℝ = h) (hh0 : h₀ ≤ h) (hh1 : h ≤ h₁) (hT : ∑ k, sv p k ≤ D) (S : Set E)
    (hS : ∀ x ∈ S, dist x o ^ 2 ≤ r ∧ (∀ a, dist x (p a) ≤ 1) ∧
      ∀ (d : Fin 3 → ℝ) (dz : ℝ) (θ : Fin 5 → ℝ) (ν : Fin 3 → ℝ) (μt μb : ℝ), Valid cyl d dz θ ν μt μb →
        (∀ j, 0 ≤ ν j * aco p o x j) ∧ 0 ≤ μt * (zT cyl C - ⟪x - o, n⟫_ℝ) ∧
          0 ≤ μb * (⟪x - o, n⟫_ℝ - zB cyl C))
    (x y : E) (hx : x ∈ S) (hy : y ∈ S) : dist x y < 1 := by
  obtain ⟨t, ht0, ht1, hht⟩ := t_of_mem h₀ h₁ h hh0 hh1
  have hβ1 : ∑ v, bary p D v = 1 := bary_sum p D
  have hβ0 : ∀ v, 0 ≤ bary p D v := bary_nonneg p D hd hD0 hT
  have hG : Gm p = fun j l => ∑ v, bary p D v * vert3 D v j l := by
    funext j l; exact Gm_decomp p D hD0.ne' j l
  have hrb := rho_le_bary p o n r h D hr hd hn hpn hD0 hD1 hT
  have hpd := Gm_pd p D hd hD0 hD1 hT
  have hevn : ∀ j, ⟪ev p j, n⟫_ℝ = 0 := fun j => by
    have e : ev p j = (p j.succ - o) - (p 0 - o) := by simp only [ev]; abel
    rw [e, inner_sub_left, hpn, hpn, sub_self]
  obtain ⟨d, gz, hg⟩ := coords4 p n hn hevn ((1 - D) / 2) (by linarith) hpd (y - x)
  have hyx : ∑ j, d j • ev p j - (-gz) • n = y - x := by rw [neg_smul, sub_neg_eq_add]; exact hg
  by_cases hxy : x = y
  · rw [hxy, dist_self]; norm_num
  have hd0 : d ≠ 0 ∨ -gz ≠ 0 := by
    by_contra hc
    push_neg at hc
    apply hxy
    rw [hc.1, hc.2] at hyx
    simp only [Pi.zero_apply, zero_smul, Finset.sum_const_zero, sub_zero] at hyx
    exact (sub_eq_zero.mp hyx.symm).symm
  obtain ⟨θ₁, ν₁, μt₁, μb₁, θ₂, ν₂, μt₂, μb₂, hv1, hv2, c, cz, hc⟩ := hdir d (-gz) hd0
  obtain ⟨hxo, hxp, hxm⟩ := hS x hx
  obtain ⟨hyo, hyp, hym⟩ := hS y hy
  obtain ⟨hx1, hx2, hx3⟩ := hxm d (-gz) θ₁ ν₁ μt₁ μb₁ hv1
  obtain ⟨hy1, hy2, hy3⟩ := hym (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂ hv2
  have hDx := lemmaD4h p o n x r h (zT cyl C) (zB cyl C) hr hn hpn hxo hxp d (-gz) θ₁ ν₁ μt₁ μb₁ hv1.1
    hx1 hx2 hx3 hv1.2.2.2.2.2
  have hDy := lemmaD4h p o n y r h (zT cyl C) (zB cyl C) hr hn hpn hyo hyp (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂
    μb₂ hv2.1 hy1 hy2 hy3 hv2.2.2.2.2.2
  have haco_e : ∀ z j, aco p o z j = -⟪z - o, ev p j⟫_ℝ := fun z j => by
    unfold aco ev; rw [← inner_neg_right]; congr 1; abel
  have e1 : ∀ j, ⟪y - x, ev p j⟫_ℝ = ⟪y - o, ev p j⟫_ℝ - ⟪x - o, ev p j⟫_ℝ := fun j => by
    rw [← inner_sub_left]; congr 1; abel
  have e2 : ⟪y - x, n⟫_ℝ = ⟪y - o, n⟫_ℝ - ⟪x - o, n⟫_ℝ := by rw [← inner_sub_left]; congr 1; abel
  have hid : dist x y ^ 2 = (∑ j, d j * aco p o x j + (-gz) * ⟪x - o, n⟫_ℝ)
      + (∑ j, (-d j) * aco p o y j + (-(-gz)) * ⟪y - o, n⟫_ℝ) := by
    have h1 : dist x y ^ 2 = ⟪y - x, ∑ j, d j • ev p j - (-gz) • n⟫_ℝ := by
      rw [hyx, real_inner_self_eq_norm_sq, dist_comm, dist_eq_norm]
    rw [h1]
    simp only [inner_sub_right, inner_sum, real_inner_smul_right, e1, e2, haco_e]
    simp only [Fin.sum_univ_three]
    ring
  have hN : dist x y ^ 2 = qf3 (Gm p) d d + (-gz) ^ 2 := by
    rw [dist_comm, dist_eq_norm, ← hyx, norm_sub_sq_real, norm_comb_sq, real_inner_smul_right, sum_inner]
    simp only [real_inner_smul_left, hevn, mul_zero, Finset.sum_const_zero, norm_smul, mul_pow,
      Real.norm_eq_abs, sq_abs, hn, one_pow, mul_one]
    ring
  -- vertex reduction of both bounds (ρ = r - h² ≤ Σ β_v r_v)
  set ZT := zT cyl C
  set ZB := zB cyl C
  have hG1 : Gbh (Gm p) (r - h ^ 2) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
      ≤ ∑ v, bary p D v * Gbh (vert3 D v) (rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁ := by
    calc Gbh (Gm p) (r - h ^ 2) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
        ≤ Gbh (Gm p) (∑ v, bary p D v * rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁ :=
          Gbh_mono _ _ _ _ _ _ _ _ _ _ _ _ hv1.1 hrb
      _ = _ := by rw [hG]; exact Gbh_bary (bary p D) hβ1 (vert3 D) (rvert D) _ _ _ _ _ _ _ _ _
  have hG2 : Gbh (Gm p) (r - h ^ 2) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂
      ≤ ∑ v, bary p D v * Gbh (vert3 D v) (rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂ := by
    calc Gbh (Gm p) (r - h ^ 2) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂
        ≤ Gbh (Gm p) (∑ v, bary p D v * rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂ :=
          Gbh_mono _ _ _ _ _ _ _ _ _ _ _ _ hv2.1 hrb
      _ = _ := by rw [hG]; exact Gbh_bary (bary p D) hβ1 (vert3 D) (rvert D) _ _ _ _ _ _ _ _ _
  -- per vertex: the h-segment inequality from the two endpoint checks (convexity in h)
  have hvert : ∀ v, Gbh (vert3 D v) (rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
        + Gbh (vert3 D v) (rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂
      < qf3 (vert3 D v) (c v) d + cz v * (-gz) := by
    intro v
    obtain ⟨-, hlo, hhi⟩ := hc v
    have c1 := Gbh_convex (vert3 D v) (rvert D v) h₀ h₁ t ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁ hv1.1 ht0 ht1
    have c2 := Gbh_convex (vert3 D v) (rvert D v) h₀ h₁ t ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂
      hv2.1 ht0 ht1
    rw [← hht] at c1 c2
    have hlo' : Gbh (vert3 D v) (rvert D v) h₀ ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
        + Gbh (vert3 D v) (rvert D v) h₀ ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂
        < qf3 (vert3 D v) (c v) d + cz v * (-gz) := hlo
    have hhi' : Gbh (vert3 D v) (rvert D v) h₁ ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
        + Gbh (vert3 D v) (rvert D v) h₁ ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂
        < qf3 (vert3 D v) (c v) d + cz v * (-gz) := hhi
    have hcv := conv_lt _ _ _ t ht0 ht1 hlo' hhi'
    linarith
  have hlt : ∑ v, bary p D v * (Gbh (vert3 D v) (rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
        + Gbh (vert3 D v) (rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂)
      < ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) := by
    obtain ⟨v₀, hv₀⟩ := Finite.exists_min (fun v => (qf3 (vert3 D v) (c v) d + cz v * (-gz))
      - (Gbh (vert3 D v) (rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
        + Gbh (vert3 D v) (rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂))
    have hε := sub_pos.mpr (hvert v₀)
    have h1 : ∑ v, bary p D v * ((qf3 (vert3 D v₀) (c v₀) d + cz v₀ * (-gz))
          - (Gbh (vert3 D v₀) (rvert D v₀) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
            + Gbh (vert3 D v₀) (rvert D v₀) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂))
        ≤ ∑ v, bary p D v * ((qf3 (vert3 D v) (c v) d + cz v * (-gz))
          - (Gbh (vert3 D v) (rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
            + Gbh (vert3 D v) (rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂)) :=
      Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hv₀ v) (hβ0 v)
    rw [← Finset.sum_mul, hβ1, one_mul] at h1
    have e : ∑ v, bary p D v * ((qf3 (vert3 D v) (c v) d + cz v * (-gz))
          - (Gbh (vert3 D v) (rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
            + Gbh (vert3 D v) (rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂))
        = ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz))
          - ∑ v, bary p D v * (Gbh (vert3 D v) (rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
            + Gbh (vert3 D v) (rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂) := by
      rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
    linarith
  have hsplit : ∑ v, bary p D v * (Gbh (vert3 D v) (rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
        + Gbh (vert3 D v) (rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂)
      = ∑ v, bary p D v * Gbh (vert3 D v) (rvert D v) h ZT ZB d (-gz) θ₁ ν₁ μt₁ μb₁
        + ∑ v, bary p D v * Gbh (vert3 D v) (rvert D v) h ZT ZB (fun j => -d j) (-(-gz)) θ₂ ν₂ μt₂ μb₂ := by
    rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
  have h1 : dist x y ^ 2 < ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) := by
    rw [hid]; linarith
  have hcs : ∀ v, (qf3 (vert3 D v) (c v) d + cz v * (-gz)) ^ 2 ≤ qf3 (vert3 D v) d d + (-gz) ^ 2 :=
    fun v => cs4 (vert3 D v) (vert3_symm D v) (vert3_psd D hD0.le hD1.le v) (c v) d (cz v) (-gz) (hc v).1
  have hn2 : ∑ v, bary p D v * (qf3 (vert3 D v) d d + (-gz) ^ 2) = dist x y ^ 2 := by
    rw [hN, hG, qf3_sum]
    have e : ∑ v, bary p D v * (qf3 (vert3 D v) d d + (-gz) ^ 2)
        = ∑ v, bary p D v * qf3 (vert3 D v) d d + (∑ v, bary p D v) * (-gz) ^ 2 := by
      rw [Finset.sum_mul, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
    rw [e, hβ1, one_mul]
  have h2 : (∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz))) ^ 2 ≤ dist x y ^ 2 := by
    calc (∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz))) ^ 2
        ≤ ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) ^ 2 := sq_sum_le _ _ hβ0 hβ1
      _ ≤ ∑ v, bary p D v * (qf3 (vert3 D v) d d + (-gz) ^ 2) :=
          Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hcs v) (hβ0 v)
      _ = dist x y ^ 2 := hn2
  have hδ := dist_nonneg (x := x) (y := y)
  have hM : 0 < ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) := by
    nlinarith [sq_nonneg (dist x y)]
  have hMd : ∑ v, bary p D v * (qf3 (vert3 D v) (c v) d + cz v * (-gz)) ≤ dist x y :=
    (pow_le_pow_iff_left₀ hM.le hδ two_ne_zero).mp h2
  nlinarith

/-! ## 6. Directions: positive homogeneity -/

theorem dirGood4h_smul (D h₀ h₁ C : ℝ) (cyl : Bool) (d : Fin 3 → ℝ) (dz t : ℝ) (ht : 0 < t)
    (h : DirGood4h D h₀ h₁ C cyl d dz) : DirGood4h D h₀ h₁ C cyl (fun j => t * d j) (t * dz) := by
  obtain ⟨θ₁, ν₁, μt₁, μb₁, θ₂, ν₂, μt₂, μb₂, hv1, hv2, c, cz, hc⟩ := h
  have e1 : (fun j => -(t * d j)) = (fun j => t * -d j) := by funext j; ring
  have e2 : -(t * dz) = t * -dz := by ring
  refine ⟨fun k => t * θ₁ k, fun j => t * ν₁ j, t * μt₁, t * μb₁, fun k => t * θ₂ k, fun j => t * ν₂ j,
    t * μt₂, t * μb₂, valid_smul cyl d dz θ₁ ν₁ μt₁ μb₁ t ht hv1, ?_, c, cz, fun v => ⟨(hc v).1, ?_, ?_⟩⟩
  · beta_reduce
    rw [e1, e2]
    exact valid_smul cyl (fun j => -d j) (-dz) θ₂ ν₂ μt₂ μb₂ t ht hv2
  · beta_reduce
    rw [e1, e2, Gbh_smul _ _ _ _ _ _ _ _ _ _ _ t ht, Gbh_smul _ _ _ _ _ (fun j => -d j) _ _ _ _ _ t ht,
      qf3_smul_right]
    have := (hc v).2.1
    nlinarith
  · beta_reduce
    rw [e1, e2, Gbh_smul _ _ _ _ _ _ _ _ _ _ _ t ht, Gbh_smul _ _ _ _ _ (fun j => -d j) _ _ _ _ _ t ht,
      qf3_smul_right]
    have := (hc v).2.2
    nlinarith

end L7

open L7

/-! ## 7. Deliverables -/

/-- **Reduction theorem (T4h').** If every direction (d, d_z) ≠ 0 is good for both cells, T4hCell holds. -/
theorem T4hCell_of_dirGood (D h₀ h₁ C : ℝ) (hD0 : 0 < D) (hD1 : D < 1)
    (hdir : ∀ (cyl : Bool) (d : Fin 3 → ℝ) (dz : ℝ), (d ≠ 0 ∨ dz ≠ 0) → DirGood4h D h₀ h₁ C cyl d dz) :
    T4hCell D h₀ h₁ C := by
  intro p o n r h hr hd hn hpn hh0 hh1 hT
  refine ⟨diam_lt_one_of _ (capBody_compact p o n r C) fun x hx y hy =>
    cell_dist_lt_h D h₀ h₁ C hD0 hD1 false (hdir false) p o n r h hr hd hn hpn hh0 hh1 hT
      (capBody p o n r C) (fun z hz => cap_facts p o n r C z hz) x y hx hy, fun i => ?_⟩
  have hcell : cylBody (fun a => p (Equiv.swap 0 i a)) o n r C 0 = cylBody p o n r C i := by
    ext x
    simp only [cylBody, Set.mem_ofPred_eq, Equiv.swap_apply_left]
    constructor
    · rintro ⟨h1, h2, h3, h4, h5⟩
      refine ⟨h1, fun a => ?_, h3, h4, fun j => ?_⟩
      · have h := h2 (Equiv.swap 0 i a); rwa [Equiv.swap_apply_self] at h
      · have h := h5 (Equiv.swap 0 i j); rwa [Equiv.swap_apply_self] at h
    · rintro ⟨h1, h2, h3, h4, h5⟩
      exact ⟨h1, fun a => h2 _, h3, h4, fun j => h5 _⟩
  rw [← hcell]
  have hT' : ∑ k, sv (fun a => p (Equiv.swap 0 i a)) k ≤ D := by rw [sv_sum_perm]; exact hT
  exact diam_lt_one_of _ (cylBody_compact _ o n r C 0) fun x hx y hy =>
    cell_dist_lt_h D h₀ h₁ C hD0 hD1 true (hdir true) (fun a => p (Equiv.swap 0 i a)) o n r h
      (fun a => hr _) (fun a b => hd _ _) hn (fun a => hpn _) hh0 hh1 hT'
      (cylBody _ o n r C 0) (fun z hz => cyl_facts _ o n r C z hz) x y hx hy

/-- **Direction cover (T4h').** -/
theorem dirGood4h_of_cover (D h₀ h₁ C : ℝ) (cyl : Bool) (T : Matrix (Fin 4) (Fin 4) ℝ)
    (hT : Function.Surjective T.mulVec)
    (hcov : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
      DirGood4h D h₀ h₁ C cyl (fun j => T.mulVec u j.castSucc) (T.mulVec u (Fin.last 3))) :
    ∀ (d : Fin 3 → ℝ) (dz : ℝ), (d ≠ 0 ∨ dz ≠ 0) → DirGood4h D h₀ h₁ C cyl d dz := by
  have key := cover_of_scale (fun δ => DirGood4h D h₀ h₁ C cyl (fun j => δ j.castSucc) (δ (Fin.last 3)))
    (fun δ t ht h => dirGood4h_smul D h₀ h₁ C cyl _ _ t ht h) T hT hcov
  intro d dz hne
  have h := key (Fin.snoc (α := fun _ => ℝ) d dz) ?_
  · simpa only [Fin.snoc_castSucc, Fin.snoc_last] using h
  · intro h0
    rcases hne with hd | hdz
    · apply hd
      funext j
      have := congrFun h0 j.castSucc
      simpa only [Fin.snoc_castSucc, Pi.zero_apply] using this
    · apply hdz
      have := congrFun h0 (Fin.last 3)
      simpa only [Fin.snoc_last, Pi.zero_apply] using this

/-- **T4hCell from a certificate cover** (the form the checker discharges). -/
theorem T4hCell_of_cover (D h₀ h₁ C : ℝ) (hD0 : 0 < D) (hD1 : D < 1) (T : Matrix (Fin 4) (Fin 4) ℝ)
    (hT : Function.Surjective T.mulVec)
    (hcov : ∀ (cyl : Bool) (u : Fin 4 → ℝ), (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
      DirGood4h D h₀ h₁ C cyl (fun j => T.mulVec u j.castSucc) (T.mulVec u (Fin.last 3))) :
    T4hCell D h₀ h₁ C :=
  T4hCell_of_dirGood D h₀ h₁ C hD0 hD1 fun cyl => dirGood4h_of_cover D h₀ h₁ C cyl T hT (hcov cyl)

end T4H

#print axioms T4H.T4hCell_of_cover

