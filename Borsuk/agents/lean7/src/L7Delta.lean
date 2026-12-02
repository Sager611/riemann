import L7Pow

/-! # Lemma Δ (agent dr5, METHOD.md §1) in Lean (agent lean7)

lean4's power-cell reduction (P7Pow_3795.lean, P7Red.L4P.pcell0_dist_lt) uses r ≥ r₀ only to obtain the total
defect bound Σ_k s_k ≤ D (total_defect, LEAN_CERT S2). With Σ s ≤ D as the hypothesis the same proof (copied
verbatim below, first line dropped) gives Lemma Δ for any five points at pairwise distance ≤ 1, any r; lean4's
certificate P7Chk.coverP_3795 (D = 205/277, β = 1/4) is reused unchanged. -/

open scoped InnerProductSpace

namespace P7Red
namespace L7D
open L5 L4P

theorem sv_sum_eq5 (q : Fin 5 → E) : ∑ k, sv q k = 10 - (∑ b, ∑ a, dist (q a) (q b) ^ 2) / 2 := by
  have h := sum_pairs (fun a b => dist (q a) (q b) ^ 2) (fun a b => by rw [dist_comm]) (fun a => by simp)
  have e : ∑ k, sv q k = ∑ k : Fin 10, (1 : ℝ) - ∑ k, dist (q (pa k)) (q (pb k)) ^ 2 := by
    rw [← Finset.sum_sub_distrib]; rfl
  rw [e]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one] at h ⊢
  norm_num
  linarith

theorem sv_sum_perm5 (p : Fin 5 → E) (σ : Equiv.Perm (Fin 5)) :
    ∑ k, sv (fun a => p (σ a)) k = ∑ k, sv p k := by
  rw [sv_sum_eq5, sv_sum_eq5]
  congr 2
  have h1 : ∀ b, ∑ a, dist (p (σ a)) (p (σ b)) ^ 2 = ∑ a, dist (p a) (p (σ b)) ^ 2 := fun b =>
    Equiv.sum_comp σ (fun a => dist (p a) (p (σ b)) ^ 2)
  simp only [h1]
  exact Equiv.sum_comp σ (fun b => ∑ a, dist (p a) (p b) ^ 2)

/-- Cell 0 of Lemma Δ (proof = lean4's pcell0_dist_lt with the total-defect bound as hypothesis). -/
theorem pcell0_dist_lt_T (β D : ℝ) (hD0 : 0 < D) (hD1 : D < 1)
    (hdir : ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGoodP β D d)
    (p : Fin 5 → E) (hd : ∀ a b, dist (p a) (p b) ≤ 1) (hT : ∑ k, sv p k ≤ D)
    (x y : E) (hx : x ∈ powerCell β p 0) (hy : y ∈ powerCell β p 0) : dist x y < 1 := by
  have hβ1 : ∑ v, bary p D v = 1 := bary_sum p D
  have hβ0 : ∀ v, 0 ≤ bary p D v := bary_nonneg p D hd hD0 hT
  have hG : Gm p = fun j l => ∑ v, bary p D v * vertR D v j l := by
    funext j l; exact Gm_decomp p D hD0.ne' j l
  have hcp : cp β p = fun j => ∑ v, bary p D v * cvec β D v j := by
    funext j; exact cp_decomp β p D hD0.ne' j
  have hpd : ∀ g : Fin 4 → ℝ, (1 - D) / 2 * ∑ j, g j ^ 2 ≤ qf (Gm p) g g := by
    intro g
    rw [hG, qf_sum]
    calc (1 - D) / 2 * ∑ j, g j ^ 2 = ∑ v, bary p D v * ((1 - D) / 2 * ∑ j, g j ^ 2) := by
          rw [← Finset.sum_mul, hβ1, one_mul]
      _ ≤ ∑ v, bary p D v * qf (vertR D v) g g :=
          Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (vert_pd D hD0.le hD1.le v g) (hβ0 v)
  obtain ⟨d, hdxy⟩ := coords p (linIndep_of_pd p ((1 - D) / 2) (by linarith) hpd) (y - x)
  by_cases hxy : x = y
  · rw [hxy, dist_self]; norm_num
  have hd0 : d ≠ 0 := by
    rintro rfl
    apply hxy
    simp only [Pi.zero_apply, zero_smul, Finset.sum_const_zero] at hdxy
    exact (sub_eq_zero.mp hdxy.symm).symm
  obtain ⟨ν₁, θ₁, ν₂, θ₂, t₁, t₂, hv1, hv2, c, hc⟩ := hdir d hd0
  have hDx := lemmaDP β p x hx d ν₁ θ₁ t₁ hv1
  have hDy := lemmaDP β p y hy (fun j => -d j) ν₂ θ₂ t₂ hv2
  have hid := dist_identity p x y d hdxy
  have hG1 : GbP (Gm p) (cp β p) d ν₁ θ₁ t₁ = ∑ v, bary p D v * GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁ := by
    rw [hG, hcp]; exact GbP_sum _ hβ1 (vertR D) (cvec β D) d ν₁ θ₁ t₁
  have hG2 : GbP (Gm p) (cp β p) (fun j => -d j) ν₂ θ₂ t₂
      = ∑ v, bary p D v * GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂ := by
    rw [hG, hcp]; exact GbP_sum _ hβ1 (vertR D) (cvec β D) _ ν₂ θ₂ t₂
  have hlt : ∑ v, bary p D v * (GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁
        + GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂)
      < ∑ v, bary p D v * qf (vertR D v) (c v) d := by
    obtain ⟨v₀, hv₀⟩ := Finite.exists_min (fun v => qf (vertR D v) (c v) d
      - (GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁ + GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂))
    have hε := sub_pos.mpr (hc v₀).2
    have h1 : ∑ v, bary p D v * (qf (vertR D v₀) (c v₀) d
        - (GbP (vertR D v₀) (cvec β D v₀) d ν₁ θ₁ t₁
          + GbP (vertR D v₀) (cvec β D v₀) (fun j => -d j) ν₂ θ₂ t₂))
        ≤ ∑ v, bary p D v * (qf (vertR D v) (c v) d
        - (GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁ + GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂)) :=
      Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hv₀ v) (hβ0 v)
    rw [← Finset.sum_mul, hβ1, one_mul] at h1
    have e : ∑ v, bary p D v * (qf (vertR D v) (c v) d
        - (GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁ + GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂))
        = ∑ v, bary p D v * qf (vertR D v) (c v) d
          - ∑ v, bary p D v * (GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁
            + GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂) := by
      rw [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
    linarith
  have hsplit : ∑ v, bary p D v * (GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁
        + GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂)
      = ∑ v, bary p D v * GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁
        + ∑ v, bary p D v * GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂ := by
    rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun v _ => by ring
  have h1 : dist x y ^ 2 < ∑ v, bary p D v * qf (vertR D v) (c v) d := by
    rw [hid]; linarith
  have hcs : ∀ v, qf (vertR D v) (c v) d ^ 2 ≤ qf (vertR D v) d d := fun v =>
    cs_lite (vertR D v) (vert_symm D v) (vert_psd D hD0.le hD1.le v) (c v) d (hc v).1
  have hn : ∑ v, bary p D v * qf (vertR D v) d d = dist x y ^ 2 := by
    rw [← qf_sum (bary p D) (vertR D) d d, ← hG, ← norm_comb_sq, hdxy, dist_comm, dist_eq_norm]
  have h2 : (∑ v, bary p D v * qf (vertR D v) (c v) d) ^ 2 ≤ dist x y ^ 2 := by
    calc (∑ v, bary p D v * qf (vertR D v) (c v) d) ^ 2
        ≤ ∑ v, bary p D v * qf (vertR D v) (c v) d ^ 2 := sq_sum_le _ _ hβ0 hβ1
      _ ≤ ∑ v, bary p D v * qf (vertR D v) d d :=
          Finset.sum_le_sum fun v _ => mul_le_mul_of_nonneg_left (hcs v) (hβ0 v)
      _ = dist x y ^ 2 := hn
  have hδ := dist_nonneg (x := x) (y := y)
  have hM : 0 < ∑ v, bary p D v * qf (vertR D v) (c v) d := by nlinarith [sq_nonneg (dist x y)]
  have hMd : ∑ v, bary p D v * qf (vertR D v) (c v) d ≤ dist x y :=
    (pow_le_pow_iff_left₀ hM.le hδ two_ne_zero).mp h2
  nlinarith

end L7D

open L7D L5 L4P

/-- **Lemma Δ** (dr5 METHOD.md §1): five points at pairwise distance ≤ 1 with total defect Σ_k (1 - |p_a - p_b|²) ≤ D
⇒ every β-power cell (weights β·D_a, cut by the unit balls) has diameter < 1. -/
def PowDelta (β D : ℝ) : Prop := ∀ (p : Fin 5 → E), (∀ a b, dist (p a) (p b) ≤ 1) →
  ∑ k, (1 - dist (p (pa k)) (p (pb k)) ^ 2) ≤ D → ∀ i, Metric.diam (powerCell β p i) < 1

theorem PowDelta_of_dirGoodP (β D : ℝ) (hD0 : 0 < D) (hD1 : D < 1)
    (hdir : ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGoodP β D d) : PowDelta β D := by
  intro p hd hT i
  rw [← L4P.pcell_perm β p i]
  have hT' : ∑ k, sv (fun a => p (Equiv.swap 0 i a)) k ≤ D := by rw [sv_sum_perm5]; exact hT
  exact L5.diam_lt_one_of _ (L4P.pcell_isCompact β _ 0) fun x hx y hy =>
    pcell0_dist_lt_T β D hD0 hD1 hdir _ (fun a b => hd _ _) hT' x y hx hy

end P7Red

/-- **Lemma Δ in Lean** with lean4's certificate (D = 205/277, β = 1/4). -/
theorem lemmaDelta : P7Red.PowDelta (1 / 4) (205 / 277) :=
  P7Red.PowDelta_of_dirGoodP (1 / 4) (205 / 277) (by norm_num) (by norm_num)
    (P7Red.dirGoodP_of_cover _ _ P7Chk.Tmat P7Chk.Tmat_surj P7Chk.coverP_3795)

#print axioms lemmaDelta
