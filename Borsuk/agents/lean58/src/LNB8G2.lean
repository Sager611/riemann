import LNB8G1

/-! # Lemma B for n = 8 (agent lean58; simplex8 proof.md §3, with an elementary local argument)

For |S| = 5, j ∈ S and T = {j} ∪ Sᶜ (the unique partner of X S in the cell of v_j): there is κ > 0 with
  |z - X S|² ≤ 1 - κ |z - X T|   for every z in the cell of v_j inside all unit balls (lemmaB_unif: one κ for all S, j).
Local part (local_coords): with Δ = λ(z) - crit T, A = S \ {j}, B = Sᶜ, P = Σ_A Δ, Q = Σ_B Δ: the sphere constraints at
A give Δ_m ≥ -P/2, the cell constraints at B give Δ_m ≤ Δ_j; hence P ≥ 0, 5Q ≤ -4P, ‖Δ‖₁ ≤ 22(P - Q) and
|λ - crit S|² = 2 - (P - Q) + |Δ|² ≤ 2 - ‖Δ‖₁/22 + ‖Δ‖₁². Far part (lemmaB_far): compactness and the equality case of
Theorem A(8). -/

open scoped InnerProductSpace

namespace Borsuk58
namespace B8

/-- The complementary critical set {j} ∪ Sᶜ. -/
def tcomp (j : Fin 9) (S : Finset (Fin 9)) : Finset (Fin 9) := insert j (Finset.univ \ S)

theorem tcomp_card {S : Finset (Fin 9)} {j : Fin 9} (hS : S.card = 5) (hj : j ∈ S) : (tcomp j S).card = 5 := by
  unfold tcomp
  rw [Finset.card_insert_of_notMem (by simp [hj]), Finset.card_univ_sdiff, hS]
  rfl

theorem tcomp_inter {S : Finset (Fin 9)} {j : Fin 9} (hj : j ∈ S) : S ∩ tcomp j S = {j} := by
  ext i
  simp only [tcomp, Finset.mem_inter, Finset.mem_insert, Finset.mem_sdiff, Finset.mem_univ, true_and,
    Finset.mem_singleton]
  constructor
  · rintro ⟨h1, h2 | h2⟩
    · exact h2
    · exact absurd h1 h2
  · rintro rfl; exact ⟨hj, Or.inl rfl⟩

theorem sum_split {S : Finset (Fin 9)} {j : Fin 9} (hj : j ∈ S) (f : Fin 9 → ℝ) :
    ∑ i, f i = f j + ∑ i ∈ S.erase j, f i + ∑ i ∈ Finset.univ \ S, f i := by
  rw [← Finset.sum_add_sum_compl S f, ← Finset.add_sum_erase S f hj, Finset.compl_eq_univ_sdiff]

/-- **Local inequality in barycentric coordinates.** -/
theorem local_coords {S : Finset (Fin 9)} {j : Fin 9} (hS : S.card = 5) (hj : j ∈ S) (l : Fin 9 → ℝ)
    (hl1 : ∑ i, l i = 1) (hmax : ∀ i, l i ≤ l j) (hball : ∀ i, ∑ k, l k ^ 2 ≤ 1 + 2 * l i) :
    ∑ i, (l i - crit S i) ^ 2 ≤
      2 - (∑ i, |l i - crit (tcomp j S) i|) / 22 + (∑ i, |l i - crit (tcomp j S) i|) ^ 2 := by
  classical
  set T := tcomp j S with hTdef
  set Δ : Fin 9 → ℝ := fun i => l i - crit T i with hΔ
  set A := S.erase j with hAdef
  set B := Finset.univ \ S with hBdef
  have hcA : A.card = 4 := by rw [hAdef, Finset.card_erase_of_mem hj, hS]
  have hcB : B.card = 4 := by rw [hBdef, Finset.card_univ_sdiff, hS]; rfl
  have hT5 : T.card = 5 := tcomp_card hS hj
  have hTj : crit T j = 1/3 := mem_iff_crit.mp (Finset.mem_insert_self _ _)
  have hTA : ∀ i ∈ A, crit T i = -1/6 := by
    intro i hi
    have hi' := Finset.mem_erase.mp hi
    have : i ∉ T := by
      simp only [hTdef, tcomp, Finset.mem_insert, Finset.mem_sdiff, Finset.mem_univ, true_and, not_or]
      exact ⟨hi'.1, fun h => h hi'.2⟩
    unfold crit; rw [if_neg this]
  have hTB : ∀ i ∈ B, crit T i = 1/3 := by
    intro i hi
    apply mem_iff_crit.mp
    simp only [hTdef, tcomp, Finset.mem_insert]
    exact Or.inr hi
  have hSj : crit S j = 1/3 := mem_iff_crit.mp hj
  have hSA : ∀ i ∈ A, crit S i = 1/3 := fun i hi => mem_iff_crit.mp (Finset.mem_erase.mp hi).2
  have hSB : ∀ i ∈ B, crit S i = -1/6 := by
    intro i hi
    have : i ∉ S := (Finset.mem_sdiff.mp hi).2
    unfold crit; rw [if_neg this]
  have hΔ0 : ∑ i, Δ i = 0 := by
    simp only [hΔ, Finset.sum_sub_distrib, hl1, crit_sum5 hT5, sub_self]
  set P := ∑ i ∈ A, Δ i with hP
  set Q := ∑ i ∈ B, Δ i with hQ
  have hsplit : ∀ f : Fin 9 → ℝ, ∑ i, f i = f j + ∑ i ∈ A, f i + ∑ i ∈ B, f i := fun f => sum_split hj f
  have hsplit0 : Δ j + P + Q = 0 := by rw [← hsplit Δ]; exact hΔ0
  have hA1 : ∑ i ∈ A, crit T i * Δ i = -1/6 * P := by
    rw [hP, Finset.mul_sum]; exact Finset.sum_congr rfl (fun i hi => by rw [hTA i hi])
  have hB1 : ∑ i ∈ B, crit T i * Δ i = 1/3 * Q := by
    rw [hQ, Finset.mul_sum]; exact Finset.sum_congr rfl (fun i hi => by rw [hTB i hi])
  have hinner : ∑ i, crit T i * Δ i = -P/2 := by
    rw [hsplit (fun i => crit T i * Δ i), hA1, hB1, hTj]
    linarith
  have hl2 : ∑ i, l i ^ 2 = 2/3 - P + ∑ i, Δ i ^ 2 := by
    have e : ∀ i, l i ^ 2 = crit T i ^ 2 + 2 * (crit T i * Δ i) + Δ i ^ 2 := fun i => by
      simp only [hΔ]; ring
    rw [Finset.sum_congr rfl (fun i _ => e i), Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
      hinner, crit_sq_sum, hT5]
    push_cast; ring
  have hsq0 : 0 ≤ ∑ i, Δ i ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
  have hA5 : ∀ m ∈ A, -P/2 ≤ Δ m := fun m hm => by
    have h1 := hball m
    have h2 : l m = -1/6 + Δ m := by simp only [hΔ, hTA m hm]; ring
    rw [hl2, h2] at h1
    linarith
  have hB6 : ∀ m ∈ B, Δ m ≤ Δ j := fun m hm => by
    have h1 := hmax m
    simp only [hΔ, hTB m hm, hTj]
    linarith
  have hP0 : 0 ≤ P := by
    have h1 : ∑ i ∈ A, (-P/2) ≤ P := Finset.sum_le_sum hA5
    rw [Finset.sum_const, hcA, nsmul_eq_mul] at h1
    push_cast at h1
    linarith
  have hQ5 : 5 * Q ≤ -4 * P := by
    have h1 : Q ≤ ∑ i ∈ B, Δ j := Finset.sum_le_sum hB6
    rw [Finset.sum_const, hcB, nsmul_eq_mul] at h1
    push_cast at h1
    linarith
  have h9 : ∑ i ∈ A, |Δ i| ≤ 5 * P := by
    have h1 : ∑ i ∈ A, |Δ i| ≤ ∑ i ∈ A, (Δ i + P) :=
      Finset.sum_le_sum fun i hi => abs_le.mpr ⟨by linarith [hA5 i hi], by linarith⟩
    rw [Finset.sum_add_distrib, Finset.sum_const, hcA, nsmul_eq_mul] at h1
    push_cast at h1
    linarith
  have h10 : |Δ j| ≤ P - Q := abs_le.mpr ⟨by linarith, by linarith⟩
  have h11 : ∑ i ∈ B, |Δ i| ≤ 16 * (P - Q) := by
    have hm : ∀ m ∈ B, |Δ m| ≤ 4 * (P - Q) := by
      intro m hm
      have hlow : 3 * P + 4 * Q ≤ Δ m := by
        have h1 : Δ m + ∑ i ∈ B.erase m, Δ i = Q := Finset.add_sum_erase B Δ hm
        have h2 : ∑ i ∈ B.erase m, Δ i ≤ ∑ i ∈ B.erase m, Δ j :=
          Finset.sum_le_sum fun i hi => hB6 i (Finset.mem_of_mem_erase hi)
        rw [Finset.sum_const, Finset.card_erase_of_mem hm, hcB, nsmul_eq_mul] at h2
        push_cast at h2
        linarith
      exact abs_le.mpr ⟨by linarith, by linarith [hB6 m hm]⟩
    calc ∑ i ∈ B, |Δ i| ≤ ∑ i ∈ B, 4 * (P - Q) := Finset.sum_le_sum hm
      _ = 16 * (P - Q) := by rw [Finset.sum_const, hcB, nsmul_eq_mul]; push_cast; ring
  have hD : ∑ i, |Δ i| ≤ 22 * (P - Q) := by
    rw [hsplit (fun i => |Δ i|)]
    linarith
  have h13 : ∑ i, (l i - crit S i) ^ 2 = 2 - (P - Q) + ∑ i, Δ i ^ 2 := by
    have e : ∀ i, (l i - crit S i) ^ 2
        = Δ i ^ 2 + 2 * ((crit T i - crit S i) * Δ i) + (crit T i - crit S i) ^ 2 := fun i => by
      simp only [hΔ]; ring
    have hgA : ∑ i ∈ A, (crit T i - crit S i) * Δ i = -1/2 * P := by
      rw [hP, Finset.mul_sum]
      exact Finset.sum_congr rfl (fun i hi => by rw [hTA i hi, hSA i hi]; ring)
    have hgB : ∑ i ∈ B, (crit T i - crit S i) * Δ i = 1/2 * Q := by
      rw [hQ, Finset.mul_sum]
      exact Finset.sum_congr rfl (fun i hi => by rw [hTB i hi, hSB i hi]; ring)
    have hg : ∑ i, (crit T i - crit S i) * Δ i = (Q - P) / 2 := by
      rw [hsplit (fun i => (crit T i - crit S i) * Δ i), hgA, hgB, hTj, hSj]
      ring
    have hg2A : ∑ i ∈ A, (crit T i - crit S i) ^ 2 = 1 := by
      have e : ∀ i ∈ A, (crit T i - crit S i) ^ 2 = 1/4 := fun i hi => by rw [hTA i hi, hSA i hi]; norm_num
      rw [Finset.sum_congr rfl e, Finset.sum_const, hcA]; norm_num
    have hg2B : ∑ i ∈ B, (crit T i - crit S i) ^ 2 = 1 := by
      have e : ∀ i ∈ B, (crit T i - crit S i) ^ 2 = 1/4 := fun i hi => by rw [hTB i hi, hSB i hi]; norm_num
      rw [Finset.sum_congr rfl e, Finset.sum_const, hcB]; norm_num
    have hg2 : ∑ i, (crit T i - crit S i) ^ 2 = 2 := by
      rw [hsplit (fun i => (crit T i - crit S i) ^ 2), hg2A, hg2B, hTj, hSj]
      norm_num
    rw [Finset.sum_congr rfl (fun i _ => e i), Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
      hg, hg2]
    ring
  have h14 : ∑ i, Δ i ^ 2 ≤ (∑ i, |Δ i|) ^ 2 := by
    have e : ∑ i, Δ i ^ 2 = ∑ i, |Δ i| ^ 2 := Finset.sum_congr rfl fun i _ => (sq_abs _).symm
    rw [e]
    exact Finset.sum_sq_le_sq_sum_of_nonneg fun i _ => abs_nonneg _
  rw [h13]
  have hDD : (∑ i, |Δ i|) / 22 ≤ P - Q := by linarith
  linarith

section Simplex

variable (v : Fin 9 → E 8) (hv : ∀ i j, i ≠ j → dist (v i) (v j) = 1)
include hv

/-- **Lemma B, local part.** -/
theorem lemmaB_local {S : Finset (Fin 9)} {j : Fin 9} (hS : S.card = 5) (hj : j ∈ S) (z : E 8)
    (hz : Bary.InCell v j z) (hsmall : dist z (X v (tcomp j S)) ≤ 1/200) :
    dist z (X v S) ^ 2 ≤ 1 - dist z (X v (tcomp j S)) / 88 := by
  obtain ⟨l, hl1, rfl⟩ := Bary.exists_pt v hv (by norm_num) z
  obtain ⟨hmax, hball⟩ := Bary.cell_coords v hv l hl1 j hz
  have hT5 := tcomp_card hS hj
  have hloc := local_coords hS hj l hl1 hmax hball
  set D := ∑ i, |l i - crit (tcomp j S) i| with hD
  have hdS := Bary.dist_pt v hv l (crit S) hl1 (crit_sum5 hS)
  have hdT := Bary.dist_pt v hv l (crit (tcomp j S)) hl1 (crit_sum5 hT5)
  rw [← X_def] at hdS hdT
  set d := dist (Bary.pt v l) (X v (tcomp j S)) with hd
  have hd0 : 0 ≤ d := dist_nonneg
  have hD0 : 0 ≤ D := Finset.sum_nonneg fun i _ => abs_nonneg _
  -- |Δ|₂² ≤ D² and D² ≤ 9 |Δ|₂²
  have hsq : ∑ i, (l i - crit (tcomp j S) i) ^ 2 ≤ D ^ 2 := by
    have e : ∑ i, (l i - crit (tcomp j S) i) ^ 2 = ∑ i, |l i - crit (tcomp j S) i| ^ 2 :=
      Finset.sum_congr rfl fun i _ => (sq_abs _).symm
    rw [e]; exact Finset.sum_sq_le_sq_sum_of_nonneg fun i _ => abs_nonneg _
  have hcs : D ^ 2 ≤ 9 * ∑ i, (l i - crit (tcomp j S) i) ^ 2 := by
    have h := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := fun i => |l i - crit (tcomp j S) i|)
    simp only [Finset.card_univ, Fintype.card_fin, sq_abs] at h
    exact_mod_cast h
  have hdD : d ≤ D := by nlinarith
  have hDsmall : D ≤ 1/44 := by nlinarith
  have hDD : D ^ 2 ≤ D / 44 := by nlinarith
  nlinarith

/-- **Lemma B, far part** (compactness + equality case of Theorem A(8)). -/
theorem lemmaB_far {S : Finset (Fin 9)} {j : Fin 9} (hS : S.card = 5) (hj : j ∈ S) :
    ∃ ε > 0, ∀ z, Bary.InCell v j z → 1/200 ≤ dist z (X v (tcomp j S)) → dist z (X v S) ≤ 1 - ε := by
  classical
  set Z := {z : E 8 | Bary.InCell v j z ∧ 1/200 ≤ dist z (X v (tcomp j S))} with hZ
  rcases Z.eq_empty_or_nonempty with hZe | hZne
  · refine ⟨1, one_pos, fun z hz hd => ?_⟩
    have : z ∈ Z := ⟨hz, hd⟩
    rw [hZe] at this; exact absurd this (Set.notMem_empty z)
  have hZc : IsCompact Z := by
    apply Metric.isCompact_of_isClosed_isBounded
    · have h1 : IsClosed {z : E 8 | ∀ i, dist z (v i) ≤ 1} := by
        simp only [Set.setOf_forall]
        exact isClosed_iInter fun i => isClosed_le (continuous_id.dist continuous_const) continuous_const
      have h2 : IsClosed {z : E 8 | ∀ i, dist z (v j) ≤ dist z (v i)} := by
        simp only [Set.setOf_forall]
        exact isClosed_iInter fun i =>
          isClosed_le (continuous_id.dist continuous_const) (continuous_id.dist continuous_const)
      have h3 : IsClosed {z : E 8 | 1/200 ≤ dist z (X v (tcomp j S))} :=
        isClosed_le continuous_const (continuous_id.dist continuous_const)
      have : Z = ({z : E 8 | ∀ i, dist z (v i) ≤ 1} ∩ {z : E 8 | ∀ i, dist z (v j) ≤ dist z (v i)}) ∩
          {z : E 8 | 1/200 ≤ dist z (X v (tcomp j S))} := by
        ext z; simp [hZ, Bary.InCell, and_assoc]
      rw [this]
      exact (h1.inter h2).inter h3
    · exact Metric.isBounded_closedBall.subset (fun z hz => Metric.mem_closedBall.mpr (hz.1.1 0))
  have hcont : ContinuousOn (fun z : E 8 => dist z (X v S)) Z := (continuous_id.dist continuous_const).continuousOn
  obtain ⟨z₀, hz₀, hmax⟩ := hZc.exists_isMaxOn hZne hcont
  have hXS := X_mem_cell v hv hS hj
  obtain ⟨hle, heq⟩ := thmA8_geo v hv j z₀ (X v S) hz₀.1 hXS
  have hlt : dist z₀ (X v S) < 1 := by
    refine lt_of_le_of_ne hle fun h1 => ?_
    obtain ⟨S1, T1, hS1, hT1, hST1, hz1, hX1⟩ := heq h1
    have hT1S : T1 = S := (X_inj v hv hT1 hS hX1.symm)
    subst hT1S
    have hS1T : S1 = tcomp j T1 := by
      apply Finset.eq_of_subset_of_card_le
      · intro i hi
        simp only [tcomp, Finset.mem_insert, Finset.mem_sdiff, Finset.mem_univ, true_and]
        by_cases hij : i = j
        · exact Or.inl hij
        · right
          intro hiS
          have : i ∈ S1 ∩ T1 := Finset.mem_inter.mpr ⟨hi, hiS⟩
          rw [hST1, Finset.mem_singleton] at this
          exact hij this
      · rw [tcomp_card hT1 hj, hS1]
    have := hz₀.2
    rw [hz1, hS1T, dist_self] at this
    norm_num at this
  refine ⟨1 - dist z₀ (X v S), by linarith, fun z hz hd => ?_⟩
  have h1 : dist z (X v S) ≤ dist z₀ (X v S) := isMaxOn_iff.mp hmax z ⟨hz, hd⟩
  linarith

/-- **Lemma B.** -/
theorem lemmaB {S : Finset (Fin 9)} {j : Fin 9} (hS : S.card = 5) (hj : j ∈ S) :
    ∃ κ > 0, ∀ z, Bary.InCell v j z → dist z (X v S) ^ 2 ≤ 1 - κ * dist z (X v (tcomp j S)) := by
  obtain ⟨ε, hε, hfar⟩ := lemmaB_far v hv hS hj
  refine ⟨min (1/88) ε, lt_min (by norm_num) hε, fun z hz => ?_⟩
  have hd0 : 0 ≤ dist z (X v (tcomp j S)) := dist_nonneg
  have hT := X_mem_cell v hv (tcomp_card hS hj) (Finset.mem_insert_self j _)
  have hd1 : dist z (X v (tcomp j S)) ≤ 1 := (thmA8_geo v hv j z _ hz hT).1
  have hκ1 : min (1/88) ε ≤ 1/88 := min_le_left _ _
  have hκ2 : min (1/88) ε ≤ ε := min_le_right _ _
  by_cases hsmall : dist z (X v (tcomp j S)) ≤ 1/200
  · have := lemmaB_local v hv hS hj z hz hsmall
    nlinarith
  · push_neg at hsmall
    have h1 := hfar z hz hsmall.le
    have h2 : 0 ≤ dist z (X v S) := dist_nonneg
    have hε1 : ε ≤ 1 := by linarith
    nlinarith

/-- **Lemma B, uniform constant** over all (S, j). -/
theorem lemmaB_unif : ∃ κ > 0, ∀ (S : Finset (Fin 9)) (j : Fin 9), S.card = 5 → j ∈ S → ∀ z, Bary.InCell v j z →
    dist z (X v S) ^ 2 ≤ 1 - κ * dist z (X v (tcomp j S)) := by
  classical
  have h : ∀ p : Finset (Fin 9) × Fin 9, ∃ κ > 0, p.1.card = 5 → p.2 ∈ p.1 → ∀ z, Bary.InCell v p.2 z →
      dist z (X v p.1) ^ 2 ≤ 1 - κ * dist z (X v (tcomp p.2 p.1)) := by
    intro p
    by_cases hp : p.1.card = 5 ∧ p.2 ∈ p.1
    · obtain ⟨κ, hκ, hB⟩ := lemmaB v hv hp.1 hp.2
      exact ⟨κ, hκ, fun _ _ => hB⟩
    · exact ⟨1, one_pos, fun h1 h2 => absurd ⟨h1, h2⟩ hp⟩
  choose κ hκpos hκ using h
  obtain ⟨p₀, hp₀⟩ := Finite.exists_min κ
  refine ⟨κ p₀, hκpos p₀, fun S j hS hj z hz => ?_⟩
  have h1 := hκ (S, j) hS hj z hz
  have h2 := hp₀ (S, j)
  have hd : 0 ≤ dist z (X v (tcomp j S)) := dist_nonneg
  have : κ p₀ * dist z (X v (tcomp j S)) ≤ κ (S, j) * dist z (X v (tcomp j S)) :=
    mul_le_mul_of_nonneg_right h2 hd
  linarith

end Simplex

end B8
end Borsuk58

#print axioms Borsuk58.B8.local_coords
#print axioms Borsuk58.B8.lemmaB_unif
