import LNB8G2

/-! # Theorem B for n = 8: the run-end tie-break (agent lean58; simplex8 proof.md §3)

The nearest-vertex cells of a unit regular 8-simplex have diameter exactly 1; their unit pairs are the critical pairs
(X S, X T), S ∩ T = {j}. Rule: runEnd S ∈ S with runEnd S + 1 ∉ S (cyclically); if S ∩ T = {j} and runEnd S = j then
runEnd T ≠ j. Parts (r > 0 small): F_j = (K ∩ cell_j minus the open balls B(X S, r), S ∈ 𝒮, j ∈ S, runEnd S ≠ j)
∪ (K ∩ closed balls B̄(X S, r), S ∈ 𝒮, runEnd S = j), 𝒮 = {S : |S| = 5, X S ∈ K}. Lemma B rules out unit pairs
between a ball and a cell; each F_j is compact without unit pairs, so diam F_j < 1. -/

open scoped InnerProductSpace

namespace Borsuk58
namespace B8

/-- A cyclic run-end of S (an element j ∈ S with j + 1 ∉ S, indices mod 9), if any. -/
noncomputable def runEnd (S : Finset (Fin 9)) : Fin 9 :=
  if h : ∃ j ∈ S, j + 1 ∉ S then Classical.choose h else 0

theorem runEnd_spec {S : Finset (Fin 9)} (hS : S.card = 5) : runEnd S ∈ S ∧ runEnd S + 1 ∉ S := by
  have hex : ∃ j ∈ S, j + 1 ∉ S := by
    by_contra hno
    push_neg at hno
    obtain ⟨j₀, hj₀⟩ : S.Nonempty := Finset.card_pos.mp (by rw [hS]; norm_num)
    have hall : ∀ k : ℕ, (⟨(j₀.val + k) % 9, Nat.mod_lt _ (by norm_num)⟩ : Fin 9) ∈ S := by
      intro k
      induction k with
      | zero =>
        have e : (⟨(j₀.val + 0) % 9, Nat.mod_lt _ (by norm_num)⟩ : Fin 9) = j₀ := by
          ext; simp only [add_zero]; exact Nat.mod_eq_of_lt j₀.isLt
        rw [e]; exact hj₀
      | succ k ih =>
        have h1 := hno _ ih
        have e : (⟨(j₀.val + (k + 1)) % 9, Nat.mod_lt _ (by norm_num)⟩ : Fin 9) =
            (⟨(j₀.val + k) % 9, Nat.mod_lt _ (by norm_num)⟩ : Fin 9) + 1 := by
          ext; simp only [Fin.val_add, Fin.val_one]; omega
        rw [e]; exact h1
    have huniv : S = Finset.univ := by
      apply Finset.eq_univ_of_forall
      intro i
      have h1 := hall ((i.val + 9 - j₀.val) % 9)
      have e : (⟨(j₀.val + (i.val + 9 - j₀.val) % 9) % 9, Nat.mod_lt _ (by norm_num)⟩ : Fin 9) = i := by
        ext; simp only; have := i.isLt; have := j₀.isLt; omega
      rwa [e] at h1
    rw [huniv, Finset.card_univ, Fintype.card_fin] at hS
    norm_num at hS
  unfold runEnd
  rw [dif_pos hex]
  exact Classical.choose_spec hex

/-- **The rule.** -/
theorem rule {S T : Finset (Fin 9)} (hS : S.card = 5) (hT : T.card = 5) {j : Fin 9} (hST : S ∩ T = {j})
    (hf : runEnd S = j) : runEnd T ≠ j := by
  intro hfT
  have hU : S ∪ T = Finset.univ := by
    apply Finset.eq_univ_of_card
    have := Finset.card_union_add_card_inter S T
    rw [hST, Finset.card_singleton, hS, hT] at this
    rw [Fintype.card_fin]; omega
  have h1 := (runEnd_spec hS).2
  have h2 := (runEnd_spec hT).2
  rw [hf] at h1
  rw [hfT] at h2
  have : j + 1 ∈ S ∪ T := by rw [hU]; exact Finset.mem_univ _
  rcases Finset.mem_union.mp this with h | h
  · exact h1 h
  · exact h2 h

theorem two_le_inter {S S' : Finset (Fin 9)} (hS : S.card = 5) (hS' : S'.card = 5) (hne : S ≠ S')
    (hf : runEnd S' = runEnd S) : 2 ≤ (S ∩ S').card := by
  set j := runEnd S
  have hjS := (runEnd_spec hS).1
  have hjS' : j ∈ S' := by rw [← hf]; exact (runEnd_spec hS').1
  have hj : j ∈ S ∩ S' := Finset.mem_inter.mpr ⟨hjS, hjS'⟩
  by_contra hlt
  push_neg at hlt
  have h1 : (S ∩ S').card = 1 := by
    have := Finset.card_pos.mpr ⟨j, hj⟩
    omega
  have h2 : S ∩ S' = {j} := by
    obtain ⟨a, ha⟩ := Finset.card_eq_one.mp h1
    rw [ha] at hj ⊢
    rw [Finset.mem_singleton.mp hj]
  exact rule hS hS' h2 rfl hf

theorem four_point_aux (p q d : E 8) :
    ‖d + p - q‖ ^ 2 = ‖p + d‖ ^ 2 + ‖q - d‖ ^ 2 - ‖d‖ ^ 2 - 2 * ⟪p, q⟫_ℝ := by
  rw [norm_sub_sq_real (d + p) q, norm_add_sq_real d p, norm_add_sq_real p d, norm_sub_sq_real q d, inner_add_left,
    real_inner_comm p d, real_inner_comm q d]
  ring

theorem four_point (y z a b : E 8) :
    dist y z ^ 2 = dist y b ^ 2 + dist z a ^ 2 - dist a b ^ 2 - 2 * ⟪y - a, z - b⟫_ℝ := by
  have e1 : y - z = (a - b) + (y - a) - (z - b) := by abel
  have e2 : y - b = (y - a) + (a - b) := by abel
  have e3 : z - a = (z - b) - (a - b) := by abel
  rw [dist_eq_norm, dist_eq_norm, dist_eq_norm, dist_eq_norm, e1, e2, e3]
  exact four_point_aux (y - a) (z - b) (a - b)

theorem diam_lt_one_of_compact {F : Set (E 8)} (hF : IsCompact F) (h : ∀ y ∈ F, ∀ z ∈ F, dist y z < 1) :
    Metric.diam F < 1 := by
  rcases F.eq_empty_or_nonempty with hFe | hFne
  · rw [hFe, Metric.diam_empty]; exact one_pos
  have hc : ContinuousOn (fun p : E 8 × E 8 => dist p.1 p.2) (F ×ˢ F) := continuous_dist.continuousOn
  obtain ⟨p, hp, hmax⟩ := (hF.prod hF).exists_isMaxOn (hFne.prod hFne) hc
  refine lt_of_le_of_lt (Metric.diam_le_of_forall_dist_le dist_nonneg fun y hy z hz => ?_) (h p.1 hp.1 p.2 hp.2)
  exact isMaxOn_iff.mp hmax (y, z) ⟨hy, hz⟩

/-- **Theorem B, n = 8.** -/
theorem reg8 : RegSplit 8 := by
  classical
  rintro K hK hdiam ⟨v, hvK, hv⟩
  obtain ⟨κ, hκ, hB⟩ := lemmaB_unif v hv
  have hKne : K.Nonempty := ⟨v 0, hvK 0⟩
  have hball : ∀ x ∈ K, ∀ y ∈ K, dist x y ≤ 1 := fun x hx y hy => by
    rw [← hdiam]; exact Metric.dist_le_diam_of_mem hK.isBounded hx hy
  -- radii for missing partners
  let q : Finset (Fin 9) → ℝ := fun S =>
    if X v (tcomp (runEnd S) S) ∈ K then 1 else 1 - √(1 - κ * Metric.infDist (X v (tcomp (runEnd S) S)) K)
  have hq : ∀ S, 0 < q S := by
    intro S
    simp only [q]
    split_ifs with h
    · exact one_pos
    · have hρ : 0 < Metric.infDist (X v (tcomp (runEnd S) S)) K :=
        (hK.isClosed.notMem_iff_infDist_pos hKne).mp h
      have : √(1 - κ * Metric.infDist (X v (tcomp (runEnd S) S)) K) < 1 :=
        (Real.sqrt_lt' one_pos).mpr (by nlinarith)
      linarith
  obtain ⟨S₀, hS₀⟩ := Finite.exists_min q
  set r : ℝ := min (min (1/16) (κ/2)) (q S₀) / 2 with hr
  have hr0 : 0 < r := by
    have := hq S₀
    rw [hr]; positivity
  have hr1 : r < 1/16 := by
    have h1 : min (min (1/16) (κ/2)) (q S₀) ≤ 1/16 := (min_le_left _ _).trans (min_le_left _ _)
    rw [hr]; linarith [hq S₀, (min_le_left _ _ : min (min (1/16 : ℝ) (κ/2)) (q S₀) ≤ min (1/16) (κ/2))]
  have hr2 : r < κ/2 := by
    have h1 : min (min (1/16) (κ/2)) (q S₀) ≤ κ/2 := (min_le_left _ _).trans (min_le_right _ _)
    have h0 : 0 < min (min (1/16) (κ/2)) (q S₀) := by
      have := hq S₀; refine lt_min (lt_min (by norm_num) (by linarith)) this
    rw [hr]; linarith
  have hr3 : ∀ S, r < q S := by
    intro S
    have h1 : min (min (1/16) (κ/2)) (q S₀) ≤ q S₀ := min_le_right _ _
    have h0 : 0 < min (min (1/16) (κ/2)) (q S₀) := by
      have := hq S₀; refine lt_min (lt_min (by norm_num) (by linarith)) this
    have := hS₀ S
    rw [hr]; linarith
  -- the parts
  let L : Fin 9 → Set (E 8) := fun j => {x | x ∈ K ∧ (∀ i, dist x (v j) ≤ dist x (v i)) ∧
    ∀ S : Finset (Fin 9), S.card = 5 → X v S ∈ K → j ∈ S → runEnd S ≠ j → r ≤ dist x (X v S)}
  let R : Fin 9 → Set (E 8) := fun j => {x | x ∈ K ∧ ∃ S : Finset (Fin 9), S.card = 5 ∧ X v S ∈ K ∧
    runEnd S = j ∧ dist x (X v S) ≤ r}
  refine ⟨fun j => L j ∪ R j, ?_, ?_⟩
  · -- cover
    intro x hx
    obtain ⟨j, hj⟩ := Finite.exists_min (fun i => dist x (v i))
    by_cases h : ∀ S : Finset (Fin 9), S.card = 5 → X v S ∈ K → j ∈ S → runEnd S ≠ j → r ≤ dist x (X v S)
    · exact Set.mem_iUnion.mpr ⟨j, Or.inl ⟨hx, hj, h⟩⟩
    · push_neg at h
      obtain ⟨S, hS, hSK, -, -, hd⟩ := h
      exact Set.mem_iUnion.mpr ⟨runEnd S, Or.inr ⟨hx, S, hS, hSK, rfl, hd.le⟩⟩
  · intro j
    -- closedness
    have hLc : IsClosed (L j) := by
      have h1 : IsClosed {x : E 8 | ∀ i, dist x (v j) ≤ dist x (v i)} := by
        simp only [Set.setOf_forall]
        exact isClosed_iInter fun i =>
          isClosed_le (continuous_id.dist continuous_const) (continuous_id.dist continuous_const)
      have h2 : IsClosed {x : E 8 | ∀ S : Finset (Fin 9), S.card = 5 → X v S ∈ K → j ∈ S → runEnd S ≠ j →
          r ≤ dist x (X v S)} := by
        simp only [Set.setOf_forall]
        exact isClosed_iInter fun S => isClosed_iInter fun _ => isClosed_iInter fun _ => isClosed_iInter fun _ =>
          isClosed_iInter fun _ => isClosed_le continuous_const (continuous_id.dist continuous_const)
      have e : L j = K ∩ ({x : E 8 | ∀ i, dist x (v j) ≤ dist x (v i)} ∩ {x : E 8 | ∀ S : Finset (Fin 9),
          S.card = 5 → X v S ∈ K → j ∈ S → runEnd S ≠ j → r ≤ dist x (X v S)}) := Set.ext fun x => Iff.rfl
      rw [e]; exact hK.isClosed.inter (h1.inter h2)
    have hRc : IsClosed (R j) := by
      have e : R j = K ∩ ⋃ S : Finset (Fin 9), {x : E 8 | (S.card = 5 ∧ X v S ∈ K ∧ runEnd S = j) ∧
          dist x (X v S) ≤ r} := by
        ext x; simp only [R, Set.mem_setOf_eq, Set.mem_inter_iff, Set.mem_iUnion]
        constructor
        · rintro ⟨hx, S, h1, h2, h3, h4⟩; exact ⟨hx, S, ⟨h1, h2, h3⟩, h4⟩
        · rintro ⟨hx, S, ⟨h1, h2, h3⟩, h4⟩; exact ⟨hx, S, h1, h2, h3, h4⟩
      rw [e]
      refine hK.isClosed.inter (isClosed_iUnion_of_finite fun S => ?_)
      by_cases hP : S.card = 5 ∧ X v S ∈ K ∧ runEnd S = j
      · have e2 : {x : E 8 | (S.card = 5 ∧ X v S ∈ K ∧ runEnd S = j) ∧ dist x (X v S) ≤ r} =
            {x | dist x (X v S) ≤ r} := by
          ext x; simp only [Set.mem_setOf_eq]; exact ⟨fun h => h.2, fun h => ⟨hP, h⟩⟩
        rw [e2]; exact isClosed_le (continuous_id.dist continuous_const) continuous_const
      · have e2 : {x : E 8 | (S.card = 5 ∧ X v S ∈ K ∧ runEnd S = j) ∧ dist x (X v S) ≤ r} = ∅ := by
          ext x; simp only [Set.mem_setOf_eq, Set.mem_empty_iff_false, iff_false, not_and]
          intro h; exact absurd h hP
        rw [e2]; exact isClosed_empty
    have hFc : IsCompact ((L j ∪ R j) ∩ K) := hK.inter_left (hLc.union hRc)
    -- no unit pairs
    have hcellL : ∀ x ∈ L j, Bary.InCell v j x := fun x hx =>
      ⟨fun i => hball x hx.1 (v i) (hvK i), hx.2.1⟩
    -- case (iii): a ball point and a cell point
    have hiii : ∀ y ∈ R j, ∀ z ∈ L j, dist y z < 1 := by
      rintro y ⟨hyK, S, hS, hSK, hSj, hyS⟩ z hz
      have hjS : j ∈ S := hSj ▸ (runEnd_spec hS).1
      set T := tcomp j S with hT
      have hT5 := tcomp_card hS hjS
      have hBz := hB S j hS hjS z (hcellL z hz)
      have hST : S ∩ T = {j} := tcomp_inter hjS
      have hdST : dist (X v S) (X v T) ^ 2 = 1 := by
        have := dist_X v hv hS hT5
        rw [hST, Finset.card_singleton] at this
        push_cast at this
        linarith
      by_cases hTK : X v T ∈ K
      · have hjT : j ∈ T := Finset.mem_insert_self j _
        have hfT : runEnd T ≠ j := rule hS hT5 hST hSj
        have hzT : r ≤ dist z (X v T) := hz.2.2 T hT5 hTK hjT hfT
        have hyT : dist y (X v T) ≤ 1 := hball y hyK _ hTK
        have h4 := four_point y z (X v S) (X v T)
        have hin : -⟪y - X v S, z - X v T⟫_ℝ ≤ dist y (X v S) * dist z (X v T) := by
          have := abs_real_inner_le_norm (y - X v S) (z - X v T)
          rw [← dist_eq_norm, ← dist_eq_norm] at this
          linarith [neg_abs_le (⟪y - X v S, z - X v T⟫_ℝ)]
        have hyz2 : dist y z ^ 2 < 1 := by
          have hw : 0 < dist z (X v T) := lt_of_lt_of_le hr0 hzT
          have hy2 : dist y (X v T) ^ 2 ≤ 1 := by nlinarith [dist_nonneg (x := y) (y := X v T)]
          have hp : dist y (X v S) * dist z (X v T) ≤ r * dist z (X v T) :=
            mul_le_mul_of_nonneg_right hyS dist_nonneg
          nlinarith
        nlinarith [dist_nonneg (x := y) (y := z)]
      · have hq' : q S = 1 - √(1 - κ * Metric.infDist (X v T) K) := by
          simp only [q, hSj, ← hT, if_neg hTK]
        have hρ : Metric.infDist (X v T) K ≤ dist z (X v T) := by
          rw [dist_comm]; exact Metric.infDist_le_dist_of_mem hz.1
        have hzS : dist z (X v S) ≤ √(1 - κ * Metric.infDist (X v T) K) := by
          apply Real.le_sqrt_of_sq_le
          have : κ * Metric.infDist (X v T) K ≤ κ * dist z (X v T) := mul_le_mul_of_nonneg_left hρ hκ.le
          linarith
        have h3 := hr3 S
        rw [hq'] at h3
        calc dist y z ≤ dist y (X v S) + dist (X v S) z := dist_triangle _ _ _
          _ ≤ r + √(1 - κ * Metric.infDist (X v T) K) := by rw [dist_comm (X v S) z]; linarith
          _ < 1 := by linarith
    refine diam_lt_one_of_compact hFc fun y hy z hz => ?_
    rcases hy.1 with hyL | hyR <;> rcases hz.1 with hzL | hzR
    · -- (i) both in the cell part
      by_contra hc
      push_neg at hc
      have h1 : dist y z = 1 := le_antisymm (hball y hy.2 z hz.2) hc
      obtain ⟨S, T, hS, hT, hST, rfl, rfl⟩ := (thmA8_geo v hv j _ _ (hcellL _ hyL) (hcellL _ hzL)).2 h1
      have hjS : j ∈ S := Finset.mem_of_mem_inter_left (hST ▸ Finset.mem_singleton_self j)
      have hjT : j ∈ T := Finset.mem_of_mem_inter_right (hST ▸ Finset.mem_singleton_self j)
      by_cases hf : runEnd S = j
      · have hfT := rule hS hT hST hf
        have := hzL.2.2 T hT hz.2 hjT hfT
        rw [dist_self] at this; linarith
      · have := hyL.2.2 S hS hy.2 hjS hf
        rw [dist_self] at this; linarith
    · rw [dist_comm]; exact hiii z hzR y hyL
    · exact hiii y hyR z hzL
    · -- (ii) two ball points
      obtain ⟨-, S, hS, hSK, hSj, hyS⟩ := hyR
      obtain ⟨-, S', hS', hS'K, hS'j, hzS'⟩ := hzR
      by_cases hSS : S = S'
      · subst hSS
        calc dist y z ≤ dist y (X v S) + dist (X v S) z := dist_triangle _ _ _
          _ ≤ r + r := by rw [dist_comm (X v S) z]; linarith
          _ < 1 := by linarith
      · have h2 := two_le_inter hS hS' hSS (by rw [hSj, hS'j])
        have hd := dist_X v hv hS hS'
        have h2' : (2 : ℝ) ≤ (S ∩ S').card := by exact_mod_cast h2
        have hd2 : dist (X v S) (X v S') ≤ 7/8 := by
          have : dist (X v S) (X v S') ^ 2 ≤ 3/4 := by linarith
          nlinarith [dist_nonneg (x := X v S) (y := X v S')]
        calc dist y z ≤ dist y (X v S) + dist (X v S) z := dist_triangle _ _ _
          _ ≤ dist y (X v S) + (dist (X v S) (X v S') + dist (X v S') z) := by
            linarith [dist_triangle (X v S) (X v S') z]
          _ ≤ r + (7/8 + r) := by rw [dist_comm (X v S') z]; linarith
          _ < 1 := by linarith

end B8

/-- **n = 8 with Theorem B.** Borsuk(8) ⟺ rows m = 3..8 on [5/18, (m-1)/(2m)] and the top row m = 9 on [5/18, 4/9). -/
theorem borsuk8_iff_rowsB : BorsukN 8 ↔
    RowOn 8 3 (Set.Icc (5/18) (1/3)) ∧ RowOn 8 4 (Set.Icc (5/18) (3/8)) ∧ RowOn 8 5 (Set.Icc (5/18) (2/5)) ∧
    RowOn 8 6 (Set.Icc (5/18) (5/12)) ∧ RowOn 8 7 (Set.Icc (5/18) (3/7)) ∧ RowOn 8 8 (Set.Icc (5/18) (7/16)) ∧
    RowOn 8 9 (Set.Ico (5/18) (4/9)) := by
  rw [borsukN_iff_rowsB (by norm_num : 0 < 8) B8.reg8]
  have hr : (((8 : ℕ) : ℝ) + 2) / (4 * (((8 : ℕ) : ℝ) + 1)) = 5 / 18 := by norm_num
  rw [hr]
  constructor
  · rintro ⟨H, H9⟩
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · simpa [rowTop_3] using H 3 (by norm_num) (by norm_num)
    · simpa [rowTop_4] using H 4 (by norm_num) (by norm_num)
    · simpa [rowTop_5] using H 5 (by norm_num) (by norm_num)
    · simpa [rowTop_6] using H 6 (by norm_num) (by norm_num)
    · simpa [rowTop_7] using H 7 (by norm_num) (by norm_num)
    · simpa [rowTop_8] using H 8 (by norm_num) (by norm_num)
    · simpa [rowTop_9] using H9
  · rintro ⟨h3, h4, h5, h6, h7, h8, h9⟩
    refine ⟨fun m hm3 hm8 => ?_, by simpa [rowTop_9] using h9⟩
    interval_cases m
    · simpa [rowTop_3] using h3
    · simpa [rowTop_4] using h4
    · simpa [rowTop_5] using h5
    · simpa [rowTop_6] using h6
    · simpa [rowTop_7] using h7
    · simpa [rowTop_8] using h8

end Borsuk58

#print axioms Borsuk58.B8.reg8
#print axioms Borsuk58.borsuk8_iff_rowsB
