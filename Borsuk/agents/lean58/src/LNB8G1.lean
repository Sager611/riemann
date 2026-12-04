import LNBary
import LNB8A

/-! # Theorem A(8), geometric form (agent lean58)

For a unit regular simplex v₀, …, v₈ in ℝ⁸: the critical points X S = pt v (crit S), crit S = 1/3 on S, -1/6 off S
(|S| = 5). thmA8_geo: two points of the cell of v_j inside all unit balls are at distance ≤ 1, and at distance 1 only if
they are X S, X T with |S| = |T| = 5, S ∩ T = {j}. -/

open scoped InnerProductSpace

namespace Borsuk58
namespace B8

/-- crit S: 1/3 on S, -1/6 off S. -/
noncomputable def crit (S : Finset (Fin 9)) (i : Fin 9) : ℝ := if i ∈ S then 1/3 else -1/6

theorem sum_ind (S : Finset (Fin 9)) (c : ℝ) : ∑ i, (if i ∈ S then c else 0) = S.card * c := by
  rw [Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]

theorem crit_sum (S : Finset (Fin 9)) : ∑ i, crit S i = (S.card : ℝ) / 2 - 3/2 := by
  have e : ∀ i, crit S i = -1/6 + (if i ∈ S then 1/2 else 0) := by
    intro i; unfold crit; split_ifs <;> norm_num
  simp only [e, Finset.sum_add_distrib, sum_ind, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
    nsmul_eq_mul]
  push_cast; ring

theorem crit_sum5 {S : Finset (Fin 9)} (hS : S.card = 5) : ∑ i, crit S i = 1 := by
  rw [crit_sum, hS]; norm_num

theorem crit_sq_sum (S : Finset (Fin 9)) : ∑ i, crit S i ^ 2 = 1/4 + (S.card : ℝ) / 12 := by
  have e : ∀ i, crit S i ^ 2 = 1/36 + (if i ∈ S then 1/12 else 0) := by
    intro i; unfold crit; split_ifs <;> norm_num
  simp only [e, Finset.sum_add_distrib, sum_ind, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
    nsmul_eq_mul]
  push_cast; ring

theorem crit_diff_sq (S S' : Finset (Fin 9)) :
    ∑ i, (crit S i - crit S' i) ^ 2 = ((S.card : ℝ) + S'.card - 2 * (S ∩ S').card) / 4 := by
  have e : ∀ i, (crit S i - crit S' i) ^ 2
      = (if i ∈ S then 1/4 else 0) + (if i ∈ S' then 1/4 else 0) - 2 * (if i ∈ S ∩ S' then 1/4 else 0) := by
    intro i
    unfold crit
    by_cases h1 : i ∈ S <;> by_cases h2 : i ∈ S' <;> simp [h1, h2] <;> norm_num
  simp only [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, sum_ind]
  ring

theorem crit_le (S : Finset (Fin 9)) (i : Fin 9) : crit S i ≤ 1/3 := by
  unfold crit; split_ifs <;> norm_num

theorem crit_ge (S : Finset (Fin 9)) (i : Fin 9) : -1/6 ≤ crit S i := by
  unfold crit; split_ifs <;> norm_num

theorem mem_iff_crit {S : Finset (Fin 9)} {i : Fin 9} : i ∈ S ↔ crit S i = 1/3 := by
  unfold crit; split_ifs with h <;> simp [h] <;> norm_num

section Simplex

variable (v : Fin 9 → E 8) (hv : ∀ i j, i ≠ j → dist (v i) (v j) = 1)
include hv

/-- The critical point X S. -/
noncomputable def X (S : Finset (Fin 9)) : E 8 := Bary.pt v (crit S)

omit hv in
theorem X_def (S : Finset (Fin 9)) : X v S = Bary.pt v (crit S) := rfl

theorem X_mem_cell {S : Finset (Fin 9)} (hS : S.card = 5) {j : Fin 9} (hj : j ∈ S) : Bary.InCell v j (X v S) := by
  refine Bary.cell_of_coords v hv (crit S) (crit_sum5 hS) j (fun i => ?_) (fun i => ?_)
  · have : crit S j = 1/3 := mem_iff_crit.mp hj
    rw [this]; exact crit_le S i
  · rw [crit_sq_sum, hS]; have := crit_ge S i; push_cast; linarith

theorem X_inj {S S' : Finset (Fin 9)} (hS : S.card = 5) (hS' : S'.card = 5) (h : X v S = X v S') : S = S' := by
  have h1 := Bary.pt_inj v hv _ _ (crit_sum5 hS) (crit_sum5 hS') h
  ext i
  rw [mem_iff_crit, mem_iff_crit, h1]

theorem dist_X {S S' : Finset (Fin 9)} (hS : S.card = 5) (hS' : S'.card = 5) :
    2 * dist (X v S) (X v S') ^ 2 = (10 - 2 * ((S ∩ S').card : ℝ)) / 4 := by
  rw [X_def, X_def, Bary.dist_pt v hv _ _ (crit_sum5 hS) (crit_sum5 hS'), crit_diff_sq, hS, hS']
  push_cast; ring

/-- **Theorem A(8), geometric form.** -/
theorem thmA8_geo (j : Fin 9) (y z : E 8) (hy : Bary.InCell v j y) (hz : Bary.InCell v j z) :
    dist y z ≤ 1 ∧ (dist y z = 1 → ∃ S T : Finset (Fin 9), S.card = 5 ∧ T.card = 5 ∧ S ∩ T = {j} ∧
      y = X v S ∧ z = X v T) := by
  classical
  obtain ⟨l, hl1, rfl⟩ := Bary.exists_pt v hv (by norm_num) y
  obtain ⟨m, hm1, rfl⟩ := Bary.exists_pt v hv (by norm_num) z
  obtain ⟨hlmax, hlball⟩ := Bary.cell_coords v hv l hl1 j hy
  obtain ⟨hmmax, hmball⟩ := Bary.cell_coords v hv m hm1 j hz
  set σ := Equiv.swap (0 : Fin 9) j with hσ
  have hPl := Bary.inP_swap l hl1 j hlmax hlball
  have hPm := Bary.inP_swap m hm1 j hmmax hmball
  obtain ⟨hA, hEq⟩ := ThmA.thmA8 hPl hPm
  have hsw : ∑ i, (l (σ i) - m (σ i)) ^ 2 = ∑ i, (l i - m i) ^ 2 :=
    Equiv.sum_comp σ (fun i => (l i - m i) ^ 2)
  rw [hsw] at hA hEq
  have hd := Bary.dist_pt v hv l m hl1 hm1
  refine ⟨?_, fun h1 => ?_⟩
  · by_contra hc
    push_neg at hc
    nlinarith
  · have h2 : ∑ i, (l i - m i) ^ 2 = 2 := by rw [h1] at hd; linarith
    obtain ⟨h0l, h0m, hk⟩ := hEq h2
    have hval : ∀ i, (l (σ i) = 1/3 ∧ m (σ i) = 1/3 ∧ i = 0) ∨ (l (σ i) = 1/3 ∧ m (σ i) = -1/6) ∨
        (l (σ i) = -1/6 ∧ m (σ i) = 1/3) := by
      intro i
      refine Fin.cases ?_ (fun k => ?_) i
      · exact Or.inl ⟨h0l, h0m, rfl⟩
      · rcases hk k with h | h
        · exact Or.inr (Or.inl h)
        · exact Or.inr (Or.inr h)
    let S' := Finset.univ.filter (fun i => l (σ i) = 1/3)
    let T' := Finset.univ.filter (fun i => m (σ i) = 1/3)
    have hl' : ∀ i, l (σ i) = crit S' i := by
      intro i
      unfold crit
      by_cases h : l (σ i) = 1/3
      · have hi : i ∈ S' := Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩
        rw [if_pos hi]; exact h
      · have hi : i ∉ S' := fun hi => h (Finset.mem_filter.mp hi).2
        rw [if_neg hi]
        rcases hval i with h' | h' | h'
        · exact absurd h'.1 h
        · exact absurd h'.1 h
        · exact h'.1
    have hm' : ∀ i, m (σ i) = crit T' i := by
      intro i
      unfold crit
      by_cases h : m (σ i) = 1/3
      · have hi : i ∈ T' := Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩
        rw [if_pos hi]; exact h
      · have hi : i ∉ T' := fun hi => h (Finset.mem_filter.mp hi).2
        rw [if_neg hi]
        rcases hval i with h' | h' | h'
        · exact absurd h'.2.1 h
        · exact h'.2
        · exact absurd h'.2 h
    have hST' : S' ∩ T' = {0} := by
      ext i
      simp only [Finset.mem_inter, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_singleton, S', T']
      constructor
      · rintro ⟨h1, h2⟩
        rcases hval i with h' | h' | h'
        · exact h'.2.2
        · rw [h'.2] at h2; norm_num at h2
        · rw [h'.1] at h1; norm_num at h1
      · rintro rfl; exact ⟨h0l, h0m⟩
    have hcard : ∀ (U : Finset (Fin 9)) (f : Fin 9 → ℝ), ∑ i, f i = 1 → (∀ i, f (σ i) = crit U i) → U.card = 5 := by
      intro U f hf hfU
      have h1 : ∑ i, crit U i = 1 := by
        rw [← Finset.sum_congr rfl (fun i _ => hfU i), Equiv.sum_comp σ f, hf]
      rw [crit_sum] at h1
      have h2 : (U.card : ℝ) = 5 := by linarith
      exact_mod_cast h2
    have hcS' := hcard S' l hl1 hl'
    have hcT' := hcard T' m hm1 hm'
    have hσσ : ∀ i, σ (σ i) = i := fun i => Equiv.swap_apply_self _ _ _
    have hmap : ∀ (U : Finset (Fin 9)) (i : Fin 9), i ∈ U.map σ.toEmbedding ↔ σ i ∈ U := by
      intro U i
      rw [Finset.mem_map_equiv]
      simp [hσ, Equiv.symm_swap]
    have hcritmap : ∀ (U : Finset (Fin 9)) (i : Fin 9), crit (U.map σ.toEmbedding) i = crit U (σ i) := by
      intro U i
      unfold crit
      rw [if_congr (hmap U i) rfl rfl]
    refine ⟨S'.map σ.toEmbedding, T'.map σ.toEmbedding, by rw [Finset.card_map, hcS'],
      by rw [Finset.card_map, hcT'], ?_, ?_, ?_⟩
    · rw [← Finset.map_inter, hST', Finset.map_singleton]
      simp [hσ]
    · rw [X_def]; congr 1; funext i
      rw [hcritmap, ← hl', hσσ]
    · rw [X_def]; congr 1; funext i
      rw [hcritmap, ← hm', hσσ]

end Simplex

end B8
end Borsuk58

#print axioms Borsuk58.B8.thmA8_geo
#print axioms Borsuk58.B8.dist_X
#print axioms Borsuk58.B8.X_mem_cell
