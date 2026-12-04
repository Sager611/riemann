import LNB8G3

/-! # The top point of each row ⇐ splitting of sets containing a unit regular simplex (agent lean58)

RegSplitK n k: every compact K ⊂ ℝⁿ of diameter 1 containing k + 1 points pairwise at distance 1 splits
(RegSplit n = RegSplitK n n is Theorem B). At the top R² = (m-1)/(2m) of row m, the m contacts of an m-contact
representation are pairwise at distance 1 (Jung equality, rep_top); hence RegSplitK n (m - 1) removes the top point of
row m (rowOn_Icc_of_Ico). Interface for K_m-type results, no instance claimed for k < n: e.g. jung8's K₈ node is
RegSplitK 8 7, and borsuk8_iff_rowsK8 is the n = 8 frame with it. -/

namespace Borsuk58

variable {n : ℕ}

/-- Compact sets of diameter 1 containing k + 1 points pairwise at distance 1 split (Splits: a cover by n + 1 sets,
empty parts allowed, each trace of diameter < 1). -/
def RegSplitK (n k : ℕ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 →
  (∃ v : Fin (k + 1) → E n, (∀ i, v i ∈ K) ∧ ∀ i j, i ≠ j → dist (v i) (v j) = 1) → Splits n K

theorem regSplitK_self : RegSplitK n n ↔ RegSplit n := Iff.rfl

/-- More equidistant points: a weaker statement. -/
theorem RegSplitK.mono {k k' : ℕ} (hkk : k ≤ k') (h : RegSplitK n k) : RegSplitK n k' := by
  rintro K hK hd ⟨v, hvK, hv⟩
  refine h K hK hd ⟨fun i => v (Fin.castLE (by omega) i), fun i => hvK _, fun i j hij => hv _ _ ?_⟩
  intro h'
  exact hij (Fin.castLE_injective _ h')

/-- **Top of row m, explicit contacts.** If c = Σ w_a p_a (w > 0, Σ w = 1), |p_a - c| = R, the p_a lie in a set of
diameter ≤ 1 and R² ≥ (m-1)/(2m), then the given contacts are pairwise at distance 1 (Jung equality). -/
theorem contacts_top (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (c : E n) (R : ℝ) {m : ℕ}
    (p : Fin m → E n) (w : Fin m → ℝ) (hpK : ∀ a, p a ∈ K) (hpR : ∀ a, dist (p a) c = R) (hw : ∀ a, 0 < w a)
    (hw1 : ∑ a, w a = 1) (hpc : ∑ a, w a • p a = c) (hR : rowTop m ≤ R ^ 2) :
    ∀ a b, a ≠ b → dist (p a) (p b) = 1 := by
  have hpos : 0 < m := by
    rcases Nat.eq_zero_or_pos m with h0 | h0
    · subst h0; simp at hw1
    · exact h0
  have hpd : ∀ a b, dist (p a) (p b) ≤ 1 := fun a b =>
    (Metric.dist_le_diam_of_mem hK.isBounded (hpK a) (hpK b)).trans hd
  refine jung_eq_dist p w c R hw hw1 hpc hpR hpd ?_
  have hcs := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := w)
  rw [hw1, Finset.card_univ, Fintype.card_fin, one_pow] at hcs
  have hm : (0 : ℝ) < m := by exact_mod_cast hpos
  unfold rowTop at hR
  rw [div_le_iff₀ (by positivity)] at hR
  push_cast at hcs
  nlinarith

/-- **Top of row m.** If K (diameter ≤ 1) has an m-contact representation with R² ≥ (m-1)/(2m), then K contains m
points pairwise at distance 1 (the contacts of the representation, contacts_top). -/
theorem rep_top (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (c : E n) (R : ℝ) (m : ℕ)
    (h : ContactRep K c R m) (hR : rowTop m ≤ R ^ 2) :
    ∃ p : Fin m → E n, (∀ a, p a ∈ K) ∧ ∀ a b, a ≠ b → dist (p a) (p b) = 1 := by
  obtain ⟨p, w, -, hpK, hpR, hw, hw1, hpc⟩ := h
  exact ⟨p, hpK, contacts_top K hK hd c R p w hpK hpR hw hw1 hpc hR⟩

/-- **Removing the top point of row m** with RegSplitK n (m - 1). -/
theorem rowOn_Icc_of_Ico {m : ℕ} (hm : 1 ≤ m) {r₀ : ℝ} (hB : RegSplitK n (m - 1))
    (h : RowOn n m (Set.Ico r₀ (rowTop m))) : RowOn n m (Set.Icc r₀ (rowTop m)) := by
  intro K hK hd c R hmin hS hrep hminm
  rcases lt_or_eq_of_le hS.2 with hlt | heq
  · exact h K hK hd c R hmin ⟨hS.1, hlt⟩ hrep hminm
  · obtain ⟨p, hpK, hp⟩ := rep_top K hK hd.le c R m hrep heq.ge
    obtain ⟨k, rfl⟩ : ∃ k, m = k + 1 := ⟨m - 1, by omega⟩
    have hB' : RegSplitK n k := by simpa using hB
    exact hB' K hK hd ⟨p, hpK, hp⟩

theorem rowOn_Icc_iff_Ico {m : ℕ} (hm : 1 ≤ m) {r₀ : ℝ} (hB : RegSplitK n (m - 1)) :
    RowOn n m (Set.Icc r₀ (rowTop m)) ↔ RowOn n m (Set.Ico r₀ (rowTop m)) :=
  ⟨RowOn.mono Set.Ico_subset_Icc_self, rowOn_Icc_of_Ico hm hB⟩

/-- **n = 8 with a K₈ theorem** (jung8's node, open): rows 8 and 9 both lose their top point. -/
theorem borsuk8_iff_rowsK8 (hK8 : RegSplitK 8 7) : BorsukN 8 ↔
    RowOn 8 3 (Set.Icc (5/18) (1/3)) ∧ RowOn 8 4 (Set.Icc (5/18) (3/8)) ∧ RowOn 8 5 (Set.Icc (5/18) (2/5)) ∧
    RowOn 8 6 (Set.Icc (5/18) (5/12)) ∧ RowOn 8 7 (Set.Icc (5/18) (3/7)) ∧ RowOn 8 8 (Set.Ico (5/18) (7/16)) ∧
    RowOn 8 9 (Set.Ico (5/18) (4/9)) := by
  rw [borsuk8_iff_rowsB]
  have h8 := rowOn_Icc_iff_Ico (n := 8) (m := 8) (r₀ := 5/18) (by norm_num) hK8
  rw [rowTop_8] at h8
  rw [h8]

end Borsuk58

#print axioms Borsuk58.rep_top
#print axioms Borsuk58.rowOn_Icc_of_Ico
#print axioms Borsuk58.borsuk8_iff_rowsK8
