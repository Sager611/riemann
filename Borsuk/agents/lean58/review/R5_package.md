# Review package R5 (lean58: LNTop — top point of each row), 2026-12-04T15:27:45.601Z
## Module doc
/-! # The top point of each row ⇐ splitting of sets containing a unit regular simplex (agent a research track)

RegSplitK n k: every compact K ⊂ ℝⁿ of diameter 1 containing k + 1 points pairwise at distance 1 splits
(RegSplit n = RegSplitK n n is Theorem B). At the top R² = (m-1)/(2m) of row m, the m contacts of an m-contact
representation are pairwise at distance 1 (Jung equality, rep_top); hence RegSplitK n (m - 1) removes the top point of
row m (rowOn_Icc_of_Ico). Interface for K_m-type results, no instance claimed for k < n: e.g. jung8's K₈ node is
RegSplitK 8 7, and borsuk8_iff_rowsK8 is the n = 8 frame with it. -/

namespace Borsuk58

## Shared definitions (reviewed in R1/R1b)
def ContactRep (K : Set (E n)) (c : E n) (R : ℝ) (m : ℕ) : Prop := ∃ (p : Fin m → E n) (w : Fin m → ℝ), AffineIndependent ℝ p ∧ (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧ (∀ a, 0 < w a) ∧ ∑ a, w a = 1 ∧ ∑ a, w a • p a = c
noncomputable def rowTop (m : ℕ) : ℝ := ((m : ℝ) - 1) / (2 * m)
def RowOn (n m : ℕ) (S : Set ℝ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R → R ^ 2 ∈ S → ContactRep K c R m → (∀ m', m' < m → ¬ ContactRep K c R m') → Splits n K
def RegSplit (n : ℕ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → (∃ v : Fin (n + 1) → E n, (∀ i, v i ∈ K) ∧ ∀ i j, i ≠ j → dist (v i) (v j) = 1) → Splits n K
borsuk8_iff_rowsB (reviewed R3): BorsukN 8 ↔ RowOn 8 3 (Icc (5/18) (1/3)) ∧ … ∧ RowOn 8 8 (Icc (5/18) (7/16)) ∧ RowOn 8 9 (Ico (5/18) (4/9)).
## LNTop.lean (proofs omitted; compiles, no sorry)
/-- Compact sets of diameter 1 containing k + 1 points pairwise at distance 1 split. -/
def RegSplitK (n k : ℕ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 →
  (∃ v : Fin (k + 1) → E n, (∀ i, v i ∈ K) ∧ ∀ i j, i ≠ j → dist (v i) (v j) = 1) → Splits n K

theorem regSplitK_self : RegSplitK n n ↔ RegSplit n := ...

/-- More equidistant points: a weaker statement. -/
theorem RegSplitK.mono {k k' : ℕ} (hkk : k ≤ k') (h : RegSplitK n k) : RegSplitK n k' := by ...

/-- **Top of row m.** An m-contact representation with R² ≥ (m-1)/(2m) of a set of diameter ≤ 1 consists of m points
pairwise at distance 1. -/
theorem rep_top (K : Set (E n)) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (c : E n) (R : ℝ) (m : ℕ)
    (h : ContactRep K c R m) (hR : rowTop m ≤ R ^ 2) :
    ∃ p : Fin m → E n, (∀ a, p a ∈ K) ∧ ∀ a b, a ≠ b → dist (p a) (p b) = 1 := by ...

/-- **Removing the top point of row m** with RegSplitK n (m - 1). -/
theorem rowOn_Icc_of_Ico {m : ℕ} (hm : 1 ≤ m) {r₀ : ℝ} (hB : RegSplitK n (m - 1))
    (h : RowOn n m (Set.Ico r₀ (rowTop m))) : RowOn n m (Set.Icc r₀ (rowTop m)) := by ...

theorem rowOn_Icc_iff_Ico {m : ℕ} (hm : 1 ≤ m) {r₀ : ℝ} (hB : RegSplitK n (m - 1)) :
    RowOn n m (Set.Icc r₀ (rowTop m)) ↔ RowOn n m (Set.Ico r₀ (rowTop m)) := ...

/-- **n = 8 with a K₈ theorem** (jung8's node, open): rows 8 and 9 both lose their top point. -/
theorem borsuk8_iff_rowsK8 (hK8 : RegSplitK 8 7) : BorsukN 8 ↔
    RowOn 8 3 (Set.Icc (5/18) (1/3)) ∧ RowOn 8 4 (Set.Icc (5/18) (3/8)) ∧ RowOn 8 5 (Set.Icc (5/18) (2/5)) ∧
    RowOn 8 6 (Set.Icc (5/18) (5/12)) ∧ RowOn 8 7 (Set.Icc (5/18) (3/7)) ∧ RowOn 8 8 (Set.Ico (5/18) (7/16)) ∧
    RowOn 8 9 (Set.Ico (5/18) (4/9)) := by ...

## #print axioms
'Borsuk58.rep_top' depends on axioms: [propext, Classical.choice, Quot.sound]
'Borsuk58.rowOn_Icc_of_Ico' depends on axioms: [propext, Classical.choice, Quot.sound]
'Borsuk58.borsuk8_iff_rowsK8' depends on axioms: [propext,
 Classical.choice,
 Quot.sound,
 Borsuk58.ThmA.bbo8._native.native_decide.ax_1_1]
resource wrapper: peak [measurement omitted], rc 0, 53 s

