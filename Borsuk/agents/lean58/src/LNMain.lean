import LNCone

/-! # Borsuk's conjecture in ℝ⁵–ℝ⁸: the Lean frame (agent lean58)

For every n ≥ 1 (borsukN_iff_rows): Borsuk(n) ⟺ the rows m = 3..n+1, each on [r₀(n), (m-1)/(2m)], with the low
threshold r₀(n) = (n+2)/(4(n+1)) discharged by central simplex cones (Cone.low_regime). Here a row is
RowOn n m S: every compact K ⊂ ℝⁿ of diameter 1 whose smallest enclosing ball B(c, R) has R² ∈ S and minimal contact
number m splits into n + 1 parts of diameter < 1. Explicit forms for n = 5, 6, 7, 8 below; with Theorem B
(RegSplit n) the top row is half-open (borsukN_iff_rowsB). -/

namespace Borsuk58

theorem quarter_lt (n : ℕ) : (1 : ℝ) / 4 < ((n : ℝ) + 2) / (4 * ((n : ℝ) + 1)) := by
  rw [div_lt_div_iff₀ (by norm_num) (by positivity)]
  nlinarith

/-- **Borsuk(n) ⟺ rows** (n ≥ 1), low regime discharged. -/
theorem borsukN_iff_rows {n : ℕ} (hn : 0 < n) : BorsukN n ↔ Rows n (((n : ℝ) + 2) / (4 * ((n : ℝ) + 1))) :=
  borsukN_iff_rows_of_low _ (quarter_lt n) (Cone.low_regime hn)

/-- **Borsuk(n) ⟺ rows with the Jung point removed**, given Theorem B in dimension n. -/
theorem borsukN_iff_rowsB {n : ℕ} (hn : 0 < n) (hB : RegSplit n) :
    BorsukN n ↔ RowsB n (((n : ℝ) + 2) / (4 * ((n : ℝ) + 1))) :=
  borsukN_iff_rowsB_of_low _ (quarter_lt n) (Cone.low_regime hn) hB

theorem rowTop_3 : rowTop 3 = 1 / 3 := by norm_num [rowTop]
theorem rowTop_4 : rowTop 4 = 3 / 8 := by norm_num [rowTop]
theorem rowTop_5 : rowTop 5 = 2 / 5 := by norm_num [rowTop]
theorem rowTop_6 : rowTop 6 = 5 / 12 := by norm_num [rowTop]
theorem rowTop_7 : rowTop 7 = 3 / 7 := by norm_num [rowTop]
theorem rowTop_8 : rowTop 8 = 7 / 16 := by norm_num [rowTop]
theorem rowTop_9 : rowTop 9 = 4 / 9 := by norm_num [rowTop]

/-- **n = 5.** Borsuk(5) ⟺ rows m = 3, 4, 5, 6 on [7/24, 1/3], [7/24, 3/8], [7/24, 2/5], [7/24, 5/12]. -/
theorem borsuk5_iff_rows : BorsukN 5 ↔
    RowOn 5 3 (Set.Icc (7/24) (1/3)) ∧ RowOn 5 4 (Set.Icc (7/24) (3/8)) ∧ RowOn 5 5 (Set.Icc (7/24) (2/5)) ∧
    RowOn 5 6 (Set.Icc (7/24) (5/12)) := by
  rw [borsukN_iff_rows (by norm_num : 0 < 5)]
  have hr : (((5 : ℕ) : ℝ) + 2) / (4 * (((5 : ℕ) : ℝ) + 1)) = 7 / 24 := by norm_num
  rw [hr]
  constructor
  · intro H
    refine ⟨?_, ?_, ?_, ?_⟩
    · simpa [rowTop_3] using H 3 (by norm_num) (by norm_num)
    · simpa [rowTop_4] using H 4 (by norm_num) (by norm_num)
    · simpa [rowTop_5] using H 5 (by norm_num) (by norm_num)
    · simpa [rowTop_6] using H 6 (by norm_num) (by norm_num)
  · rintro ⟨h3, h4, h5, h6⟩ m hm3 hm6
    interval_cases m
    · simpa [rowTop_3] using h3
    · simpa [rowTop_4] using h4
    · simpa [rowTop_5] using h5
    · simpa [rowTop_6] using h6

/-- **n = 6.** Borsuk(6) ⟺ rows m = 3..7 on [2/7, (m-1)/(2m)]. -/
theorem borsuk6_iff_rows : BorsukN 6 ↔
    RowOn 6 3 (Set.Icc (2/7) (1/3)) ∧ RowOn 6 4 (Set.Icc (2/7) (3/8)) ∧ RowOn 6 5 (Set.Icc (2/7) (2/5)) ∧
    RowOn 6 6 (Set.Icc (2/7) (5/12)) ∧ RowOn 6 7 (Set.Icc (2/7) (3/7)) := by
  rw [borsukN_iff_rows (by norm_num : 0 < 6)]
  have hr : (((6 : ℕ) : ℝ) + 2) / (4 * (((6 : ℕ) : ℝ) + 1)) = 2 / 7 := by norm_num
  rw [hr]
  constructor
  · intro H
    refine ⟨?_, ?_, ?_, ?_, ?_⟩
    · simpa [rowTop_3] using H 3 (by norm_num) (by norm_num)
    · simpa [rowTop_4] using H 4 (by norm_num) (by norm_num)
    · simpa [rowTop_5] using H 5 (by norm_num) (by norm_num)
    · simpa [rowTop_6] using H 6 (by norm_num) (by norm_num)
    · simpa [rowTop_7] using H 7 (by norm_num) (by norm_num)
  · rintro ⟨h3, h4, h5, h6, h7⟩ m hm3 hm7
    interval_cases m
    · simpa [rowTop_3] using h3
    · simpa [rowTop_4] using h4
    · simpa [rowTop_5] using h5
    · simpa [rowTop_6] using h6
    · simpa [rowTop_7] using h7

/-- **n = 7.** Borsuk(7) ⟺ rows m = 3..8 on [9/32, (m-1)/(2m)]. -/
theorem borsuk7_iff_rows : BorsukN 7 ↔
    RowOn 7 3 (Set.Icc (9/32) (1/3)) ∧ RowOn 7 4 (Set.Icc (9/32) (3/8)) ∧ RowOn 7 5 (Set.Icc (9/32) (2/5)) ∧
    RowOn 7 6 (Set.Icc (9/32) (5/12)) ∧ RowOn 7 7 (Set.Icc (9/32) (3/7)) ∧ RowOn 7 8 (Set.Icc (9/32) (7/16)) := by
  rw [borsukN_iff_rows (by norm_num : 0 < 7)]
  have hr : (((7 : ℕ) : ℝ) + 2) / (4 * (((7 : ℕ) : ℝ) + 1)) = 9 / 32 := by norm_num
  rw [hr]
  constructor
  · intro H
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    · simpa [rowTop_3] using H 3 (by norm_num) (by norm_num)
    · simpa [rowTop_4] using H 4 (by norm_num) (by norm_num)
    · simpa [rowTop_5] using H 5 (by norm_num) (by norm_num)
    · simpa [rowTop_6] using H 6 (by norm_num) (by norm_num)
    · simpa [rowTop_7] using H 7 (by norm_num) (by norm_num)
    · simpa [rowTop_8] using H 8 (by norm_num) (by norm_num)
  · rintro ⟨h3, h4, h5, h6, h7, h8⟩ m hm3 hm8
    interval_cases m
    · simpa [rowTop_3] using h3
    · simpa [rowTop_4] using h4
    · simpa [rowTop_5] using h5
    · simpa [rowTop_6] using h6
    · simpa [rowTop_7] using h7
    · simpa [rowTop_8] using h8

/-- **n = 8.** Borsuk(8) ⟺ rows m = 3..9 on [5/18, (m-1)/(2m)]. -/
theorem borsuk8_iff_rows : BorsukN 8 ↔
    RowOn 8 3 (Set.Icc (5/18) (1/3)) ∧ RowOn 8 4 (Set.Icc (5/18) (3/8)) ∧ RowOn 8 5 (Set.Icc (5/18) (2/5)) ∧
    RowOn 8 6 (Set.Icc (5/18) (5/12)) ∧ RowOn 8 7 (Set.Icc (5/18) (3/7)) ∧ RowOn 8 8 (Set.Icc (5/18) (7/16)) ∧
    RowOn 8 9 (Set.Icc (5/18) (4/9)) := by
  rw [borsukN_iff_rows (by norm_num : 0 < 8)]
  have hr : (((8 : ℕ) : ℝ) + 2) / (4 * (((8 : ℕ) : ℝ) + 1)) = 5 / 18 := by norm_num
  rw [hr]
  constructor
  · intro H
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · simpa [rowTop_3] using H 3 (by norm_num) (by norm_num)
    · simpa [rowTop_4] using H 4 (by norm_num) (by norm_num)
    · simpa [rowTop_5] using H 5 (by norm_num) (by norm_num)
    · simpa [rowTop_6] using H 6 (by norm_num) (by norm_num)
    · simpa [rowTop_7] using H 7 (by norm_num) (by norm_num)
    · simpa [rowTop_8] using H 8 (by norm_num) (by norm_num)
    · simpa [rowTop_9] using H 9 (by norm_num) (by norm_num)
  · rintro ⟨h3, h4, h5, h6, h7, h8, h9⟩ m hm3 hm9
    interval_cases m
    · simpa [rowTop_3] using h3
    · simpa [rowTop_4] using h4
    · simpa [rowTop_5] using h5
    · simpa [rowTop_6] using h6
    · simpa [rowTop_7] using h7
    · simpa [rowTop_8] using h8
    · simpa [rowTop_9] using h9

end Borsuk58

#print axioms Borsuk58.borsukN_iff_rows
#print axioms Borsuk58.borsukN_iff_rowsB
#print axioms Borsuk58.borsuk5_iff_rows
#print axioms Borsuk58.borsuk6_iff_rows
#print axioms Borsuk58.borsuk7_iff_rows
#print axioms Borsuk58.borsuk8_iff_rows
