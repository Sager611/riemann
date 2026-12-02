import L7DRObl
import L7Final
import L7DRQ
import L7DRC_0
import L7DRT_0_0
import L7DRT_0_1
import L7DRT_0_2
import L7DRT_0_3
import L7DRT_0_4
import L7DRC_1
import L7DRT_1_0
import L7DRT_1_1
import L7DRT_1_2
import L7DRT_1_3
import L7DRT_1_4
import L7DRC_2
import L7DRT_2_0
import L7DRT_2_1
import L7DRT_2_2
import L7DRT_2_3
import L7DRT_2_4
import L7DRC_3
import L7DRT_3_0
import L7DRT_3_1
import L7DRT_3_2
import L7DRT_3_3
import L7DRT_3_4
import L7DRC_4
import L7DRT_4_0
import L7DRT_4_1
import L7DRT_4_2
import L7DRT_4_3
import L7DRT_4_4
import L7DRC_5
import L7DRT_5_0
import L7DRT_5_1
import L7DRT_5_2
import L7DRT_5_3
import L7DRT_5_4
import L7DRC_6
import L7DRT_6_0
import L7DRT_6_1
import L7DRT_6_2
import L7DRT_6_3
import L7DRT_6_4
import L7DRC_7
import L7DRT_7_0
import L7DRT_7_1
import L7DRT_7_2
import L7DRT_7_3
import L7DRT_7_4
import L7DRC_8
import L7DRT_8_0
import L7DRT_8_1
import L7DRT_8_2
import L7DRT_8_3
import L7DRT_8_4
import L7DRC_9
import L7DRT_9_0
import L7DRT_9_1
import L7DRT_9_2
import L7DRT_9_3
import L7DRT_9_4
import L7DRC_10
import L7DRT_10_0
import L7DRT_10_1
import L7DRT_10_2
import L7DRT_10_3
import L7DRT_10_4
import L7DRC_11
import L7DRT_11_0
import L7DRT_11_1
import L7DRT_11_2
import L7DRT_11_3
import L7DRT_11_4
import L7DRC_12
import L7DRT_12_0
import L7DRT_12_1
import L7DRT_12_2
import L7DRT_12_3
import L7DRT_12_4
import L7DRC_13
import L7DRT_13_0
import L7DRT_13_1
import L7DRT_13_2
import L7DRT_13_3
import L7DRT_13_4
import L7DRC_14
import L7DRT_14_0
import L7DRT_14_1
import L7DRT_14_2
import L7DRT_14_3
import L7DRT_14_4

/-! # Band5 and Borsuk(4) ⟺ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) in Lean (agent lean7): final assembly

DRObl from dr5's certificates: the DR5Q facts (one native_decide), 15 cover files (L7DRC_j) and 75 tree files
(L7DRT_j_i), each checked by native_decide; soundness of the checkers: L7DRSound, L7CovSound; the real side:
L7DRMain, L7DRObl. T4hAll, PowDelta5: L7Final. -/

namespace DRC

/-- The DR5Q facts used by DRObl. -/
def qdOK (Q : QData) : Bool :=
  decide (Q.D ≤ 205/277) && decide (Q.dirs.length = 65) && slicesOK Q &&
  (List.range 15).all (fun j => boundsOK Q j && decide ((Q.slices.getD j slice0).beta.length = 65))

theorem qd_ok : qdOK qd = true := by native_decide

theorem covers_ok (j : ℕ) (hj : j < 15) : ∃ txt, coverOK qd j txt = true := by
  interval_cases j
  · exact ⟨_, cover_ok_0⟩
  · exact ⟨_, cover_ok_1⟩
  · exact ⟨_, cover_ok_2⟩
  · exact ⟨_, cover_ok_3⟩
  · exact ⟨_, cover_ok_4⟩
  · exact ⟨_, cover_ok_5⟩
  · exact ⟨_, cover_ok_6⟩
  · exact ⟨_, cover_ok_7⟩
  · exact ⟨_, cover_ok_8⟩
  · exact ⟨_, cover_ok_9⟩
  · exact ⟨_, cover_ok_10⟩
  · exact ⟨_, cover_ok_11⟩
  · exact ⟨_, cover_ok_12⟩
  · exact ⟨_, cover_ok_13⟩
  · exact ⟨_, cover_ok_14⟩

theorem trees_ok (j : ℕ) (hj : j < 15) (i : Fin 5) : ∃ F, treeFileOK qd j i F = true := by
  interval_cases j <;> fin_cases i
  · exact ⟨_, tree_ok_0_0⟩
  · exact ⟨_, tree_ok_0_1⟩
  · exact ⟨_, tree_ok_0_2⟩
  · exact ⟨_, tree_ok_0_3⟩
  · exact ⟨_, tree_ok_0_4⟩
  · exact ⟨_, tree_ok_1_0⟩
  · exact ⟨_, tree_ok_1_1⟩
  · exact ⟨_, tree_ok_1_2⟩
  · exact ⟨_, tree_ok_1_3⟩
  · exact ⟨_, tree_ok_1_4⟩
  · exact ⟨_, tree_ok_2_0⟩
  · exact ⟨_, tree_ok_2_1⟩
  · exact ⟨_, tree_ok_2_2⟩
  · exact ⟨_, tree_ok_2_3⟩
  · exact ⟨_, tree_ok_2_4⟩
  · exact ⟨_, tree_ok_3_0⟩
  · exact ⟨_, tree_ok_3_1⟩
  · exact ⟨_, tree_ok_3_2⟩
  · exact ⟨_, tree_ok_3_3⟩
  · exact ⟨_, tree_ok_3_4⟩
  · exact ⟨_, tree_ok_4_0⟩
  · exact ⟨_, tree_ok_4_1⟩
  · exact ⟨_, tree_ok_4_2⟩
  · exact ⟨_, tree_ok_4_3⟩
  · exact ⟨_, tree_ok_4_4⟩
  · exact ⟨_, tree_ok_5_0⟩
  · exact ⟨_, tree_ok_5_1⟩
  · exact ⟨_, tree_ok_5_2⟩
  · exact ⟨_, tree_ok_5_3⟩
  · exact ⟨_, tree_ok_5_4⟩
  · exact ⟨_, tree_ok_6_0⟩
  · exact ⟨_, tree_ok_6_1⟩
  · exact ⟨_, tree_ok_6_2⟩
  · exact ⟨_, tree_ok_6_3⟩
  · exact ⟨_, tree_ok_6_4⟩
  · exact ⟨_, tree_ok_7_0⟩
  · exact ⟨_, tree_ok_7_1⟩
  · exact ⟨_, tree_ok_7_2⟩
  · exact ⟨_, tree_ok_7_3⟩
  · exact ⟨_, tree_ok_7_4⟩
  · exact ⟨_, tree_ok_8_0⟩
  · exact ⟨_, tree_ok_8_1⟩
  · exact ⟨_, tree_ok_8_2⟩
  · exact ⟨_, tree_ok_8_3⟩
  · exact ⟨_, tree_ok_8_4⟩
  · exact ⟨_, tree_ok_9_0⟩
  · exact ⟨_, tree_ok_9_1⟩
  · exact ⟨_, tree_ok_9_2⟩
  · exact ⟨_, tree_ok_9_3⟩
  · exact ⟨_, tree_ok_9_4⟩
  · exact ⟨_, tree_ok_10_0⟩
  · exact ⟨_, tree_ok_10_1⟩
  · exact ⟨_, tree_ok_10_2⟩
  · exact ⟨_, tree_ok_10_3⟩
  · exact ⟨_, tree_ok_10_4⟩
  · exact ⟨_, tree_ok_11_0⟩
  · exact ⟨_, tree_ok_11_1⟩
  · exact ⟨_, tree_ok_11_2⟩
  · exact ⟨_, tree_ok_11_3⟩
  · exact ⟨_, tree_ok_11_4⟩
  · exact ⟨_, tree_ok_12_0⟩
  · exact ⟨_, tree_ok_12_1⟩
  · exact ⟨_, tree_ok_12_2⟩
  · exact ⟨_, tree_ok_12_3⟩
  · exact ⟨_, tree_ok_12_4⟩
  · exact ⟨_, tree_ok_13_0⟩
  · exact ⟨_, tree_ok_13_1⟩
  · exact ⟨_, tree_ok_13_2⟩
  · exact ⟨_, tree_ok_13_3⟩
  · exact ⟨_, tree_ok_13_4⟩
  · exact ⟨_, tree_ok_14_0⟩
  · exact ⟨_, tree_ok_14_1⟩
  · exact ⟨_, tree_ok_14_2⟩
  · exact ⟨_, tree_ok_14_3⟩
  · exact ⟨_, tree_ok_14_4⟩

/-- **DRObl** (the deep rest of the upper five-contact band) from dr5's certificates. -/
theorem drObl : Settle4.DRObl := by
  have h := qd_ok
  simp only [qdOK, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true, List.mem_range] at h
  obtain ⟨⟨⟨hD, hdl⟩, hsl⟩, hall⟩ := h
  have hD' : (qd.D : ℝ) ≤ 205/277 := by
    have h1 : ((qd.D : ℚ) : ℝ) ≤ ((205/277 : ℚ) : ℝ) := Rat.cast_le.mpr hD
    have h2 : ((205/277 : ℚ) : ℝ) = 205/277 := by push_cast; ring
    rw [h2] at h1
    exact h1
  refine drObl_of qd hD' hdl hsl (fun j hj => (hall j hj).1) (fun j hj => (hall j hj).2)
    covers_ok trees_ok

end DRC

namespace Settle4

/-- **Band5**: every compact K ⊂ ℝ⁴ of diameter 1 with a five-contact representation and 3/8 ≤ r < 759/2000
splits into five parts of diameter < 1. -/
theorem band5 : Band5 := band5_of_dr DRC.drObl

/-- **Borsuk(4) ⟺ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8)** (no hypotheses). -/
theorem borsuk4_iff_open_38_final : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) :=
  borsuk4_iff_open_38_of_dr DRC.drObl

end Settle4

#print axioms DRC.drObl
#print axioms Settle4.band5
#print axioms Settle4.borsuk4_iff_open_38_final
