import L7M5
import L7Delta
import L7T4hC_P01
import L7T4hC_P02
import L7T4hC_P03
import L7T4hC_P04
import L7T4hC_P05
import L7T4hC_P06
import L7T4hC_P07
import L7T4hC_P08
import L7T4hC_P09
import L7T4hC_P10

/-! # Borsuk(4) with the upper five-contact band (agent lean7): final assembly

Inputs (each a compiled module; certificate runs by native_decide):
* L7T4 (= lean6 T4Cell_0369.lean): Theorem T4, T4Cell (369/1000) (-7/32);
* L7Pow (= lean4 P7Pow_3795.lean): P7Pow (759/2000) (1/4);
* L7Delta: Lemma Δ from lean4's certificate (no new native_decide);
* L7T4hC_P01..P10: crux's T4h' with D = 529/8192 on ten h-pieces covering [-9/128, 9/128];
* L7M5: Band5 from T4hAll, PowDelta5, DRObl (standard axioms).
Glue: T4Red/Settle4 capBody, cylBody, T4Cell and P7Red/Settle4 powerCell, P7Pow are textually identical definitions
over the same EuclideanSpace ℝ (Fin 4); the identifications below are definitional. -/

open scoped InnerProductSpace

namespace Settle4
namespace L7F

/-- crux's T4h' on |h| ≤ 9/128 from the ten certified pieces. -/
theorem t4hAll : T4hAll := by
  intro q o n r h hr hd hn hpn hh hT
  have hT' : ∑ k, T4Red.L6.sv q k ≤ 529/8192 := hT
  have h1 := abs_le.mp hh
  by_cases c1 : h ≤ -1/16
  · exact ⟨_, T4HC.T4hCell_P01 q o n r h hr hd hn hpn (by linarith) c1 hT'⟩
  by_cases c2 : h ≤ -7/128
  · exact ⟨_, T4HC.T4hCell_P02 q o n r h hr hd hn hpn (by linarith) c2 hT'⟩
  by_cases c3 : h ≤ -3/64
  · exact ⟨_, T4HC.T4hCell_P03 q o n r h hr hd hn hpn (by linarith) c3 hT'⟩
  by_cases c4 : h ≤ -41/1024
  · exact ⟨_, T4HC.T4hCell_P04 q o n r h hr hd hn hpn (by linarith) c4 hT'⟩
  by_cases c5 : h ≤ -5/256
  · exact ⟨_, T4HC.T4hCell_P05 q o n r h hr hd hn hpn (by linarith) c5 hT'⟩
  by_cases c6 : h ≤ 0
  · exact ⟨_, T4HC.T4hCell_P06 q o n r h hr hd hn hpn (by linarith) c6 hT'⟩
  by_cases c7 : h ≤ 5/256
  · exact ⟨_, T4HC.T4hCell_P07 q o n r h hr hd hn hpn (by linarith) c7 hT'⟩
  by_cases c8 : h ≤ 5/128
  · exact ⟨_, T4HC.T4hCell_P08 q o n r h hr hd hn hpn (by linarith) c8 hT'⟩
  by_cases c9 : h ≤ 1/16
  · exact ⟨_, T4HC.T4hCell_P09 q o n r h hr hd hn hpn (by linarith) c9 hT'⟩
  · exact ⟨_, T4HC.T4hCell_P10 q o n r h hr hd hn hpn (by linarith) (by linarith) hT'⟩

/-- Lemma Δ in Settle4 form. -/
theorem powDelta5 : PowDelta5 := fun p hd hT i => lemmaDelta p hd hT i

/-- Theorem T4 in Settle4 form and the four-contact rule (lean6's glue). -/
theorem T4Cell_369 : Settle4.T4Cell (369/1000) (-7/32) := T4Cell_0369
theorem T4Rule_369 : Settle4.T4Rule (369/1000) := Settle4.T4Rule_of_T4Cell _ _ T4Cell_369

/-- P7Pow and the five-contact rule above 0.3795 (lean6's glue). -/
theorem P7Pow_759 : Settle4.P7Pow (759/2000) (1/4) := P7Pow_final
theorem P7Rule_759 : Settle4.P7Rule (759/2000) := Settle4.P7Rule_of_P7Pow _ _ P7Pow_759

end L7F

open L7F

/-- **Band5 modulo the deep rest**: every five-contact K with 3/8 ≤ r < 759/2000 splits, given DRObl. -/
theorem band5_of_dr (hDR : DRObl) : Band5 := band5_of t4hAll powDelta5 hDR

/-- **Borsuk(4) by contact type, upper five-contact band closed up to the deep rest** (no hypotheses):
Borsuk(4) ⟺ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) ∧ DRObl. -/
theorem borsuk4_iff_open_final7 : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) ∧ DRObl :=
  borsuk4_iff_open_dr T4Rule_369 P7Rule_759 t4hAll powDelta5

/-- With the deep rest closed (DRObl), Borsuk(4) ⟺ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8). -/
theorem borsuk4_iff_open_38_of_dr (hDR : DRObl) : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) :=
  borsuk4_iff_open_38 T4Rule_369 P7Rule_759 (band5_of_dr hDR)

end Settle4

#print axioms Settle4.L7F.t4hAll
#print axioms Settle4.L7F.powDelta5
#print axioms Settle4.band5_of_dr
#print axioms Settle4.borsuk4_iff_open_final7
#print axioms Settle4.borsuk4_iff_open_38_of_dr

