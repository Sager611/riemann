import T4PChk
import L7Route

/-! # T4PAsm: T4Rule (365/1000) from the 30 cone certificates (agent t4dep)

Relabelling (s₂₃ maximal, s₀₂ maximal among the side edges), the Kuhn cover of the canonical defects by 30 chains, the cone
lemma (cone_bary), the five power cells of the cone's sites, and the main lemma (pd_dist_lt) give T4Rule_of_cones. -/

open scoped InnerProductSpace

namespace T4P
open T4Red T4Red.L6 T4Chk

def chT : Fin 30 → Fin 6 → Fin 6 := ![![5, 1, 4, 3, 2, 0],
    ![5, 1, 3, 4, 2, 0],
    ![5, 1, 4, 2, 3, 0],
    ![5, 1, 2, 4, 3, 0],
    ![5, 1, 3, 2, 4, 0],
    ![5, 1, 2, 3, 4, 0],
    ![5, 1, 4, 3, 0, 2],
    ![5, 1, 3, 4, 0, 2],
    ![5, 1, 4, 0, 3, 2],
    ![5, 1, 0, 4, 3, 2],
    ![5, 0, 1, 4, 3, 2],
    ![5, 1, 3, 0, 4, 2],
    ![5, 1, 0, 3, 4, 2],
    ![5, 0, 1, 3, 4, 2],
    ![5, 1, 4, 2, 0, 3],
    ![5, 1, 2, 4, 0, 3],
    ![5, 1, 4, 0, 2, 3],
    ![5, 1, 0, 4, 2, 3],
    ![5, 0, 1, 4, 2, 3],
    ![5, 1, 2, 0, 4, 3],
    ![5, 1, 0, 2, 4, 3],
    ![5, 0, 1, 2, 4, 3],
    ![5, 1, 3, 2, 0, 4],
    ![5, 1, 2, 3, 0, 4],
    ![5, 1, 3, 0, 2, 4],
    ![5, 1, 0, 3, 2, 4],
    ![5, 0, 1, 3, 2, 4],
    ![5, 1, 2, 0, 3, 4],
    ![5, 1, 0, 2, 3, 4],
    ![5, 0, 1, 2, 3, 4]]

def rkT : Fin 30 → Fin 6 → Fin 6 := ![![5, 1, 4, 3, 2, 0],
    ![5, 1, 4, 2, 3, 0],
    ![5, 1, 3, 4, 2, 0],
    ![5, 1, 2, 4, 3, 0],
    ![5, 1, 3, 2, 4, 0],
    ![5, 1, 2, 3, 4, 0],
    ![4, 1, 5, 3, 2, 0],
    ![4, 1, 5, 2, 3, 0],
    ![3, 1, 5, 4, 2, 0],
    ![2, 1, 5, 4, 3, 0],
    ![1, 2, 5, 4, 3, 0],
    ![3, 1, 5, 2, 4, 0],
    ![2, 1, 5, 3, 4, 0],
    ![1, 2, 5, 3, 4, 0],
    ![4, 1, 3, 5, 2, 0],
    ![4, 1, 2, 5, 3, 0],
    ![3, 1, 4, 5, 2, 0],
    ![2, 1, 4, 5, 3, 0],
    ![1, 2, 4, 5, 3, 0],
    ![3, 1, 2, 5, 4, 0],
    ![2, 1, 3, 5, 4, 0],
    ![1, 2, 3, 5, 4, 0],
    ![4, 1, 3, 2, 5, 0],
    ![4, 1, 2, 3, 5, 0],
    ![3, 1, 4, 2, 5, 0],
    ![2, 1, 4, 3, 5, 0],
    ![1, 2, 4, 3, 5, 0],
    ![3, 1, 2, 4, 5, 0],
    ![2, 1, 3, 4, 5, 0],
    ![1, 2, 3, 4, 5, 0]]

set_option maxHeartbeats 20000000 in
/-- **Cover lemma.** Canonical defects (s 5 = s₂₃ maximal, s 1 = s₀₂ maximal among the side edges) are antitone along
one of the 30 chains. -/
theorem cover30 (s : Fin 6 → ℝ) (h5 : ∀ e, s e ≤ s 5) (h21 : s 2 ≤ s 1) (h31 : s 3 ≤ s 1) (h41 : s 4 ≤ s 1) :
    ∃ c : Fin 30, ∀ i : Fin 5, s (chT c i.succ) ≤ s (chT c i.castSucc) := by
  have g0 := h5 0
  have g1 := h5 1
  have g2 := h5 2
  have g3 := h5 3
  have g4 := h5 4
  rcases le_total (s 0) (s 1) with c0 | c0
  · rcases le_total (s 0) (s 2) with c1 | c1
    · rcases le_total (s 0) (s 3) with c2 | c2
      · rcases le_total (s 0) (s 4) with c3 | c3
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨1, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨4, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨2, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨3, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨5, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨1, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨22, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨3, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨23, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
      · rcases le_total (s 0) (s 4) with c3 | c3
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨14, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨15, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨3, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨22, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨14, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨19, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨27, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
    · rcases le_total (s 0) (s 3) with c2 | c2
      · rcases le_total (s 0) (s 4) with c3 | c3
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨6, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨7, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨1, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨6, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨11, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨24, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨22, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
      · rcases le_total (s 0) (s 4) with c3 | c3
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨8, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨6, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨16, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨14, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨9, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨12, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨9, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨25, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨17, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨9, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨20, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨28, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
  · rcases le_total (s 0) (s 2) with c1 | c1
    · rcases le_total (s 0) (s 3) with c2 | c2
      · rcases le_total (s 0) (s 4) with c3 | c3
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨22, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨22, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
      · rcases le_total (s 0) (s 4) with c3 | c3
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨14, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨14, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨22, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨14, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨19, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨27, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
    · rcases le_total (s 0) (s 3) with c2 | c2
      · rcases le_total (s 0) (s 4) with c3 | c3
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨6, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨6, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨6, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨11, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨24, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨22, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
      · rcases le_total (s 0) (s 4) with c3 | c3
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨8, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨6, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨16, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨14, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨0, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
        · rcases le_total (s 2) (s 3) with c4 | c4
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨10, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨13, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨10, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨26, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
          · rcases le_total (s 2) (s 4) with c5 | c5
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨18, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨10, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
            · rcases le_total (s 3) (s 4) with c6 | c6
              · exact ⟨21, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩
              · exact ⟨29, fun i => by fin_cases i <;> simp [chT] <;> linarith⟩

/-! ## Relabelling -/

theorem sv_perm (p : Fin 4 → E) (τ ρ : Equiv.Perm (Fin 4)) (k : Fin 6) (a b : Fin 4) (ha : ρ (pa6 k) = a)
    (hb : ρ (pb6 k) = b) : sv (fun x => p ((τ * ρ) x)) k = 1 - dist (p (τ a)) (p (τ b)) ^ 2 := by
  simp only [sv, Equiv.Perm.mul_apply, ha, hb]

theorem sv_id (p : Fin 4 → E) (τ : Equiv.Perm (Fin 4)) (k : Fin 6) :
    sv (fun x => p (τ x)) k = 1 - dist (p (τ (pa6 k))) (p (τ (pb6 k)))  ^ 2 := rfl

/-- **Relabelling.** Some relabelling makes s₂₃ (index 5) maximal and s₀₂ (index 1) maximal among 03, 12, 13. -/
theorem exists_canon (p : Fin 4 → E) : ∃ τ : Equiv.Perm (Fin 4),
    (∀ e, sv (fun a => p (τ a)) e ≤ sv (fun a => p (τ a)) 5) ∧ sv (fun a => p (τ a)) 2 ≤ sv (fun a => p (τ a)) 1 ∧
    sv (fun a => p (τ a)) 3 ≤ sv (fun a => p (τ a)) 1 ∧ sv (fun a => p (τ a)) 4 ≤ sv (fun a => p (τ a)) 1 := by
  obtain ⟨τ, hτ⟩ := Finite.exists_max (fun τ : Equiv.Perm (Fin 4) =>
    toLex (sv (fun a => p (τ a)) 5, sv (fun a => p (τ a)) 1))
  have hfst : ∀ ρ : Equiv.Perm (Fin 4), sv (fun a => p ((τ * ρ) a)) 5 ≤ sv (fun a => p (τ a)) 5 := fun ρ => by
    have h := hτ (τ * ρ)
    rw [Prod.Lex.toLex_le_toLex] at h
    rcases h with h | ⟨h, -⟩
    · exact h.le
    · exact h.le
  have hsnd : ∀ ρ : Equiv.Perm (Fin 4), sv (fun a => p ((τ * ρ) a)) 5 = sv (fun a => p (τ a)) 5 →
      sv (fun a => p ((τ * ρ) a)) 1 ≤ sv (fun a => p (τ a)) 1 := fun ρ heq => by
    have h := hτ (τ * ρ)
    rw [Prod.Lex.toLex_le_toLex] at h
    rcases h with h | ⟨-, h⟩
    · exact absurd heq h.ne
    · exact h
  have side : ∀ ρ : Equiv.Perm (Fin 4), ((ρ 2 = 2 ∧ ρ 3 = 3) ∨ (ρ 2 = 3 ∧ ρ 3 = 2)) →
      sv (fun a => p ((τ * ρ) a)) 1 ≤ sv (fun a => p (τ a)) 1 := fun ρ hρ => by
    apply hsnd
    rcases hρ with ⟨h2, h3⟩ | ⟨h2, h3⟩
    · rw [sv_perm p τ ρ 5 2 3 h2 h3, sv_id]; rfl
    · rw [sv_perm p τ ρ 5 3 2 h2 h3, sv_id, dist_comm]; rfl
  refine ⟨τ, fun e => ?_, ?_, ?_, ?_⟩
  · fin_cases e
    · have h := hfst (Equiv.swap 0 2 * Equiv.swap 1 3)
      rw [sv_perm p τ _ 5 0 1 (by decide) (by decide)] at h; exact h
    · have h := hfst (Equiv.swap 2 3 * Equiv.swap 0 2)
      rw [sv_perm p τ _ 5 0 2 (by decide) (by decide)] at h; exact h
    · have h := hfst (Equiv.swap 0 2)
      rw [sv_perm p τ _ 5 0 3 (by decide) (by decide)] at h; exact h
    · have h := hfst (Equiv.swap 2 3 * Equiv.swap 1 2)
      rw [sv_perm p τ _ 5 1 2 (by decide) (by decide)] at h; exact h
    · have h := hfst (Equiv.swap 1 2)
      rw [sv_perm p τ _ 5 1 3 (by decide) (by decide)] at h; exact h
    · exact le_refl _
  · have h := side (Equiv.swap 2 3) (Or.inr ⟨by decide, by decide⟩)
    rw [sv_perm p τ _ 1 0 3 (by decide) (by decide)] at h; exact h
  · have h := side (Equiv.swap 0 1) (Or.inl ⟨by decide, by decide⟩)
    rw [sv_perm p τ _ 1 1 2 (by decide) (by decide)] at h; exact h
  · have h := side (Equiv.swap 0 1 * Equiv.swap 2 3) (Or.inr ⟨by decide, by decide⟩)
    rw [sv_perm p τ _ 1 1 3 (by decide) (by decide)] at h; exact h

/-! ## The five power cells -/

/-- Site functional ℓ(x) = Σ_j c_j aco_j(x) + β ⟨x - o, n⟩ + b. -/
noncomputable def ell (p : Fin 4 → E) (o n : E) (S : Site) (x : E) : ℝ :=
  (S.c0 : ℝ) * aco p o x 0 + (S.c1 : ℝ) * aco p o x 1 + (S.c2 : ℝ) * aco p o x 2 + (S.β : ℝ) * ⟪x - o, n⟫_ℝ + (S.b : ℝ)

theorem hsVal_frame (p : Fin 4 → E) (o n x : E) : hsVal p o n frameHS.R x = 1/2 - ⟪x - o, n⟫_ℝ := by
  simp [hsVal, HS.R, frameHS, Fin.sum_univ_three]
  ring

theorem hsVal_bis (p : Fin 4 → E) (o n x : E) (s t : Site) :
    hsVal p o n (bisHS s t).R x = ell p o n s x - ell p o n t x := by
  simp [hsVal, HS.R, bisHS, ell, Fin.sum_univ_three]
  ring

theorem cell_hs (C : Cone) (k : Fin 5) (p : Fin 4 → E) (o n x : E) (hz : ⟪x - o, n⟫_ℝ ≤ 1/2)
    (hk : ∀ j, ell p o n (C.S j) x ≤ ell p o n (C.S k) x) : ∀ h, 0 ≤ hsVal p o n (HRk C k h) x := by
  intro h
  refine Fin.cases ?_ (fun j => ?_) h
  · simp only [HRk, hsOf, Fin.cons_zero]
    rw [hsVal_frame]
    linarith
  · simp only [HRk, hsOf, Fin.cons_succ]
    rw [hsVal_bis]
    linarith [hk (k.succAbove j)]

/-- **T4Rule (365/1000) from the cone certificates.** -/
theorem T4Rule_of_cones (hc : ∀ c : Fin 30, ∃ C : Cone, ConeGood (chT c) (rkT c) C) :
    Settle4.T4Rule (365/1000) := by
  rintro K hK hd c R hmin hR ⟨p₀, w₀, -, hpK₀, hpR₀, hw₀, hw1₀, hpc₀⟩
  obtain ⟨τ, hcan5, hcan2, hcan3, hcan4⟩ := exists_canon p₀
  set p : Fin 4 → E := fun a => p₀ (τ a) with hp
  set w : Fin 4 → ℝ := fun a => w₀ (τ a) with hw
  have hpK : ∀ a, p a ∈ K := fun a => hpK₀ _
  have hpR : ∀ a, dist (p a) c = R := fun a => hpR₀ _
  have hwp : ∀ a, 0 < w a := fun a => hw₀ _
  have hw1 : ∑ a, w a = 1 := (Equiv.sum_comp τ w₀).trans hw1₀
  have hpc : ∑ a, w a • p a = c := (Equiv.sum_comp τ (fun a => w₀ a • p₀ a)).trans hpc₀
  have hsum : ∑ a, w a • (p a - c) = 0 := by
    simp only [smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hw1, one_smul, hpc, sub_self]
  obtain ⟨n₀, hn₀, hn₀p⟩ := Settle4.exists_unit_normal (fun a => p a - c) w (hwp 0).ne' hsum
  obtain ⟨n, hn, hnp, hKn⟩ := Settle4.orient K hK.isBounded hd.le c n₀ hn₀
  have hpn : ∀ a, ⟪p a - c, n⟫_ℝ = 0 := fun a => hnp _ (hn₀p a)
  have hpd : ∀ x ∈ K, ∀ a, dist x (p a) ≤ 1 := fun x hx a =>
    (Metric.dist_le_diam_of_mem hK.isBounded hx (hpK a)).trans hd.le
  have hxK : ∀ x ∈ K, dist x c ^ 2 ≤ R ^ 2 := fun x hx =>
    pow_le_pow_left₀ dist_nonneg (Metric.mem_closedBall.mp (hmin.1 hx)) 2
  have hr : ∀ a, dist (p a) c ^ 2 = R ^ 2 := fun a => by rw [hpR a]
  have hdd : ∀ a b, dist (p a) (p b) ≤ 1 := fun a b => hpd _ (hpK a) b
  obtain ⟨ci, hci⟩ := cover30 (sv p) hcan5 hcan2 hcan3 hcan4
  obtain ⟨C, hC⟩ := hc ci
  have hr0 : (73/200 : ℝ) ≤ R ^ 2 := by linarith [hR]
  obtain ⟨β, hβ0, hβ1, hGm, hrb⟩ := cone_bary p w c (R ^ 2) hr hdd hwp hw1 hpc hr0 (chT ci) (rkT ci) hC.cr
    (lamR C) hC.lam (rvR C) hC.rvo hC.phi hci
  have hdef : ∀ g : Fin 3 → ℝ, qf3 (Gm p) g g = 0 → g = 0 := fun g hg => by
    rw [hGm] at hg
    exact gram_def_of β hβ0 hβ1 (EvR (rkT ci) C) hC.pd g hg
  refine ⟨fun k => {x | ∀ j, ell p c n (C.S j) x ≤ ell p c n (C.S k) x}, fun x _ => ?_, fun k => ?_⟩
  · obtain ⟨k, hk⟩ := Finite.exists_max (fun k => ell p c n (C.S k) x)
    exact Set.mem_iUnion.mpr ⟨k, hk⟩
  · have hcl : IsClosed {x | ∀ j, ell p c n (C.S j) x ≤ ell p c n (C.S k) x} := by
      simp only [Set.setOf_forall]
      exact isClosed_iInter fun j => isClosed_le (by unfold ell aco; fun_prop) (by unfold ell aco; fun_prop)
    apply diam_lt_one_of _ (hK.inter_left hcl)
    rintro x ⟨hxA, hxK'⟩ y ⟨hyA, hyK'⟩
    exact pd_dist_lt (EvR (rkT ci) C) (rvR C) (HRk C k) (fun v j l => gramR_symm _ j l)
      (fun v x => (hC.pd v x).1) (hC.dir k) p c n (R ^ 2) hr hn hpn β hβ0 hβ1 hGm hrb hdef x y
      (hxK x hxK') (hpd x hxK') (cell_hs C k p c n x (hKn x hxK') hxA)
      (hxK y hyK') (hpd y hyK') (cell_hs C k p c n y (hKn y hyK') hyA)

end T4P
