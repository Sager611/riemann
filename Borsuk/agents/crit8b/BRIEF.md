# Brief crit8b — n = 8: one conditional graph-first candidate, screened before scaling

## Context
Read Borsuk/agents/crit8/STATUS.md, theorem_C.md, notes.md and screens/; Borsuk/agents/graph/notes/ (SOS pipeline); TREE Q7 and NOGO.
- A counterexample in ℝ⁸ is a diameter-1 set whose diameter graph has χ ≥ 10.
- **Constraints:**
  - ω ≤ 8 (Theorem B) and α ≥ 3 (A_α).
  - Index-type, equality-case, spectral and ϑ bounds are capped at 9 (Q7, Q7-E, Lemma V, V+).
  - Robust index ceiling (Theorem G).
  - Catlin blow-ups are barred: C7[K4] and C_{2k+1}[K_m] (Theorem C, Lemma K).
  - Moric–Pach: two unit d-simplices whose union has diameter 1 share ≥ d − 2 vertices.
  - Lemma RV: a rank-d vector colouring with threshold −1/d.
  - Paley(61) ∉ ℝ⁸. Paley(37) and Paley(53) in ℝ⁸ are open (level-2 SOS feasible).
- **Review 2026-12-03_0012:** "nominate an asymmetric 10-critical graph escaping Q7 and the Catlin barrier, then test for a rank-eight Euclidean realization with unit edges and all distances ≤ 1. Scale only after a candidate passes both combinatorial and geometric screens."

## Goal
1. Nominate ONE asymmetric 10-critical graph that passes every screen above. Check the combinatorial screens exactly. Run the geometric screens (RV vector colouring, Moric–Pach, Λ/Λ′, rank) with exact certificates.
2. Only then test realisation in ℝ⁸: exact coordinates (success, with a DRAT certificate that the graph is not 9-colourable) or an exact non-realisability certificate (barrier).
3. Alternatively, decide Paley(37) or Paley(53) in ℝ⁸ exactly.

## Method
- Write a prediction, the dimension budget and a measured stop trigger first.
- No sweeps. Get fresh reviewer verdicts.
