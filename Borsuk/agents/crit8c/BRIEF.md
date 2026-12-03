# Brief crit8c — n = 8: an independent graph-first nominee (screen first, realise second)

## Context
Read Borsuk/agents/crit8/STATUS.md, theorem_C.md and notes.md; agents/crit8b/STATUS.md and notes.md; TREE Q7, D7, D11; NOGO.
- A counterexample in ℝ⁸ is a diameter-1 set whose diameter graph has χ ≥ 10.
- **Constraints:**
  - ω ≤ 8 (Theorem B) and α ≥ 3 (A_α).
  - Index, equality-case, spectral and ϑ bounds ≤ 9 (Q7, Q7-E, Lemma V/V+).
  - Robust index ceiling (Theorem G).
  - Gadget compositions reduce to small-cap problems (D11, R083).
  - Catlin blow-ups barred (Theorem C, Lemma K).
  - Moric–Pach screen; Lemma RV vector-colouring screen.
- **Previous nominees failed:**
  - C7[K4] (Theorem C).
  - H = G13[K3] − 2: passes every screen, but has no realisation on spheres (Theorem P13) and off-sphere numerics fail (penalty 0.82).
- **Review 2026-12-03_0813:** add one independent n = 8 graph-first scout; nominate a 10-critical graph outside the Q7/D11 and Catlin exclusions; screen for a rank-eight Euclidean realisation with unit edges and all distances ≤ 1; advance only an exact realisation plus a checkable certificate that the graph is not 9-colourable.

## Goal
1. **Nominate one graph from a class NOT covered by crit8/crit8b** (no lexicographic blow-ups G[K_m]). Examples: Hajós or Ore constructions, Erdős-type high-girth constructions, shift-graph variants, critical graphs from known non-topological constructions. It must be 10-critical, K₉-free, α ≥ 3, not index-type, and pass the exact screens.
2. **Realisation numerics first** (penalty → 0?). If the penalty stays clearly positive (as for H, 0.82), record and stop. If the penalty → 0, go for exact coordinates and a DRAT certificate that the graph is not 9-colourable, then get a fresh reviewer verdict.

## Method
- Write a prediction and a measured stop trigger first. No sweeps.
- Exact arithmetic for every claim. Work in Borsuk/agents/crit8c/.
