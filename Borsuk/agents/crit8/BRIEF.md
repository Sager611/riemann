# Brief crit8 — n = 8: one independent disproof attempt starting from critical graphs (TREE D7 inverted)

## Context
- A counterexample in ℝ⁸ is a finite X ⊂ ℝ⁸ of diameter 1 whose diameter graph G has χ(G) ≥ 10.
- **Known constraints on G:**
  - ω(G) ≤ 8: sets containing a unit regular 8-simplex split (Theorem B, agents/simplex8/proof.md).
  - α(G) ≥ 3: α ≤ 2 implies χ ≤ d + 1 (A_α).
  - Spectral and ϑ bounds are ≤ 9 (Lemma V, V+).
  - Every index-type topological bound of a diameter graph in ℝ⁸ is ≤ 9 (Lemma T / Q7, agents/n8/lemma_T.md). So graphs whose χ ≥ 10 is forced by the ℤ₂-index (Kneser, Schrijver, generalized Mycielskians with high index) cannot be diameter graphs in ℝ⁸.
  - The equality-case route is barred too (Q7-E, agents/eqtop/).
  - Robust index ceiling (Theorem G, agents/gadget/thmG.md).
  - Paley(73) is not a diameter graph in ℝ⁸ (Theorem Q).
- So a candidate G must be 10-chromatic for a non-topological reason (for example Hajós or Ore constructions, Catlin-type sums, high-girth or counting-based graphs), while being topologically loose (index ≤ 8), K₉-free and with α ≥ 3.
- **Review 2026-12-02_2013:** "Invert D7: start with a 10-critical graph whose chromatic obstruction survives Q7, then test diameter realization by rank-eight Euclidean distance matrices and rigidity constraints. Require exact coordinates and an uncolourability certificate for success."

## Goal
1. **Candidates.** Pick a small set of 10-chromatic (ideally 10-critical) graphs meeting the constraints above, each with a stated reason why χ ≥ 10 is not topological, and check the constraints exactly.
2. **Realisation in ℝ⁸.** Distances must be 1 on edges and < 1 on non-edges, with Gram rank ≤ 8. Use exact rigidity and rank arguments, and SDP/SOS non-realisability certificates (reuse agents/graph's level-2 SOS pipeline: notes/J_sos_certificates.md, code/).
3. **Outcome.**
   - Success: exact coordinates, a DRAT certificate that the graph is not 9-colourable, and a fresh reviewer verdict.
   - Failure: a barrier lemma for the candidate class (for example, the construction forces Gram rank > 8).

## Method
- Explicit dimension budget (Gram rank ≤ 8).
- Write a prediction and a measured stop trigger before computing. Name the decision each experiment changes.
- No catalogue sweeps.
- Exact arithmetic for every claim. Work in Borsuk/agents/crit8/.
