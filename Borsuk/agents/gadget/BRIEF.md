# Brief gadget — n = 5–8 hedge: simplex-free colour-forcing gadgets (TREE node D11), dimension-budgeted

## Context
- **Capped bounds:**
  - Index, coindex and Stiefel–Whitney-height bounds are ≤ d + 1 in ℝ^d (Q7). The equality-case route has no analogue in ℝ⁵–ℝ⁸ (Barrier Q7-E, agents/eqtop/schema.md).
  - Spectral, ϑ and vector-chromatic bounds are ≤ d + 1 (Lemma V, V+), and α ≤ 2 implies χ ≤ d + 1 (A_α).
  - Paley and circulant counting candidates are excluded at the tightest dimensions (Theorem Q, agents/graph/notes/K_paley_mechanism.md).
- **No unit simplex:** sets containing a unit regular d-simplex split for 3 ≤ d ≤ 8 (Theorem B, agents/simplex8/proof.md). So a counterexample in ℝ^d has clique number ≤ d, and every gadget must be K_{d+1}-free.
- **Review 2026-12-02_1617:** keep one hedge for n = 5–8, and only for a distinct mechanism: "a simplex-free colour-forcing gadget with a proposed rank-eight Euclidean distance matrix (D11), not another index calculation".

## Goal (one mechanism, capped)
1. **Design** one explicit K_{d+1}-free colour-forcing gadget for some d ∈ {5, …, 8}.
   - It is a finite point set in ℝ^d (Gram rank ≤ d) of diameter 1, with exact coordinates.
   - Its diameter graph forces a relation in every (d+1)-colouring: for example, two specified points at distance < 1 must share a colour, or a specified set cannot be rainbow.
   - The forcing needs an exact certificate (DRAT checked with drat-trim, or exhaustive).
2. **Compose** gadgets so that the forced relations chain into a contradiction, keeping every non-edge strictly below 1. Or prove a barrier: why composition fails within the dimension budget (for example, forcing gadgets need Gram rank > d, or composition creates a pair at distance > 1).
3. **If a composite is found:** it is a counterexample candidate. Certify it exactly (DRAT plus exact coordinates) and get a fresh reviewer verdict.

## Method
- Write a prediction, the dimension budget and a stop trigger before any computation. Stop triggers count only measured time or counts.
- Use exact arithmetic.
- No catalogue searches of symmetric families (lattices, Weyl orbits, windows).
- Get reviewer verdicts. Work in Borsuk/agents/gadget/.
