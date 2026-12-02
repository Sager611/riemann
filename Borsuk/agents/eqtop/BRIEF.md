# Brief eqtop — n = 5–8 hedge: equality-case and non-index topological obstructions (dimension-budgeted)

## Context
- **Index ceiling** (TREE Q7; agents/n8/lemma_T.md; audit agents/simplex8/audit.md): ℤ₂-index lower bounds (box complex, Lovász, OpenAI index) of compact sets in ℝ^d are ≤ d + 1.
  - Spectral, ϑ and vector-chromatic bounds are also ≤ d + 1 (Lemma V, V+).
  - α ≤ 2 implies χ ≤ d + 1 (A_α).
  - K_{d+1} gadgets are dead for d ≤ 8 (Theorem B).
  - Paley and circulant counting is excluded at the tightest dimensions (Theorem Q; agents/graph/notes/K_paley_mechanism.md).
- **The only known mechanism that beats d + 1** is OpenAI #156: ℝP³ ⊂ ℝ⁹ needs ≥ 11 parts, via index d plus a rank-4 real equality case (/tmp/oai156.txt; agents/n8/STATUS.md, sections.md, spectral.md). Agent n8 showed that it cannot be carried into ℝ⁸ (T2), and the Jordan structures that do fit ℝ⁸ (ℂP², S⁷, joins) split into 9 (Lemma S, R045).
- **Q7 excludes index lower bounds, not all topology** (review reviews/2026-12-02_1218.md, START 3: one explicitly dimension-budgeted, non-index disproof mechanism).

## Goal (one mechanism, capped)
1. **Abstract** the ℝ⁹ mechanism into a precise theorem schema: compact X ⊂ ℝ^D with index D (equality in Lemma T) plus an equality-case condition E implies χ ≥ D + 2. For each condition E, state the smallest dimension it needs (the dimension budget).
2. **For d ≤ 8:** either construct X ⊂ ℝ^d meeting the schema, with an exact certificate, or prove a barrier: no X ⊂ ℝ^d meets the equality condition beyond the cases that split. Such a barrier extends Q7 from index bounds to equality-case bounds.
3. **Alternatively,** settle one other non-index topological invariant (ℤ_p-indices for odd p, the Fadell–Husseini index, Stiefel–Whitney height of the box complex, obstruction classes): is it capped at d + 1 for compact sets in ℝ^d, or not?

## Method
- Write the prediction, the dimension budget and a stop trigger first.
- Get fresh reviewer verdicts. No catalogue searches.
- Literature only through scouts (arXiv). Work in Borsuk/agents/eqtop/.
