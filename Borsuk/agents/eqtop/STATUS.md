WORKING
2026-12-02 12:52 UTC

## Plan (written before any computation)
Mechanism: OpenAI #156 equality case, abstracted as a *graded spectral structure* (GSS) of shape (n₁ = 0, n₂, …, n_k): level j = partner set of level j+1 (closed n_j-manifold), index recursion i_j = 1 + n_j + i_{j−1}, so index-tight in ℝ^d iff **d + 1 = Σ_j (n_j + 1)** (dimension budget). A (d+1)-cover gives a support complex K (facets of size n_k + 1, mod-2 cycle, facet complements carry the level-(k−1) complex, complementarity / neighbourliness where derivable). Contradiction ⟺ the support system is UNSAT (combinatorial) or f_*[X] = Σ facets impossible (topological).

Prediction (falsifiable):
- P1: (0,1,2,3) (ℝP³ ⊂ ℝ⁹) UNSAT by SAT = machine re-check of OpenAI Thm 6.5; (0,1,2) and (0,2,4) SAT (ℝP²₆, ℂP²₉).
- P2: connected levels ⇒ depth ≥ 4 needs d ≥ 9; every shape with d ≤ 8 is SAT under derivable axioms ⇒ no combinatorial equality obstruction in ℝ⁵–ℝ⁸.
- P3: residual topological templates in d ≤ 8 (e.g. orientable surface with complementary circle partners in ℝ⁵, S²×S² with S²-partners in ℝ⁸) are not realisable (projective-plane rigidity).

Stop triggers:
- an UNSAT shape with d ≤ 8 under derivable axioms → switch to constructing X of that shape (≤ 6 h), exact certificate;
- P1 fails (ℝP³ system SAT) → my axiom derivation is wrong; fix before anything else;
- otherwise: write barrier + budget table, fresh reviewer, DONE by 2026-12-03 20:00 UTC.

## Files
- STATUS.md (this), BRIEF.md
