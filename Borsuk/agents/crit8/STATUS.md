WORKING
UTC: 2026-12-02 20:27
Claim under test: the Catlin-type lexicographic blow-up C7[K4] (28 vertices, alpha 3, omega 8, chi 10 by counting) is the smallest natural 10-chromatic non-topological candidate; is it a diameter graph in R^8?

## Plan
1. Candidates: C7[K4] = Cay(Z28, +-{1,6,7,8,13,14}) (main); further G[K_m] blow-ups and one non-lexicographic class if time permits. Exact checks: chi (SAT/DRAT), criticality, alpha, omega, theta, Lambda/Lambda', rank screen, SW index.
2. Realisation in R^8: structure lemma (complete joins force orthogonal direction spaces), numerics, level-2 SOS (graph agent's circulant pipeline, even q).
3. Outcome: exact coordinates + DRAT (success) or a barrier lemma (failure).

## Predictions (written before any computation)
- P1: C7[K4] is NOT a diameter subgraph in R^8: numerical penalty (edges (s-1)^2, non-edges max(s-1,0)^2) stays >= 1e-3 over >= 200 starts; it IS realisable (injectively) in R^9. Decision: penalty < 1e-10 in R^8 => stop everything, exact reconstruction (counterexample route); otherwise go to exact non-realisability.
- P2: level-2 SOS (Z28-symmetric) is INFEASIBLE for C7[K4] in R^8 (theta of the complement = 4(1 + sec(pi/7)) = 8.44 > 8, the graph agent's empirical theta-law), giving an exact certificate. Decision: certificate => certified barrier, then a human-readable structural proof; feasible => the theta-law fails on lexicographic products, go to the structural proof only.
Stop triggers: numerics capped at 30 min local CPU; SOS solve capped at 2 h (AWS if > 300 MB).

## Files
(none yet)

## Next
Exact combinatorial checks of C7[K4]; numerical realisation test.
