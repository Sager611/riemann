WORKING
UTC: 2026-12-01 23:28
Claim: graph-level barriers for n = 5–7 disproofs + numerical tests of the remaining graph-first routes.
Proved (each: fresh reviewer COMPLETE, verdicts in the notes):
- Theorem A (notes/A_alpha2.md): X ⊂ R^d of diameter 1 (repetitions allowed) with alpha(G) <= 2 has chi(G) <= pos(J − D) <= d + 1 and |X| <= 2d + 2. So every (d+2)-chromatic sub-configuration of a counterexample has alpha >= 3; complements of triangle-free graphs never work. (Size bound = H. Yi, arXiv:2610.40367; the colouring statement is ours.)
- Lemma V (notes/B_graph_caps.md): chi_v(H) <= d + 1 for diameter subgraphs in R^d (Jung lift); weighted Hoffman ratio <= d + 1; theta(H-bar) <= d + 1 for spherical sets. Eigenvalue/theta certificates never prove a counterexample.
- Reused: topological cap = agent n8's Lemma T (Hom/box-complex bounds <= d + 1); with it, Kneser/Schrijver/Mycielski/Borsuk graphs need dimension >= chi − 1 (R069's numerical lower bounds become theorems).
- D11 gadgets: reduce to near-counterexamples; K_{d+1}-gadgets impossible (at most one K_{d+1}; sets containing it split, orchestrator numerics n <= 7).
Numerical (negative so far):
- Circulant counting candidates for R^5 (N = 19–24, omega <= 4, alpha <= 3, chi >= 7, chi_v <= 6; 44 graphs): no cyclic-orbit realisation (exact LP), penalty >= 0.73.
- Counting route = k-diametral configurations (notes/C_counting_route.md): (k−1)(d+1)+1 points with alpha <= k−1 would be a counterexample. Local: d = 4, 5, k = 4 not found (best penalty = 1, trivial basin). AWS batch kd1 (d = 4–7, k = 4, 5; multiset and distinct points; 3 h) running since 23:16 UTC.
- Edge-critical subgraphs of Schrijver graphs (not covered by Lemma T, since a chi-critical subgraph may lose topological tightness): SG(8,2) subgraphs in R^4 penalty >= 0.70 (4 trials); batch for SG(8,2), KG(8,2), SG(10,3) (n = 4), SG(9,2), SG(11,3) (n = 5) running locally.
Files: notes/A_alpha2.md, notes/B_graph_caps.md, notes/C_counting_route.md, LEDGER.md, code/*.py, out/, aws/.
Next: collect kd1 and critsub results; circulant screen for d = 6, 7; final summary with suggested TREE/NOGO lines.
