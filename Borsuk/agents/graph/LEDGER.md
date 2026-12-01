# Node "graph" (D7/D11, n = 5–7): evidence ledger

| claim | scope | status | certificate / evidence | file |
|---|---|---|---|---|
| Theorem A: α(G) ≤ 2 ⇒ χ(G) ≤ d + 1 and N ≤ 2d + 2 | every d, finite configurations (repetitions allowed) | proved (2 reviewers, 2nd COMPLETE) | Tutte–Berge + block ranks of J − D (Rosenfeld, Polyanskii/Perron) | notes/A_alpha2.md |
| Lemma V: χ_v(H) ≤ d + 1; weighted Hoffman ratio ≤ d + 1; ϑ(H̄) ≤ d + 1 for spherical X | every d | proved (2nd reviewer COMPLETE) | Jung lift | notes/B_graph_caps.md |
| Topological cap (Hom(K₂,·), B₀, Lovász) ≤ d + 1 | every d | proved by agent n8 (Lemma T) — reused | barycentre map | Borsuk/agents/n8/lemma_T.md |
| Kneser, Schrijver, generalised Mycielski, Borsuk graphs: ddim ≥ χ − 1 (R069 lower bounds) | all | proved (corollary of Lemma T) | ind B₀ | notes/B_graph_caps.md |
| Clique facts: ≤ 1 K_{d+1}; K_d's pairwise share ≥ d − 2; vertex-transitive ⇒ K_d-free for N ≥ d²/(d−2) | all | literature + elementary proof | Schur et al. 2003; Kupavskii–Polyanskii 2014 | notes/B_graph_caps.md |
| D11 gadgets reduce to near-counterexamples; K_{n+1} gadgets excluded | n ≤ 7 | reduction (proved); K_{n+1}-split numerical (orchestrator) | — | notes/B_graph_caps.md |
| Circulant counting candidates for ℝ⁵ (Cay(ℤ_N,S), N = 19–24, ω ≤ 4, α ≤ 3, χ ≥ 7, χ_v ≤ 6): 44 graphs | d = 5 | numerical negative: no cyclic-orbit realisation (exact LP over all frequency sets), penalty ≥ 0.73 (20 starts each) | circ_screen.py, circ_realize.py | out/circ_d5_a3*.jsonl |
| Counting route: k-diametral configurations with (k−1)(d+1) + 1 points (each would be a counterexample) | d = 4–7, k = 4 | running | kdiam_search2.py (finds all known extremal configurations) | out/kdiam_r1.jsonl, aws/ |
