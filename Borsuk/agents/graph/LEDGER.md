# Node "graph" (D7/D11, n = 5–7): evidence ledger (agent graph)

| claim | scope | status | certificate / evidence | file |
|---|---|---|---|---|
| Theorem A: α(G) ≤ 2 ⇒ χ(G) ≤ pos(J − D) ≤ d + 1 and N ≤ 2d + 2 | every d, finite configurations (repetitions allowed) | proved (2 reviewers; 2nd COMPLETE 2026-12-01 ~22:46 UTC) | Tutte–Berge + block ranks of J − D (Rosenfeld; Polyanskii/Perron–Frobenius) | notes/A_alpha2.md |
| Lemma V: χ_v(H) ≤ d + 1; weighted Hoffman ratio ≤ d + 1; ϑ(H̄) ≤ d + 1 for spherical X | every d | proved (2nd reviewer COMPLETE ~22:55 UTC) | Jung lift | notes/B_graph_caps.md |
| Topological cap (Hom(K₂,·), B₀, Lovász) ≤ d + 1 | every d | proved by agent n8 (Lemma T) — reused | barycentre map | Borsuk/agents/n8/lemma_T.md |
| Kneser, Schrijver, generalised Mycielski of tight seeds, Borsuk graphs, Kaiser–Stehlík edge-critical G_n: dimension ≥ χ − 1 | all | proved (Lemma T + tightness; Stiebitz for Mycielski) | — | notes/B_graph_caps.md |
| ≤ 1 K_{d+1}; K_{d+2} − e impossible; pure Hajós sums of K_{d+2} impossible; vertex-transitive ⇒ K_d-free for N ≥ d²/(d−2) | all | proved (reviewer ~00:10 UTC) | elementary; KP 2014 cited | notes/B_graph_caps.md |
| D11: equality gadget ⟺ realised (d+2)-critical graph minus an edge (candidate, not a counterexample) | all | proved | — | notes/B_graph_caps.md |
| sets containing K_{d+1} split into d + 1 parts | d ≤ 7 | numerical (orchestrator) | code/simplex_cells.py | — |
| SRG counting with ω(Γ) = 3 (λ = 1 family): N ≤ 3(f + 1) | 5 SRGs | checked (reviewer) | eigenvalue arithmetic | notes/B_graph_caps.md |
| Circulant counting candidates Cay(ℤ_N,S), α ≤ 3, χ ≥ d + 2: d = 5 (44 graphs, N = 19–24): no cyclic realisation, penalty ≥ 0.73; d = 6 (325 graphs, N = 22–30): running | d = 5, 6 | computational (cyclic LP) / numerical | circ_screen.py, circ_realize.py | out/circ_d*_a3*.jsonl |
| Edge-critical subgraphs of SG(8,2) (12), KG(8,2) (6), SG(10,3) (1) in ℝ⁴, SG(9,2) (6) in ℝ⁵: penalty 0.67–0.86 | n = 4, 5 | numerical | crit_sub.py | out/critsub_*.jsonl |
| H4:01 63-vector 6-chromatic orthogonality core as diameter subgraph in ℝ⁴: penalty 3.0 (30 starts); Hoffman bound 3.97 | n = 4 | numerical | core63_test.py | — |
| Counting route: k-diametral configurations with (k−1)(d+1)+1 points (each a counterexample): not found for (d,k) = (4,4), (5,4) locally (best penalty = 1, trivial basin); AWS kd1 d = 4–7, k = 4, 5 (multiset and distinct) running | d = 4–7 | numerical | kdiam_search2.py | notes/C_counting_route.md, aws/kd1 |
