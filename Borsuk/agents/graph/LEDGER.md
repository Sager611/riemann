# Node "graph" (D7/D11, n = 5–7): evidence ledger (agent graph)

| claim | scope | status | certificate / evidence | file |
|---|---|---|---|---|
| Theorem A: α(G) ≤ 2 ⇒ χ(G) ≤ d + 1 and N ≤ 2d + 2 (Theorem A′: χ ≤ pos(J − D); reviewer COMPLETE ~00:50 UTC) | every d, finite configurations (repetitions allowed) | proved (2 reviewers; 2nd COMPLETE 2026-12-01 ~22:46 UTC) | Tutte–Berge + block ranks of J − D (Rosenfeld; Polyanskii/Perron–Frobenius) | notes/A_alpha2.md |
| Lemma V: χ_v(H) ≤ d + 1; nonnegative weighted Hoffman ratio ≤ d + 1 (superseded by the audit's Lemma V+: ϑ(H̄) and signed Hoffman ratios ≤ 1/(1 − 2r) ≤ d + 1 for every finite X) | every d | proved (2nd reviewer COMPLETE ~22:55 UTC; V+ by the audit's reviewer) | Jung lift | notes/B_graph_caps.md, agents/simplex8/audit.md §2 |
| Topological cap (Hom(K₂,·), B₀, Lovász) ≤ d + 1 | every d | proved by agent n8 (Lemma T) — reused | barycentre map | Borsuk/agents/n8/lemma_T.md |
| Kneser, Schrijver, generalised Mycielski of tight seeds, Borsuk graphs, Kaiser–Stehlík edge-critical G_n: dimension ≥ χ − 1 | all | proved (Lemma T + tightness; Stiebitz for Mycielski) | — | notes/B_graph_caps.md |
| ≤ 1 K_{d+1}; K_{d+2} − e impossible; pure Hajós sums of K_{d+2} impossible; vertex-transitive ⇒ K_d-free for N ≥ d²/(d−2) | all | proved (reviewer ~00:10 UTC) | elementary; KP 2014 cited | notes/B_graph_caps.md |
| D11: equality gadget ⟺ realised (d+2)-critical graph minus an edge (candidate, not a counterexample) | all | proved | — | notes/B_graph_caps.md |
| sets containing K_{d+1} split into d + 1 parts | d ≤ 7 | numerical (orchestrator) | code/simplex_cells.py | — |
| SRG counting with ω(Γ) = 3 (λ = 1 family): N ≤ 3(f + 1) | 5 SRGs | checked (reviewer) | eigenvalue arithmetic | notes/B_graph_caps.md |
| Circulant counting candidates Cay(ℤ_N,S), α ≤ 3, χ ≥ d + 2: d = 5 (44 graphs, N = 19–24): no cyclic realisation, penalty ≥ 0.73; d = 6 (325 graphs, N = 22–30): no cyclic realisation, penalty >= 0.726 (10 starts) | d = 5, 6 | computational (cyclic LP) / numerical | circ_screen.py, circ_realize.py | out/circ_d*_a3*.jsonl |
| Edge-critical subgraphs of SG(8,2) (12), KG(8,2) (6), SG(10,3) (1) in ℝ⁴, SG(9,2) (6) in ℝ⁵: penalty 0.67–0.86 | n = 4, 5 | numerical | crit_sub.py | out/critsub_*.jsonl |
| H4:01 63-vector 6-chromatic orthogonality core as diameter subgraph in ℝ⁴: penalty 3.0 (30 starts); Hoffman bound 3.97 | n = 4 | numerical | core63_test.py | — |
| Counting route: k-diametral configurations with (k−1)(d+1)+1 points (each a counterexample): not found for (d,k) = (4,4), (5,4) locally (best penalty = 1, trivial basin); AWS kd1 d = 4–7, k = 4, 5 (multiset and distinct) running | d = 4–7 | numerical | kdiam_search2.py | notes/C_counting_route.md, aws/kd1 |
| Lemma Λ (link lemma): links of j-cliques lie on S^(n−j) of radius > 1/√2 ⇒ exact local conditions (A)–(E) | all n | proved (reviewer COMPLETE ~00:40 UTC) | Kupavskii 2014 Lemma 1, 3, Thm 2; Hopf–Pannwitz; Theorem A′ | notes/D_link_lemma.md, code/link_screen.py |
| Exact exclusions in ℝ⁴ by Λ: 12 edge-critical subgraphs of SG(8,2), 6 of KG(8,2), M(K₅), Hajós(K₆,K₆), SG(8,2), KG(8,2), SG(9,2), the H4:01 63-vector 6-chromatic core | n = 4 | proved (certificates printed by link_screen.py; core63 checked in ℤ[φ]) | Λ | out/link_*.jsonl |
| Λ excludes none of the 44 + 325 circulant counting candidates (d = 5, 6) nor SG(9,2) subgraphs in ℝ⁵ | n = 5, 6 | prediction P1 refuted ⇒ stopping trigger: local line stopped for counting candidates | — | out/link_circ_d*.jsonl |
| Vertex links in ℝ⁵ can be Lenz configurations (K_{m,m} on S⁴_r for every r > 1/√2), so no local edge-count obstruction exists at vertex level for n ≥ 5 | n ≥ 5 | proved (construction: Lenz in the hyperplane x₅ = h, r² = 1/2 + h²) | — | notes/D_link_lemma.md |
