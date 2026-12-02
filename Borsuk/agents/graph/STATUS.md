WORKING
UTC: 2026-12-02 05:06
Refocus (orchestrator 00:15 review): non-topological, simplex-free critical graphs; exact certificates; explicit target lemmas, no catalogues.

## DELIVERABLE (review 0420) — DONE: three explicitly non-topological critical graphs, exact screen (notes/H_three_graphs.md)
- G13 = Cay(Z13, ±{2,3,4,6}) (complement of the Ramsey(3,5) graph; 7-critical, α = 2, ω = 4): non-topological (w⁴ = 0, so not even topologically 5-chromatic). Λ, Λ′, V+ (ϑ = 5.18), SW all pass; EXCLUDED exactly by the rank constraint (Theorem A′: pos(J − D) ≥ χ = 7 > 6; ι = 7).
- H₀ (edge-critical subgraph of SG(9,2), 27 vertices, 164 edges): non-topological (zig-zag-free 7-colouring, w⁵ = 0). Λ, Theorem A, V+, rank (ι = 6), SW all pass; EXCLUDED exactly by Λ′ (two-point link {03, 04} carries two disjoint odd cycles on S³).
- Γ19 = Cay(Z19, ±{1,2,3,5,7}) (vertex-critical; Γ19* = Γ19 minus a 9-edge path of ±1 edges is 7-critical): non-topological (w⁵ = 0). Passes Λ, Λ′, D+, Lemma S, Theorem A on subsets, V+ (ϑ = 5.03), rank (ι = 6, tight), SW ⇒ CANDIDATE; numerically not realisable (≥ 0.73). Explicit rank-feasibility question: is there a rank-≤5 EDM on Z19 with D = 1 on differences ±{1,2,3,5,7} and D < 1 otherwise? Any solution has pos(J − D) = 6 exactly; target K4 (numerically true on Γ19) would answer "no".

## Suggested TREE / NOGO lines (for the orchestrator)
- TREE (graph, D7/D11): Lemma Λ′ (proved): common neighbourhoods of co-matching sets (any two points; triples with ≥ 2 unit pairs; …) lie on spheres of radius > 1/√2 ⇒ Kupavskii/Hopf–Pannwitz conditions; excludes all SG(9,2) edge-critical subgraphs in R^5 (incl. non-topological ones), 35/44 (d = 5) and 257/325 (d = 6) circulant counting candidates.
- TREE: Theorem W (proved): 4-diametral sets have ≤ 24 / 29 / 55 / 85 points in R^4…R^7; inside these windows the only circulant counting candidates are Paley(17) (R^4) and Γ19 (R^5).
- TREE: Lemma R (proved): pos(J − D) ≥ ι(H) (α ≤ 2 blocks + PD pair blocks) — the rank screen; G13 (complement of Ramsey(3,5)) is excluded by it alone.
- TREE: explicit open targets: Γ19 / its 10-vertex core C10 (R^5, merge-type), Paley(17) (R^4); rank-feasibility question in notes/H_three_graphs.md.
- NOGO: local link conditions, ϑ, SW heights, the integral primary obstruction and the rank screen together cannot close the counting route: Γ19 and Paley(17) pass all of them (exact).
- NOGO: Λ′ alone does not exclude every 7-chromatic subgraph of SG(9,2) (CEGAR survivor; it is excluded by Lemma T).

## (Earlier header) Deliverable plan (review 0420)
Graphs: G1 = H_0 (edge-critical 7-chromatic subgraph of SG(9,2), R^5); G2 = G13 = complement of the Ramsey(3,5) graph
Cay(Z13, ±{1,5}), i.e. Cay(Z13, ±{2,3,4,6}) (α = 2, ω = 4, χ = 7, R^5); G3 = Γ19 = Cay(Z19, ±{1,2,3,5,7}) (α = 3, χ = 7, R^5).
Screens: Λ, Λ′, Theorem A (α ≤ 2 subsets), Lemma V/V+ (ϑ), rank: interlacing of J − D on co-matching sets and joins of
α ≤ 2 parts (pos(J − D) ≤ n + 1), Lemma S/T (SW heights; integral primary obstruction).
- P11 (written before computing): (a) G13 is non-topological (w⁵ = 0 on Hom(K2, G13)), 7-vertex-critical, and excluded in
  R^5 by Theorem A (rank: χ ≤ pos(J − D) ≤ 6); (b) Γ19 is 7-vertex-critical and survives every exact screen, including the
  join-inertia rank bound (value ≤ 6) — it stays a candidate, numerically non-realisable; (c) H_0's zig-zag-free 7-colouring
  re-verifies (not topologically 7-chromatic) and Λ′ excludes it. STOP trigger: no other graphs or searches; if (a) fails
  (G13 topological), replace G13 by H_5; time box 2 h (until ~07:00 UTC); then report and notify.
  OUTCOME: (a), (b), (c) confirmed; in addition Λ′ does not exclude G13 (only the rank constraint does) and Γ19 is not edge-critical (Γ19* is).

## Current claim (new, 03:55 UTC)
Lemma Λ′ (co-matching link lemma, notes/F_comatching_links.md): in a diameter configuration in R^n, every co-matching vertex set K (non-adjacent pairs inside K pairwise disjoint — e.g. ANY two points) is affinely independent with circumradius² < 1/2 (Lemma J: joins of singletons and pairs), so its common neighbourhood lies on S^(n−|K|) of radius > 1/√2; Λ's conditions (A)–(E) and a new spherical Lemma T (Lemma S: ind Hom(K2, H[L]) ≤ n − |K| − 1) apply. Status: PROVED — reviewer 1 GAPS (Lemma S reweighting, edge cases; fixed), fresh reviewer 2 (1de02050, ~03:56 UTC) COMPLETE. Consequences (certified, two independent programs, explicit certificates):
- all 6 random edge-critical subgraphs H_0..H_5 of SG(9,2) (χ = 7) are NOT diameter subgraphs in R^5 — including the cohomologically loose H_0, H_1, H_2, H_3, H_5 (w^5 = 0), i.e. the first exact non-topological, non-spectral exclusions of 7-critical K5-free graphs in R^5. Certificate H_0: points 03, 04 (non-adjacent) have the disjoint odd cycles 68–15–27 and 17–28–16–58–26 in their common neighbourhood (Kupavskii Thm 2(3) on S^3).
- 35/44 circulant counting candidates for d = 5 excluded; the survivors form ONE isomorphism class Γ19 = Cay(Z_19, ±{1,2,3,5,7}) (α = 3, χ = 7, w^5 = 0, no cyclic-orbit realisation, penalty ≥ 0.73).
- Forbidden in R^5: 2K1 ∨ (odd cycle ⊔ odd cycle); in R^4: 2K1 ∨ F for any F with a component having more edges than vertices.

## Next line (Γ19 rank-feasibility, injective cores)
- P12 OUTCOME: first part refuted (windows w ≤ 14 are injectively realisable, penalty ≤ 3e−15), but W15 = Γ19[{0..14}] (61 edges) is not: min penalty 3.8e−4 / 2.5e−5 / 6.4e−7 / 3.1e−9 at separation 0.1 / 0.05 / 0.02 / 0.005 (∝ sep⁴: near-realisations collapse independent sets, e.g. {2,8,12}, {0,4}, {6,14}). So Γ19's obstruction is injectivity on a 15-vertex window (3-parameter reflection family x_i = σ_i(x_{i−4}) with 4 extra equations: generically empty).
- P14 OUTCOME: refuted — P17 − v (16 vertices, still 6-chromatic) is robustly non-realisable (0.73), but P17 − {0,1} is merge-type (penalty 1.5e−3 = 15·sep⁴ at sep 0.1). General point: proper subgraphs of an (n+2)-critical graph are (n+1)-colourable, hence multiset-realisable (collapse onto a simplex); their obstructions are injectivity (merge) effects, which is exactly Λ′'s territory. P17 core line stopped (trigger).
- P14 (written before running): P17 in R^4 has a vertex-minimal non-realisable induced subgraph (core) on ≤ 12 vertices whose penalty does NOT vanish as the separation → 0 (robust, i.e. not an injectivity effect: penalty at sep 0.01 ≥ 1e−3), which makes an interval/algebraic exclusion feasible. Trigger: if the core's penalty scales like sep⁴ (merge-type), record and stop the P17 core line.
- P13 OUTCOME: confirmed — core C10 = Γ19[{0,5,7,8,9,10,11,12,13,14}] (10 vertices, 30 edges) is not injectively realisable in R^5 (penalty ∝ sep⁴; near-solutions merge 8 and 12), realisable in R^6; vertex-minimal. Target Γ′ (C10 not injectively realisable in R^5) recorded in notes/H_three_graphs.md.
- P13 (before the core search): W15 contains an induced subgraph on ≤ 12 vertices that is not injectively realisable (penalty ≥ 1e−5 at sep 0.1, 60 starts). Trigger: if W15 is a minimal core, go to an exact (interval or algebraic) proof on the reflection family; time box 1 h.
- P12 (written before running code/window_real.py): with distinct points (all distances ≥ 0.1), some window W = {0,…,w−1} of Γ19 with w ≤ 12 has no realisation in R^5 (min penalty ≥ 1e−4 over 60 starts), while windows with w ≤ 8 are realisable (penalty < 1e−12). STOP: if every window up to w = 16 is realisable, the obstruction is global ⇒ stop the core line and record it.

## Theorem W (new, notes/G_window.md; fresh reviewer 609d1212 running)
A 4-diametral SET (α(G) ≤ 3, distinct points) in R^4 / R^5 / R^6 / R^7 has ≤ 24 / 29 / 55 / 85 points (Yi's bounds for configurations: 37 / 51 / 68 / 87). Proof: Theorem A on non-neighbourhoods (deg ≥ N − 2d − 3) + Λ′ pair links (≤ 7 in R^4, ≤ 9 in R^5, recursion above) + double counting. Inside these windows the circulant counting candidates are exactly P17 (R^4) and Γ19 (R^5); both pass every local/spectral/SW condition ⇒ exact barrier: local methods cannot close the counting route.

## Target lemma (explicit, open)
- P: the Paley graph P17 is not a diameter subgraph in R^4 (α = ω = 3, h = 3, ϑ(P̄17) = √17, Λ′/D+/Theorem-A-on-subsets pass, no cyclic realisation, penalty ≥ 1.43). If it were realisable, Borsuk would fail in R^4.
- Γ: Γ19 is not a diameter subgraph in R^5. It is the only d = 5 circulant counting candidate (N ≤ 24) surviving every exact cap (T/SW, V+, A, Λ′); if it were realisable, Borsuk would fail in R^5.
- K4 (α ≤ 3 ⇒ χ ≤ pos(J − D)): OPEN (notes/E_K4_open.md); would exclude Γ19.

## Predictions and stopping triggers
- P1: refuted for Λ on circulants (0/44, 0/325) ⇒ clique-link line stopped. Superseded by Λ′ (35/44).
- P2: confirmed (AWS kd1: no k-diametral configuration, k = 4, 5, d = 4–7). No expansion.
- P3: K4 recorded open.
- P4: penalty part confirmed (H_0 0.70, H_5 0.67); small-core part refuted (H − v realisable for most v) ⇒ core search stopped. Exact exclusion then came from Λ′.
- P6: refuted in part — 3/44 d = 5 circulants have w^5 ≠ 0 (all three also excluded by Λ′).
- P7 (POST-HOC: written after the 7-second d = 6 run had already finished; not a valid prediction): Λ′ excludes 257/325 (79%) of the d = 6 circulant counting candidates in R^6 = 41 of 50 isomorphism classes (out/cm_circ_d6.jsonl); survivors: 9 classes (N = 22: 5, 23: 3, 25: 1), all with w^6 = 0; independent verification running.

- P8 (written before running code/k4_test.py): target K4 holds on Γ19 — no configuration in any dimension (k = 18) with unit pairs ⊇ E(Γ19), all distances ≤ 1, and pos(J − D) ≤ 6 (best objective ≥ 1e−3 over 40 starts). Controls: C5 with P = 2 must fail (Theorem A′), C6 with P = 2 must succeed. Trigger: objective < 1e−8 ⇒ extract an exact witness (counterexample to K4) and stop the K4 line; otherwise record numerical support, no expansion. OUTCOME: confirmed numerically (best 0.478 at k = 18, 0.491 at k = 6; controls behave); recorded in notes/E_K4_open.md; no expansion.

- P9 OUTCOME: REFUTED — after 980 iterations CEGAR found a 7-chromatic subgraph of SG(9,2) (178 edges, out/sg92_survivor.jsonl) passing Λ′ (both programs) and Λ; it has w⁵ ≠ 0, so Lemma T excludes it (topological, not a target). Trigger applied: line stopped. Open: whether Λ′ ∪ T exclude every 7-chromatic subgraph of SG(9,2).
- P9 (written before running code/cegar_lp.py): every subgraph H ⊆ SG(9,2) with χ(H) ≥ 7 violates Λ′ in R^5 (CEGAR returns UNSAT within 1 h); same for KG(9,2) within 2 h. Trigger: no resolution in budget ⇒ stop and record unresolved; a SURVIVOR ⇒ compute its w^5 and penalty, record it as an explicit target, claim refuted.

- P10 (written before the rerun) — OUTCOME: confirmed (d = 5: the rerun gives the same 44 graphs, none for N = 25–29, Γ19 only; d = 4: one class, P17): with the corrected circulant screen (earlier versions skipped connected circulants without a unit generator) Λ′ leaves only the Γ19 class among d = 5 circulant counting candidates with 19 ≤ N ≤ 29 (the window given by Theorem W, notes/G_window.md), and at most 5 classes for d = 4 (16 ≤ N ≤ 24). Trigger: if > 10 classes survive for d = 5, stop extending and report Λ′ as insufficient there.

## Results with labels
- proved: Theorem A/A′ (α ≤ 2), Lemma V (superseded by V+), clique facts, Lemma Λ, Lemmas Λ′, J, S (reviewers COMPLETE).
- certified (exact computation): Λ′ exclusions above (out/cert_critsub_SG92_R5.jsonl, out/cert_circ_d5_R5.jsonl); H_4 also by w^5 ≠ 0 (code/sw_index.py, validated on K4, K5, C5, C7, K33, Grötzsch, Kaiser–Stehlík G_9).
- numerical: kd1 counting search negative; H_0/H_5 penalties ≥ 0.67; Γ19 penalty ≥ 0.73; zig-zag-free 7-colourings of H_0, H_5 (coind B0 ≤ 5).
Files: notes/A_alpha2.md, B_graph_caps.md, C_counting_route.md, D_link_lemma.md, E_K4_open.md, F_comatching_links.md; LEDGER.md; code/comatch_screen.py, cert_verify.py, sw_index.py; out/.
Next: novelty scout on Λ′ (running); independent d = 6 certificates (running); SW of the SG(10,3) critical subgraph (R^4, running); attack target Γ.
