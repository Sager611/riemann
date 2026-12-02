WORKING
UTC: 2026-12-02 04:16
Refocus (orchestrator 00:15 review): non-topological, simplex-free critical graphs; exact certificates; explicit target lemmas, no catalogues.

## Current claim (new, 03:55 UTC)
Lemma Λ′ (co-matching link lemma, notes/F_comatching_links.md): in a diameter configuration in R^n, every co-matching vertex set K (non-adjacent pairs inside K pairwise disjoint — e.g. ANY two points) is affinely independent with circumradius² < 1/2 (Lemma J: joins of singletons and pairs), so its common neighbourhood lies on S^(n−|K|) of radius > 1/√2; Λ's conditions (A)–(E) and a new spherical Lemma T (Lemma S: ind Hom(K2, H[L]) ≤ n − |K| − 1) apply. Status: PROVED — reviewer 1 GAPS (Lemma S reweighting, edge cases; fixed), fresh reviewer 2 (1de02050, ~03:56 UTC) COMPLETE. Consequences (certified, two independent programs, explicit certificates):
- all 6 random edge-critical subgraphs H_0..H_5 of SG(9,2) (χ = 7) are NOT diameter subgraphs in R^5 — including the cohomologically loose H_0, H_1, H_2, H_3, H_5 (w^5 = 0), i.e. the first exact non-topological, non-spectral exclusions of 7-critical K5-free graphs in R^5. Certificate H_0: points 03, 04 (non-adjacent) have the disjoint odd cycles 68–15–27 and 17–28–16–58–26 in their common neighbourhood (Kupavskii Thm 2(3) on S^3).
- 35/44 circulant counting candidates for d = 5 excluded; the survivors form ONE isomorphism class Γ19 = Cay(Z_19, ±{1,2,3,5,7}) (α = 3, χ = 7, w^5 = 0, no cyclic-orbit realisation, penalty ≥ 0.73).
- Forbidden in R^5: 2K1 ∨ (odd cycle ⊔ odd cycle); in R^4: 2K1 ∨ F for any F with a component having more edges than vertices.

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

- P9 (written before running code/cegar_lp.py): every subgraph H ⊆ SG(9,2) with χ(H) ≥ 7 violates Λ′ in R^5 (CEGAR returns UNSAT within 1 h); same for KG(9,2) within 2 h. Trigger: no resolution in budget ⇒ stop and record unresolved; a SURVIVOR ⇒ compute its w^5 and penalty, record it as an explicit target, claim refuted.

- P10 (written before the rerun) — OUTCOME: confirmed (d = 5: the rerun gives the same 44 graphs, none for N = 25–29, Γ19 only; d = 4: one class, P17): with the corrected circulant screen (earlier versions skipped connected circulants without a unit generator) Λ′ leaves only the Γ19 class among d = 5 circulant counting candidates with 19 ≤ N ≤ 29 (the window given by Theorem W, notes/G_window.md), and at most 5 classes for d = 4 (16 ≤ N ≤ 24). Trigger: if > 10 classes survive for d = 5, stop extending and report Λ′ as insufficient there.

## Results with labels
- proved: Theorem A/A′ (α ≤ 2), Lemma V (superseded by V+), clique facts, Lemma Λ, Lemmas Λ′, J, S (reviewers COMPLETE).
- certified (exact computation): Λ′ exclusions above (out/cert_critsub_SG92_R5.jsonl, out/cert_circ_d5_R5.jsonl); H_4 also by w^5 ≠ 0 (code/sw_index.py, validated on K4, K5, C5, C7, K33, Grötzsch, Kaiser–Stehlík G_9).
- numerical: kd1 counting search negative; H_0/H_5 penalties ≥ 0.67; Γ19 penalty ≥ 0.73; zig-zag-free 7-colourings of H_0, H_5 (coind B0 ≤ 5).
Files: notes/A_alpha2.md, B_graph_caps.md, C_counting_route.md, D_link_lemma.md, E_K4_open.md, F_comatching_links.md; LEDGER.md; code/comatch_screen.py, cert_verify.py, sw_index.py; out/.
Next: novelty scout on Λ′ (running); independent d = 6 certificates (running); SW of the SG(10,3) critical subgraph (R^4, running); attack target Γ.
