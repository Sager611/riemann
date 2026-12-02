WORKING
UTC: 2026-12-02 22:59
Claim: Theorem C (PROVED, elementary, 2 fresh reviewers): C7[K4] — the smallest natural 10-critical, non-topological, K9-free, alpha = 3 candidate for n = 8 — admits NO map into R^8 with unit edges and all distances <= 1 (coincidences allowed), i.e. no diameter graph in R^8 receives a homomorphism from C7[K4]. Barrier lemma for the Catlin-type class: Lemma K (robust Kneser chain). File: theorem_C.md.

## Results
1. Theorem C — PROVED. Proof: Jung (R^2 <= 4/9) + regular 7-simplices on consecutive block pairs give a slack budget sum eps <= 1/18 per K8; the spherical lift z_u = (sqrt2(x_u - o), sqrt(1 - 2R^2)) in R^9 makes the 4-dim block spans nearly orthogonal (consecutive cosine <= 2/15); Lemma K forbids 7-cycles of 4-dim subspaces of R^9 with consecutive cosines < sin(pi/14) = 0.2225. Reviewer 1: Theorem C no gap (corollary gap fixed); reviewer 2: sound, wording gaps fixed.
   Honest scope: for INJECTIVE realisations the statement already follows from Kupavskii–Polyanskii (arXiv:1402.3694, Moric–Pach: two unit d-simplices in R^d with union of diameter 1 share >= d - 2 vertices; consecutive K8's of C7[K4] share 4 < 6). Theorem C adds: all homomorphic images (coincident points), an elementary proof, and Lemma K. The existing screens (Lambda, Lambda', iota) do not test Moric–Pach: suggested new screen.
2. Lemma K (robust Kneser chain) — PROVED, sharp: m-dim subspaces Y_0..Y_{2k} of R^D with m > k(D - 2m) have max_i ||P_{Y_i}P_{Y_{i+1}}|| >= sin(pi/(2(2k+1))). Numerically attained (code/kneser_robust.py: 0.222523 for (4,9), (3,6), (2,4)). Novelty scout (arXiv): NOT FOUND.
3. Family: C_{2k+1}[K_m] (m >= k + 1, chi >= 2m + 2) is not a diameter subgraph of R^{2m} for k <= 8 and all m >= k + 1, and for every k when m is large (table: out/thmC_check.json). Blow-ups G[K4] in R^8 need odd girth(G) >= 9 (and, injectively, G a matching by Moric–Pach).
4. Lemma RV (PROVED, elementary; notes.md section 3): radial projection from the circumcentre gives a rank-d vector colouring with threshold -1/d of any diameter subgraph of R^d. Numerically fails for C7[K4]/R^8, Paley 37/53/61 in R^8 and all open circulant targets of agents/graph. Exact VC certificates: P17/R^4 (CERTIFIED both programs, Gamma-reduced; second proof of Theorem P).
5. Paley(61) is not a diameter subgraph of R^8: CERTIFIED (graph agent's reviewed pipeline, Gamma-reduced level 2, kappa = 836433/4649345; independent verifier running). Prediction P4 (feasible) FALSIFIED for q = 61; P37/R^8 and P53/R^8 level-2 FEASIBLE (kappa -0.0021, -0.0020): open; VC Gamma-reduced runs on AWS.
6. Candidate checks for C7[K4] (all pass): chi = 10, 10-critical, omega = 8, alpha = 3, theta-bar 8.44, Lambda/Lambda' pass, iota = 8, SW height 6 (w^6 != 0, w^7 = 0).
7. Negative (numerical): level-2 SOS is feasible for C7[K4]/R^8 in the geometric, VC and even the exact-Kneser formulation (P2, P3 FALSIFIED): degree-4 certificates cannot see Lemma K.

## Files
theorem_C.md (statement, proof, reviews); notes.md (structure, Lemma RV, numerics, SOS limits); code/ (thmC_check.py, kneser_robust.py, vc_sos_{sym,gamma,cert,verify}.py, veccol_*.py, lorentz*.py, realize.py, c7k4_colour.py, copies of graph agent's circ_sos_*); screens/; out/; aws/.

## Suggested TREE/NOGO lines
- NOGO (proved): C7[K4] (10-critical Catlin blow-up) admits no homomorphism into a diameter graph of R^8 (Theorem C; Lemma K robust Kneser chain) — agents/crit8/theorem_C.md.
- NOGO (proved): C_{2k+1}[K_m] in R^{2m}, k <= 8, m >= k+1; K4-blow-ups G[K4] in R^8 need odd girth >= 9.
- NOGO (certified): Paley(61) not in R^8 (with Theorem Q's P73: open n = 8 Paley candidates are P37, P53).
- Tool: Lemma RV (rank-d vector colouring) — necessary condition, numerically decisive on all open counting targets; Moric–Pach screen (any two K_d share >= d - 2) should be added to the graph screens.

## Predictions (cont.)
- P5 (22:59, before the runs): Sherali–Adams products (circ_sos_gamma SA) and VC level 2 leave P37/R^8 and P53/R^8 FEASIBLE (kappa <= 0). Stop trigger: if all feasible, the Paley line stops here (record P37, P53 as open n = 8 counting candidates).

## Reviews
- Theorem C / Lemma K: reviewer 1 and 2 (fresh) — Theorem C no gap; corollary/wording gaps fixed.
- Lemma RV + KP corollary: fresh reviewer (~22:55 UTC) VERDICT COMPLETE.

## Next
P37/P53 SA and VC retries (CLARABEL2, AWS); then DONE.
