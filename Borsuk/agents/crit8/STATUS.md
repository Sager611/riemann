DONE
UTC: 2026-12-02 23:50
Summary (agent crit8; n = 8; TREE D7 inverted: start from a 10-critical non-topological graph, test realisation in R^8).
Outcome = FAILURE branch of the brief with a barrier: the natural smallest candidate C7[K4] (28 vertices, chi = 10, 10-critical,
omega = 8, alpha = 3, theta-bar 8.44, SW height 6 — every earlier screen silent) admits no realisation in R^8, even with coincident
points (Theorem C, two independent proofs, two fresh reviews). New tool: Lemma K (sharp robust Kneser chain). Side results:
Lemma RV (rank-d vector colouring, reviewed), Paley(61) not in R^8 (certified). No candidate survives with exact coordinates.

## Claims with status
1. Theorem C — PROVED (theorem_C.md). No map C7[K4] -> R^8 with unit edges and all distances <= 1 (coincidences allowed); i.e. no
   diameter graph of R^8 receives a homomorphism from C7[K4].
   Proof 1 (elementary): Jung (R^2 <= 4/9) + regular 7-simplices on consecutive block pairs give a slack budget sum eps <= 1/18 per K8;
   the spherical lift z_u = (sqrt2 (x_u - o), sqrt(1 - 2R^2)) in R^9 makes consecutive 4-dim block spans nearly orthogonal (cosine
   <= 2/15); Lemma K forbids this (needs >= sin(pi/14) > 1/7). Reviews: reviewer 1 — Theorem C no gap (corollary gap fixed);
   reviewer 2 — sound (wording fixed).
   Proof 2 (certified): Kupavskii–Polyanskii (arXiv:1402.3694, Moric–Pach) => block images pairwise share >= 6 of 8 points =>
   (kissat + drat-trim VERIFIED, union sizes 11..20 UNSAT) <= 10 points => chi <= 9. For INJECTIVE realisations KP alone suffices
   (consecutive K8's share 4 < 6): the injective case was already a consequence of the literature; the existing screens
   (Lambda, Lambda', iota) do not test it — new screen code/kp_screen.py.
2. Lemma K (robust Kneser chain) — PROVED, sharp (theorem_C.md): m-dim subspaces Y_0..Y_{2k} of R^D (cyclic) with m > k(D - 2m)
   satisfy max_i ||P_{Y_i} P_{Y_{i+1}}|| >= sin(pi/(2(2k+1))); attained (numerics 0.22252, 0.30902, 0.17370 for n = 7, 5, 9).
   Novelty scout (arXiv only): NOT FOUND.
3. Family — PROVED: C_{2k+1}[K_m] (m >= k + 1, chi >= 2m + 2) is not a diameter subgraph of R^{2m} for k <= 8 and all m >= k + 1, and
   for every k once m is large (out/thmC_check.json). K4-blow-ups G[K4] in R^8: odd girth(G) >= 9 with coincidences; G a matching if
   injective (KP corollary, reviewer COMPLETE).
4. Lemma RV — PROVED (fresh reviewer COMPLETE; notes.md section 3): radial projection from the circumcentre turns any diameter
   subgraph of R^d into a rank-d vector colouring with threshold -1/d. Numerically fails for C7[K4]/R^8, Paley 37/53/61 in R^8 and
   for every open circulant target of agents/graph (P29/R^6, P37/R^7, P41/R^7, C22_2, C22_4, C23b/R^6). Exact VC certificate:
   P17/R^4 (both programs; second proof of Theorem P).
5. Paley(61) is not a diameter subgraph of R^8 — CERTIFIED (graph agent's reviewed Gamma-reduced pipeline, code unchanged;
   kappa = 836433/4649345; circ_sos_cert CERTIFIED + independent circ_sos_verify 'no realisation'; out/gamcert_p61_d8.json.gz).
   With Theorem Q (P73), the Paley counting candidates left in R^8 are P37 (chi 10) and P53 (chi 11): numerically non-realisable,
   but every degree-4 relaxation tried is FEASIBLE (geometric, + Sherali–Adams (P37), + Jung radius bound, vector-colouring) —
   budget-exhausted for degree 4.
6. Negative (numerical solver results, not proofs): level-2 SOS is feasible for C7[K4]/R^8 in the geometric, vector-colouring and
   exact-Kneser formulations (so degree-4 certificates cannot express Lemma K). Lorentzian relaxation of C7[K4] (pos <= 9, neg <= 1,
   signs on non-edges) is infeasible numerically (target K4 on C7[K4]).
7. Exact candidate checks for C7[K4]: chi = 10 (alpha = 3 counting + explicit 10-colouring), 10-critical (G - v, both edge orbits
   9-coloured and checked), Lambda/Lambda' pass, iota = 8, SW height 6 (w^6 != 0, w^7 = 0), K9-free.
Predictions: P1 confirmed; P2 (theta-law) and P3 (VC level 2) falsified; P4 falsified for q = 61 only; P5, P6 confirmed (stop
triggers applied; Paley line stopped).

## Compact bridge
Not applicable: all claims are non-existence statements for configurations (no splitting claim).

## Files
theorem_C.md (Theorem C: two proofs, Lemma K, Lemma Z, corollaries, reviews); notes.md (candidate, structure, Lemma RV, numerics,
SOS limits, KP relation, Paley); code/: thmC_check.py, kneser_robust.py, kp_screen.py, kp_comb.py, vc_sos_{sym,gamma,cert,verify}.py,
geoj_sos_gamma.py, veccol_{rank,any}.py, lorentz{2,3}.py, realize.py, c7k4_margin.py, c7k4_colour.py, mk_c7k4.py, copies of
agents/graph circ_sos_{sym,gamma,cert,verify}.py; screens/ (C7[K4] screens); out/ (certificates, logs, kp_comb_c7.log,
thmC_check.json); aws/ (run logs).

## Suggested TREE / NOGO lines
- NOGO (proved): C7[K4] (10-critical Catlin blow-up, alpha 3, omega 8, non-topological) admits no homomorphism into a diameter graph
  of R^8 — Theorem C (elementary: robust Kneser Lemma K; also via Kupavskii–Polyanskii + DRAT) — agents/crit8/theorem_C.md.
- NOGO (proved): cycle blow-ups C_{2k+1}[K_m] are not diameter subgraphs of R^{2m} (k <= 8, m >= k+1); K4-blow-ups G[K4] in R^8 need
  odd girth >= 9 (G a matching if injective).
- NOGO (certified): Paley(61) not in R^8; open Paley candidates in R^8: P37, P53 (degree-4 relaxations feasible: budget-exhausted).
- TREE D7 (n = 8): graph-first inverted — Catlin blow-ups closed; the counting class needs a rank argument beyond degree-4 SOS
  (Lemma RV is numerically decisive on every open counting target).
- Tools: Lemma RV (necessary condition, rank-d vector colouring); Moric–Pach screen (code/kp_screen.py) to add to the graph screens;
  Lemma K (robust Kneser chain, sharp).
- Suggested next node (proof side): sets in R^8 whose diameter graph contains a K8 split into 9 parts (would force omega <= 7 for
  counterexamples; Theorem B handles K9).
