DONE
UTC: 2026-12-02 23:15
Summary (agent crit8, n = 8, TREE D7 inverted: start from a 10-critical non-topological graph, test realisation in R^8):
the natural smallest candidate C7[K4] is NOT realisable — Theorem C (proved, elementary, two fresh reviews) — via a new sharp
"robust Kneser" Lemma K; Catlin-type blow-ups are thereby closed in R^8; side results: Lemma RV (rank-d vector colouring,
proved), Paley(61) not in R^8 (certified). No counterexample candidate survives with an exact realisation.

## Claims with status
1. Theorem C — PROVED (theorem_C.md; reviewer 1: Theorem C no gap, corollary gap fixed; reviewer 2: sound, wording fixed).
   C7[K4] (28 vertices, chi = 10, 10-critical, omega = 8, alpha = 3, theta-bar 8.44, SW height 6: every earlier barrier silent)
   admits no map into R^8 with unit edges and all distances <= 1, coincident points allowed; i.e. no diameter graph of R^8
   receives a homomorphism from C7[K4]. Proof: Jung + regular 7-simplices on consecutive block pairs give a slack budget
   sum eps <= 1/18 per K8; the spherical lift z_u = (sqrt2 (x_u - o), sqrt(1 - 2R^2)) in R^9 makes consecutive block spans
   nearly orthogonal (cosine <= 2/15); Lemma K forbids this (needs cosine >= sin(pi/14) > 1/7).
   Scope: injective realisations are already excluded by Kupavskii–Polyanskii's Moric–Pach theorem (arXiv:1402.3694; consecutive
   K8's share 4 < 6). Theorem C adds homomorphic images (coincidences), an elementary proof and Lemma K.
2. Lemma K (robust Kneser chain) — PROVED, sharp: m-dim subspaces Y_0..Y_{2k} of R^D (cyclic) with m > k(D - 2m) have
   max_i ||P_{Y_i} P_{Y_{i+1}}|| >= sin(pi/(2(2k+1))); attained (numerics 0.22252, 0.30902, 0.17370 for n = 7, 5, 9). Novelty
   (scout, arXiv): NOT FOUND.
3. Family — PROVED: C_{2k+1}[K_m] (m >= k + 1, chi >= 2m + 2) is not a diameter subgraph of R^{2m} for every k <= 8, m >= k + 1,
   and for every k once m is large (out/thmC_check.json). Blow-ups G[K4] in R^8 need odd girth(G) >= 9 (with coincidences) and
   G a matching (injective, by Moric–Pach) — reviewed (KP corollary: COMPLETE).
4. Lemma RV — PROVED (fresh reviewer COMPLETE): radial projection from the circumcentre turns any diameter subgraph of R^d into a
   rank-d vector colouring with threshold -1/d (unit vectors in R^d, <= -1/d on edges). Numerical screen: fails for C7[K4]/R^8,
   Paley 37, 53, 61 in R^8 and every open circulant target of agents/graph (P29/R^6, P37/R^7, P41/R^7, C22_2, C22_4, C23b/R^6).
   Exact VC certificate: P17/R^4 (both programs; second proof of Theorem P).
5. Paley(61) not a diameter subgraph of R^8 — CERTIFIED (graph agent's reviewed Gamma-reduced level-2 pipeline, unchanged code;
   kappa = 836433/4649345; circ_sos_cert CERTIFIED, independent circ_sos_verify 'no realisation'; out/gamcert_p61_d8.json.gz).
   With Theorem Q (P73): the open Paley counting candidates in R^8 are P37 (chi 10) and P53 (chi 11).
6. Negative / numerical: level-2 SOS is FEASIBLE for C7[K4]/R^8 in the geometric, the vector-colouring and even the exact Kneser
   formulation (degree-4 certificates cannot express Lemma K); for P37/R^8 and P53/R^8 geometric level 2 (also with Sherali–Adams
   products for P37) and VC level 2 are feasible (predictions P2, P3 falsified; P4 falsified for q = 61; P5 confirmed).
   Lorentzian relaxation of C7[K4] (pos <= 9, neg <= 1, signs on non-edges) infeasible numerically (target K4 on C7[K4]).
7. Candidate checks for C7[K4] (exact): chi = 10 (alpha = 3 counting + explicit 10-colouring), 10-critical (G - v, both edge
   orbits), Lambda/Lambda' pass, iota = 8, SW height 6 (w^6 != 0, w^7 = 0): non-topological, K9-free, alpha >= 3.

## Compact bridge
Not applicable: all claims are non-existence statements for configurations (no splitting claim).

## Files
theorem_C.md (Theorem C, Lemma K, Lemma Z, corollaries, reviews); notes.md (candidate, structure, Lemma RV, numerics, SOS limits,
Kupavskii–Polyanskii relation, Paley); code/: thmC_check.py, kneser_robust.py, kp_screen.py (Moric–Pach screen),
vc_sos_{sym,gamma,cert,verify}.py, veccol_{rank,any}.py, lorentz{2,3}.py, realize.py, c7k4_margin.py, c7k4_colour.py, mk_c7k4.py,
copies of agents/graph circ_sos_{sym,gamma,cert,verify}.py; screens/ (C7[K4] screens); out/ (certificates, logs); aws/ (run logs).

## Suggested TREE / NOGO lines
- NOGO (proved): C7[K4] (10-critical Catlin blow-up, alpha 3, omega 8, non-topological) admits no homomorphism into a diameter
  graph of R^8 (Theorem C; robust Kneser Lemma K, sharp constant sin(pi/(2n))) — agents/crit8/theorem_C.md.
- NOGO (proved): cycle blow-ups C_{2k+1}[K_m] are not diameter subgraphs of R^{2m} (k <= 8, m >= k + 1); K4-blow-ups G[K4] in R^8
  need odd girth >= 9 (and G a matching if injective) — agents/crit8/theorem_C.md.
- NOGO (certified): Paley(61) not in R^8 (Paley counting candidates left in R^8: P37, P53) — agents/crit8/notes.md section 8.
- TREE D7 (n = 8): graph-first inverted — Catlin blow-ups closed; counting (Paley) candidates P37, P53 remain, numerically
  excluded by Lemma RV; degree-4 SOS cannot close them.
- Tools: Lemma RV (rank-d vector colouring, necessary condition); Moric–Pach screen code/kp_screen.py (should join Lambda/Lambda'
  in the graph screens: C7[K4] passed all existing screens but fails Moric–Pach injectively); Lemma K (robust Kneser).
- Suggested next node (proof side): sets in R^8 whose diameter graph contains a K8 split into 9 (would force omega <= 7 for
  counterexamples; Theorem B handles K9).
