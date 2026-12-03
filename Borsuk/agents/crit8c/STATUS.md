DONE
UTC: 2026-12-03 12:45
Agent crit8c (n = 8, independent graph-first nominee; BRIEF.md; review 1113 START 3: realise H3a). Write-up: notes.md.

## Summary
Nominee H3a (out/H3a.jsonl): 28 vertices, 202 edges, alpha = 3 (chi >= 10 by 28 > 27), omega = 7, 10-critical, twin-free,
|Aut| = 1 (no blow-up, no Cayley/circulant). Built as the far graph of an RV-extremal configuration (28 unit vectors in R^8,
every 4 with cosine <= -0.1265 somewhere), so it passes Lemma RV_8 by construction. Passes every exact screen. No realisation
in R^8: all six realisation methods end in collapsed basins; mechanism found: every realisation of H3a - v is a colouring
collapse (numerically, five v), which by Prop Q excludes H3a. Exact exclusion = one rigidity statement (open obligation).
Stop trigger (penalty >= 0.3) met; parked.

## Claims with status
1. H3a: alpha = 3, omega = 7, chi = 10, 10-critical, |Aut| = 1 — CERTIFIED (out/H3a_comb_cert.json; crit8b comb_verify.py
   VERIFIED, own exhaustive alpha). Reviewer: SOUND.
2. Screens — CERTIFIED: RV_8 (integer vectors, max edge cosine -0.12649; out/H3a_rv8_cert.json, rv_verify.py);
   theta(H3a-bar) <= 15/2 (exact LDL, out/H3a_theta_cert.json); Lambda, Lambda' no violation; iota = 8; KP vacuous (no K8);
   SW w^4 != 0. Reviewer: SOUND.
3. Remark R — PROVED (reviewer SOUND): RV_d implies ind Hom(K2, H) <= d - 1 (explicit Z2-map), so RV subsumes Lemma T;
   H3a is not index-type.
4. Prop P — PROVED (reviewer SOUND after a fix): every proper subgraph of H3a is realisable in R^8 (9-colouring onto a unit
   8-simplex); no infeasible subsystem exists among subgraphs.
5. Prop Q — PROVED (reviewer SOUND): if every realisation of H3a - v is a colouring collapse for one v, H3a is not realisable.
6. Realisation of H3a in R^8 — NUMERICAL, negative: 2,000 random + 200 homotopy + 200 RV-structured starts, K7-anchored
   (2 x 500), separation 0.1-0.5: best 0.725681474733575; rank-8 Gram CCP: tail -> 1/2 (R^9 collapse); edges alone:
   unit-distance realisations exist but are rigid with squared diameter >= 2.0; H3a - e: x_u = x_w forced (3 edges);
   H3a - v: all 47-95 exact realisations per v are tripled simplices (5 v); any 26-vertex induced subgraph is flexible.
7. Universal floor — formula PROVED, optimality NUMERICAL: c3 = (1635 - 640 sqrt5)/281 = 0.725681474733575 (regular-decagon
   defect) is the best penalty for H3a, C7[K4]/R^8, Gamma19/R^5, C22_2, C22_4/R^6 and the class-wide alpha = 3 search;
   realisation penalties of alpha = 3 counting candidates are graph-blind. Reviewer: algebra SOUND.
8. Class-wide counting searches in R^8 — NUMERICAL: 28 points with every 4 containing a unit pair (alpha <= 3): 120 local +
   41,143 AWS starts (separation 0.15), all at c3 (+ repulsion); 37 points, alpha <= 4: 2,144 AWS starts, best 0.8324.
9. RV-extremal data — NUMERICAL (certified at d = 8 by claim 2): alpha = 3 graphs with 3(d+1)+1 vertices pass strict RV_d
   only from d = 8 on (d = 2..6 infeasible, d = 7 boundary only); g_3(8) = 28 (n = 29, 30 infeasible).
10. Cayley route — NUMERICAL: vertex-transitive non-blow-up counting graphs (Dic7, Z2xZ2xZ7, D14 alpha = 3; F39 alpha = 4)
   fail RV_8.
Predictions: P1 falsified (Cayley route); P2, P3, P4, P5, P6 confirmed.

## Open obligation (exact exclusion of H3a)
R(v): every diameter-1 realisation of H3a - v in R^8 is a colouring collapse (true numerically for v = 0, 4, 13, 20, 27).
It is a one-graph case of the extremal uniqueness in Yi's conjecture f4(E^d) = 3d + 3; uniqueness of the tripled simplex
for 4-diametral 3(d+1)-point configurations would close the alpha = 3 counting route in R^4..R^8. Level-2 SOS cannot help
(theta(H3a-bar) = 7.10 < 8, the graph agent's theta-law).

## Compact bridge
Not applicable: non-existence and screen statements for finite configurations only.

## Files (Borsuk/agents/crit8c/)
notes.md (sections 0-9); out/: H3a.jsonl, H3a_edges.json, H3a_comb_cert.json, H3a_rv8_cert.json, H3a_theta_cert.json,
H3a_link.jsonl, H3a_comatch.jsonl, realisation logs (*.out), Cayley screens (s1_*, s2_*; funnel outputs regenerate with
code/funnel.py), *.npy configurations (gitignored); aws/: fk2 runs (json, logs); code/: funnel.py, screen1.py, screen2.py,
famstat.py, rvone.py, gk.py, gk_anal.py, gk_struct.py, fk.py, fk2.py, fk_anal.py, fk_eval.py, mk_nominee.py,
rv_from_vecs.py, real_from.py, anchored.py, ccp_rank.py, udg.py, udg_anal.py, mindiam.py, maxdist.py, forced.py,
rigid_probe.py, core_rigid.py, colrigid.py, img_r9.py, h3a_struct.py (screens reuse crit8b/code and graph/code).

## Suggested TREE / NOGO lines
- TREE D7 (n = 8 graph-first), crit8c: RV-designed nominee H3a (28 v, alpha 3, omega 7, 10-critical, asymmetric) passes
  every exact screen incl. strict RV_8; no realisation in R^8 by six methods; H3a - v is colouring-rigid (numerical);
  exclusion reduces to rigidity R(v) (Prop Q) — parked.
- NOGO (numerical, methodological): realisation penalties of alpha = 3 counting candidates equal the graph- and
  dimension-independent decagon floor c3 = (1635 - 640 sqrt5)/281 (H3a, C7[K4], Gamma19, C22_2, C22_4, class-wide search);
  such penalties do not discriminate candidates. Trigger: a configuration below c3, or a non-collapse realisation of a
  tight (3(d+1)-point) alpha = 3 configuration.
- NOGO (numerical): counting route in R^8 — 4-diametral 28-point and 5-diametral 37-point configurations: none (43,000+
  starts, all collapsed) — agents/crit8c/aws.
- Tool / lemma: Remark R (RV_d implies the index ceiling); RV-extremal far graphs (code/gk.py + mk_nominee.py) produce
  screen-passing counting candidates in any (d, alpha); strict RV_d is necessary for counterexamples (Jung + Theorem B).
- TREE (theory target): extremal uniqueness for f4 (tripled simplex) would kill all alpha = 3 counting candidates in
  R^4..R^8; H3a gives the concrete test case R(v).

