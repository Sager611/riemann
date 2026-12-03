WORKING
UTC: 2026-12-03 10:20
Agent crit8c (n = 8, independent graph-first nominee; brief BRIEF.md). Started 08:16 UTC.

## Current claim
Nominee H3a (out/H3a.jsonl): 28 vertices, 202 edges, alpha = 3 (so chi >= 10), omega = 7 (K8-free: KP and Lemma K vacuous),
twin-free (no G[K_m] blow-up), degrees 13-17 (not vertex-transitive: no circulant/Cayley), 10-critical (SAT: chi = 10,
every H3a - v and every H3a - e 9-colourable; numerical SAT, certificate pending). Passes Lemma RV_8 numerically with margin
(max edge cosine -0.1265 < -1/8). Class: far-graph of an RV-extremal spherical configuration (new construction, below).
Screens (theta, Lambda, Lambda', iota, SW) and realisation numerics: running.

## Measured so far (numerical unless stated)
1. Cayley route (planned nominee class) fails Lemma RV_8: all alpha = 3, omega <= 7, twin-free Cayley graphs on the
   non-cyclic groups of order 28 (Dic7: 161 graphs, Z2xZ2xZ7: 495, D14 deg <= 16: 110 spectral classes) have RV_8 penalty
   >= 1.5e-3 (best max edge cosine -0.114); F39 = Z13 x| Z3 (alpha = 4, deg 16, one class): 0.178. So vertex-transitive
   non-blow-up counting graphs are not RV_8-feasible here; nominee switched to an RV-designed graph.
2. RV-extremal configurations (code/gk.py): unit vectors in R^d whose near graph (cosine > -t) is K_{k+1}-free.
   k = 3, n = 3(d+1)+1: infeasible at t = 1/d for d = 2, 3, 4, 5 (penalties 0.36, 0.19, 0.058, 0.051), FEASIBLE for d = 8
   (n = 28) up to t = 0.127 > 1/8. So "RV_d and alpha <= 3 => n <= 3(d+1)" is false in R^8 (numerically).
3. Class-wide realisation search (code/fk.py; = graph agent's k-diametral search, now d = 8): 28 points in R^8, every 4 with
   a unit pair (alpha <= 3, chi >= 10): 120 starts (random + simplex) all end at 0.725681474733575 = the planar regular-
   decagon defect (6 tripled simplex vertices joined to a regular decagon, x = 4 rho^2 = 41.18/34.93). Same value for
   d = 2, 3, 4, 5, 8 (graph-independent, dimension-independent floor). alpha = 4 planar floor (13-gon): 0.83082.

## Predictions (written 08:35 UTC, before any run)
- P1 (Cayley nominee passing RV_8): FALSIFIED (item 1); replaced by the RV-designed nominee.
- P2 (main): the nominee's realisation penalty in R^8 stays >= 0.5 over >= 2,000 random starts, >= 200 homotopy starts and
  separation-constrained runs. Stop trigger: best >= 0.3 => record, DONE; < 1e-6 => exact reconstruction + DRAT + reviewer.
- P3 (written 09:40, before running): H3a passes Lambda, Lambda', iota, theta(H3a-bar) < 9 and has SW height < 8.
- P4 (09:40): H3a's realisation penalty sits at an alpha = 3 defect floor (0.6-0.9), like C22_2 (0.7257) and C7[K4].

## Results 10:20 UTC (details notes.md)
- H3a exact screens: alpha = 3, omega = 7, 10-critical, |Aut| = 1 (comb_verify VERIFIED); RV_8 exact (integer vectors, max
  edge cosine -0.12649); theta(H3a-bar) <= 15/2 (exact LDL); Lambda, Lambda' pass; iota = 8; KP vacuous; ind <= 7 by RV
  (Remark R, notes.md section 3); SW w^4 != 0. P3 CONFIRMED.
- H3a realisation in R^8: 2,000 random starts 0.7256814747335749; 200 homotopy starts 0.7256814747335751; SEP 0.1/0.2/0.3 =
  floor + 18 SEP^4 (collapse persists); SEP 0.5: 1.75. P2, P4 CONFIRMED; stop trigger met (>= 0.3): record.
- Universal floor c3 = (1635 - 640 sqrt5)/281 = 0.725681474733575 (regular-decagon defect): also C7[K4]/R^8, Gamma19/R^5,
  C22_2, C22_4/R^6 and the class-wide 28-point search in R^8. Penalties of alpha = 3 counting candidates are graph-blind.

## AWS expansion (prediction written 10:20 UTC, before launch)
Runs (code/fk2.py, 2 h each, 12 processes): 37 points in R^8 with every 5 containing a unit pair (alpha <= 4, chi >= 10):
5 random + 3 simplex-start processes, 2 with separation 0.15; 2 processes 28 points (alpha <= 3) with separation 0.15.
Decision: a start below 0.5 refutes the universal-floor picture (then: that configuration becomes the lead; < 1e-8 =>
counterexample protocol: exact coordinates, DRAT, reviewer). Otherwise the alpha = 4 counting class in R^8 is recorded as
collapsing onto its planar floor, and n = 8 graph-first stays parked.
- P5: (37, 8, 4) best >= 0.80 in every mode (planar alpha = 4 floor 0.8308 in this functional); no start below 0.5.
- P6: (28, 8, 3), SEP 0.15: best >= c3 + 18 * 0.15^4 = 0.7348 (collapse persists, repulsion paid).

## Files
code/funnel.py, screen1.py, screen2.py, rvone.py (Cayley route); code/gk.py, gk_anal.py (RV-extremal); code/fk.py,
fk_anal.py (class-wide search); code/mk_nominee.py (nominee); out/H3a.jsonl, out/gk28_m0015.npy (its vectors).


