WORKING
2026-12-01 23:36 UTC (date -u)

Current claim (n = 8, node: regular simplex exactly critical):
- Theorem A(8): closed Voronoi cell C_0 ∩ Omega has diameter exactly 1; the only unit pairs are (x_S, x_T), |S| = |T| = 5,
  S ∩ T = {0} (lam_S = 1/3 on S, -1/6 off S).  Status: PROVED (proof + exact certified computation; reviewer 23:13 UTC: no substantive gaps, one cosmetic fixed).
- Theorem A(n), n = 3..7: cell diameter < 1.  Status: PROVED (same reduction, exact BnB; same reviewer verdict).
- Theorem B (barrier), 3 <= n <= 8: every bounded K in R^n of diameter 1 containing a unit regular simplex splits into n+1
  parts of diameter < 1 (n = 8: tie-break x_S -> cell f(S) = min cyclic run-end of S mod 9, sharpness Lemma B, closed parts).
  Status: PROVED (proof.md; reviewer 23:13 UTC: no substantive gaps).  Consequence: a Borsuk counterexample in R^n, n <= 8,
  has no n+1 points pairwise at distance = diam (finite: clique number <= n).  Novelty scout: NOT FOUND (closest:
  arXiv:2308.03889, n = 3 finite sets).
- Corollary C (completion criterion), n <= 8: every diameter-1 X inside ⋂_j B(v_j, 1) of some unit regular simplex splits
  into n+1 parts (apply Theorem B to X ∪ simplex).  Kills e.g. every subset of the brief's integer pools (code/an_pool.py).
  Status: PROVED (one-line consequence of Theorem B).
- R^9 (goal 3): no counterexample mechanism found (notes/r9.md, numerical/structural): cell diam 1.0176; bad set is a
  connected 6-5 network with codimension-1 partner sets (unlike R^8), but the coarse Hall model is SAT-colourable up to
  neighbourhood radius 0.03; linear tilted partitions fail already in R^8.

Files (Borsuk/agents/simplex8/):
- proof.md — full statement and proof (Theorems A, B; Lemma B; tie-break).
- notes/reduction.md — reduction of the cell diameter to a 4-variable inequality Phi_n <= 0 (transport + integer box bound).
- cert_phi.py — exact BnB: Phi_n < 0 for n = 3..7 (357..9491 boxes), n = 8 outside |d|_inf <= 1/32 (36,833 boxes);
  sanity: n = 9 fails (as it must), n = 8 without the local box fails only near p*.
- cert_local8.py — exact local certificate at p* (c = 8, C = 160, rho = 1/32: Phi <= -3|d|_inf).
- cellmax2.py — numerics: local maxima of the cell diameter are complementary two-level splits (n = 7: 1.899, 8: 2, 9: 2.071).

- cert_sharp8.py — Lemma B multipliers (3/10, 1/10, rank 8).  run_certs.sh reproduces all certificates.

Next: beyond K_9 in R^8 (goal 4): sets containing a regular 7-simplex (K_8); completion by an apex a± reduces to Theorem B
unless X is spread on both sides of the 7-simplex hyperplane.
