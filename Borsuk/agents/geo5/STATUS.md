DONE
UTC: 2026-12-04 12:21 (date -u). Wrapped up on orchestrator order (review 2026-12-04_1212: slot moves to n = 6). All my jobs stopped (local and AWS); nothing running.
Agent geo5 (n = 4, Open5): geometric realisability of minimal inconsistent list-colour constraint sets (BRIEF.md; START 3 of review 2026-12-04_0013).

## Answer in one line
Small minimal SEP-1c obstructions are far from realisable in R^4 at T = 0.99 (numerical, <= 6 points), but SEP-1c fails at T = 19/20 on an exact 11-point set (certified), and no dimension-free (Gram/SDP) argument can prove Lemma SEP, because a 5-point obstruction is exactly realisable in R^5 (certified). A proof must use dim = 4 and handle large obstructions.

## Claims (labels per COMMON; reviewer = fresh pi reviewer 2026-12-04 ~12:17 UTC, brief REVIEW_BRIEF_1.md)
1. CERTIFIED + reviewed (verdict: failure certified; one wording fix applied here): SEP-1c (delta = 1/2) FAILS at T = 19/20.
   certs/real_k6_T095_l02.json: exact 11-point set in R^4, 5 contacts + 6 points, r ~ 0.349980 (open residual: 0.3042 < r < 0.369 < 77/208),
   lam ~ (0.180, 0.020, 0.290, 0.300, 0.210) > 0, all contact distances strictly above 1/2 (min ~ 0.500100, so five singleton clusters and
   SEP-1c = SEP-1), points strictly inside, diameter <= 1; lists {3,4},{2,4},{2,3},{3,4},{2,4},{2,3} (all far from p0, p1), 7 far pairs, no list
   colouring (exhaustive). Verifier real_verify.py (Fractions; lists and far graph recomputed from coordinates). Also certs/real_k6_T095_l005.json.
   Scope (reviewer): refutes the T = 0.95 strengthening of Lemma SEP (SEP-1c margin < 5 % on R5); NOT Lemma SEP at 0.99, NOT 5-colourability.
2. CERTIFIED + reviewed (verdict CERTIFIED): dimension-free barrier. certs/sdpbar_P5_r368.json: exact 10-point set in R^5 (contacts span a
   4-space; r ~ 0.368 < 77/208; lam ~ (0.21, 0.11, 0.16, 0.264, 0.264) > 0; contact distances in [1/2, 1]; points strictly inside; diameter <= 1)
   whose SEP-1c system at T = 99/100 has no colouring: the 5-point parity path {3}-{3,4}-{3,4}-{3,4}-{4} (middle points far from p0, p1, p2).
   Verifier sdpbar_verify.py. Consequence (scope per reviewer): arguments using only dimension-independent Gram/inner-product constraints
   (Lemma R's W', W2', degree-2 Gram/SDP certificates) cannot prove Lemma SEP, even for 5-point obstructions; rank <= 4 must be used.
   Earlier instance at r ~ 0.3708: certs/sdpbar_P5.json. Numerical: P5's Gram relaxation is feasible for r in about (0.361, 0.372)
   (max slack +0.00085 / +0.0015 / +0.0020 at r = 0.365 / 0.368 / 0.3702, -0.0003 at 0.36; enum/sdp_rscan*_P5.log).
3. CERTIFIED (not yet reviewed): the 2-point system (two adjacent points with list {4}) is infeasible in ANY dimension for r in [0.3042, 0.3745],
   all weights (lam_a <= 2/5 by lam_a <= 1 - 2r), T = 0.99: certs/sdpcert_k2.json (B&B over weight/radius boxes, 507 rational Farkas leaves +
   110 empty leaves, complete tree), sdpcert_verify.py -> VERIFIED. k = 3, 4 systems: not done (job stopped).
4. NUMERICAL: exact census + R^4 realisability. Minimal inconsistent constraint systems (connected H, far sets F(v), constraint-critical:
   no colour addable, every edge needed; K5-free) for SEP-1c with five clusters: k = 2..6 points: 1, 2, 8, 72, 1642 systems
   (enum/obs2_m5_k5.jsonl, enum/obs_m5_k6.jsonl); merged pair: 21 + 230 (enum/obs_m4_k*.jsonl). Max slack in R^4 at T = 0.99 (squared
   distance, SLSQP 16 starts, free configuration in R5, contacts >= 1/2 apart): -0.098, -0.097, -0.074, -0.070, -0.064 for k = 2..6
   (tau_k = 0.939, 0.940, 0.951, 0.954, 0.957); merged pair <= -0.134. Results: enum/real_m*_k5.jsonl, aws/r6m*_*.jsonl.
   Structure: the best obstructions are 2-list (2-SAT) systems (S^0-level parity paths in one 3-far region, S^1-level cycles in one 2-far region);
   their configurations sit at corners of R5: a contact pair exactly at the merge threshold 1/2, lam_max = 1 - 2r, near-degenerate contacts.
   Systems with 4- or 5-lists are much worse at small k.
5. NUMERICAL (P1, SAT-exact on float graphs; core.py): known failures have LARGE minimal cores: crux5_r333 plain colouring at T = 0.90 / 0.89 /
   0.87: 6-edge-critical cores of 46 / 44 / 40 vertices, 247 / 221 / 190 edges (cores/crux5_COL_*.json); SEP-1c core at 0.90: 38 points,
   154 far pairs + 46 far-contact relations, lists of size 4 (22), 3 (12), 5 (4) (cores/crux5_SEP1C_0.90.json); plain SEP-1 core at 0.90:
   an odd 5-cycle of {0,2}-list points (cores/crux5_SEP1_0.90.json; needs the 0.044-close contact pair that SEP-1c merges).
   Petersen list instance: 4368 list colourings in 38 S5-orbits (petcol.py): no small augmentation of the Petersen or KKM blockers is an obstruction.

## Open (not done)
- tau_k beyond k = 6: k = 7 census stopped partial (43,322 systems from about 2/3 of the 802 graphs, aws/e7m5_*.jsonl), no realisability run.
- Exact R^4 (rank-4) non-realisability for the k <= 6 census: impossible with dimension-free certificates from k = 5 (claim 2); needs
  rank-4 arguments (side/pinning lemmas: BIP for 3-far regions, singleton regions on fixed sides) or degree-4 Lasserre.
- Exact dimension-free certificates for the k = 3, 4 systems (prediction: all certify; would make "<= 4 points impossible in any dimension,
  sharp at 5" a theorem).
- Delta-sensitivity: the best small obstructions use contact pairs exactly 1/2 apart; a larger merge threshold may raise SEP-1c's robustness.
- Whether large (4-/5-list, S^2/S^3-level) obstructions reach T = 0.99 (the crux cores need about 40 points at T = 0.90).

## Suggested TREE/NOGO lines
- NOGO (certified): separator rule SEP-1c (delta = 1/2) fails at T = 19/20: exact admissible 11-point set in R^4, r ~ 0.35, six 2-list points in
  Omega_{01} (agents/geo5/certs/real_k6_T095_l02.json); its margin on R5 is < 5 %.
- NOGO (certified, method barrier): dimension-free (Gram/SDP, Lemma R-type) proofs of Lemma SEP are impossible: the 5-point parity path is
  realised exactly in R^5 at T = 0.99 with an R5 configuration, r ~ 0.368 (agents/geo5/certs/sdpbar_P5_r368.json).
- TREE (numerical): minimal inconsistent SEP-1c constraint systems with <= 6 points (exact census, 1,725 systems) are not realisable in R^4 at
  T = 0.99 (best squared slack -0.064, tau ~ 0.957); known SEP-1c/COL failures have cores of 38-46 points. Reopen trigger: a rank-4 side/pinning
  lemma for the 2-list layer, or a large-k obstruction search with tau >= 0.98.

## Files (Borsuk/agents/geo5/)
core.py (group-MUS cores), enum_obs.py / enum_obs2.py / export_graphs.py (census), realise.py / run_realise.py (R^4 realisability),
sdp_bound.py, sdp_screen.py, sdp_rscan*.py (Gram relaxation), sdpcert.py + sdpcert_verify.py (exact dimension-free certificates),
sdpbar.py + sdpbar_verify.py (exact R^5 barrier), certx_real.py + real_verify.py (exact R^4 failure), petcol.py, summ.py, bycls.py, look.py,
classify.py, mkconf.py, diag.py; certs/, cores/, enum/, confs/, aws/ (all files < 5 MB; census regenerable with enum_obs2.py).
