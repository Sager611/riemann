WORKING
2026-12-02 14:39 UTC (date -u)
Claim (in progress): ExPowDR holds on ALL of DR(r), 3/8 < r < 0.3795 (not only DR*): every five-contact K with lam_min >= 183/2000 and
eta_m > 1/16 for all m splits by a power diagram of its contacts.  Proof = Lemma Delta (P7Pow certificate, sum s <= D) + 15-slice cover
(sorted-lambda boxes, exact LP checks) + 75 LP-method direction trees (exact LP checks).  No sampled directions in the certificate: each
tree covers the whole direction sphere (4 cube facets, SYM 1, as P7POW).  Uses neither the T4h' direct cover nor eta > H0(r) beyond 1/16.
Compact bridge: closed (the claim is uniform over the closed parameter set DR(r); exact strictly negative leaf bounds; reduction K -> contacts is p7cert's M5).

Band A (the target), with D = 813717991676/2^40 (p7cert's P7Pow constant):
- Lemma Delta: PROVED (reading of P7Pow's certificate).  Reviewer (13:04 UTC, fresh, points A-F): OVERALL NO GAPS (METHOD.md §6).
- Cover: CERTIFIED 13:15 UTC — 15 slices x 1,911 sorted lambda-boxes, exact safe dual bounds (cc_agg.py over aws/cc + aws/cc3 + aws/cc3local):
  4,472 boxes inside Q_j, the rest empty (phase-1 proofs) or trivially empty; 10 boxes needed cover_check3.py (exact eta QP, eps-widened LP).
- Trees: 74/75 generated, 0 failures; exact checks (tree_check.py): 70 CERTIFICATE OK (worst exact leaf bound -1.6e-6), none failed;
  pickle_consistency.py: all 74 pickles have Q_j rows and bounds equal to qbuild's.  Missing: slice [0, 0.26] cell 0 (hard cell: the first
  run made < 200 leaves in 1.5 h; rerun split by facet, DR5_FACETS + merge_facets.py, after a 4x speedup of QPoly.rows) and 2 checks in that slice.
Band A with D'' = 813717991675/2^40 <= 205/277 (decision 14:33): lean4's Lean-checked P7Pow_3795 uses D = 205/277, which is below p7cert's D by
  5.6e-13, so the Lean chain needs our region to start at sum s >= 205/277.  Re-check with D'' (env DR5_DNUM): every tree rebased (tree_rebase.py:
  only the sum-s row changes; box widened by 2^-30) and re-checked exactly (aws/tchkD); full exact cover re-run (aws/ccD).  Local test: rebased
  tree (0.78, 0.92) c0 CERTIFICATE OK, worst bound unchanged to 1e-11.
  Prediction: all 75 rebased trees and all 28,665 cover boxes pass by 2026-12-02 22:00 UTC.  Stop trigger: a rebased tree failing -> regenerate
  it once on Q''_j; a cover box failing at depth 2 of cover_check3.py -> report it.
- Lean interface: LEAN_IFACE.md FROZEN v1 (13:05 UTC); v1.1 will only set D_cover = D''.

Band B (five contacts just below 3/8: 50351/135868 + 1/256 <= r <= 3/8, lam_min >= 2/27, eta > 1/16; complement = Lemma R' + Lemma P(b)):
- Cover generated (aws/cov7B); pilots (aws/pilotB): V < 0 on every slice and cell (numerical, worst -0.0073); rules rules_B.json.
- Exact cover check (cover_check3.py): 6,808 of 31,320 boxes done, 0 failures; 75 trees + exact checks queued.
- Prediction: all trees and boxes pass by 2026-12-03 06:00 UTC.  Stop trigger: a tree failing exactly twice (one regeneration) or a box failing
  at depth 2 -> report that slice as open; no rule retuning.
Band C (0.3727 <= r <= 0.374494, lam_min >= 2/27, eta > 3/64 via Lemma P (c)): MCMC pilot max 0.9851 (pairavg, numerical); float cover
  7,381 of 31,320 boxes done.  Prediction: pilots give V < 0 on every slice.  Stop trigger: a slice with V >= 0 after one tune -> band C open there.
Band D (77/208 < r < 0.3727): MCMC pilot pairavg max 1.006 at s_01 = 0.79 (numerical): the rule family fails there; parked (reopen: a new rule).

AWS: one queue (run_queue.sh, q3.txt by mk_q.py; idempotent lines), at most 12 processes in total (4 facet trees + 7 queue + 1 old check).
Files: METHOD.md (proof), LEAN_IFACE.md, CERT_SUMMARY_A.md, Q_bandA.json, qbuild.py (Q_j), slicetree.py/slice_run.py (trees), tree_check.py,
tree_rebase.py, cover_check2/3.py, coverbb2.py, cov_agg.py, cc_agg.py, tchk_agg.py, cert_summary.py, pickle_consistency.py, slicelib.py,
covlib.py, tune_rule.py, rules_v1.json, rules_B.json, aws/{cov7,trees,cc,cc3,tchk,treesD,tchkD,ccD,cov7B,ccB,treesB,tchkB,cov7C}/.
