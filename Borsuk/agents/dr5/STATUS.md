WORKING
2026-12-02 12:59 UTC (date -u)
Claim (in progress): ExPowDR holds on ALL of DR(r), 3/8 < r < 0.3795 (not only DR*): every five-contact K with lam_min >= 183/2000 and
eta_m > 1/16 for all m splits by a power diagram of its contacts.  Proof = Lemma Delta (P7Pow certificate, sum s <= D) + 15-slice cover
(sorted-lambda boxes, exact LP checks) + 75 LP-method direction trees (exact LP checks).  No sampled directions in the certificate: each
tree covers the whole direction sphere (4 cube facets, SYM 1, as P7POW).  Uses neither the T4h' direct cover nor eta > H0(r) beyond 1/16.
Status of the pieces:
- Lemma Delta: PROVED (reading of P7Pow's certificate; reviewer pending).
- Trees: 70/75 generated (0 failures, 520-1117 leaves each; slice [0, 0.26] running).  Exact checker tree_check.py: CERTIFICATE OK on a
  test tree (slice [0.78, 0.92], cell 3, 956 leaves, worst exact bound -1.03e-5).  AWS runs of the 75 checks next.
- Cover: exact checker running on AWS (cover_check2.py, 24 processes, all 15 x 1,911 boxes); 1 facet failure (5.9e-6) from an approximate
  eta-cut QP, fixed in cover_check3.py (exact face QP + box splitting): passes.  Failures get a cover_check3 pass.
Next: tree checks (AWS); LEAN_IFACE.md (Lean-checker interface, LEAN_CERT style); reviewer on METHOD.md; final summary.
Prediction (12:59): all 75 tree checks and the cover check pass (possibly with box splitting); done by 2026-12-02 20:00 UTC.
Stop trigger: any tree claim failing exactly -> regenerate that tree once on the verified Q_j; any cover box failing at depth 2 -> report.
Files: METHOD.md (proof), STATUS.md, qbuild.py (Q_j), slicetree.py/slice_run.py (trees), tree_check.py, cover_check2/3.py, coverbb2.py,
cov_agg.py, slicelib.py, covlib.py, tune_rule.py, rules_v1.json, aws/{cov7,trees,cc,pilot}/.
