WORKING
UTC 2026-12-02 00:01 (date -u)
Current claim: P7(r0) for r0 below 1957/5000 (AWS runs), then write-up.
Results:
- CERTIFIED + REVIEWED: Theorem P7(1957/5000). For K ⊂ ℝ⁴, diam K = 1, smallest enclosing ball radius² r ≥ 0.3914, the 5 nearest-contact cells split K into 5 parts of diameter < 1 (stronger: each cell of ⋂_j B(p_j,1) has diameter < 1; the circumball is not needed). Proof: reduction lemmas C, E, R, D, L (reviewer 2026-12-01 23:58 UTC: NO GAPS) + box certificate (fresh reviewer 2026-12-02 00:03 UTC: NO GAPS after two minor fixes) + computation: 314 leaves (17 symmetry, 236 exact r-pruned, 61 interval-certified boxes, 1,035,264 direction patches), 190 s; independent check verify_p7.py: ALL CHECKS PASSED (verify_0.3914.out). Note P7_note.md.
- CERTIFIED (AWS, verification pending): r0 = 0.388 finished (444 certified boxes, 1375 r-pruned). r0 = 0.386, 0.385, 0.384 running.
- CERTIFIED (exact rational arithmetic): falsifier below the threshold. 7-point set X ⊂ ℚ⁴ with r = 3807/10000 (3/8 < r < r* = 0.3830014): contacts exactly on |p|² = r, barycentric weights > 0, all distances ≤ 1, |x − y| = 1 exactly, x, y in the cell of p_1, |x|², |y|² ≤ r. Contact cells fail there. Files falsifier.py, falsifier_points.json.
- PROVED (reviewer: NO GAPS): Lemma REG (regular contacts, cells ≤ √(41/50) < 0.906); corollary: counterexamples have K5-free diameter graphs. regular_cell.md.
- Numerical: extremal family = 9 unit edges + one short edge s; threshold s* = 0.655433, r* = 0.3830014 (cells have diameter > 1 below r*).
Files (Borsuk/agents/p7cert/): P7_note.md, p7cert.c, p7drive.py, verify_p7.py, drv_0.3914.jsonl, verify_0.3914.out, falsifier.py, falsifier_points.json, regular_cell.md, regular_check.py, aws/ (AWS runs).
Next: verify 0.388–0.384 on AWS; try 0.3835 and 0.3832; final note.
Suggested TREE line: P7 — certified: nearest-contact cells give 5 parts for r ≥ 1957/5000 (interval B&B in edge space, dual bound affine in squared edges); falsified below r* = 0.3830014 (exact 7-point set at r = 0.3807).
