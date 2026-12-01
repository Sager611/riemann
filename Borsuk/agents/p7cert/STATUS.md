WORKING
UTC 2026-12-01 23:37 (date -u)
Claim under work: P7(r0) (contact cells C_i ∩ Ω have diameter < 1 for r ≥ r0), first r0 = 1957/5000.
Results:
- PROVED (analytic; reviewer subagent 2026-12-01 23:03 UTC: "VERDICT: NO GAPS"; orchestrator request): Lemma REG. Regular unit-simplex contacts: every nearest-contact cell of ⋂B(p_j,1) has diameter ≤ √(41/50) < 0.906 (true √(3−√5) = 0.874). Corollary: every diameter-1 set in ℝ⁴ containing 5 mutually diametral points splits into 5 parts, so the diameter graph of a finite counterexample is K5-free. Files regular_cell.md, regular_check.py.
- Key structure (proved, elementary): with E = Gram(p_j − p_1) (affine in the squared edges) and a_j = <x, p_1 − p_j>, the dual bound of the support function of the cell body K' = {x : |x−p_1| ≤ |x−p_j| ≤ 1} is h(c) ≤ w'Ew/(4Θ) + <w, diag E>/2 + Θ (w = c + ν − 2θ): AFFINE in the squared edges. So bounds over a box of configurations are first-order exact, no circumcentre needed.
- Certifier p7cert.c (rigorous interval arithmetic, outward rounding): direction branch and bound with three dual candidates per side (fixed θ; exact vertex multipliers linear in the direction; Lipschitz |x| ≤ √(1−r0)). Extremal box at r0 = 0.3914 (half-width 0.04 in all 10 edge coordinates): certified in 2–5 s.
- Driver p7drive.py: edge-space branch and bound over [0, d_max]^10 with exact S4 fundamental domain and exact rational r-pruning (R(q) ≤ −b'A⁻¹b/2 when V'QV ≺ 0). Running for r0 = 0.3914 (drv_0.3914.*).
- Proved (Jung identity): every edge e satisfies r ≤ (2+d)/(5+3d), d = 1 − e²; the extremal family (9 unit edges + one short edge) attains it.
- Numerical: family threshold r* = 0.3830014 (s* = 0.655433).
Files: Borsuk/agents/p7cert/{regular_cell.md, regular_check.py, cellgeo.py, p7c.py (float prototype), p7cert.c, p7drive.py, proto2.py}.
Next: finish the r0 = 0.3914 run; independent coverage/verification script; then lower r0 (0.388 … 0.384) on AWS; exact falsifier at r ≈ 0.38; note + reviewer.
