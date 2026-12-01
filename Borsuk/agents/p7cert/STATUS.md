WORKING
UTC 2026-12-01 23:05 (date -u)
Claim under work: P7(r0) (contact cells C_i ∩ Ω have diameter < 1 for r ≥ r0), first r0 = 1957/5000.
Results:
- PROVED (analytic; reviewer subagent 2026-12-01 23:03 UTC: "VERDICT: NO GAPS"; orchestrator request): Lemma REG. Regular unit-simplex contacts: every nearest-contact cell of ⋂B(p_j,1) has diameter ≤ √(41/50) < 0.906 (true √(3−√5) = 0.874). Corollary: every diameter-1 set in ℝ⁴ containing 5 mutually diametral points splits into 5 parts, so the diameter graph of a finite counterexample is K5-free. Files regular_cell.md, regular_check.py.
- Formulation (a-coordinates, cellgeo.py): a_j = <x, p_1 − p_j>; cell body = {a ≥ 0 : a'Ma − 2<λ,a> + 2 max a_j ≤ 1 − r}, |x−y|² = (a−b)'M(a−b), M = Gram(p_j − p_1)^{-1}. Reproduces the p7_adv values exactly.
- Proved (Jung identity, elementary): for every edge, r ≤ (2+d)/(5+3d), d = 1 − e² (so every edge ≥ 0.8679 at r ≥ 0.3914); the bound is attained exactly by the extremal family (9 unit edges + one short edge s). Also: r = max_μ Σμ_iμ_j e_ij² is nondecreasing in every edge (r-pruning of edge boxes is rigorous at one corner).
- Numerical: family threshold s* = 0.655433, r* = 0.3830014; 17.5k random configurations: D ≤ family value at the same r; diameter always at a vertex pair (60 full checks, gap < 1e-10).
Files: Borsuk/agents/p7cert/{regular_cell.md, regular_check.py, cellgeo.py, explore1.py, explore2.py, proto_bnb.py, c4test.py}.
Next: box-count prototype for a certified edge-space branch and bound (running); first-order-tight per-box bounds (parametric duals in a-coordinates) if the plain inflated-body count is too large.
