WORKING
2026-12-04 11:48 UTC — started. Plan (brief rows58, n = 5–8 frame by contact rows).

## Predictions and stop triggers (written before runs)
- P-LOW: the max angle θ_n of the Voronoi cone of a regular-simplex vertex has cos θ_n = −n/(n+2) (n even), −√((n−1)/(n+3)) (n odd); multistart search over the whole cone finds nothing larger. Kill trigger: any cone pair with cos < candidate − 1e-9. Decision: r₀(n) for lean58's Lean low regime.
- P-TOP: contact cells (P7Cell type) fail numerically at some r₁*(n) inside the top-only band ((n−1)/(2n), Jung) for n = 5, 6, 7; for n = 8 they fail at every r < Jung. Stop trigger: 40 adversarial starts per (n, r) without exceeding diameter 1 → treat r as numerically good. Decision: the upper end of each open window.
- P-UB: one full contact star at r = 1/3 has capture probability q*_n(120°) < 1 for n = 5..8 and increasing in n. Decision: whether a union bound can plausibly reach the row boundary 1/3 in n.

## Next
1. LOW.md: reduction + exact low regime r₀(n) (proof, numerical falsification, reviewer).
2. TOP: numerical contact-cell thresholds n = 5..8; certified r₁(n), n = 5..7.
3. UB: E₁ numerics on adversaries; M1-T transfer.

