WORKING
2026-12-01 23:47 UTC (date -u)
Current claims (all numerical unless marked):
1. Type 4 (four contacts): rule "deep cap {x4 ≤ C} + 4 contact cylinders" (frame e4 ⊥ contact hyperplane, short side up) survives
   the adversary (8-point diameter-1 configurations, 60-start SLSQP) for r ≥ ≈0.368: max part diameter 0.978 (r = 0.375, C = −0.20),
   0.982 (0.372), 0.988 (0.370, C = −0.22); fails at 0.365 (1.012). Worst configs: tetrahedra with 5 unit edges + 1 short edge,
   degenerating to the type-3 crux as r → 1/3.
2. Type 5 below 0.38: P7 power cells fail even with min weight ≥ 0.1 (1.05 at r = 0.378); cap rule only for one light contact
   (λ5 ≤ 0.05–0.1 at r = 0.375). Gap remains.
3. Type 3 outer body (contacts + frame): sampled β₅ ∈ [0.98, 0.99) at r ≥ 0.33 (UNSAT at 0.98 = exact-able lower bound), < 0.98 at
   r ≤ 0.325. No barrier at 1 on samples; continuum value open.
Running: AWS b5 (crux body r = 1/3 at 0.99/0.995/1.0 with denser samples, colouring structure).
Files: crux_adv.py, crux_adv5.py, crux_beta2.py, crux_cert.py, col_struct.py, ucirc*.py, notes.md, out/, aws/.
Next: colouring structure at the crux → explicit partition (accurate evaluation) or a sharper lower bound; write up.
