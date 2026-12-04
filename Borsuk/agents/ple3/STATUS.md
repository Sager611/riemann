WORKING
2026-12-04 11:34 UTC (date -u)
Agent ple3 (Orca). Node: Open3 row, PLE(beta, T) across 0.3042 < r <= 1/3 (BRIEF.md).
Current claim: none proved beyond the items below; PLE on the row still a CANDIDATE. Details: NOTES.md (being written).
Results so far:
- PROVED (2 lines): r < T^2/3 (= 0.332667 at T = 0.999) => G_T(X) triangle-free (3T^2 <= |x-y|^2+|y-z|^2+|z-x|^2 <= 9r); every patch neighbourhood is independent on that part of the row.
- PROVED (reduction, uses certified C1 + L2'): PLE(1/4, T) holds for X whenever the conflicted patch points Q (T-far patch partner in a common closed cell) admit, for some alpha, a set O (own colours, no same-cell Q-edge inside) covering every Q-edge whose ends lie in one b-half-plane of alpha (2-SAT, rule HALF). Exterior and lists drop out.
- NUMERICAL: HALF valid for 360/360 alpha on every set tested (open3b adversaries at 1/3, row sets, 10 new rule adversaries on the row, |Q| up to 377). ARC (fixed 120-deg arcs on Q) >= 290/360.
- NUMERICAL (barrier to transferring L3 to the row): cross-cell T-far pairs of CONFLICTED patch points reach b-angle 76.1 deg at r = 0.32 (126/108/126), 82.7 with rigid partners; 92.2 at r = 1/3. FLIP (depth-1 repair of ARC) fails numerically.
- ABSTRACT (exact SAT, b-angle/cell model only): HALF and even V2 fail on abstract configurations (pentagonal clusters, cross threshold < 72 deg; dense labels, cross threshold <= 100 deg) => no proof can use b-angles and cells alone; 4D geometry must enter.
Prediction P-ARC (10:20 UTC): >= 25 % valid alpha on all runs -> HELD (ARC >= 322/360, HALF 360/360 on all 10 runs). Decision: ARC/HALF kept as candidates; proof needs geometric (non-angular) input.
Running (AWS): gs0b/gs1b geometric scan of the conflicted cross-pair angle over the row.
Next: NOTES.md; exact certificate of the conflicted cross pair < 90 deg on the row; then proof attempt for HALF using 4D structure.
Files: plelib.py, row_geom.py, row_q.py, cross4.py, spread2.py, flip.py, half2sat.py, qstats.py, rule_adv.py, implic.py, abs_*.py, thick_l2.py, inspect_short.py, qzones.py
