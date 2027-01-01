# Two-maximal-gap Rₙ pilot

**Numerical:** All 24 uniform-mesh cells exceeded .9999 with the fixed maximal-gap triangle. The best feasible minimum in each cell ranged from .999999900076 (n=12, r=.322, g=.30, omit 222222222222) to .999999952115 (n=6, r=.3277, g=.30, omit 010201). These are lower bounds found by search, not estimates of optimality.

- **Numerical — search:** `pilot.py` ran eight restarts per cell, two with constant omission 2 and six varying the word. Ten cell winners used constant omission 2; fourteen used varying words.
- **Numerical — replay:** `pilot.py --verify` rebuilt the geometry from `best.json` and reproduced all 24 rows in `cells.tsv`. Worst site norm² excess was −2.00e−8; worst site–site and site–contact distance excesses were −1.0005e−8 and −1.0015e−8. Minimum height and window slacks were 2.00e−8 and 2.546e−6°; maximum contact–contact excess was 2.22e−16 from floating-point evaluation.
- **Files:** `cells.tsv` gives one winning row per cell, including maximum constraint residuals and triangle gaps. In `best.json`, each site is `[x,y,h,bearing_deg]` in absolute angle lifts. Order is increasing residue j, then increasing k except the omitted k; two consecutive sites per (j,k). Contacts have radius √r, bearings 0, A, 2A and height 0.
- **Limit:** Floating-point witnesses only, not interval certificates. This tests Rₙ at the specified cells, not rule C or other residue lists.
