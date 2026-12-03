WORKING
2026-12-03 00:45 UTC (date -u)
Agent open5 (n = 4, Open5 below 3/8, residual R5).

## Running
- AWS bandB (started 00:45 UTC, 12 processes): dr5's band-B pipeline (r_B = 3256431/8695552 ≈ 0.374494 ≤ r ≤ 3/8; COVERAGE_B.md
  case split: Lemma R′ / Lemma P (b) / Lemma Δ / Cover B + Trees B) re-run under open5/aws/bandB with dr5's code and inputs read-only;
  cell-0 trees split into 4 facet runs (dr5's band-A practice). Reuses dr5's 12 finished trees and 14 cover chunks.
  Decision: certified ⇒ R5's upper end moves from 3/8 to r_B (power diagrams where they provably work, brief item 1);
  a failing leaf ⇒ dr5's rule family needs retuning at that slice (record; resources go to the core).
  Prediction P-B1: all 75 trees + 105 cover chunks pass (0 failures) within 8 h wall (70 %). Stop: 10 h wall, or 2 failures in one slice.

## E1 (done, numerical) — contact-determined lens power diagrams (lpd.py)
15 sites (5 contacts + 10 lens sites at the lens points L_ab), any weights scanned, best of 4368 Petersen list colourings:
value ≥ 1.06 at fr031 (r = 0.31 near-regular; every 5-cell power diagram is certified false there, best 1.0365).
Every lens cell is ≥ 1.035 from every bulk contact cell of its admissible colours (diag: tmp/lpd_diag2.py). P-E1 FALSIFIED.
Reason (structural): lens cell ab coloured c conflicts with contact cell c near L_{d'e'}, {d',e'} = complement of {a,b,c}
(Petersen partner of ab avoiding c); the map ab → d'e' has cycles, so no fixed list colouring + fixed zone sizes resolves all
conflicts. Contact-determined piecewise-convex rules of this type are out at fr031.

Files: lpd.py, pcell.c + pc.py (robust convex-piece max distances), fd.py/fastdiam.c/geom5.py (copies of low5's), bandB/ (queue).
