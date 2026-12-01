WORKING
UTC 2026-12-01 23:37
PROVED (each with a fresh reviewer, statement and full proof inline; verdicts recorded):
1. Theorem B — every finite spherical set in R^4 with diametral angle θ ∈ (90°, arccos t₁) ≈ (90°, 110.148°) splits into 5 parts; t₁ = −0.3444461 root in (−1/2,0) of 4t³+4t²−2t−1. Reviewer 2026-12-01 23:04 UTC: CORRECT WITH MINOR FIXES (applied).
2. Theorem V (ssd reduction) — for every θ ∈ (90°, 180°): if conv X does not contain B(0, |cos θ|) (equivalently the closed caps of radius 180°−θ around X do not cover S³), then X splits into 5 parts. So every spherical counterexample in R^4 is of ssd type (node D14's condition c = r_in). Reviewer 2026-12-01 23:36 UTC: CORRECT WITH MINOR FIXES (applied).
Effect on D13: θ < 110.148° closed; on [110.148°, 131.81°) only ssd-type sets remain (D13 = D14 there). Subsumed: Theorem A (θ ≤ 104.48°), Corollary H (hemisphere case, now all θ).
Method: edge-plane colouring — for an edge pq, colour 5 = open cap of radius θ/2 around the arc midpoint (plus p); all other diametral pairs project to obtuse pairs in the plane {p,q}^⊥ (bilinear minimum over a triangle), separated by quarters; q fits a quarter if its neighbour directions leave a quarter free (far-point lemma) or if q is a virtual point with a single neighbour (Theorem V).
Numerical/negative (not proofs): single-vertex arguments cannot pass ≈113° (all-bad neighbour configurations of diameter 130° exist, code/q1_anneal.py); dual 4-frames (generalised Lemma K) fail on ssd sets above 113° (code/kframe.py).
Files: notes/edgeplane.md (all statements and proofs); code/edgeplane.py, edge_scan.py, pool_scan.py, thmB_check.py, vcheck.py, q1_anneal.py, kframe.py, ssd_flow_sph.py; out/ (logs).
Next: ssd-type sets in [110.148°, 131.81°): degree-5 lemma (5 neighbour directions always leave a free quarter) ⇒ for θ < 120° a counterexample is ssd-type with minimum degree ≥ 6; test whether such sets exist (ssd_flow runs); handle special points for θ ≥ 120°.
Suggested TREE/NOGO lines: D13 — proved for θ < 110.148° (Theorem B) and reduced to ssd-type sets for all θ > 90° (Theorem V), agents/sph/notes/edgeplane.md.
