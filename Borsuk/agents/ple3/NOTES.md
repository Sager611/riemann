# ple3 notes — PLE on the Open3 row (0.3042 < r <= 1/3)

Labels: PROVED (argument here), CERTIFIED (exact / interval with script), NUMERICAL (float search; a failed search excludes nothing),
ABSTRACT (exact finite combinatorics in the b-angle/cell model).  Setting and notation as in open3b/PLE.md: X admissible at squared
circumradius r, contacts p_0..p_2 in W, x = (u, b), patch P = {non-contacts, |b| > beta}, exterior frozen W-Voronoi, T^2 = 0.998001.

## 1. Triangle-freeness off the crux (PROVED)
If x, y, z lie in B(0, sqrt r) and are pairwise >= T apart then 3T^2 <= |x-y|^2 + |y-z|^2 + |z-x|^2 = 3(|x|^2+|y|^2+|z|^2) - |x+y+z|^2 <= 9r.
So for r < T^2/3 (= 0.332667 at T = 0.999; -> 1/3 as T -> 1) G_T(X) is triangle-free: every neighbourhood (in particular every patch
neighbourhood) is an independent set.  This is the row replacement of L3's consequence "patch neighbourhoods are bipartite" (stronger),
valid on (0.3042, T^2/3); in particular odd wheels W_5 cannot occur and K4 cannot occur.  Near the crux, U2 itself is not robust:
row_geom.py gives a cross-cell patch pair at b-angle 89.2 deg at r = 0.332667 for the triangle (120.2, 119.6, 120.2) (NUMERICAL).

## 2. Row geometry of patch pairs (NUMERICAL; row_geom.py, row_q.py, cross4.py, geo_scan.sh)
| r, central angles | min b-angle, same closed cell | min b-angle, cross cells (all patch) | cross, both ends conflicted (partners exist, all pairwise <= 1) |
|---|---|---|---|
| 1/3, 120/120/120 | 119.80 (poles) | 91.14 (U2 / BSEP) | 92.16 (partners poles); 92.91 rigid partners |
| 0.325, 124/112/124 | 121.74 | 61.26 | 83.1 (grid) |
| 0.32, 126/108/126 | 123.11 | 50.35 | 76.08 (partners poles); 82.71 rigid (outside 1/20-thickening) |
| 0.31, 128/104/128 | 127.31 | 41.38 | 91.0 (grid) |
| 0.3042, 130/100/130 | 129.82 | 53.75 | 98.7 (grid) |
Cross pairs at small b-angle are "rim pairs": u near two contacts, |u| ~ 0.45-0.52, |b| ~ 0.25-0.35, W-distance ~ 0.92-0.98.
Consequence: U2 (L3) fails on the row even when restricted to conflicted points (both ends having same-cell T-far patch partners).

## 3. Conflict-only rules (new candidates)
Q := patch points with a T-far patch partner sharing a closed W-Voronoi cell ("conflicted").
**Lemma U (PROVED).** Colouring every unconflicted patch point with (any) one of its closed cells is safe: if x is unconflicted and
coloured c, every other point of colour c is an exterior point of closed cell c (not T-far: L2', certified row-wide) or a patch point
in closed cell c (not T-far: x unconflicted).
**Rule HALF(alpha).** Q = O + R; O coloured by own closed cells, R coloured 3 / 4 by the b-half-plane [alpha, alpha+180) / rest.
Valid iff (2-SAT on Q): every Q-edge with both ends in one half-plane has an end in O; no Q-edge inside O shares a closed cell.
**Reduction (PROVED).** If for some alpha the 2-SAT is satisfiable then PLE(1/4, T) holds for X (Lemma U, L1, L2', C1; the exterior
and the lists never enter).  The statement H*: "for every finite admissible X some alpha works" is exterior-free and hereditary.
**Rule ARC(alpha)** = HALF with the canonical O = Q-points with b-angle in [alpha-60, alpha+60): fails only through Q-edges with
b-angle < 120 inside [alpha+60, alpha+180) or [alpha+180, alpha+300) (or same-cell Q-edges < 120 inside the O-arc, only near r = 1/3).
- NUMERICAL: HALF valid for 360/360 alpha on every set tested (36 open3b sets at 1/3 incl. C15*, cwadv, peadv, kgadv, pledc, f23adv;
  6 row sets; 10 new rule adversaries rule_adv.py on the row and at 1/3 with |Q| up to 377); ARC >= 290/360 (min 314/360 on f23adv_s2).
- NUMERICAL: the HALF 2-SAT implication graphs have strongly connected components of up to 318 literals (no local structure).
- NUMERICAL: Lemma FLIP (one end of every bad short Q-edge of ARC can move to O) FAILS (flip.py: slack 5-11 deg, also with rigid partners).

## 4. Abstract barriers (ABSTRACT, exact SAT; abs_*.py)
Model: points on the b-circle with labels (cells); edges any subset of {same label: angle > TS} cup {cross label: angle > TC}.
- TS = 120, TC = 70: 12-point pentagonal configurations (clusters at 72-degree spacing) where HALF fails for every alpha and even
  V2 ("O label-independent, rest bipartite") fails (abs_poly.py).  Threshold ~72 = 360/5.
- TS = 120, TC = 77, 90, 100: evenly spaced points with cycling labels (N = 18-36) defeat V2 (abs_dense.py).
So no proof of PLE/V2/HALF can use only b-angles and cells (consistent with open3b PLE.md "dense patches"); the 4D geometry
(W-positions, depth, the diameter bound among all points) must enter.
