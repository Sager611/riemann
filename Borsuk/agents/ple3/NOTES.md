# a research track — PLE on the a research track row (0.3042 < r <= 1/3): results (agent a research track, 2026-12-04)

**Verdict: no uniform proof and no exact falsifier of PLE(1/4, 0.999) on the row.**  What is established: the patch-neighbourhood lemma
off the crux (triangle-freeness), an exterior-free reduction of PLE to the conflicted patch points (V2_Q), and two exact barriers that
close the routes "transfer L3/U2 to the row" and "prove V2 from b-angle and cell separations".  Labels: PROVED, EXACT (rational
arithmetic / exhaustive / DRAT), NUMERICAL (float; context only).  Setting, notation and certified inputs (C1, L1, L2') as in
open3b/PLE.md: admissible X at squared circumradius r, contacts p_0..p_2 in W, x = (u, b), patch P = {non-contacts, |b| > 1/4},
exterior frozen W-Voronoi, T^2 = 0.998001.

## 1. Patch neighbourhoods off the crux (PROVED)
**Lemma TF.** If x, y, z lie in B(0, sqrt r) and are pairwise >= T apart, then 3T^2 <= |x-y|^2 + |y-z|^2 + |z-x|^2
= 3(|x|^2+|y|^2+|z|^2) - |x+y+z|^2 <= 9r.  Hence for r < T^2/3 (= 0.332667 at T = 0.999) G_T(X) is triangle-free: every
neighbourhood, in particular every patch neighbourhood, is an independent set (stronger than L3's "bipartite neighbourhoods"; K4 and
odd wheels are excluded).  For a fixed r < 1/3 any T with 3r < T^2 < 1 gives this (T may be chosen per configuration in the compactness
argument; the Lean bridge Open3Fin uses one eta for the whole row, see crux3/lean/FiniteMargin.lean).
NUMERICAL context: near the crux U2 is not robust (cross patch pair at b-angle 89.2 deg for r = 0.332667, triangle 120.2/119.6/120.2).

## 2. Exterior-free reduction (PROVED; uses the certified C1, L1, L2')
Q := patch points having a T-far patch point in a common closed W-Voronoi cell ("conflicted").
**Lemma U.** In any colouring in which every patch point gets one of its closed cells or 3 or 4, an unconflicted patch point may take any
of its closed cells: a T-far point of the same colour c would be an exterior point of Voronoi colour c (impossible by L2', since the
closed cell lies in the 1/20-thickened cell) or a patch point in closed cell c (then x would be conflicted).
**Reduction R0.** PLE(1/4, T) holds for X if (V2_Q) there are O subset of Q and colours c(x) in closed(x) (x in O) with no T-far pair
x, y in O and c(x) = c(y), and G_T[Q \ O] bipartite.  Colouring: unconflicted points by Lemma U, O by c, Q \ O by 3/4 along the
bipartition; lists hold by L1 and L2'; the exterior is proper by C1.  V2_Q involves the patch only (exterior and lists drop out) and is
hereditary.  Compact bridge (closed, as in open3b/PLE.md): V2_Q for every finite admissible X on a row with one T < 1 gives PLE for those X, hence a proper 5-colouring of G_T(X) with the exterior frozen, hence compact Open3 on that row by adjoining the contacts to finite subsets and graph-colouring compactness (classes of diameter <= T).  (This is open3b's Claim V2 — "the bad-pair graph has a vertex cover inducing a bipartite graph" — restricted to Q; credit
open3b PATCH.md §9.)  Candidate rules (NUMERICAL only, not evidence for a proof): HALF (3/4 by a b-half-plane, O by 2-SAT) and
ARC (fixed 120-degree b-arcs on Q).  ARC(alpha) fails only through T-far pairs of Q-points in different cells with b-angle < 120 deg
("short conflicted cross pairs") lying in one 3/4 arc (and, near r = 1/3, same-cell pairs at 119.78-120 deg).

## 3. EXACT barrier B1: short conflicted cross pairs exist on the row (b1_set.json, b1_check.py)
At r = 8/25, contacts rational on |p|^2 = 8/25 with central angles 124.0/112.0/124.0 deg (sides <= 0.99898, centre strictly inside),
seven points: contacts, x (closed cell 1), y (closed cell 2, x not in cell 2, y not in cell 1), x' (cell 1), y' (cell 2), all in
Omega_3(r) with |b|^2 > 1/16, all 21 squared distances <= 1, |x-y|^2, |x-x'|^2, |y-y'|^2 >= 998001/10^6, x' and y' strictly
outside the 1/20-thickening of the other cells, and <b_x, b_y> > 0 (b-angle 85.14 deg).  b1_check.py verifies everything in
fractions: ALL EXACT CHECKS PASSED.  Consequence: on the row U2 (and BSEP's cross-cell 91-degree bound) fails even for conflicted
patch points with rigid same-cell partners, so the r = 1/3 residual-configuration framework (edges only between b-angles > 90 deg)
cannot be transferred to the row by discarding unconflicted points.
NUMERICAL context (geo_scan.sh, admissible triangles): conflicted cross pairs reach 79.4 deg (r 0.32, 124.2/111.6/124.2), 84.9 with
rigid partners, 92.2 at r = 1/3; same-cell T-far patch pairs stay >= 119.78 deg (r = 1/3) .. 129.5 (r = 0.305).

## 4. EXACT barrier: b-angles and cells alone cannot prove V2 (abs_barrier.py, abs_barrier_cnf.py, cnf/)
Abstract model: labelled points on the b-circle; edges = ALL pairs at angular distance > TS (same label) or > TC (different labels).
- 24 points at 15-degree spacing (offset 1/3 deg), labels cycling 0,1,2, TS = 120, TC = 100: no V2 colouring (no O without same-label
  edges with the rest bipartite); kissat UNSAT, drat-trim VERIFIED (300 clauses).  Also TC = 90 (N 24) and TC = 85 (N 21): VERIFIED.
- Exhaustive (no SAT): 18 points at 20-degree spacing, TS 120, TC 77; and 12 points in five clusters at 72-degree spacing, TS 120,
  TC 70 — no V2 colouring.  Every vertex has a same-label edge (all conflicted).
Consequence: an argument using only "same-cell T-far patch pairs have b-angle > 120 deg" and "cross-cell T-far conflicted pairs have
b-angle > 100 deg" (both stronger than what holds on the row) cannot prove V2 or PLE-via-V2; a proof must use the 4D positions
(u, depth, the diameter bound across all pairs).  (Quantifies open3b's remark "dense patches" in PLE.md.)

## 5. Open core (what a uniform proof needs)
V2_Q for every finite admissible X on the row: the conflicted points split into a part without same-cell T-far pairs and a bipartite
part.  Equivalent targets: H* (some b-half-plane works, 2-SAT) or ARC* (some rotation avoids every short conflicted cross pair).  A
proof must control short conflicted cross pairs (B1) with genuinely 4D constraints (Section 4).  No reopen trigger short of a
structural lemma of that kind (e.g. a capacity bound showing the rotation windows of short conflicted cross pairs cannot cover the
circle) or a geometric realisation of an abstract V2 obstruction (falsifier route; open3b found none at r = 1/3).

## Falsification attempt (NUMERICAL, context only)
P-V2R: the pool kill-point CEGAR in V2 mode (v2_cegar_row.py, copy of open3b ple_dcegar) from six row starts stalled at once with V2
SAT; no V2 or PLE failure was produced.  No exact falsifier.

## Files
plelib.py (helpers), row_geom.py / row_q.py / cross4.py / geo_scan.sh (row geometry, NUMERICAL), b1_build.py / b1_set.json /
b1_check.py (barrier B1, EXACT), abs_barrier.py / abs_barrier_cnf.py / cnf/*.cnf (abstract barrier, EXACT; DRAT files regenerated by
kissat), half2sat.py / qstats.py / rule_adv.py / implic.py / walks.py / flip.py / fodd.py / arctop.py / canon_alpha.py / ostar.py
(rule exploration, NUMERICAL, superseded by review 2026-12-04_1212).
