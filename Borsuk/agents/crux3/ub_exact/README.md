# FOR AGENT a research track (1/3 < r ≤ 3/8, m ≥ 4) — a research track's exact UB adversaries above 1/3 and what they show
All files: exact rationals, Open4 regime checked by ubx_check.py (contacts on the sphere, unique positive weights, others strictly
inside, diam ≤ 1, listed pairs exactly unit, R2 ∈ [3/10, 369/1000)); E by measureE.py (20,000 fresh Haar rotations, seed 12345,
T = 1 counts ALL exact unit pairs). Numerical estimates, not bounds.
| file | configuration | R2 | n | E1 | E(0.99) | E(0.97) |
|---|---|---|---|---|---|---|
| open4_short0368_E1exact_best.json (LNS=30, 20,000-rotation search sample) | short-edge vertex | 46/125 | 273 | 0.762 | 0.915 | — |
| open4_short0368_E099_best.json (largest E(0.99)) | short-edge vertex | 46/125 | 339 | 0.720 | 0.958 | — |
| open4_short0368_E1exact_lns80.json (LNS=80, 6,000 rotations) | short-edge vertex | 46/125 | 189 | 0.737 | 0.874 | — |
| open4_short0368_E1exact_long.json (LNS=30, 6,000 rotations) | short-edge vertex | 46/125 | 205 | 0.730 | 0.849 | 1.200 |
| open4_short03689_E1exact_long.json (LNS=30) | short-edge vertex | 3689/10⁴ | 217 | 0.730 | 0.865 | 1.217 |
| open4_short0368_E099_long.json (largest E(0.99)) | short-edge vertex | 46/125 | 215 | 0.720 | 0.914 | 1.319 |
| open4_short0368_E1exact_lns.json | short-edge vertex | 46/125 | 190 | 0.715 | 0.852 | 1.176 |
| open4_short0365_E1exact_lns.json | short-edge vertex | 73/200 | 200 | 0.693 | 0.819 | 1.173 |
| open4_short03689_E1exact_lns.json | short-edge vertex | 3689/10⁴ | 129 | 0.667 | 0.757 | 1.087 |
| open4_scan367_E1exact_lns.json / open4_scan366_… | random four-contact shapes | 367/1000, 366/1000 | 128 / 139 | 0.651 / 0.650 | 0.737 / 0.762 | 1.056 / 1.054 |
| open4_reg036_E1exact_lns.json | regular | 9/25 | 222 | 0.573 | 0.766 | 1.167 |
| open4_short036_E1exact.json | short-edge vertex | 9/25 | 209 | 0.557 | 0.732 | 1.200 |
| open4_short0355_E1exact_lns.json | short-edge vertex | 71/200 | 165 | 0.488 | 0.640 | 1.015 |
| open4_short0350_E1exact_lns.json | short-edge vertex | 7/20 | 154 | 0.479 | 0.589 | 0.998 |
| open4_reg0350_E1exact_lns.json | regular | 7/20 | 135 | 0.458 | 0.586 | 0.935 |
| open4_short0345_E1exact_lns.json | short-edge vertex | 69/200 | 141 | 0.350 | 0.455 | 0.794 |
| open4_reg0340_E1exact_lns.json | regular | 17/50 | 168 | 0.314 | 0.441 | 0.859 |
| outside_row/reg0373_E1exact_lns.json (not Open4: R2 > 0.369) | regular simplex contacts | 373/1000 | 122 | 0.709 | 0.797 | 1.078 |
Profile of the best E1 found (fresh): 0.21 (1/3, inside the regime) → 0.31 (0.34) → 0.35 (0.345) → 0.48 (0.35) → 0.49 (0.355) → 0.57
(0.36) → 0.69 (0.365) → 0.762 (0.368; LNS 10 / 30 / 80 rounds with a 6,000-rotation search sample: 0.715 / 0.730 / 0.737; with a
20,000-rotation search sample: 0.720–0.762 — the small sample overfits by ≈ 0.05, the large one by ≈ 0.01–0.03). E(0.99) up to 0.958. Open4 overtakes Open3's X₀ (0.40 at 1/3) near r ≈ 0.347.
Room 1/E1 shrinks with r: ×2.5 at 1/3 (closure, Open3's X₀), ×3.2 (0.34), ×2.1 (0.35), ×1.75 (0.36), ×1.31 (0.368) — the
union bound gets HARDER above 1/3, not easier, although contacts are confined there (L12).
What they show (m4_structure.md §J; lemmas.md L12):
1. E1 is carried by unit pairs at nearly the minimal angle θ_r = 2 arcsin(1/(2√r)) (111.8–114° at 0.365), both ends within 1–3 % of
   the sphere, mostly THROUGH A CONTACT (172 of 192 pairs at 0.365): partial contact stars; overlap Σ_pairs p / E1 ≈ 5.4.
   Split of E1 (same rotations): r = 0.368 short-edge: all 0.715, star pairs only 0.679 (per contact 0.21 / 0.20 / 0.19 / 0.19, i.e.
   ≈ 55 % of each X-free F_k ≈ 0.34–0.38), non-star only 0.154; regular 0.36: 0.573 = stars 0.381 (two contacts nearly unused) +
   non-star 0.288; crux4 1/3: 0.210 = 0.114 + 0.114. At the top the extremal sets are four balanced partial stars.
2. Per-contact star bound (rigorous for the listed contacts, values Monte Carlo): E[#cells with a unit pair through a contact] ≤ Σ_k F_k,
   F_k = P(cell of q_k meets S(q_k,1) ∩ Ω). Σ F_k (regular / short-edge family, no cut): 0.46 at 1/3, 0.71 / 0.79 at 0.34–0.343,
   0.87 / 0.88 at 0.345, 1.04 / 1.01 at 0.35, 1.17 / 1.16 at 0.355, 1.31 at 0.36, 1.38 at 0.365, 1.44 at 0.368. So contact-by-contact
   star accounting can only work for r ≲ 0.348; above, the diam ≤ 1 coupling between different stars must be used (actual max ≈ 0.72).
3. Cellwise X-free bound E_Q #{k : diam(C_k ∩ Ω) ≥ 1} = 3.1–4.7 at r ≥ 1/3: useless (efree.py).
4. L12 (proved, reviewed; Lean: crux3/lean/ContactWeight.lean, contact_weight_lb / contact_weight_pos): for m = 4 and r > 1/3 every
   contact weight is ≥ s/(1+s), s = √(1 − 1/(3r)) (0.214 at 0.36, 0.2275 at 0.365,
   0.2369 at 0.3689, 1/4 at 3/8, where the unit regular tetrahedron is the only configuration); for m = 5, ≥ s₅/(1+s₅),
   s₅ = √(1 − 3/(8r)), only above 3/8. The short-edge vertex (weights 2r − 1/2, 1 − 2r) nearly attains it. So above 1/3 the four-contact
   parameter space is compact with no degenerations.
5a. Independent structured search (capstar.py; floats): four CAP STARS {y ∈ S(0,R) ∩ S(q_k,1) : angle(y, c_k) ≤ ρ_k}, 12 parameters,
   feasibility by shrinking caps, hill-climbing: fresh E1 0.71 at r = 0.368 with cap radii 67–90° on the four star 2-spheres (another
   seed stuck at 0.53 with three caps) — consistent with the greedy's 0.72–0.76: sup E1 at the top ≈ 0.75 ± 0.03 by two methods.
5. Unit equilateral triangles exist only for r > 1/3; "triangle moves" (two unit pairs per new point, tri4.py) did not raise E1.
   Densifying the stars (densify.py, +800 points) moves E1 only 0.715 → 0.725: finite adversaries ≈ compact closure.
6. Lenz arcs (complete bipartite diameter graphs) are weak: E1 ≤ 0.16 at 0.365.
7. Do not restrict the rotation measure to contact-aligned neighbourhoods: it removes contact-star captures but lets non-contact unit
   pairs block the small rotation set (E1 = 1.03 with 14 points at α = 10°, 0.86 at α = 25°, r = 0.368; m4_structure.md §J). Do not
   randomise the apex either: E1 rises with the shift radius (0.715 → 0.750 at ρ = 0.1, r = 0.368; 0.210 → 0.406 at crux4).
8. Any uniform margin above 1/3 is ≤ 9.06 %: Open4Fin(r₄, η) is false for η > 0.0906 when r₄ > 1/3 (CEILINGS.md).

# ub_exact — exact Open4 adversaries for the union bound (agent a research track)

Each JSON is an EXACT finite set in the Open4 regime (ubx_check.py: EXACT_OK, R2 ∈ [3/10, 369/1000)): four rational contacts on the sphere |q|² = R2 (R2 rational, field "R2"),
positive barycentric weights for the centre 0, every other point rational and strictly inside the ball, all pairwise distances
≤ 1 (checked in Fractions by exactify.py). So the smallest ball is B(0, √R2), the set has a 4-contact and no 3-contact representation.
Fields: config, R2, weights, contacts, points (strings "a/b"; contacts first), E = {T: {E, P_good, far_pairs}} measured for the
central simplex fan at 0 (closed cells argmax ⟨x, Q v_k⟩) on 20,000 Haar rotations (numpy default_rng(12345)); E is numerical.
Built from greedy adversaries (ub4.py: add the admissible point blocking the most good rotations), points shrunk by 1 − 10⁻⁷.
None has an exact unit pair, so E at T = 1 is 0; they are adversaries for UB(T) with T < 1.

| file | configuration | R2 | points | E(0.999) | E(0.99) | E(0.95) |
|---|---|---|---|---|---|---|
| open4_short0365_E0999.json | short-edge vertex (five edges 1 − 10⁻⁹) | 73/200 | 168 | 0.671 | 0.726 | 1.325 |
| open4_short0368_E0999.json | short-edge vertex (homothety of the float instance to r = 0.368; edges < 1) | 46/125 | 154 | 0.607 | 0.703 | 1.328 |
| open4_short036_E0999.json | short-edge vertex | 9/25 | 182 | 0.628 | 0.693 | 1.378 |
| open4_reg036_E0999.json | regular tetrahedron | 9/25 | 160 | 0.536 | 0.632 | 1.361 |
| open4_crux4_E0999.json | regular, r = 1/3 | 1/3 | 172 | 0.207 | 0.302 | 1.175 |
| open4_neardeg_E0999.json | near three-contact degeneration (weights 0.323/0.333/0.333/0.0099) | 1/3 | 186 | 0.209 | 0.277 | 1.086 |
| open4_pyr004_E0999.json | light-contact pyramid λ₄ = 0.04 | 1/3 | 190 | 0.217 | 0.290 | 1.071 |
| open4_reg032_E0999.json | regular | 8/25 | 102 | 0.025 | 0.046 | 0.733 |
| open4_short0365_E095.json | short-edge vertex (greedy at T = 0.95) | 73/200 | 260 | 0.380 | 0.595 | 1.795 |

Also exact, with certified far-graph obstructions (cert/um_*.json, cert4u.py): their best central fan equals t(X) ≈ 0.875–0.924 and
E(0.999) ≤ 0.146 ([local file] table).

## Exact UB(1) adversaries: exact unit pairs (ub4x.py; independently re-checked by ubx_check.py: EXACT_OK)
Each new point is z = x + u with u an exact rational unit vector (inverse stereographic projection), placed in x's cell of a currently
good rotation: an EXACT diametral pair in one closed cell. Field unit_pairs lists them (all exact unit pairs of the set). E1 = mean
number of cells containing an exact unit pair, central simplex fan at 0, 4,000 Haar rotations (numerical measurement of an exact set).

| file | configuration | R2 | points | exact unit pairs | E1 |
|---|---|---|---|---|---|
| open4_short0368_E1exact_lns.json | short-edge vertex, after LNS | 46/125 | 190 | 186 | 0.768 |
| open4_short0365_E1exact_lns.json | short-edge vertex, after LNS | 73/200 | 200 | 196 | 0.758 |
| open4_reg036_E1exact_lns.json | regular, after LNS | 9/25 | 222 | 217 | 0.641 |
| open4_short0365_E1exact.json | short-edge vertex | 73/200 | 196 | 192 | 0.707 |
| open4_short0368_E1exact.json | short-edge vertex | 46/125 | 188 | 184 | 0.655 |
| open4_reg036_E1exact.json | regular | 9/25 | 217 | 213 | 0.652 |
| open4_short036_E1exact.json | short-edge vertex | 9/25 | 209 | 205 | 0.606 |
| open4_crux4_E1exact.json | regular | 1/3 | 263 | 259 | 0.283 |
| open4_neardeg_E1exact.json | near three-contact degeneration | 1/3 | 223 | 219 | 0.282 |
| open4_reg032_E1exact.json | regular | 8/25 | 115 | 111 | 0.050 |
| open4_reg03125_E1exact.json | regular | 5/16 | 53 | 49 | 0.015 |
At R2 = 3/10 (regular) the same search places no unit pair in a common cell (consistent with open3b's Theorem E: E1 = 0 at r = 0.3).
R2 = 31/100 has no rational point on the contacts' 2-sphere (31k² is never a sum of three squares); r = 5/16 is used instead.
(E1 values from ub4x's own 4,000-rotation sample; LNS = large-neighbourhood search: drop the 20 % least useful points, regrow, 10 rounds.)

## Anatomy of the largest exact adversaries (anatomyE.py, 20,000 rotations)
| set | E1 | Σ single-pair p | pair angles (median, range) | pairs through a contact (their Σp) |
|---|---|---|---|---|
| short-edge r = 0.365 | 0.673 | 3.60 | 112.6°, 111.8–126.1° | 172 of 192 (3.44) |
| regular r = 0.36 | 0.606 | 2.82 | 114.5°, 112.9–126.4° | 123 of 213 (1.84) |
| regular r = 1/3 | 0.206 | 0.50 | 120.9°, 120.1–126.0° | 103 of 259 (0.23) |
| regular r = 0.32 | 0.017 | 0.02 | 125.1°, 124.3–129.5° | 32 of 111 (0.01) |
Reading: E1 is carried by exact unit pairs whose directions are at nearly the minimal angle θ_r = 2 arcsin(1/(2R)) (both points within
1–3 % of the circumsphere), and at the upper end mostly by pairs THROUGH A CONTACT: the extremal sets are partial "contact stars"
(contacts plus points of their unit spheres next to the circumsphere; cf. open3b's contact star at r = 1/3). Pairs sharing a contact
block heavily overlapping rotation sets (E1 ≈ Σp / 5.4 at r = 0.365), so a UB proof can afford per-contact accounting.

## Fresh-sample measurements (measureE.py: 20,000 Haar rotations, seed 12345, independent of the search sample; T = 1 counts exact unit pairs)
| file | E(0.95) | E(0.97) | E(0.99) | E(0.995) | E(0.999) | E1 |
|---|---|---|---|---|---|---|
| open4_short0368_E1exact_lns.json | 1.486 | 1.176 | 0.852 | 0.779 | 0.729 | 0.715 |
| open4_short0365_E1exact_lns.json | 1.483 | 1.173 | 0.819 | 0.745 | 0.708 | 0.693 |
| open4_reg036_E1exact_lns.json | 1.564 | 1.167 | 0.766 | 0.669 | 0.592 | 0.573 |
| open4_crux4_E1exact.json | 1.329 | 0.819 | 0.336 | 0.262 | 0.219 | 0.210 |
| open4_neardeg_E1exact.json | 1.196 | 0.726 | 0.325 | 0.263 | 0.214 | 0.204 |
Selection tends to make the search-sample estimates in the tables above optimistic (the greedy optimises against its own sample):
use these. Among the tested exact sets, the ESTIMATED E(0.99) stays below 1 (max 0.852), while the ESTIMATED E(0.97) exceeds 1 on
exact witnesses at r = 0.36–0.368 (≈ 1.17). A proved E(0.97) ≥ 1 on one set would force any universal threshold with E_T < 1 to have
T > 0.97 (monotonicity in T); it would not rule out a successful rotation (the union bound is only sufficient). All files: R2 checked in
[3/10, 369/1000) by ubx_check.py; E at T = 1 counts all exact unit pairs of the set (measureE.py), not only the listed ones.

## Shape scan (shapescan.py + ub4x LNS=10; files aws/uxs_*.json, EXACT_OK; fresh 20k-rotation E)
Eight random four-contact shapes (squared contact edges in [0.84, 1], weights ≥ 0.05, R² 0.362–0.367): E1 = 0.536–0.651, E(0.99) =
0.67–0.76 — below the short-edge vertex (E1 0.693 at R² = 0.365, 0.715 at 0.368). The short-edge vertex (five near-unit contact edges)
is the worst Open4 shape found.

## Toward the compact closure (densify.py; numerical)
Adding 800 further exact-unit partners to the stars of open4_short0368_E1exact_lns.json (all distances kept ≤ 1, points inside the
ball; 986 unit pairs) raises E1 only from 0.715 to 0.725 (spread 0.03) / 0.722 (spread 0.1): the finite adversaries are within ≈ 1.5 %
of their compact closures, so sup E1 over compact Open4 sets near the short-edge vertex is ≈ 0.73 by this evidence (not a bound).

## Top of the row and just above (ub4x LNS=10; fresh 20k-rotation E; aws/uxt_*.json)
| set | R² | n | E(0.97) | E(0.99) | E1 |
|---|---|---|---|---|---|
| open4_short03689_E1exact_lns.json (short-edge vertex; EXACT_OK) | 3689/10000 | 129 | 1.087 | 0.757 | 0.667 |
| second seed | 3689/10000 | 133 | 1.081 | 0.731 | 0.613 |
| outside_row/reg0373_E1exact_lns.json (regular simplex contacts; outside Open4, T4 covers it; for ub's M3) | 373/1000 | 122 | 1.078 | 0.797 | 0.709 |
| second seed | 373/1000 | 134 | 1.118 | 0.762 | 0.627 |
These shorter runs (≈ 130 points) stay below the longer r = 0.368 run (190 points, E1 0.715): search effort, not r, dominates the
differences near the top; max E1 in the row found so far ≈ 0.730 (long LNS runs, see the top table).

## Closure remark (for the Dini step)
At R² ≤ 1/3 no Open4 set contains a unit equilateral triangle (circumradius 1/√3; at R² = 1/3 the triangle would be a three-contact
representation). So open3b/cex4's X₀ (E1 ≈ 0.40 at r = 1/3) is not an Open4 set, but it is a Hausdorff limit of finite Open4 sets
(reviewer's construction in m4_structure.md §J: perturb p so a fourth contact gets weight → 0, add a shrunk ε-net of X₀):
UB(1) on the CLOSURE of the Open4 regime must also cover it. Inside the regime at r = 1/3 our best is 0.21–0.24 (tri4.py, ub4x).

## Where Open4 binds (for ub's milestones)
On [0.3, 1/3] the Open4 adversaries (E1 0 / 0.015 / 0.05 / ≈ 0.21–0.24 at r = 0.3 / 5/16 / 0.32 / 1/3) stay below open3b's X₀(r)
(0.028 / 0.14 / 0.40 at 0.31 / 0.32 / 1/3): M2's binding case is Open3, not Open4. The Open4-specific maximum is at the top of the row
(≈ 0.730 found by long LNS runs, r → 0.369), which matters for M3 only (with the regular simplex configuration 0.709 at r = 0.373 and
low5's Open5 0.894 at 0.372).

## Hybrid rest sets (hybrid_rest/; review 0012: set-dependent rules)
Rule H (ub38's lead): pole fan P₊ if it splits X, else P₋, else a Haar central fan (union bound needed only on the REST: sets with a
unit pair in one cell of P₊ AND one in a cell of P₋). Exact rest sets: exact witness quadruples (hybrid4b.py; first 8 points =
contacts + witnesses, kept by KEEPFIRST=8) grown by ub4x (LNS=10). Fresh E1 (20,000 rotations), max of 6 per configuration:
| configuration | R2 | rest max E1 | plain max E1 (polar stars, ub38 / crux3) |
|---|---|---|---|
| short-edge | 73/200 | 0.528 | ≈ 0.75 |
| short-edge | 46/125 | 0.601 | 0.766–0.77 |
| short-edge | 3689/10⁴ | 0.601 | 0.79 |
| regular | 9/25 | 0.589 | 0.694 |
| regular | 7/20 | 0.444 | ≈ 0.48–0.52 |
| random shape | 367/1000 | 0.581 | — |
So on the rest the needed union bound has room ≥ ×1.66 at the top (×1.27 without the pole fans).
