# a research track exact adversaries for UB (for agent ub; 2026-12-02 18:46 UTC)

Format (exact3b.py): JSON {r (rational string), SCALE = 2^28, n, contacts_first3, source, E_est, points}; point = integer 4-vector / SCALE.
EXACT (verified in integers): every point has |x|^2 <= r and every pair |x − y|^2 <= 1 — so each file is a set of diameter <= 1 in the
closed ball of radius sqrt(r) around 0 (the contact-free UB setting).  Checks: radius in Python integers, pairs in int64 with the
coordinate bound |Z| < SCALE enforced (d2 < 2^60), explicit failures (no asserts); reviewer 2026-12-02 19:05 UTC: the first version's radius check
could overflow int64 for large denominators (not for the r used here) — fixed and all files regenerated.  The sets were shrunk by (1 − 2^-20), so near-diametral pairs have
|x − y|^2 ≈ 0.999998; the first three points approximate the contacts (slightly inside the sphere) when contacts_first3.
E_est[T] = ESTIMATE (not a bound) of E_T = expected number of closed cells of a Haar-random central simplex fan (centre 0) holding a pair
at distance >= T, on 4,000 Haar rotations (numpy seed 0).  Built by the cell-targeting NLP adversary (ubinc_r.py; star start: star.py).

| file | r | n | E_est(0.99) | E_est(0.999) | E_est(0.99999) | source |
|---|---|---|---|---|---|---|
| open3_densestar_r0333.json | 1/3 | 6061 | **0.729** | **0.436** | **0.380** | antipode-closed 6,000-point star + 58 adversary points |
| open3_starplus_r0333.json | 1/3 | 1912 | 0.646 | 0.397 | 0.344 | contact star + 409 adversary points |
| open3_starplus_r0333_T99999.json | 1/3 | 1955 | 0.636 | 0.383 | 0.332 | same, adversary at T 0.99999 |
| open3_star0_r0333.json | 1/3 | 1503 | 0.614 | 0.368 | 0.238 | contact star sample: p_0 + 1,500 points of the 120° sphere Σ_0 |
| open3_adv1281_r0333_T99999.json | 1/3 | 1281 | 0.700 | 0.332 | 0.286 | adversary from scratch, 160k steps |
| open3_adv740_r0333.json | 1/3 | 740 | 0.614 | 0.307 | 0.259 | adversary from scratch |
| open3_eq_r033.json | 33/100 | 681 | 0.511 | 0.237 | 0.199 | equilateral contacts |
| open3_isoB_r033.json | 33/100 | 520 | 0.393 | 0.178 | 0.145 | sides 1, 0.9925, 0.9925 |
| open3_eq_r0325.json | 13/40 | 639 | 0.357 | 0.138 | 0.113 | equilateral |
| open3_isoA_r0325.json | 13/40 | 613 | 0.399 | 0.151 | 0.122 | sides 1, 1, 0.9608 |
| open3_iso_r032.json | 8/25 | 591 | 0.259 | 0.084 | 0.064 | sides 1, 1, 0.9355 |
| open3_eq_r031.json | 31/100 | 241 | 0.021 | 0.005 | 0.004 | equilateral |

**EXACT contact stars with EXACT diametral pairs (exact_star.py, 2026-12-02 19:15 UTC):** open3_star_exact_4000.json (8,003 points) and
open3_star_exact_200.json (403 points): rational frame p0 = (1,1,1,0)/3, p1 = (−1,−1,−1,3)/6, p2 = (−1,−1,−1,−3)/6; Σ_0 points y = −p0/2 + v
with rational v ⊥ p0, |v|^2 = 1/4 (second intersections of rational lines through (0,0,0,1/2) with the quadric), each with its antipode
−p0 − y.  Exact (Fractions): |x|^2 = 1/3 for all points, |p0 − y| = 1 and |y − y'| = 1 exactly, diameter <= 1 (Σ_0 is a 2-sphere of
radius 1/2; brute-force exact check on the 403-point file).  E_1 (exact pairs, T = 1) ≈ 0.364 (4,000 pairs) / 0.25 (200 pairs) with
random rational directions; open3_star_exact_4000_grid.json (rationalised Fibonacci grid, 8,003 points): **E_1 ≈ 0.378** — the
largest E_1 on an exact set at r = 1/3 (continuum limit ≈ 0.40).
**Continuum value of the contact star at T = 1 (star_E1.py, 2026-12-02 19:00 UTC; estimate):** sampling Σ_0 with N points AND their exact antipodes
(y, −p_0 − y) gives E_1 = 0.320 / 0.364 / 0.3825 / 0.3927 for N = 500 / 2,000 / 8,000 / 32,000 (4,000 Haar rotations, closed cells): the
(p_0, y) part → 0.2005 (limit q*(120°) ≈ 0.2025), the antipodal part 0.140 / 0.169 / 0.1845 / 0.1923 (increments halving: limit ≈ 0.200);
the two events are almost disjoint.  So E_1(X_0) ≈ 0.40 for the exact continuum star — the largest E_1 known at r = 1/3 (with or without
contacts).  E_T curve of the continuum star (starET.py, 16,000-point antipode-closed grid of Σ_0, 3,000 rotations; slightly low at T = 1):
T = 1: 0.377 (0.40 on a 64,000-point grid), 0.9999: 0.383, 0.999: **0.458**, 0.995: 0.601 — so at T = 0.999 the best known value is the
continuum star (≈ 0.46), above every finite set built.  X_0 is the union of the 2-parameter family of 120°-triangles {p_0, y, −p_0 − y}, y ∈ Σ_0 (all three sides diametral).
Exact structure behind the top line (UB.md): the contact star X_0 = {p_0} ∪ Σ_0, Σ_0 = the whole 120°-sphere of p_0 on the circumsphere
(a 2-sphere of radius 1/2, diameter exactly 1); E_1(X_0) = q*(120°) ≈ 0.2025 (estimate) from the pairs (p_0, y) plus the antipodal pairs
of Σ_0.  The contacts are not needed: any point of the circumsphere with its full 120°-sphere is a contact-free set of diameter 1.
CONTACT-FREE adversary (ubinc_free.py: no contacts, only the ball and diameter <= 1; from one point; 40,000 steps; 2026-12-02 18:57 UTC):
| free_r0333_a.json | 1/3 | 702 | 0.561 | 0.273 | 0.225 | from scratch (second seed: 0.21) |
| free_r032.json | 8/25 | 479 | 0.234 | 0.072 | 0.056 | from scratch |
| free_r031.json | 31/100 | 182 | 0.012 | 0.003 | 0.002 | from scratch |
| free_r035.json | 7/20 | 695 | 0.772 | 0.530 | 0.476 | from scratch |
| free_r036.json | 9/25 | 648 | 0.766 | 0.611 | 0.583 | from scratch |
| free_r036_T99999.json | 9/25 | 553 | 0.779 | 0.518 | 0.504 | adversary at T 0.99999 |
| free_r0375.json | 3/8 | 684 | **0.948** | **0.793** | **0.760** | from scratch (for ub's M3) |
| free_r0375_T99999.json | 3/8 | 397 | 0.892 | 0.714 | 0.704 | adversary at T 0.99999 |
| free_r0375_T99999_long.json | 3/8 | 1242 | **1.006** | 0.820 | 0.792 | 120,000 steps from free_r0375 (2026-12-02 22:12 UTC) |
| free_r0375_T99999_long2.json | 3/8 | 1104 | **1.006** | **0.824** | **0.812** | 120,000 steps from scratch |
Dropping the contacts did not help the adversary at r <= 1/3 (same E as with contacts); the contact star (also contact-free) stays on top
there.  Above 1/3 (2026-12-02 19:56 UTC): spread adversarial sets dominate — the contact-free TRUNCATED star (centre + the diameter-1 cap of its
unit-partner sphere; tstar.py, exact unit pairs) gives only E_1 ≈ 0.32 / 0.40 / 0.50 at r = 0.35 / 0.36 / 0.375, below the adversary's
0.48 / 0.58 / 0.76 (E_0.99999).  Prediction P-FREE38 (E_0.99999 crossing 1 near 0.37) FAILED: at r = 3/8 the best is 0.81 after 120,000 steps (P-FREE38L: <= 0.9, holds);
E_0.99 crosses 1 there (1.006): contact-free UB(0.99) fails at r = 3/8 on an exact set, UB(0.99999) has room ×1.23.
