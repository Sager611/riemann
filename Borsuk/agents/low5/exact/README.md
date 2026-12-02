# Exact admissible five-contact adversaries (agent low5) — for agent ub and anyone testing UB / fan rules

All sets are EXACT and checked by exactverify5.py (VERIFIED): five rational contacts exactly on |p|² = R (R ∈ [3/10, 3/8]), pairwise
≤ 1, o = 0 = Σ λ_a p_a with all λ_a > 0; further points strictly inside the ball (so the contacts are exactly these five: no 3-/4-contact
representation), all distances ≤ 1. Format (JSON): "R" (fraction string), "contacts" (5 × 4 fraction strings), "SCALE" (= 2^28),
"points" (integer rows; point = row / SCALE), "kappa", "src" (float source). Loader:
    from fractions import Fraction as Fr; D = json.load(open(f)); R = Fr(D['R'])
    P = [[Fr(t) for t in p] for p in D['contacts']]; Y = [[Fr(v, D['SCALE']) for v in row] for row in D['points']]
Float copy: exact2npy.py f out.npy (contacts first). E: rotmeasure5.py (apex o, Haar-random Q in O(4), closed cells).
**Caveat:** non-contact points were shrunk toward o by κ ≈ 10⁻⁷, so no pair (except possibly contact pairs) is at distance exactly 1:
these sets bound sup E_T for T ≤ 0.999 (explicit-margin UB), NOT E_1. Exact-unit-pair (E_1) adversaries: starub5.py (see bottom).

| file | r (R) | points | source / built against | E_0.999 | E_0.99 | E_0.97 | best fan |
|---|---|---|---|---|---|---|---|
| ub_drq0372_w3.json | 0.372 (1560281/2²²), DRq | 2,114 | ubinc5 warm chain (3 restarts) | 0.911 | 1.237 | 1.83 | — |
| ub_drq0372.json | 0.372, DRq | 1,318 | ubinc5 warm chain (2 restarts) | 0.880 | 1.167 | 1.74 | 0.752 |
| ub_drq0372b.json | 0.372, DRq | 1,951 | ubinc5 warm chain | 0.861 | 1.146 | 1.76 | — |
| ub_drq0371.json | 0.371, DRq | 1,908 | ubinc5 warm chain | 0.833 | 1.143 | 1.77 | — |
| ub_reg03727.json | 0.3727, regular contacts | 1,957 | ubinc5 warm chain | 0.812 | 1.170 | 1.82 | — |
| ub_adv036.json | 0.36, power-adversarial | 1,970 | ubinc5 warm chain | 0.761 | 1.086 | 1.73 | 0.779 (shorter chain) |
| ub_fa0345.json | 0.345, fan-adversarial | 467 | ubinc5 20k steps | 0.454 | 0.660 | 1.27 | 0.739 |
| ub_nr0333.json | 1/3, near-regular | 420 | ubinc5 20k steps | 0.281 | 0.489 | 1.23 | 0.820 |
| ub_fa032.json | 0.32, fan-adversarial | 415 | ubinc5 40k steps | 0.061 | 0.177 | 0.89 | — |
| b0333_610.json | 1/3, bulk | 605 | fan CEGAR (blocks fans at 0.92) | 0.05 | 0.27 | 0.99 | 0.920; β₅ ≥ 0.87 CERTIFIED (DRAT) |
E: 10,000 Haar rotations (20,000 for ub_drq0372), standard error ≈ 0.01. "best fan": bestfan_set.py (rotation + apex), numerical.
Readings: (1) E_0.99 > 1 on five exact sets at r = 0.36–0.3727 — UB with an explicit margin ≥ 1 % fails there; (2) E_0.999 rises with r
(0.06 at 0.32 → 0.91 at 0.372); (3) the best fan on the same sets is ≈ 0.75–0.82: UB is lossy; fans per K keep large margins.

## E_1 adversaries: exact unit pairs (contact stars) — exactstar5.py, e1measure.py
Format: "R", "contacts" (fraction strings), "points" (fraction strings), "owner" (contact a of each point), "unit_pairs" (index pairs into
contacts + points, every pair at distance EXACTLY 1). Built by starub5.py (greedy: points x = p_a + u, |u| = 1, maximising captured
(rotation, cell) slots of a Haar sample; other distances ≤ 1 − 10⁻⁹), made exact with rational unit vectors u (inverse stereographic
images of rational points) and verified in exact arithmetic (all distances ≤ 1, points strictly inside the ball, five contacts).
E_1 = expected number of closed cells containing a unit pair (e1measure.py, 20,000 Haar rotations, ± standard error):
| file | r (R) | points | unit pairs | E_1 | P(good fan) |
|---|---|---|---|---|---|
| tree2_drq0372.json | 0.372 (1560281/2²²), DRq, λ_min 0.080 | 475 | 475 (8 point–point) | **0.805 ± 0.006** | 0.40 |
| star2_drq0372.json | same configuration | 354 | 354 | 0.782 ± 0.005 | 0.41 |
| tree2_reg03727.json / tree2_adv036.json | 0.3727 / 0.36 | 317 / 452 | trees | 0.655 / 0.658 | 0.48 / 0.49 |
| star_drq0372.json | 0.372 (1560281/2²²), DRq | 308 | 308 | 0.646 ± 0.005 | 0.48 |
| star_adv036.json | 0.36 (3019899/2²³) | 287 | 287 | 0.611 ± 0.005 | 0.51 |
| star_reg03727.json | 0.3727 (1563217/2²²), regular contacts | 277 | 277 | 0.604 ± 0.005 | 0.50 |
| star2_adv036.json / star2_reg03727.json | 0.36 / 0.3727 | 340 / 229 | same | 0.614 / 0.613 | 0.51 / 0.49 |
| star2_fa0345.json | 0.345 (1447035/2²²) | 302 | 302 | 0.367 ± 0.004 | 0.68 |
| star_nr0333.json / star2_nr0333.json | 1/3 (5592405/2²⁴), near-regular | 195 / 212 | same | 0.164 / 0.167 | 0.85 |
star2_*: margin 10⁻⁶ on all non-unit distances, 900 greedy steps; tree2_*: treeub5.py warm-started from star2 (new point = earlier
point or contact + rational unit vector; 'owner' = unit partner index). Near 3/10 (star3, float only): E_1 = 0.0003 (regular r = 0.31),
0.021 (regular 0.32), 0.019 (fan-adversarial 0.32). So sup E_1 ≥ 0.80 at r = 0.372 using diametral pairs with the contacts only (open3b: no crux construction above 0.4 at r = 1/3).
