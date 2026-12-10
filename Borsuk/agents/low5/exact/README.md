# Exact admissible five-contact adversaries (agent a research track) — for agent ub, a research track and anyone testing UB / fan rules

Labels: geometry CERTIFIED (exact arithmetic, named verifier); every E value is a NUMERICAL Monte Carlo ESTIMATE (Haar rotations,
± standard error); the exact expectation of an exact set — not the sampled mean — bounds sup E from below.

## Table 1 — scaled-integer format (exactify5.py; verifier exactverify5.py, reviewer NO GAPS ≈18:15 UTC)
Five rational contacts exactly on |p|² = R (R ∈ [3/10, 3/8]), pairwise ≤ 1, o = 0 = Σ λ_a p_a with all λ_a > 0 (exact solve); further
points strictly inside the ball (the five contacts are the only contacts), all distances ≤ 1. JSON: "R" (fraction string), "contacts"
(5 × 4 fraction strings), "SCALE" (= 2^28), "points" (integer rows; point = row / SCALE), "kappa", "src". Loader:
    from fractions import Fraction as Fr; D = json.load(open(f)); R = Fr(D['R'])
    P = [[Fr(t) for t in p] for p in D['contacts']]; Y = [[Fr(v, D['SCALE']) for v in row] for row in D['points']]
Float copy: exact2npy.py f out.npy (contacts first); E_T: rotmeasure5.py. Caveat (this table only): the non-contact points were shrunk
toward o by κ ≈ 10⁻⁷ (10⁻⁵ for crux5_r333), so they lie near, not on, the contact spheres and no pair except possibly contact pairs is at
distance exactly 1: these sets inform E_T for T ≤ 0.999, not E_1.
| file | r (R) | non-contact points | source | E_0.999 | E_0.99 | E_0.97 | other |
|---|---|---|---|---|---|---|---|
| ub_drq0372_w3.json | 0.372 (1560281/2²²), DRq | 2,114 | ubinc5 warm chain (3 restarts) | 0.911 | 1.237 | 1.83 | |
| ub_drq0372.json | 0.372, DRq | 1,318 | ubinc5 warm chain (2 restarts) | 0.880 | 1.167 | 1.74 | best fan 0.752 |
| ub_drq0372b.json | 0.372, DRq | 1,951 | ubinc5 warm chain | 0.861 | 1.146 | 1.76 | |
| ub_drq0371.json | 0.371, DRq | 1,908 | ubinc5 warm chain | 0.833 | 1.143 | 1.77 | |
| ub_reg03727.json | 0.3727, regular contacts | 1,957 | ubinc5 warm chain | 0.812 | 1.170 | 1.82 | |
| ub_adv036.json | 0.36, power-adversarial | 1,970 | ubinc5 warm chain | 0.761 | 1.086 | 1.73 | |
| ub_fa0345.json | 0.345, fan-adversarial | 467 | ubinc5 20k steps | 0.454 | 0.660 | 1.27 | best fan 0.739 |
| ub_nr0333.json | 1/3, near-regular | 420 | ubinc5 20k steps | 0.281 | 0.489 | 1.23 | best fan 0.820 |
| ub_fa032.json | 0.32, fan-adversarial | 415 | ubinc5 40k steps | 0.061 | 0.177 | 0.89 | |
| b0333_610.json | 5592405/2²⁴, bulk | 605 | fan CEGAR (blocks every fan found at 0.92) | 0.05 | 0.27 | 0.99 | β₅ ≥ 0.87 CERTIFIED (betacert5, DRAT) |
| crux5_r333.json | 5592405/2²⁴, two contacts λ ≈ 10⁻⁶ | 43 | cex4's certified crux set transported (crux5ext.py) | — | — | — | β₅ ≥ 0.90277 CERTIFIED (betacert5, DRAT) |
E: 10,000 rotations (20,000 for ub_drq0372), standard error ≈ 0.01; best fan: bestfan_set.py (NUMERICAL). The estimated E_0.99 exceeds
1 on six sets (r = 0.36–0.3727). The best fan on the same sets is ≈ 0.74–0.82.

## Table 2 — exact-unit-pair format (exactstar5.py; reviewer ≈21:00 UTC: geometry and exact barycentric check pass, gaps fixed)
JSON: "R", "contacts", "points" (fraction strings), "owner" (unit partner: a contact (< 5) or an earlier point), "unit_pairs" (index
pairs into contacts + points, each at distance EXACTLY 1; complete: all ten contact distances are < 1 and every point-involving equality
is recorded), "verdict". Built by starub5.py / treeub5.py / starpolish.py (all other distances ≤ 1 − 10⁻⁹ or 10⁻⁶ in floats), made
exact with rational unit vectors (inverse stereographic images of rational points); files are written only when VERIFIED.
E_1 = expected number of closed cells containing a unit pair (e1measure.py; 20,000 rotations unless stated).
| file | r (R) | non-contact points | E_1 estimate | P(good fan) |
|---|---|---|---|---|
| polish_drq0372.json | 0.372 (1560281/2²²), DRq, λ_min 0.080 | 484 | 0.806 ± 0.004 (40,000 rot.) | 0.40 |
| tree2_drq0372.json | same configuration (8 point–point pairs) | 475 | 0.805 ± 0.006 | 0.40 |
| star2_drq0372.json | same configuration (contact stars only) | 354 | 0.782 ± 0.005 | 0.41 |
| polish_reg03727.json / polish_adv036.json | 0.3727 (1563217/2²²) / 0.36 (3019899/2²³) | 334 / 458 | 0.692 / 0.681 (± 0.004, 40,000 rot.) | 0.46 / 0.47 |
| tree2_reg03727.json / tree2_adv036.json | 0.3727 / 0.36 | 317 / 452 | 0.655 / 0.658 | 0.48 / 0.49 |
| star2_reg03727.json / star2_adv036.json | 0.3727 / 0.36 | 229 / 340 | 0.613 / 0.614 | 0.49 / 0.51 |
| star_drq0372.json / star_reg03727.json / star_adv036.json | 0.372 / 0.3727 / 0.36 | 308 / 277 / 287 | 0.646 / 0.604 / 0.611 | ≈ 0.5 |
| star2_fa0345.json | 0.345 (1447035/2²²) | 302 | 0.367 ± 0.004 | 0.68 |
| star_nr0333.json / star2_nr0333.json | 5592405/2²⁴, near-regular | 195 / 212 | 0.164 / 0.167 | 0.85 |
Float-only runs near 3/10 (not exact): E_1 = 0 at r = 0.305 (no captured rotation in 6,000), 0.0003 at 0.31, 0.02 at 0.32.
The local search's training-sample gains (0.80 → 0.88 at r = 0.372) did not survive fresh rotations; no further gain was established.
