# Numerical pilot, not a certificate

Use the light-contact frame described in PROOF.md and descending horizontal gaps z. Assign central if t ≥ θ·z, else a largest horizontal index. Evaluate both sides of ties. For each of eight θ (zero-based rows of SCORES in [map.py](map.py)), sample every order cone, both labels. The four nonnegative coordinates (z, |t−θ·z|) are integers summing to n: take the last point of each ray in the outer body. For each label type, improve the largest sampled pair locally in its two order cones by constrained optimization. The coarse minimum of these refined maxima chooses θ. Repeat for that θ at n=7. Raw and refined columns refer to the label type with the largest refined estimate at that resolution; this need not be the largest raw estimate. A refinement can miss other active orders.

Calibration: the n=4 raw estimate for the selected cell misses 0.0256 on split at 0.35. Even the refined estimate changes by 0.0247 on the last row. These are lower estimates subject to numerical error and local search; no small deficit is safe. Regular gives estimates <0.99 starting at the second radius, light near 1 at 0.35, split >1. Xiang's example at 0.3655 is a genuine limitation, not just a poor fit. Above 0.36635, failures here do not concern the reviewed inhomogeneous or diameter-dependent rules.

Regular = scaled regular 4-simplex. Light = regular tetrahedral base and axial apex at √r. Split = Xiang's two disjoint short edges, h=0.038. al_* use [the archived contact data](../open5b/NOTE.md); only these inputs, not the tested rules, are shared.

| Shape | r | h | θ | n=4 | refined | n=7 | refined |
|---|---:|---:|---:|---:|---:|---:|---:|| regular | 0.310000 | 0.1392 | 1 | 1.01737 | 1.01737 | 1.01737 | 1.01737 |
| light | 0.310000 | 0.0250 | 1 | 1.01737 | 1.01737 | 1.01737 | 1.01737 |
| regular | 0.333300 | 0.1443 | 1 | 0.97983 | 0.97983 | 0.97983 | 0.97983 |
| light | 0.333300 | 0.0250 | 1 | 1.02427 | 1.02427 | 1.02427 | 1.02427 |
| regular | 0.350000 | 0.1479 | 1 | 0.95309 | 0.95309 | 0.95309 | 0.95309 |
| light | 0.350000 | 0.0250 | 1 | 0.99801 | 0.99801 | 0.99801 | 0.99801 |
| split | 0.350000 | 0.0380 | 1 | 1.02720 | 1.05279 | 1.03941 | 1.05279 |
| regular | 0.360000 | 0.1500 | 1 | 0.93723 | 0.93723 | 0.93723 | 0.93723 |
| light | 0.360000 | 0.0250 | 1 | 0.98240 | 0.98240 | 0.98240 | 0.98240 |
| split | 0.360000 | 0.0380 | 3 | 1.01695 | 1.01711 | 1.01973 | 1.03496 |
| regular | 0.365500 | 0.1511 | 1 | 0.92855 | 0.92855 | 0.92855 | 0.92855 |
| light | 0.365500 | 0.0250 | 1 | 0.97384 | 0.97384 | 0.97384 | 0.97384 |
| split | 0.365500 | 0.0380 | 4 | 1.00464 | 1.01452 | 1.00464 | 1.01452 |
| al_cont_d0.040 | 0.364296 | 0.0400 | 2 | 0.98877 | 1.01047 | 0.98877 | 1.01047 |
| al_cont_d0.060 | 0.359482 | 0.0600 | 1 | 0.99824 | 1.00111 | 0.97397 | 1.01474 |
| al_cont_d0.100 | 0.357786 | 0.1000 | 1 | 1.01707 | 1.03315 | 1.02124 | 1.03263 |
| al_cont_d0.140 | 0.348475 | 0.1400 | 1 | 0.99322 | 1.00696 | 0.96927 | 1.00696 |
| al_drq_03705 | 0.370500 | 0.0249 | 5 | 1.01919 | 1.01919 | 1.01919 | 1.01919 |
| al_front_d0.03 | 0.369273 | 0.0300 | 4 | 1.01947 | 1.01947 | 1.01947 | 1.01947 |
| al_front_d0.04 | 0.365960 | 0.0400 | 3 | 0.99100 | 1.00312 | 0.99559 | 1.01437 |
| al_front_d0.14 | 0.349765 | 0.1400 | 6 | 1.00221 | 1.00221 | 1.00221 | 1.02689 |

## Long pairs on the outer bodies

Below are the longest pairs found for every selected fan with an estimate ≥ 1. Coordinates are (x₁,x₂,x₃,x₄,t) **before** sorting and rounding to five decimals; t is relative to the original centre. C is central, P peripheral. These numerical pairs can lie on the closed cell boundaries. They diagnose large cell diameters, not impossibility of every assignment of ties.

| Shape | r | Cell | First point | Second point |
|---|---:|:---:|---|---|
| regular | 0.310000 | C | (0.25434, 0.25434, -0.25434, -0.25434, 0.22636) | (-0.25434, -0.25434, 0.25434, 0.25434, 0.22636) |
| light | 0.310000 | C | (0.25434, 0.25434, -0.25434, -0.25434, 0.22636) | (-0.25434, -0.25434, 0.25434, 0.25434, 0.22636) |
| light | 0.333300 | C | (0.25607, 0.25607, -0.25607, -0.25607, 0.22790) | (-0.25607, -0.25607, 0.25607, 0.25607, 0.22790) |
| split | 0.350000 | C | (0.16593, 0.34110, -0.30740, -0.19962, 0.26790) | (-0.19962, -0.30740, 0.34110, 0.16593, 0.26790) |
| split | 0.360000 | C | (0.21645, 0.29697, -0.28115, -0.23227, 0.17577) | (-0.23227, -0.28115, 0.29697, 0.21645, 0.17577) |
| split | 0.365500 | C | (0.25116, -0.25116, 0.25116, -0.25116, 0.13060) | (-0.24306, 0.25602, -0.26898, 0.25602, 0.13313) |
| al_cont_d0.040 | 0.364296 | C | (0.25251, -0.23784, 0.25251, -0.26718, 0.17200) | (-0.23784, 0.25251, -0.26718, 0.25251, 0.17200) |
| al_cont_d0.060 | 0.359482 | P | (0.08756, -0.26268, 0.08756, 0.08756, -0.49645) | (-0.22311, 0.24819, -0.27327, 0.24819, 0.22202) |
| al_cont_d0.100 | 0.357786 | C | (0.06561, 0.39689, -0.29571, -0.16679, 0.28408) | (-0.16679, -0.29571, 0.39689, 0.06561, 0.28408) |
| al_cont_d0.140 | 0.348475 | P | (0.25103, -0.25103, -0.25103, 0.25103, 0.22341) | (-0.34534, 0.11511, 0.11511, 0.11511, -0.38628) |
| al_drq_03705 | 0.370500 | P | (0.00000, 0.00000, 0.00000, 0.00000, -0.60869) | (0.48271, -0.16090, -0.16090, -0.16090, 0.24457) |
| al_front_d0.03 | 0.369273 | P | (0.00000, 0.00000, 0.00000, 0.00000, -0.60623) | (0.47985, -0.15995, -0.15995, -0.15995, 0.24952) |
| al_front_d0.04 | 0.365960 | C | (0.25352, -0.24110, 0.25352, -0.26594, 0.15211) | (-0.24110, 0.25352, -0.26594, 0.25352, 0.15211) |
| al_front_d0.14 | 0.349765 | C | (0.25657, -0.23905, 0.25657, -0.27410, 0.20596) | (-0.23903, 0.25657, -0.27411, 0.25657, 0.20596) |

**What to avoid.** The central failures put horizontally reversed high pairs in one cap, typically a large z₂ gap. Raising the threshold along this ray sends points to peripheral cells, where they can conflict with a low z₃ point or the negative height axis. A rule for X need not meet both requirements on the full outer body: a pair farther than 1 cannot coexist in X. For the anchor case even the simple choice of axis sign excludes heights below −1/2 relative to the four sites.

In [Xiang's split example](https://zenodo.org/records/25246007) the conflicts U–V, U–W, W–Z all have distance > 1. The equality of the ordered data of U,V and height monotonicity on W,Z obstruct a common threshold on the full lens. But S = 0.3655−0.038² = 0.364056, so the new four-anchor certificate applies to **any diameter-one subset containing these contacts**, not the lens. For example, with the displayed orientation W has anchor height −0.54606+0.038 = −0.50806. If it occurs, the opposite end has height at most 0.49194; reverse the axis. This illustrates why retaining the restriction to X matters. Below the new criteria, merely certifying a smaller sample of the same fan cannot resolve such conflicts.

Replay from the repository root:

```sh
uv run --no-project --with numpy --with scipy python Borsuk/agents/borsukfive4/map.py
```

Fields: shape, r, h, score index, raw/refined at n=4 and n=7, type of the larger refined result (+1 central, −1 peripheral), two points. Floating-point ties can change equivalent winners.
