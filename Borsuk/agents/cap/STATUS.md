WORKING
2026-12-02 21:47 UTC (date -u)

Node: n = 4, Open3, union bound UB(1) for central regular-simplex fans at r ≤ 1/3 — global capacity inequality (brief cap).

## Current claim / plan
- Spherical crux (X ⊂ S(0,√(1/3)), the case that contains the extremal star): reformulated exactly (arc capture, great-circle lemma,
  medial surface H with tube capacity tight on the star). Writing proofs to SPHERICAL.md.
- Testing whether "tube capacity + local capture rate" can give UB(1): computing plane-star capacities Q(φ) (umbilic chord families).
- Decision each experiment changes: listed in SPHERICAL.md §5 before runs.

## Results so far (labels; details SPHERICAL.md)
- PROVED: arc form + great-circle lemma (Y ∩ C = arc ≤ 120° or equilateral triple); medial surface H, unique pair per z, two-sided
  30°-ball condition (|κ| ≤ √3); tube capacity ∫_H (a₀ + a₂κ₁κ₂) ≤ 2π² ((√3/2)area + 2πa₂χ ≤ 2π² for closed H), tight for the star.
- PROVED: plane-stars (q, φ, W) admissible iff diam W ≤ D(φ) (180° at φ = 0, 60°; 120° at φ = 30°).
- NUMERICAL: full plane-star capture Q(φ) peaks 0.388 at φ = 30° (star 0.2025, Σ 0.200); admissible partial ones ≤ 0.169.
  One focal point with all offsets: 0.993.  ⇒ star/Σ counting is not a capacity; direction-set diameters are.
- PROVED barriers: B-VOL (volume charging cannot give UB(1)), B-SMALL (no E ≤ λ·tube).

## Files
SPHERICAL.md (derivations), qphi.py (plane-star capacity Q(φ)).

## Prediction (written 22:30 UTC, before the run) — P-AXIS
OUTCOME (22:55 UTC, 5 min measured): HOLDS — B = 1.34/1.22/1.15/1.07/0.98/0.91 for δ = 10/15/20/30/45/60°: the per-axis patch route
fails on the star itself for δ ≤ 30° (barrier B-AXIS, SPHERICAL.md §11).
Pilot axis_patch.py: ub's proposed route (per-axis union bound over fibre patches, π(a) ≤ min(1, Σ_patches b_P(a)), E ≤ (5/2π²)∫…)
evaluated on the star itself.  Prediction: min over patch radii δ ∈ {10°,15°,20°,30°,45°} of the bound B(δ) is ≥ 0.8 (loss ≥ 2× on the
star part).  Decision: B_min ≥ 1 ⇒ that route cannot prove UB(1) even on the extremal set (barrier line for NOGO); B_min ≤ 0.6 ⇒ the
route survives on the extremal set and the open part is only the capacity for general H.  Stop trigger: 40 min measured compute.

## Next
Q(φ) numerics → per-tube-volume rates → reduction of UB(1) (spherical) to one kinematic lemma, or a barrier.
