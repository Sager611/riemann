# Falsification ledger

## Two alternating profiles realize both 120° orbits and antipodes

One placement, with orthonormal planes. Set `R=557/1000`, `b=251/1000`, `H=(1+T²)/2`, `v=1/(2R)−R`, `u=√(R²−v²)`, `a=√(H/4−b²)`, `m=11/200`, `h=b/2`. Freeze exactly the three contacts `(u,v), (−u,v), (0,−R)` in W, with zero transverse part. The first two are unit from the third, and the positive centre weights are proportional to `(R,R,2v)`. The common squared radius is `310249/1000000`. For unit transverse roots `e_i` at `60i°`, `i=0,…,5`, append

- owner A: `((a,m+(-1)^i h), b e_i)`;
- owner B: `((−a,m−(-1)^i h), b e_i)`.

Cross squares are exactly `H` at differences `2,3,4` mod 6 and `H−3b²` otherwise. Within one owner they are at most `5b²`. All patch radii, owners and patch-to-contact bounds pass outward dyadics; all actual lists are full. Thus the constant-W exclusion of simultaneous 120°/180° far edges cannot be extended to two profiles per owner. Three patches (A₀ and B₂,B₃) already falsify that exclusion, and each deletion drops one required angle. This is **not** an all-order blocker.

Each fan sector contains a block of two adjacent rays. Shared reserves are compatible exactly when their blocks coincide. The owners must pick the same pairing parity (probability `1/2`) and then the same two labelled blocks (`1/6`); hence exact good mass `1/12`. Ordinary frozen actual lists also permit using own colours everywhere, before and after every deletion.

Arbitrarily many patches can be added within `1/100°` of each ray, retaining its profile. Across patch pairs the change of squared separation is bounded by `2b²·(2π/(100·180))< (1−T²)/2`, so the exact crossed graph on the six clusters is unchanged and the contacts still certify diameter 1. The successful centred configurations keep mass at least `(1−1/3000)²/12` by excluding starts within `1/100°` of the six centre-bearing events in both owners. These are narrow cluster grids, not the collapsed full-circle grid.

## The unconditional lower turn is false

Reuse `R,b,H` above; write `r=R²`, `c=v/R`, `a=√(r−b²)`, and identify W with complex numbers. Take contact directions `1, (c+i√(1−c²))², −(c+i√(1−c²))`; this is the same contact triangle in a rotated basis. Put `q=7/80`, `t=(1−q²−2iq)/(1+q²)`, and

\[
 D=(H-2r)/(2a^2),\quad E=(H-2r-\sqrt3 b^2)/(2a^2),\quad d=-D+i\sqrt{1-D^2},\quad e=-E+i\sqrt{1-E^2}.
\]

The four W coordinates are `at, ate d̄, atd, ate`; their transverse bearings are `0,120,90,210` at depth `b`. Owners `(A,A,B,B)` are strict, all patch norms equal `R`, and all actual lists are full. Exactly `02 13 03` are far, each at squared distance `H`: matches at 90° and the long cross at 150°. Remaining cross `12` is short (30°) and nonfar. Hence the lower unconditional turn is false at this radius, even with the long cross required far. Every single patch deletion destroys the two disjoint matches. This is not a full cube (nor a selector obstruction); all points can use contact colours only (A's 0° and 120° bearings need different fan slots if using a pure fan). For a pure repair, give A₀ contact and A₁ reserve 3, B₀ contact and B₁ reserve 4; each two-ray owner can separate its 120°-spaced rays. No same-owner far edge.

## Other lift tests

- The inherited linearly collapsing near-cubes have both long crosses ≥150° and both disjoint matches ≤90°; the [paired cut](../x3meas2/REVIEW_REQUEST2.md#2-apply-the-cut-to-the-cube-templates) excludes them even at closed depth on the whole band. Every compact near-cube lift would retain these four witnesses, so no actual lists exist for this abstract collapse.
- Full regular angular grids: the [profile bound](REVIEW_REQUEST.md#1-one-profiled-endpoint-bounds-a-directed-orbit) rules out a bounded-profile lift with ≤79 profiles per target at arbitrarily fine mesh. The fixed-radius numerical pilots on 12 and 24 rays per owner (weakening the grid to shifts ≥120°) found maximum squared defects about `.0277` and `.0330`; no exact unrestricted grid exclusion or zero-good input.
- The unmodified signed-deficit test accepts the extended radius band from `.326`, but at `.322` leaves outer `b≈.2752`, `b'≈.2761`, `r−s≈r−s'≈.0656` unresolved. Tightening to 89°/89°/151° still leaves a box at `.322`. These boxes are failures of sufficient interval tests, not placements.

**Replay.** From repository root with `PYTHONPATH=Borsuk/agents/x3sel4:Borsuk/agents/x3sel6`, run `python -B -O Borsuk/agents/x3meas3/controls.py` and `python -B -O Borsuk/agents/x3meas3/cube_cut.py`. Each `--mutate` and `controls.py --mutate-capacity` must reject. `cube_cut.py --lower angle-floor` and `cube_cut.py --lower angle-floor --tighten` replay unresolved branches. `grid_pilot.py` requires NumPy and SciPy and is numerical only.
