# Which rotations can be bad together?

**No saving on the prescribed bisector circle.** From r=0.307123 through .363 a finite four-contact example blocks it completely. From r=1/3 even the *whole associated torus* admits a constant label satisfying every pair test. [Candidate proofs A–B](REVIEW_REQUEST.md), pending review. Neither statement concerns all of SO(4). The subgroup in the small-radius proof depends on the label; using just one of these subgroups for the union loses that advantage.

Here r is squared circumradius or, for the contact-free relaxation, squared containing radius. A fan is bad when two points at least T apart belong to one closed cone. Except for A–B and their elementary derivations, **all results below are numerical**, not certificates.

## Maximum compatible mass

Use counting or Haar measure normalized to 1. Select at most one label per rotation; connect two choices if they cannot be witnessed by two chords with all four cross distances ≤1. A feasible selection is an independent set. The mass cannot exceed 1, so a full selection is tight without optimizing anything further. Compatibility of pairs is necessary, not sufficient, for a common set. Entries 1 in the finite tests are explicit numerical full selections; “?” means no conclusion, not a smaller bound.

| r | Bisector circle (continuous) | Five cyclic samples | Binary T,O | Binary I | 12² / 24² torus grids | Continuous torus |
|---|---:|---:|---:|---:|---:|---:|
| .30922 | 1 | 1 | 1 | ? | 1 / ? | ? |
| .314 | 1 | 1 | 1 | 1 | 1 / 1 | ? |
| .32 | 1 | 1 | 1 | 1 | 1 / 1 | ? |
| 1/3, .345, .363 | 1 | 1 | 1 | 1 | 1 / 1 | 1 |

Use monotonicity of the **containing-ball** test for larger r. [pack.py](pack.py) uses 120 equally spaced phases with speeds (1,0),(0,1),(1,1),(1,2),(2,3) on the bisector plane and its orthogonal complement. T,O,I act by left quaternion multiplication (24,48,120 elements). [transversal.py](transversal.py) uses a richer witness menu and bounded Boolean search when greedy selection fails. Every selected pair is rechecked against the witness matrix, with squared-distance tolerance 10⁻¹⁰. A failed search is inconclusive, since the finite witness menu is incomplete. At .32 a four-strip rule (labels 5,7,13,9 in successive quadrants of the second angle) works on the 24-grid but [fails the menu test](strips.py) at relative angles (0°,4°); the grid is not a continuous bound.

## Phase differences

For the bisector rotation of 01|23, [grid.tsv](grid.tsv) gives every ordered pair of the fifteen labels and every integer degree. Columns: r, first index, second index, run lengths from angle 0° to 359°. A dot means explicit compatible chords, X a separating inequality, ? unresolved. Index order:

    01|23 01|24 01|34 02|13 02|14 02|34 03|12 03|14 03|24 04|12 04|13 04|23 12|34 13|24 14|23

A balanced label means the two largest cone coefficients of one endpoint are in the first pair and those of the other endpoint in the second, allowing ties and exchange. [Xiang](https://zenodo.org/records/25246007) gives this cover through .30922. Above that **do not assume completeness**: [vertex–facet capture](../chords4/LAYER.md) already occurs at (4−√6)/5. Full assignments using just balanced labels still obstruct the pair method. We only give the exclusion side through .30922; higher rows use positive witnesses only.

| r | X, all 81,000 | ?, all | X, different labels only | ?, different labels only |
|---|---:|---:|---:|---:|
| .300 | 34063 | 0 | 31036 | 0 |
| .305 | 7431 | 2324 | 6740 | 1984 |
| .30922 | 3483 | 2530 | 3116 | 2104 |
| .314 | — | 3055 | — | 2596 |
| .320 | — | 2421 | — | 2068 |
| 1/3 | — | 1260 | — | 1144 |
| .345 | — | 934 | — | 896 |
| .363 | — | 386 | — | 384 |

**Compatible witnesses.** [phases.py](phases.py) takes the two unit face bisectors w,v (dot −2/3) and unit contrasts s,t. Use endpoints √r(aw±√(1−a²)s), √r(bv±√(1−b²)t) with ab=3(1/(2r)−1)/2, a,b>√(3/8). Include rigid chords at .3 and unequal radii on the bisectors. Minimize the maximum of the four squared cross distances over both menus. At .3 only the rigid chords are possible.

**Exclusions.** Project the facing endpoints on the unit vector n along the rigid bisector difference. For each endpoint use Xiang's coordinates (C,Z,P₁,P₂), projection cosine ν, length t. With M=1/(2r)−1 one has tC≥3√r M/2=:A: use C≥3ν/2 and monotonicity of ν(√(1−r+rν²)−√r ν). In a bin s∈[l,u]⊂[0,.1] write D=√(r/(9−30u+30u²)). Then 0≤tZ≤√5 u D, |P₂|≤√3 Z, and

    |tP₁| ≤ min(√(r−A²), D √L(l)/M),
    L(s)=4−20s+40s²−M²(9−30s+45s²).

This follows from Xiang's bound on the leading imbalance and L decreasing here; skip negative L(l). Minimize projections over these boxes (40 bins), using n for one endpoint and −n for the other. Sum >1 excludes the label pair. Example: the 3,116 different-label exclusions at .30922 are genuine additional constraints numerically, not a restatement of the same-label bound.

**Exact set description, not a fast evaluator.** For any r≤.4 and any two labels, allow a quadruple of endpoints with nonnegative cone coefficients on the mesh δ=2⁻ʰ in [0,2], preserving the two leading-index inequalities. Retain norms ≤√r+4δ and both chord lengths in 1±8δ. For each quadruple intersect the four angular tests for cross distances ≤1+8δ (each squared distance is A+B cos θ+C sin θ); union over quadruples to obtain Fₕ. Then the impossible angles equal the union over h of the complements of Fₕ. Indeed the four-ray Gram matrix has least eigenvalue 1/4, so coefficients are ≤2; rounding down preserves weak order and moves each endpoint by ≤4δ. Conversely a convergent subsequence of feasible quadruples as h grows gives actual witnesses. Overlapping leading pairs can be included by the same definition. The integer-degree table is a screen, not an evaluation of this infinite union.

## Actual bad fractions

[Growth](grow.py) starts with 3–5 centred contacts, adds compatible points on the sphere one unit from subsets of contacts, then fills radially to first contact or the ball. We check all pair distances and score 1,536-point clouds on a common 4,096-frame panel, then evaluate the best T≈1 cloud per row on a separate 8,192-frame panel. No maximizer claim. QR with sign correction samples Haar orthogonal frames; an odd permutation of the simplex preserves the partition and reverses orientation.

| r | Seed | Train bad, T=1−10⁻¹⁰ | Fresh bad, same T | Fresh bad, T=.9999 |
|---|---|---:|---:|---:|
| .32 | regular 5 | 211 | 461 | 467 |
| 1/3 | regular 5 | 944 | 1962 | 2104 |
| .345 | regular 4 | 1653 | 3344 | 3374 |
| .363 | opposite pairs | 2396 | 4716 | 4773 |

Largest training figure at .9999: **2425/4096 = 59.2%**. The .363 seed is ±e₁/2+a e₃, ±e₂/2−a e₃, a=√(.363−.25). The best fresh T≈1 fraction is **4716/8192 = 57.6%**. No all-bad Haar example found.

[Small samples](attack.py), 2,048 frames: the 40-point all-slope example gives 51/52 bad at the two thresholds, respectively. Maxima across 21 such blockers: 95/96. Across the 78 fifteen-point systems and three 25-point systems the maxima are 167/601 and 18/513, including radii outside the target grid. “20 witnesses” in the equivariant family counts certificates, not points. The 20 noncontact points in each 25-point system alone give at most 18/2048 at the inherited centre. Eight 16,384-point arc samples give at most 178/2048 at .9999.

**Revolution and transfer.** Revolve the Reuleaux triangle about a vertex axis. Diameters reduce to meridian diameters (opposite azimuths maximize distance), hence vertex-to-arc pairs. Any cone capturing one also captures a vertex pair: on the shorter great-circle arc starting at the vertex the other endpoint has angle ≥120°, and the 120° direction is another vertex. Antipodes cannot fit. Thus only pole–rim and opposite rim pairs matter. For unit pole a in sum-zero coordinates, the first test projects −a onto the cone containing a and checks length ≥1/2. For the second, i minimizes aᵢ and one needs a unit vector z in the sum-zero space with z·a=0 and √3|zⱼ−zᵢ|≤aⱼ−aᵢ. Maximize squared norm at box-section vertices. In 65,536 draws the union counts are **21,295 / 32,229 / 40,936** for n=4/5/6. The same torus obstruction starts at (2−1/√2)/4 in n=5 and 5/16 in n=6; this is a limit of the relaxation, not a higher-dimensional partition.

## Replay

From this directory with NumPy and SciPy, using a local SAT executable only for the final command:

    python -B check.py
    python -B attack.py small 2048
    python -B attack.py rev 65536
    python -B grow.py
    python -B phases.py 360 .30 .305 .30922 .314 .32 .3333333333333333 .345 .363
    python -B pack.py pack 120 .30922 .314 .32 .3333333333333333 .345 .363
    python -B pack.py strips 24 .32
    python -B strips.py .32 180
    python -B transversal.py kissat .314 .30922

Optional extra arguments to the small test: a blocker module directory exposing rings.inputs(), then an arc data directory with compressed integer coordinates. The other small tests use the in-tree open5/open5b certificates. Counts are numerical and depend on the QR convention. [check.py](check.py) uses exact fractions for the narrow decimal inequalities in A, not for the random experiments.