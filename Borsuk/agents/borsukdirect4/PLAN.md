# Candidate band certificate: quadrature × planar reflection

## What the attacks say

E5 survives the finite [rule comparisons](TABLE.md). A single phase or even four equally spaced phases **in one fixed reflection frame** cannot replace the continuous search: [multi.tsv](multi.tsv) contains an exact list blocking them. Use the four quadrature phases **twice**, with and without reflecting the second planar coordinate. No transverse reflection is required for a sufficient certificate. Failure at all eight choices is a necessary condition for failure of E5.

The [finite system](PROOF.md#e5-exact-finite-inequality) has **355 real parameters** for this obstruction: 80 four-dimensional sites, 8 sets of four offsets, r and two triangle angles. Quadrature makes the normal coordinates rational. Eliminate offsets for 323 parameters and 11,584 cycle inequalities; or keep them for 320 linear score comparisons. There are also 80 radius tests, 240 contact tests, 3160 pairwise diameter comparisons and 40 designated lower bounds. No distinctness assumptions or general-position restrictions. For certified exclusion relax the strict lower bounds to non-strict.

The numerical search targets simultaneous blocking, not the T of an observed colouring. Define d* as the supremum of the smallest designated length over feasible closed-cell assignments with no lower cutoff. **All measured values below are lower estimates of d*, not upper bounds.** A positive gap between .9999 and an attained value is not a proof margin.

|r|triangle|Smallest loss in 6 starts|Largest achieved min length|
|---|---|---:|---:|
|.322|equilateral|.001695|.982209|
|.322|extreme|.001187|.982344|
|.3277|equilateral|.001967|.982344|
|.3277|extreme|.000871|.982344|
|.331|equilateral|.001492|.982344|
|.331|extreme|.001277|.982344|
|1/3|both coincide|.001290|.982344|

[band.py](band.py) and [penalty.py](penalty.py) target squared length .99993 with score gap .00001. Loss is a sum of squared residuals in mixed units. [margin.py](margin.py) continues at squared targets .985 and .965, projects onto the score halfspaces, contracts globally including the offsets to fit the ball and all unit balls, and checks the result numerically. See [band.tsv](band.tsv) and [margin.tsv](margin.tsv); code, extreme bit, start, then loss and minimum slack or three attained lengths. The repeated .982344 values are near √.965, a **search artefact**. The .01756 apparent headroom cannot be used as discretisation tolerance. Failure could be much closer or above the target.

Other controls: [one](block.tsv), [two](double.tsv), [five samples on an interval](length.tsv), [transverse ring symmetry](rings.tsv), [eight-phase alternatives](eight.tsv). The raw outputs are numerical; exact examples depend only on [cert.py](cert.py) and its two inputs. The apparent four-phase gap from three local starts disappeared at the fourth independent penalty start; hence a large direct grid run is premature.

## Certificate plan and scale

1. **First falsification.** Reoptimise the 8-list problem with variable r, triangle and no forced strict score gap: equal winning scores are allowed in a blocker. Warm-start with the verified four-list witness extended to its planar reflection. Use a bisection on the common lower length with inequality rather than equality penalties and vary the slot matching. A verified eight-frame obstruction would end this sufficient test only.
2. **Relaxations before subdivision.** Use the three contact boxes of the span proof, a common squared-radius interval and all cross constraints; subdivide r and the two half-angle tangents only if necessary. Bound offsets by ±1 relative to row 4, using both directions of every comparison and the unit-ball bound. For each phase/row work with a pair midpoint u and half-vector h. Keep both norms |u±h|²≤r, the linear score tests, and the convex upper-distance constraints. The one reversed inequality is 4|h|²≥.9999². Split the direction of h into projective cones, or branch on the sign of the coordinate with the largest secant error in that inequality. Keep all endpoints unordered. Prove a box empty by exact interval bounds or rational dual certificates of infeasibility of the resulting outer linear relaxations. Use the two-point midvector inequalities from PROOF.md and short phase cycles for early pruning.
3. **Pilot decision.** Try the coarsest 8 signed axis cones of the 4D half-vector (4 up to sign), and run consistency propagation over the 40 row domains, not a Cartesian product. Record survivors and certified prunes at the next two depths. A single residual feasible box does not establish a counterexample. Stop and seek stronger inequalities if the projected live frontier grows by ≥2 per level without tightening the reversed length gap, or if a representative local solve returns a near-threshold witness.
4. **Scale.** A raw product is already 4⁴⁰≈1.21·10²⁴ assignments before finer cone cuts, triangle or midpoint refinement. At even 10⁶ tests/s this is about 38 billion years. The actual four-row integer exclusion took 635,531 visits at k=.3; all six [arc tests](box.tsv) together used about 10.4 CPU seconds with overflow checks. These are much cheaper than the 355-variable subproblem. A bounded pilot of 10⁵–10⁶ nodes at an assumed 1–10 ms per relaxation would take roughly 100–10,000 CPU seconds, plus proof replay. No credible full-run estimate follows until those pruning rates are measured. **Do not launch a full grid on the present evidence.**
