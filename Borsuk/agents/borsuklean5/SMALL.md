# Small squared radius: proof map

**Target.** Compact K in ℝ⁴, diameter ≤1, contained in a closed ball of radius R with R²≤30922/100000. No minimum-ball assumption. The conclusion is five sets covering K, each intersecting K in a set of diameter strictly less than 1. No explicit uniform margin. Translate to the origin and use the orientation group of linear isometries, including reflections. The reduction in OpenRanges.lean retains the exclusions on smaller contact representations, replacing 3/10 ≤ r with 30922/100000 < r.

## Diameter pairs

1. [Simplex](Simplex.lean): five unit vectors with off-diagonal inner products −1/4. The cone omitted at j is where the jth support value is smallest. Its four generators form a basis; the coefficients of a nonzero member are nonnegative, so normalise them to a weight p. For the unnormalised combination A(p), 4‖A(p)‖² = 5Σpᵢ²−1.
2. [Pressure](Pressure.lean), [Shape](Shape.lean): a diameter pair gives −⟨A(p),A(q)⟩ ≥ (9539/15461)‖A(p)‖‖A(q)‖. To bound this expression from above it suffices to find r with ⟨vᵢ,A(p)+A(r)⟩ ≥ 0 for each generator; nonnegativity of q and Cauchy–Schwarz do the rest. No nearest-point existence theorem. A sorted p must have exactly two leading entries above (p₀+p₁)/3. Otherwise explicit comparison vectors contradict the angular bound. The two-active comparison then implies the checker's scalar feasibility inequalities.
3. [OrderPairs](OrderPairs.lean), [Pairs](Pairs.lean): both leading entries are ≥3/10 and ‖A(p)‖²≥1/4. An overlap of leading pairs would force 4⟨A(p),A(q)⟩≥−0.55, impossible. Each cone thus has three unordered labels. Ties inside a leading or trailing pair are harmless. Each labelled event can use either ordering of that pair.
4. [Chart](Chart.lean), [Radial](Radial.lean), [ChartSwap](ChartSwap.lean): the chart is an orthonormal basis adapted to the two leading entries and the other pair. Coordinates of an endpoint are the unit direction from (s,d,f) and its radius. Working scale U=10⁷ for both (hence U² for the product). The projection bound also gives the lower radial constraint. The opposite endpoint's chart is obtained by reversing all four entries; this is exactly the reflection in the first two coordinates and the signed swap in the other two implemented by rotated.

## Phase exclusions and averaging

[Turning](Turning.lean), [Symmetry](Symmetry.lean): for a cross pair with relative phase a, the determining trigonometric coefficients are K=(2 cos a+√5 sin a)/3 and Sn=(√5 cos a−2 sin a)/3. Sn decreases on [0,1.5]. Up to 0.175, K increases and the constraint becomes stricter. From 0.175 through 1.5 the bound using |Sn| and the worst signs on the transverse terms is enough to rule out two occurrences of the same label. [Angles](Angles.lean) certifies integer trigonometric brackets by small-angle errors and 34 rounded doublings.

[Slide](Slide.lean): take three occurrences at phases 0, m, k. If k≥0.13962 and ≤0.175, then 0.112≤m and 0.02762≤k−m are forbidden when the two outer endpoint parameters have the required order. Reverse both orderings and exchange the endpoints when the order differs. The endpoints at m are still a diameter pair. The sign reduction flips both transverse coordinates on all four endpoints together.

[Circle](Circle.lean) replaces circle measure by 24796 equally spaced samples. Gaps of 691 through 5919 steps are forbidden. A start has no predecessor within 690 positions, hence has 5919 empty predecessors. With ≥4 starts these disjoint gaps already give the estimate. Otherwise each run lies in [0,690] from its start. For a run extending to k≥551, the three-occurrence test excludes offsets 442 through k−109, or 109 through k−442, so at most 551 samples remain. Thus at most 1653 per label.

[Averaging](Averaging.lean), [Compact](Compact.lean), [Orbit](Orbit.lean), [Labelling](Labelling.lean): the labelled events are closed by compact projection. Integrate the discrete estimate using left invariance of Haar measure, with each label's own rotations. Since 15·1653=24795, some orientation avoids every label. Compactness of the cone sections turns absence of diameter pairs into strict diameter reduction.

## Integer checks

The proof checks the input from Xiang's [archive](https://zenodo.org/records/25246007), not the Python verifier. [small_tree.py](small_tree.py) translates a tree into string inputs and stack boundaries; false inputs cannot prove a positive conclusion. In particular no claimed PSD pivots are trusted.

- [SmallCode](SmallCode.lean) and [MatrixCode](MatrixCode.lean): closed integer functions. Every directional and radial approximation is one-sided. [SmallI](SmallI.lean) proves validity even if the square-root guess is inexact; [Narrow](Narrow.lean) and [Trim](Trim.lean) preserve all feasible triples; [Ratios](Ratios.lean), [Direction](Direction.lean), [Radius](Radius.lean) establish the enclosures.
- [Block](Block.lean), [BlockSum](BlockSum.lean): upper-bound the residual quadratic on a block around its centre, keeping the exact radial maximum test. [Schur](Schur.lean) compensates rounded quotients by a dimension-sized diagonal shift at each step. [BlockForm](BlockForm.lean), [Residual](Residual.lean), [Unsat](Unsat.lean) identify the homogeneous 17-dimensional form and derive a contradiction. [SmallDist](SmallDist.lean) accounts for all rounded rotation errors.
- [Traverse](Traverse.lean), [BoxLogic](BoxLogic.lean) and [SmallLeaves](SmallLeaves.lean): the decoder rejects no feasible witness without proof. It must carry that witness from the initial stack through every accepted piece. Consecutive stacks match by definitional equality; the final empty stack is impossible.

## Reproduction and falsification

After [replay.sh](replay.sh), run `bash small-replay.sh "$out"` from this folder, with `out` the fresh directory. On one serial run, 175 large and 77 small modules took ~59 min total; peak per-process memory 3134 MB. Timing depends on contention. Axiom counts beyond propext, Classical.choice and Quot.sound: 0 balanced, 103 four anchors, 119 large reduction, 38 small radius, 157 middle reduction. No sorryAx.

[Reject.lean](Reject.lean) is deliberately outside the proof closure. It checks eleven failures: cuts removed, empty forms, missing upper rows, a one-unit change to a trigonometric bracket, a lost stack frame, an invalid split, four false leaf claims and an indefinite matrix. From the repository root, with `out` absolute:

```sh
d=Borsuk/agents/borsuklean5
suffix=so; if [ "$(uname)" = Darwin ]; then suffix=dylib; fi
LEAN_PATH="$out" lake env lean -j 1 -DwarningAsError=true -R "$d" \
  --plugin="$out/libMatrixCode.$suffix" "$d/Reject.lean"
```

All eleven were rejected in the clean build. To regenerate just the tree inputs, save the archive's `certificates/small.tree` as `tree.tmp` in this folder and run `python3 -B -c 'import small_tree; small_tree.parts()'` here (Python ≥3.12). Regeneration is unnecessary for proof checking.
