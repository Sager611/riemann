# Direct attacks: measured ratios, not infima

The following are numerical upper scores for a **finite corpus**, rounded up to five decimal places. No row proves optimality, a counterexample or a bound on a continuous body. Each entry is the maximum of four attained five-colour diameters (one input per fill). A number <.9999 means the rule survived those attacks.

|r|triangle|half-circle|C|E5|
|---|---|---:|---:|---:|
|.322|equilateral|.96980|.91905|.91754|
|.322|extreme|.96964|.91905|.91754|
|.3277|equilateral|.96910|.91985|.91923|
|.3277|extreme|.96939|.91905|.91986|
|.331|equilateral|.96980|.91980|.91497|
|.331|extreme|.96982|.91905|.91523|
|1/3|both coincide|.96951|.91905|.91361|

Reproduce using `bash run.sh` (C++17, Python with NumPy) and compare work/trials to [trials.tsv](trials.tsv). Fields: radius tag–extreme bit–fill number, count, half-circle, C, E5, E5 diagnostic residual at phase 0 (not a certified bound). Duplicate endpoint rows are a control. All 768 sites including all contacts are classified and all within-colour distances directly checked. The search stops at the first missed cutoff, not necessarily a monotone test.

* [corpus.py](corpus.py) starts from the specified contacts and uses greedy radial saturation. Fills 0 and 1 preseed 48-gons on translated parallel rings, including opposite-bearing unit pairs; fill 2 prioritises near-planar directions with common small transverse component; fill 3 uses no extra seeds. Every fill also has biased rays near contacts, the axis and the contact plane. Input compatibility checked in floating point with 10⁻¹⁰ tolerance.
* [direct.cpp](direct.cpp) uses the [cap and path half-circle rule](../borsukhalf4/CLOSED.md) with six orders, nine cap radii, 3° phase steps and shifts of the lower split by 0, ±15°, ±30°. Blocking tests are against the cutoff currently tried. Zero transverse projection assigned first quadrant.
* [C](../borsukcomplete4/RULES.md) uses common transverse height, 12 trials, a 1° grid and a greedy chain of two maximal intervals (width ≤179°) with a suffix test on the default class. A zero width is allowed in the envelope only: split a nonempty surviving arc, or place two tiny adjacent arcs in an empty gap. No nearest-contact change is needed for this repair.
* [E5](../borsukarc4/REDUCED.md) uses the fixed published matrix, 8 angles, two reflection bits and direct offset iteration. A pass requires strictly positive exclusion residual at every colour; the final assignment is checked independently. The [offset alternative](../borsukarc4/STRESS.md) explains the finite feasibility test. A failed iteration alone certifies nothing.

## Regression cases and the overall worst

[extra.py](extra.py) additionally runs all three rules on the exact E5 obstruction inputs and the [four former C breakers](../borsukarc4/corpus.tsv) at the endpoint. As in the original trials, classifications and diameters here are numerical. [extra.tsv](extra.tsv) has the same columns. The eight extra .322 extreme inputs do not increase any maximum. At 1/3 the extra cases raise C to .94972607 on all four C breakers: the old obstruction really does **not** prevent this attack from attaining .9999.

|Worst including regressions|.322|.3277|.331|1/3|
|---|---:|---:|---:|---:|
|Half-circle|.96980|.96939|.96982|.96951|
|C|.91905|.91985|.91980|.94973|
|E5|.91754|.91986|.91523|.91361|

All entries survived. The strongest observed margin is E5, more than .080 below the direct target. Its four-quadrature restriction **in one fixed reflection frame** nevertheless has an [exact counterexample](PROOF.md#lower-witness-and-distinct-list-exclusions).

