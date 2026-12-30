# Four-contact cap and five-contact power map

The [admitted archives](../borsukcomplete45/MAP.md) contain 96 four-contact and 93 five-contact training clouds, 8,192 or 16,384 points each. [TABLE.tsv](TABLE.tsv) has every case. Diameters are for **finite inward lattice samples**, not continuum optima. The listed bounds are attained upper bounds with conservative score strips, not proofs of optimality. The exact failures are on separate compatible point sets that can be retained in completions.

| Rule | Real parameters | Worst attained T | Exact attack or control |
|---|---:|---:|---|
| Nearest horizontal contact + one height cut | 1 | .9859948 | [7 points](seven.json) |
| Nearest + height cut per owner | 4 | .9784388 | Same 7 points |
| Shift nearest centre + one cut | 4 | .9670061 | [40 points](all.json), both signs |
| Four contact scores + axial fifth, slope ±.6 | 4 | .9458989 | Same 40 points |
| As above, arbitrary axial slope | 5 | .9458989 | Same 40 points for **every** slope |
| Axial or any ±half-contact lift, either height sign | 4 | ≤.9458989 | [40 points, 18 frames](eighteen.json) |
| Axial or negative full lift, either sign | 4 | ≤.9458989 | [40 points, 10 frames](full-1.json) |
| **Axial or positive full lift**, either sign | **4** | **≤.9458989** | **Survived 426 exact inputs at .95** |
| Five nearest contacts | 0 | .9999982 | [Prior 15-point failure](../open5/kkm/certx_pow_adv0355.json) |
| Five contact powers, adaptive offsets | 4 | .9999981 | Same prior failure at T=1, replayed |

All four lifted rows may use the same zero-tilt assignments on the large samples. Only the exact small configurations distinguish these rules. In particular the unshifted axial direction ±.6 clears the sample target yet is impossible uniformly. A horizontal origin shift realizes every offset difference among the four horizontal contacts by affine independence.

## Exact attacks

- [BARRIER.md](BARRIER.md) proves the negative claims, including the single all-slope counterexample at r≈.333778. [SYSTEM.md](SYSTEM.md) gives the best surviving rule and its universal finite system.
- [bank.json](bank.json): 21 rational configurations, 7–40 points. Includes seven sphere tests (six 31-point rings on common unit spheres and one 32-point single-sphere patch, plus four contacts) and rational blocker configurations. [rings.py](rings.py) gives the ring parametrization and checks each distance. The 21 are *not* independent trials. [choices.json](choices.json) records further working single-frame assignments, not a proof of absence where no assignment was found.
- [stencil.json](stencil.json): all 405 maximal compatible subsets of [the 28-point half-turn stencil](../borsukball4/BARRIER.md) at r=1/3, q=u=.258, with the four contacts appended. Each has 10–18 points. The full stencil has distances >1 and is not an admissible attack. [stencil.py](stencil.py) uses the maximal-clique recursion in the compatibility graph and exact signs of $a+b/\sqrt3$. All tested closed cells have diameter ≤.95. Passing these subsets also covers all their subconfigurations. These 405 overlap extensively.
- [Rotations](ROTATIONS.md): the fewest successes among 1,024 random centred frames at .9999 were 850 (four contacts) and 700 (five). A finite-cloud statistic only.

## Numerical work and checks

[cap.cpp](cap.cpp) finds axial or owner-threshold proposals. For a fixed sign, offset vector and owners, a conflict in the same owner forces at least its lower signed-height endpoint into the low cap; the maximum of these necessary minima is the smallest admissible cutoff. Check the remaining cap pairs. Independent cutoffs use one such maximum per owner. The fit is heuristic in offsets; ties and every distance are rechecked by [assess.py](assess.py), [report.py](report.py) and [within.cpp](within.cpp). [tilt.py](tilt.py) tightens the axial pass. On this data it always stopped at the first successful slope +.6. For five contacts the same score optimization uses no additional colour.

Coordinates are integer multiples of $10^{-7}$. Contact normals rounded to $10^{-8}$ differ in Euclidean norm from the displayed basis by at most $10^{-8}$; [the original Gram verification](../borsukcomplete45/GENERATOR.md) adds less than $2\cdot10^{-9}$. The pair of contact score errors is therefore at most $2(1.2\cdot10^{-8})(.61)<10^{-7}$, covered by the $10^8$ score strip in units $10^{-15}$. Every potentially winning owner is included. Threshold comparisons use exact lattice heights. The finite scoring ledger contains signed integer offsets and heights. Squared distances in the table are converted to outward upper lengths by integer square roots, printed in $10^{-7}$ units in the TSV. Input bounds precede multiplication (four squared differences ≤$16\cdot10^{14}$, scores ≤$5\cdot10^{15}$); all fit signed 64 bits. Python exact attacks use arbitrary precision.
