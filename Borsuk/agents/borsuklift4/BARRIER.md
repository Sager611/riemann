# One 58-point set defeats the ten lifted frames, even at unit distance

**Theorem for review.** In ℝ⁴ there exists a diameter-one set of 58 rational points, with four strictly balancing contacts on its minimum ball and squared radius
$$r=(56280636101/10^{11})^2,\qquad .31675<r<.363,$$
for which none of the following five-cell winner diagrams works, even after arbitrary additive offsets and tie-breaking. In coordinates $(a,b)\in\mathbb R^3\times\mathbb R$, write $p_i$ for the four horizontal contacts and $e$ for the unit height direction. Use normal vector v to mean score $v\cdot x+w_v$.

1. Four contact normals and $q+\sigma(3/5)e$, with $q=0$ or any one of the four contacts and $\sigma=\pm1$.
2. Any three of the four contact normals and the two axial normals $\pm(3/5)e$.

The point set is **one common obstruction**, with all cross-distances checked. It is not a counterexample to Borsuk's conjecture. The cell test fails also on every superset, with the original contact frame. At least one completion exists with precisely the same enclosing ball: adjoin the concentric ball of radius $1-\sqrt r$, then take a maximal diameter-one extension as in [the completion lemma](../borsukcomplete45/GENERATOR.md).

## Proof

Use the entry **compact-1** of [tests.json](tests.json). Its four contacts are on the sphere and lie in the horizontal hyperplane, affinely independent. Strictly positive coefficients sum to one and balance the four contacts at zero. Every other point lies strictly inside. Averaging the squared distances to a putative centre z with those coefficients gives $r+\|z\|^2$, proving minimality. The 54 other points form 27 designated pairs at distance exactly 1. Every pair of points in the entire set has distance ≤1. See the rational checks below.

For each list of normals the following table gives, in normal order, five of the 27 pairs (zero-based). The certificate supplies offsets putting both endpoints of pair i strictly into cell i. A baseline can depend on the frame; no baseline must be shared between rows. The minimum pairwise strict score gap across all rows is >$10^{-8}$.

| Frame | Pair indices |
|---|---|
| 0 + | 0 1 2 5 3 |
| 0 − | 14 1 4 5 6 |
| p₀ + | 7 8 11 9 25 |
| p₀ − | 10 1 11 12 13 |
| p₁ + | 14 1 15 16 17 |
| p₁ − | 18 1 19 5 6 |
| p₂ + | 20 8 24 21 22 |
| p₂ − | 14 23 2 18 24 |
| p₃ + | 7 8 11 9 25 |
| p₃ − | 0 8 15 12 26 |
| Drop p₀ | 1 2 5 3 6 |
| Drop p₁ | 0 2 9 3 6 |
| Drop p₂ | 0 1 12 3 6 |
| Drop p₃ | 0 1 2 3 6 |

For any different offsets in that frame choose a cell whose offset increased the most. Its two designated endpoints remain strict winners against every competing score. Thus that cell has diameter at least one. This argument also applies if all offsets decrease, or several share the maximal change. This proves the theorem, with no numerical optimization premise.

## Exact data

Each entry is [radius numerator, contact records, pair records, frame codes, pair indices, offset rows]. Let $D=10^{11}$. A direction record has a list of integers divided by D to form t, then an insertion index and sign. Insert $\pm(1-\|t\|^2)/(1+\|t\|^2)$ into $2t/(1+\|t\|^2)$ at that zero-based index. This has norm 1 exactly. Contact records encode three-dimensional directions multiplied by the radius, followed by height zero. Nine-integer pair records encode the midpoint (first four integers divided by D) and a four-dimensional unit difference; add and subtract half this difference. In other entries eight integers encode the endpoints directly on the same grid. Offsets are signed integers in units of $1/D$. The code [j,σ] with j=0,…,4 gives q=0 or q=$p_{j-1}$. A code [−j,0] drops $p_{j-1}$, retaining the remaining contacts in order followed by the positive and negative height normals.

[exact.py](exact.py) uses rational elimination, direct norms and strict scores. [cycles.py](cycles.py) reconstructs the coordinates separately, checks balancing via determinant signs, checks all cross-distances by polarization, ignores supplied offsets, and checks all 84 simple directed cycles per frame. Thus the main example has 1,176 independently positive cycle sums. See [CYCLES.md](CYCLES.md) for what the cycle test proves. The source of a numerical warm start is **not** a claim of symmetry of the final sites.
