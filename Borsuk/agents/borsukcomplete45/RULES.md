# Rule comparison: 189 fitted geometries and untouched continuations

**Recommendation:** use the nearest of five sites *adapted to the actual body*. Fit four-dimensional affine scores under pairwise diameter pressure, intersect their equalities to get a common apex, then use the [ordinary Voronoi construction](PROOF.md#2-ordinary-voronoi-representation). This rule has the lowest maximum below. After nine local adjustments it also gives a **proved .9499** on each of the 189 continuum outer bodies, separately checked including ties. The continuum theorem is not inferred from the table.

| Rule | Worst fit | Worst extended + true sites | Worst fit sample |
|---|---:|---:|---|
| Prescribed contacts, plus one if needed | .9999982 | — | 3-13-37-0-8192 |
| Five samples nearest free-cell means | .9745278 | — | 3-7-5667-0-8192 |
| Farthest-first (best of six) | .9954350 | — | 5-12-37-0-8192 |
| Five optimized sample sites | .9328633 | .9329817 | 0-13-37-0-8192 |
| Initial affine fit | .9564153 | — | 3-7-5667-0-8192 |
| Fitted affine, five ordinary interior sites | .9211871 | .9257325 | 2-4-313-2-16384 |
| Regular-simplex fan, moved | .9269860 | .9419780 | 3-7-5353-3-16384 |
| Regular-simplex fan, centred | .9481023 | .9481065 | 3-7-5353-3-8192 |

Baseline Voronoi seeds use the inward lattice copies, not exact site coordinates. The other four final rules add 2,048 new rays per sample with **no refitting**. The first 8,192 or 16,384 points are checked identical; directions are continued in their original modes, not assumed independent. The extended column also charges for actual unrounded contacts and ambiguous labels. All numbers rounded upwards. File name = radius index, shape index, seed, mode, point count. See [MAP.md](MAP.md). The optimized sample-site and optimized interior-site rules are different; neither is restricted to contacts. All diameters here concern finite point clouds only.

## Fitting

1. [rules.py](rules.py) fits a multinomial linear classifier to the free colouring, with an intercept and quadratic regularizer. Its initial scores are a baseline, not a geometric approximation assumption. [fit.py](fit.py) and [pressure.cpp](pressure.cpp) use the labelled far pairs, not just classification error. For near ties retain each possible label c. For every far pair add a penalty proportional to its excess squared distance times the square of the smaller score slack plus a buffer (positive part). The gradient pushes the less secure endpoint across a boundary. Use annealed gradient steps; retain the best feasible colouring. [refine.py](refine.py) and [retune.py](retune.py) tighten, or retain the prior solution, while checking exact realized diameter after rounding.
2. For a regular fan centre the five normal rows and orthogonally project the four columns by polar decomposition at every iteration; hold offsets at zero for the six-parameter restriction. The translated regular fan has six rotational and four translational parameters. Its fitted apex norms are <.195. The unrestricted affine norm bound is .340. All are strictly inside the guaranteed inner ball.
3. For sample sites compare contacts, prototypes nearest free-cell means, six farthest-insertion starts and sites nearest the translated regular fan rays at six lengths; [sites.py](sites.py) attempts three rounds of single-site replacements aligned with the fan. [benchmark.py](benchmark.py) and [holdout.py](holdout.py) separate fitted and continued measurements. Exploratory [ordered intersections of balls](balls.cpp) needed more than 40 support points on two difficult samples; this was not the selected simple rule.
4. [outer.py](outer.py) and [repair.py](repair.py) then test the affine scores on the entire witness lens, using tangent cuts at currently worst vertices and a linearized fit to move scoring planes if needed. They do **not** use the fresh extension. [pack.py](pack.py) discards all unused lattice witnesses. Only the exact outer proof, not successful optimization, implies the continuum conclusion.

## Why the fitted regular fan is exactly regular

The stored integer matrix has normals Y and intercepts b in units of $1/L$, $L=10^8$. Let $P=I-\mathbf1\mathbf1^T/5$, $H=Y^TPY$ and $E=\|5H-5L^2I\|_\infty$ (absolute row-sum norm). Since $E<5L^2$, H is positive definite. The matrix $Q=PYH^{-1/2}$ satisfies $Q^TQ=I$ and $QQ^T=P$, so its five rows form a regular simplex. Subtracting a common row does not affect winners. Spectral calculus yields
$$
 \|PY-LQ\|_2 \le E/(5L),
$$
by $|\sqrt\lambda-L|=|\lambda-L^2|/(\sqrt\lambda+L)$. At lattice scale $M=10^7$ the score difference of two rows moves by ≤$4ME/(5L)$ since every input has norm ≤2M. [rigid.py](rigid.py) checks strict separation on the training set by integer arithmetic. [audit_rules.py](audit_rules.py) independently evaluates H by pairwise row differences and considers all labels within the error on extensions. The apex is $-Q^Tb/L$, with squared norm $b^TPb/L^2$, checked rationally. For a free affine classifier solve the exact four score-difference equations instead.

[diam.cpp](diam.cpp) checks lattice labels. [audit_rules.py](audit_rules.py) includes every assignment allowed by near ties and by replacing the first contacts with the exact ones. In lattice units the verified basis error and displacement are <21 per point. Site score differences move by <120M (two site distances compared as differences of squares); affine score differences move by <110L because each normal norm is at most 2L. Polar correction costs the separately tested strip. For the true contacts each score difference changes by ≤84L from moving the input (21 times the upper bound 4L for a row difference norm) plus ≤26L from the tested polar correction, so 110L covers both. The distance itself is enlarged by 42 lattice units. Components and labels are checked before multiplication; sums in the L-scaled Gram are bounded by $5L^2$, scores by $5ML$, and all subsequent large products use arbitrary-precision integers. Independent recipe and validation steps are in [REPLAY.md](REPLAY.md).
