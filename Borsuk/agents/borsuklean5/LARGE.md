# Large squared radius: proof map

**Quantifiers.** [Four](Four.lean): bounded X with diameter one, four arbitrary closed-convex-hull points with **their own** minimum squared radius ≥ 36384/100000. [Finish](Finish.lean): compact X with diameter one and five supporting contacts at minimum squared radius ≥ 3659/10000. Both give diameter ≤ 99999/100000 for each of five classes intersected with X. [Route6](../lean6/Route6.lean) translates the rules for actual contact representations into an equivalence; its Open4 and Open5 clauses retain the exclusions on smaller representations. The only API refreshes for that file are isolated in [route.py](route.py). No claim for all of Borsuk4.

## Coordinates

Let S denote squared anchor radius, D the 4×4 matrix with zero diagonal and off-diagonal 1−dist², P centring, e₀=(1,1,1,1)/4, M=PDP, v=PDe₀. All matrices here act on ℝ⁴ including the constant-vector line.

- [Budget](Budget.lean) proves the two-weight variance inequality by a sum of squares. First use it with s=1 and positive weights to force the total upper-triangle deficit below one. Then use s equal to the true deficit total to prove s ≤ 16d/(1−8d) for d ≥ 3/8−S. The second application allows signed centre weights.
- [Operators](Operators.lean) bounds the operator norm by the largest row sum n using squared differences; the vector v has norm ≤ n/4 by centring a vector in [0,n/4]⁴.
- [Gram](Gram.lean) extends √2 times the centred anchor map to the missing dimension by sending the constant unit vector to the oriented normal. Its Gram operator is I+M. Normalising by the positive inverse square root yields an actual linear isometry. [Shift](Shift.lean) computes the transformed centroid: the shift is (I+M)⁻¹ᐟ²v. Its squared norm determines the exact scalar variance 3/8−S. [Permute](Permute.lean) transports the spectral decomposition under every reordering; the rotation does not depend on which permutation sorts the test point.

## Integer coefficient tests

- [Sym](Sym.lean), [Words](Words.lean) and [Mean](Mean.lean) verify a finite expectation identity. Take six independent draws among the six edges and zero. Keys are sorted lists; equal-key packets are added, never assumed equal. Projection between adjacent noncommuting factors uses 4P. No correctness property of sorting, sample counts, or merging distinct keys is needed beyond preservation of weighted sums.
- [Scores](Scores.lean), [Coefficients](Coefficients.lean): each rational estimate is checked by clearing denominators and proving a linear inequality on every packet. [Products](Products.lean) and [Reduction](Reduction.lean) identify the expectation with the two degree-6 and degree-5 spectral polynomials minus the penalised variance term. [Scalar](Scalar.lean) uses factored remainders with nonnegative coefficients in 1/(√(1+x)+1), not an appeal to convergence. [Expansion](Expansion.lean) lifts them by an orthonormal eigenbasis.
- [Envelope](Envelope.lean) checks rational floors and parameter bounds. In particular square-root candidate generation is untrusted: the lower and upper squares are always tested. [Decode](Decode.lean), [Horizontal](Horizontal.lean) transfer the estimates to the three gap coefficients. The fourth gap coefficient for each suffix is zero. [Model](Model.lean), [Rule](Rule.lean) use actual suffix averages of point-to-anchor distance inequalities to produce the quadratic forms.
- [LocalMap](LocalMap.lean) and [geometry checker](GEOMETRY.md) give the five classes. Only the closed arithmetic tests use native_decide.

## Four anchors

[Anchor](Anchor.lean) orients the normal so no point lies below −1/2. If a point violates that condition, reversing the axis works by the diameter bound. The weighted average of squared distances to the anchors is ‖x‖²+S. The three resulting inequalities and the anchor row suffice. [Four](Four.lean) applies the existing minimum-ball contact theorem to the four-point set. Its representation needs at least four points by Jung, hence exactly four by injectivity. Closed convex hull preserves diameter, so none of the four witnesses has to belong to X.

## Five contacts

Write R for squared radius and μ for the least weight. Choose the fifth contact accordingly. The plane of the other four has signed height −h; orient the normal to give the fifth height H ≥ 0. [Face](Face.lean) gives μ(H+h)=h and represents every horizontal vector by prescribed-sum coefficients. Thus H≥4h and S=R−h².

- [Light](Light.lean), [Signed](Signed.lean) first bound total deficit <1 using the actual first four weights. If S≥0.36384 the signed centre weights of that face are positive: at the largest absolute weight compare the row equations with row sums <1/2. Apply the anchor rule after translation.
- [DiagonalLoss](DiagonalLoss.lean) proves the lifted diagonal inequality without inverse matrices. For the fifth deficit vector u and ρ=(1−2R)/μ−1, each first-block row dᵢ satisfies dᵢ+uᵢ ≤ ρ. When ρ≤1, bound wᵀDw ≥ −Σdᵢwᵢ²; then uᵢ≤ρ(1−dᵢ) and Σuᵢ≤ρ give the lifted squared-distance bound 1−ρ². The coefficients w are chosen to cancel the horizontal residual and optimise the sum. When ρ>1 the claimed weight bound follows directly.
- [BoxCase](BoxCase.lean), [Rise](Rise.lean) control μ,H, the horizontal residual Y and the row cap. [Cash](Cash.lean) estimates the third coefficient via the sum of fifth deficits. [Cap](Cap.lean) absorbs its dependence on H by a sign split. [Axis](Axis.lean) transports this bound through the permutation appropriate to the test point. [Vertical](Vertical.lean), [Shifted](Shifted.lean) translate both cap inequalities to the coordinate τ=t+h. The error budget is 0.76 times the h-width for squared radius ≤0.367, 0.79 otherwise.
- [Grid](Grid.lean) tests rectangular coverage. Every interval pair is excluded by S≥0.36384, excluded by 16h²>R, or contained in a certified row. The original 51 rows include one anchor row. Another 149 use the interval boxes and separators of [Xiang](https://zenodo.org/records/25246007), transformed to τ at the midpoint and adjusted once by 10⁻⁴. Rebuild the inequalities, cuts and vertices; no assumed external range. Above 0.3884 use S≥15R/16.
