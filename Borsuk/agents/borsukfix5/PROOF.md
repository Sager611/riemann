# Contact partitions in dimension five

## Baseline (27 Dec 2026)

Let X be compact in ℝ⁵. Translate the minimum ball centre to 0; diameter 1, squared radius r. Count **support** contacts: a minimal subset of the sphere in X enclosing 0 in its convex hull. Its m points span dimension m−1 and r ≤ (m−1)/(2m) by the variance identity. Thus m=2 forces r=1/4; m=3,4,5,6 have upper endpoints 1/3,3/8,2/5,5/12 respectively.

- Lean ([LNLowSharp](../lean58/src/LNLowSharp.lean), [LNThmB](../lean58/src/LNThmB.lean)): six parts for all r < r₀ = (2−√2)/2, including all m=2; also r=5/12 (necessarily a unit regular 5-simplex among the points; native computation in the proof). The reduction `borsuk5_iff_rowsB_sharp` leaves [r₀,top] for m=3,4,5 and [r₀,top) for m=6, not a proof on those intervals.
- On paper: some unspecified neighbourhood of 5/12 by compactness ([ledger](../../LEDGER.md)); at m=3, r=1/3 the transverse-rotation-invariant case ([R106](../../rounds/R106.md)), **not** arbitrary sets. Restricted list and finite-input lemmas are not contact-row theorems. The general upper bound 12 quoted on the dimension page has a reported improvement to 11 ([sources](LITERATURE.md)); neither gives six.

## Small radius: rotation depending on X (paper proof for review)

**Claim A.** For r ≤ 2933/10000 in dimension five, one orientation of the six regular simplex cones cuts X into parts of diameter ≤ H = .999999. This is **not** a fixed partition of the outer body. The idea of excluding bad rotations by phase separation is from [Xiang in dimension four](https://zenodo.org/records/25246007). All decimal constants in proofs are rationals.

Work in the sum-zero hyperplane of ℝ⁶ with orthogonal projector P. For the cone where coordinate i is maximal, unit directions are −Pp/|Pp|, p ≥ 0, pᵢ=0. Put c=1/√2, R²=.2933. A pair of length ≥ H in one closed cone has unit directions x,y (neither endpoint is zero) with

> −x·y ≥ M = H²/(2R²)−1 > .7047, M²/(1−M²) > .9866.

Indeed its squared distance is separately convex in the two radii in [0,R], with only the corner (R,R) capable of H².

### Projection and labels

Given x, project its negative onto the cone. Equivalently project Pp before normalizing. This projection equals −Pq with qᵢ=0 and qⱼ=(h−pⱼ)₊ for j≠i, where 6h=Σ(p+q). This equation has a unique positive root (the right side starts positive and has slope at most 5). The residual P(p+q) is orthogonal to −Pq and has nonpositive dot with every generator −Peⱼ, j≠i, proving the formula. Thus −x·y ≤ |Pq|/|Pp| for any such y.

Rescale to h=1. Let T be the support of q, S the other indices except i, t=|T|, s=5−t. Then Σ_S p=s+1 (so s≥1), t≥1 by the dot bound. Write A=(s+1)/s, V_S=Σ_S(pⱼ−A)² and B=|Pq|². Orthogonality gives |Pp|²=A+V_S+B (the residual has coordinates −1 at i, pⱼ−1 on S and 0 on T). Hence
B ≥ .9866(A+V_S).
The convex quadratic B=Σq²−(Σq)²/6 on [0,1]ᵗ has maximum at a corner, max_{0≤k≤t} k(6−k)/6. Dividing by A gives, for t=1,2,3,4, respectively 2/3,1,1,3/4. This proves −x·y ≤ c even without the lower bound (when t=0 the bound is immediate); here {s,t}={2,3}.

Set b=mean_T p, V_T=Σ_T(pⱼ−b)². Every qⱼ on T exceeds .9: constraining one coordinate to [0,.9], the same corner check gives maxima ≤1.21 for t=2 and ≤1.41 for t=3. Thus 0≤b<.1. Since |P1_T|²=A,
B/A=(1−b)²+V_T/A ≤ (1−b)²+t(t−1)b²/A ≤ 1−2b+5b².
The right side decreases to b=.1 and at .007 is below .9866, so b<.007. Also V_S/A ≤ .0134/.9866.

Write a=−P1_S/|P1_S|, d=−P1_T/|P1_T|. Then a·d=−c. Within their plane the component of x is
(√2 a + b d)/√N, N=|Pp|²/A≥1.9866.
Its component perpendicular to a **in this plane** has norm ≤ cb/√N < .0036. In the two mutually orthogonal spaces of within-block zero-sum deviations, perpendicular to this plane, its norms are
√(V_S/(AN)) < .083 and √(V_T/(AN)) < .0101.
Consequently x·a > .9964 (positive sign by the formula) and |x−a|<.085.

Repeat for y. Its own primary block must be T: otherwise the normalized primary vectors have dot ≥ −1/2 by counting intersections of two subsets of sizes 2 or 3 of the same five indices. Indeed disjoint pairs give −1/2, triples intersect, and a pair and triple with nonempty intersection give ≥0. The total error < .17 contradicts −x·y ≥ M. Thus the labels are the 6·10=60 choices of i and a 2+3 split, ordering the pair so x has the 2-block. Both endpoint radii exceed .9985R since R²(1+.9985²+1.414214·.9985)<H².

### Exact packing threshold and pilot

For each label independently use the circle subgroup rotating a toward d, through angle 3π/4, fixing their orthogonal complement. For phases separated by θ∈[δ,π/2−δ], δ=π/122, compare the **first** x with the **later** y. Their primary vectors have negative dot c(cos θ+sin θ) ≥ c(cos δ+sin δ) > .7249 (use .0257<δ<.0258 and the quadratic/cubic lower Taylor bounds). The secondary errors in the plane and the two swapped block errors give negative dot at least
.7249·.9964²−2·.0036−.0036²−2·.083·.0101 > .7107.
This beats the exact cross-pair threshold 1/(2R²·.9985²)−1: indeed 2R²·.9985²·1.7107>1. So the two phases cannot both exhibit that bad label, since the cross distance would exceed 1.

For Haar-random frame U, each label event has probability ≤1/61: among the 61 right translates by phases jδ (0≤j≤60), at most one occurs. One may define the event by existence of endpoints at distance ≥H satisfying the closed direction and radius bounds above for that label, using ≥ and ≤ in place of strict bounds. It is compact by projection. Haar invariance and 60/61<1 now give a good frame. The 61 translates are for one label at a time; the exact requirement for this union bound is probability <1/60 per label. Assign ties arbitrarily. This proves the claimed uniform margin without a finite-set limit. The radius is sufficient, not claimed sharp. For bounded nonclosed X apply the result to its closure.

## Region selected from the [map](MAP.md)

Of the new radii sampled, the aligned regular six-contact case has the clearest estimated margin, persisting from .375 to Jung. Here the orthogonal complement of the support is zero-dimensional. Instead of discretizing the 14 shape parameters and all endpoint directions, use the permutation symmetry of an enclosing model in a polar frame. Target: all six-contact shapes for r≥33/80, and a frame test reaching r=.364 on regular shapes. No claim that the region is optimal.

## Six-contact theorem (paper proof for review)

**Claim B.** The **whole** outer body
Ω = B(0,√r) ∩ ⋂ᵢ B(pᵢ,1) (closed balls) for a six-point support admits a fixed partition into six parts of squared diameter ≤ .9995 in either case:

1. d = Σ_{i<j}(1−|pᵢ−pⱼ|²) ≤ 1/6. This includes **every** X with r≥33/80, since r>2/5 forces six support contacts.
2. With P the sum-zero projector as before, put qᵢ=Peᵢ. In some orthonormal identification with the sum-zero hyperplane, there are .93≤a≤1 and 0≤e≤.1 such that
   |√2 pᵢ−a qᵢ|≤e for all i, and .7075−r+.765e ≤ .368a.
   This includes **regular** supports at every r∈[.364,5/12], taking a=√(12r/5), e=0. At r=.364 the inequality holds strictly by squaring; the left side decreases and right side increases thereafter.

At Jung equality the same rule in the aligned regular frame gives part diameter ≤ .916. All choices of frame in the proof depend only on the support. Ties in a cover can always be assigned to the least index. All radii are squared radii of the original set, not radii of the enlarged body.

### From arbitrary supports to the frame test

Scale the points by √2, writing zᵢ=√2 pᵢ. Write Δ for the symmetric zero-diagonal matrix with entries 1−|pᵢ−pⱼ|² off the diagonal, g=1−2r and λ for positive weights summing to one with Σλᵢzᵢ=0. The Gram matrix is I+Δ−gJ (all-ones J), so
(I+Δ)λ=g1, λᵢ≤g and 6g−1=Σ_{i<j} Δᵢⱼ(λᵢ+λⱼ).
If r≥33/80 then g≤7/40 and λᵢ+λⱼ≥1−4g, hence d≤(6g−1)/(1−4g)≤1/6. Conversely d≤1/6 implies 6g−1≤2gd, so g≤3/17, r≥7/17.

Assume d≤1/6. The operator norm of Δ is at most d by the triangle inequality over the individual edges. On the sum-zero space let A be the positive square root of I+PΔP. There is an isometry taking zᵢ to A(eᵢ−λ): their Gram matrices agree by the displayed identities, and these vectors span. Use these coordinates. Since Pλ=−PΔλ,

> zᵢ−qᵢ = ½ PΔ(eᵢ+λ) + ((I+A)⁻¹−½I)PΔ(eᵢ−λ).

Indeed A−I=(I+A)⁻¹PΔP. The second term has norm ≤.023d: the inverse difference is bounded spectrally by 1/(1+√(5/6))−1/2<.023, and |eᵢ−λ|²≤1−2(1−5g)+g≤1. For the first term bound each edge contribution before the factor ½. Ignoring its weight, a nonincident edge contributes norm ≤2g. An incident edge gives s qⱼ+t qᵢ with s=1+λᵢ and t=λⱼ, of squared norm (5s²+5t²−2st)/6 ≤ 5s²/6 since 5t≤2s. Hence each norm is <1.074. Thus |zᵢ−qᵢ| ≤ (.537+.023)d < .094. With a=1, e=.094, r≥7/17 the frame test holds.

### Moment bound and exact coverage

For x∈√2 Ω put u=|x|²≤5/6. The contact inequalities imply
xᵢ ≥ −(1−r−u/2+e√u)/a.
Since √u ≤ .765+(u−.585)/1.53 by completing the square, **all six** coordinates satisfy xᵢ≥−b(u), where

> b(u)=.368−k(u−.585),  k=(.5−e/1.53)/a ∈ [.43,.538].

At Jung with regular aligned support we can instead use b(u)=7/12−u/2. Both bounds are positive on the full parameter interval.

Cover by the six closed cones with a specified largest coordinate. For any two points x,y of √2 Ω in a common cone, write u=|x|², v=|y|², q=u+v, B=b(u)b(v), D=|x−y|². Then

> D ≤ q + √(2uv) ≤ 1.707107q, D ≤ 2q/3 + 10B − uv/(18B). (1)

The first bound is the simplex angle estimate (also proved in Claim A, with zero endpoints trivial). For the second let i be the shared maximum. Summing (xᵢ−xⱼ)(xⱼ+b(u))≥0 gives 6xᵢ b(u)≥u. Keeping term i of the nonnegative product sum yields

> x·y+6B ≥ (b(u)+u/(6b(u)))(b(v)+v/(6b(v))).

In the expansion u b(v)/b(u)+v b(u)/b(v)≥u+v since (b(v)−b(u))(u b(v)−v b(u))≥0 by monotonicity. Rearrangement gives (1). No assumption is made on distances between other points of Ω.

### Two certificates of (1) ⇒ D<t

Use t=1.999 for the band and t=1.678112=2·.916² at Jung. Both certificates start at (1), not from sample points.

1. **Rational boxes** ([check.py](check.py)). In the band cover [.43,.538] by four consecutive closed intervals of length .027; Jung uses the exact single slope. For each take [0,5/6]² for (u,v). On a square with lower corner (a₀,b₀) and side h, put Q=a₀+b₀+2h; P₀ is the product of the two maximum offsets at the respective lower endpoints (choose the slope endpoint giving the larger value independently). By (1) it is enough that

   - Q<t and 2(a₀+h)(b₀+h)<(t−Q)², **or**
   - 2Q/3+10P₀−a₀b₀/(18P₀)<t.

   Otherwise bisect both axes and require all four closed children. Coverage follows by induction from the exact endpoints, including corners. The check stops with 3,130 leaves, maximum depth 10, for the band, and 1,417 leaves, depth 12, at Jung. Six controls must fail: change the low radius to .294, allow only 60 phases, raise defect to 1/5, omit a slope interval, raise .368 to .38, or demand t=1.96 from the band bounds. Rejection means failure of that certificate, not a geometric counterexample.

2. **Polynomial proof** ([Envelope.lean](Envelope.lean)). Suppose D≥t. From the first inequality in (1), q≥1.17 (Jung: .983), q≤5/3<t, (D−q)²≤2uv. By the arithmetic mean bound
   B ≤ b(q/2)² ≤ z², with z=.61955−.215q (Jung: z=7/12−q/4). Here q/2≥.585 on the band so slope .43 is worst. The second inequality gives
   (t−q)² ≤ 2uv ≤ 36B(2q/3+10B−D) ≤ 36z²(2q/3+10z²−t).
   But 36z²(t−2q/3−10z²)+(t−q)² is strictly positive on that interval: expand around its left endpoint as in `band_gap` and `jung_gap`. This proof uses neither box subdivision nor floating arithmetic.

Undo the √2 scaling. Taking suprema gives squared diameters ≤t/2 simultaneously for all six parts. The exact checks, including the independent Lean implication from scalar hypotheses, are **certified**; the geometric steps and the rotation argument are paper claims awaiting review, not Lean theorems. For bounded nonclosed sets take the support in the closure and restrict the partition. No finite-to-compact step is left.

## Check and scope

From the repository root:

```sh
python3 Borsuk/agents/borsukfix5/check.py
lake env lean Borsuk/agents/borsukfix5/Envelope.lean
(cd Borsuk/agents/borsukfix5 && shasum -a 256 -c SHA256SUMS)
```

The general cases still left by these two arguments have .2933 < r < 33/80, subject to the support row tops and excluding the six-contact successes above. In particular three contacts at 1/3 are not resolved. See [the numerical map](MAP.md) and [the aligned-frame obstruction in higher dimensions](TRANSFER.md). Neither an unsuccessful rule nor the finite colouring estimate rules out arbitrary partitions.
