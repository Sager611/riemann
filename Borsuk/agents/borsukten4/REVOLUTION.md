# The weighted rotation inequality for bodies of revolution

**Proof for review.** Write K⊂ℝ⁴ for a convex body of constant width 1, centred at its minimum-ball centre. Assume K is invariant under the SO(3) fixing an axis pointwise. Write R for its circumradius. Here “body of revolution” means exactly this one-variable support hypothesis; invariance under just an SO(2) is not assumed sufficient.

Let pᵢ be five Haar-oriented regular-simplex unit vectors. Use the closed cells Cᵢ where pᵢ·x≥pⱼ·x for every j. Let B be the number of cells containing a unit chord of K, hᵢ=h_K(pᵢ), and

    w=clip(exp(20 Σhᵢ + 40 min hᵢ − 69), 1/20, 20).

**Result:** E[(B−1)w]≤−.05 for every such K, and <−.135 if R²≥.314. We first prove the latter estimate, then cover the remaining radii. This proves W on the stated class. It implies a rotation with B=0 and hence five parts of strictly smaller diameter by compactness, assigning boundary ties arbitrarily. This is the true count, not the ten-site or twenty-five-site upper envelope. The argument does not assert novelty of the bare partition result.

## 1. True W as a functional of the meridian

Fix the simplex instead, in the sum-zero space of ℝ⁵: pᵢ=√(5/4)Peᵢ, P the orthogonal projection. The unit axis q is now uniform on S³. Write H(c) for the support of K at directions with cosine c to q, so H(c)+H(−c)=1. Define the signed meridian by

    M_H={(a,s): a c+s√(1−c²)≤H(c) for all −1≤c≤1, s≥0}.

These are precisely the axial and transverse coordinates of points of K (use all transverse azimuths). A pair at distance one has form

    x=a q+s y,   x′=b q−t y,   y⊥q, |y|=1,   s,t≥0.

Indeed rotating a positive transverse component away from the other would otherwise increase a maximal distance. The entire sphere at height s lies in K, so 2s≤1; similarly 2t≤1. Order by a≥b, hence a−b=√(1−(s+t)²).

First, R<1: by the minimum-ball contact hull, any contact x has another contact y with x·y≤0, so 2R²≤1. Width gives h≥1−R. If x,x′ belong to one cell and s,t>0, their segment meets the axis at μq, μ=(ta+sb)/(s+t). The value μ=0 is impossible since a simplex cone is pointed and 0 is interior to K. If one endpoint is axial the same conclusion follows from its sign; two axial endpoints cannot share a cone. Consequently only the cells winning at q and −q can be bad. These are distinct and unique except on a Haar-null set. Thus B≤2 almost surely.

For a pole q let i be its maximizing label and put δⱼ=qᵢ−qⱼ for j≠i. With zⱼ=yᵢ−yⱼ define

    F(z)=Σzⱼ²−(Σzⱼ)²/5.

The exact pole flag A_H(q) is 1 if some (a,s),(b,t)∈M_H with the stated difference admits

    −aδⱼ ≤ s zⱼ,      t zⱼ ≤ bδⱼ,      Σ qⱼ zⱼ=0,     F(z)=1.       (1)

Here and below the sums in z omit i. These constraints just say both endpoints are in the cell: yᵢ=Σzⱼ/5 and yⱼ=yᵢ−zⱼ give the inverse map. No sign hypothesis on b is needed. If s or t vanishes its inequality has the stated undivided meaning. For the other pole use A_{H⁻}(−q) with H⁻(c)=H(−c). The flags are necessary and sufficient, not merely upper bounds.

In particular the functional E[Bw] integrates

    (A_H(q)+A_{H⁻}(−q)) · w(H(√(5/4)qᵢ):1≤i≤5).

The signed score E[(B−1)w] charges both flags and rewards neither. A pole possible at nearly every direction is not itself a barrier: the **overlap** must be controlled.

## 2. Two contact rings cover the parameter range

The minimum-ball centre is in the convex hull of its contacts (otherwise translate the centre slightly to shrink the radius). In both computational bands R>1/2 (the ball of radius ½ is covered separately), so no contact is equatorial by 2s≤1. Thus there are contact rings in opposite hemispheres. Pick any such two and flip the axis if needed. Their meridian points are

    (R cos φ, R sin φ),   (−R cos β, R sin β),
    0≤φ≤β≤θ=arcsin(1/(2R)).

Each whole ring belongs to K, with an axial point allowed as a degenerate ring. Opposite azimuths give cross distance 2R cos((β−φ)/2)≤1. Hence β−φ≥π−2θ, so θ≥π/3 and **R²≤1/3**. Extra rings cause no difficulty.

The upper band is parametrized by r=R²∈[.314,1/3] and α,λ∈[0,1]:

    g=3θ−π,    φ=αg,    β=π−2θ+(α+(1−α)λ)g.

Indeed for g>0 this parametrizes 0≤φ/g≤(β−π+2θ)/g≤1; at g=0 the domain is a point in the angle variables. Bisect each of r,α,λ to get eight closed parameter boxes. Within each, θ decreases in r, and β=(1−k)π+(3k−2)θ for k=α+(1−α)λ is increasing in k for fixed θ. Outward bounds give two rectangles of ring coordinates.

## 3. Outer meridian, support and chord strips

Given a ring (A,S), every (a,s)∈M_H obeys

    a²+s²≤R²,     (a−A)²+(s+S)²≤1.                                 (2)

Use the opposite azimuth for the second constraint. On a closed height strip evaluate at its lower height, the largest R and the smallest S of the tile; use both extremes of A to enclose a. These inequalities give closed intervals I(s) enclosing the axial coordinate. For the south chart reflect the axial intervals. With 128 support bands the rectangles [a₋,a₊]×[0,s₊] yield the envelope

    H(c)≤L(c)=max over bands of {max(a₋c,a₊c)+s₊√(1−c²)}.

Width gives H(c)≥1−L(−c). This use of both support signs is important; no interpolation of a finite approximation as a constant-width body is required.

For pole tests use 512 height strips on [0,1/2]. For a strip pair with axial intervals [a₋,a₊],[b₋,b₊], let [d₋,d₊] enclose √(1−(s+t)²). Discard only if the a−b interval misses this interval. Valid upper bounds are

    a≤min(a₊,b₊+d₊),     b≤min(b₊,a₊−d₋).

Divide each bound by the smaller height if nonnegative, the larger if negative. This gives u≥a/s and v≥b/t. When a lower height vanishes use +∞ for a nonnegative numerator; a negative numerator at actual zero height cannot help at a unique pole. The test on the first two inequalities in (1) is now relaxed to −uδⱼ≤zⱼ≤vδⱼ; infinite sides are omitted. Retain the componentwise maximal (u,v) rows. Each discarded row has a retained dominator, because larger u,v only loosen (1).

The [strip generator](../helpers/rotstrips/generate.py) uses rational Taylor bounds and integer roots; [independent audit](../helpers/rotvalidate/RESULT.md). All finite caps and bands are outward rounded on a 10⁻⁹ grid. The integer 10¹⁵ denotes logical infinity, not a finite cap. The eight-tile [table](../helpers/rotstrips/tiles.hpp) has SHA-256 `f1297e00b0ac6d6cb7e39cd84b7793c3923b25e34c302eaf47b01aab5ef169b3`.
## 4. Excluding a pole on a whole axis tetrahedron

Use the ordered chart of [the ten-site proof](PROOF.md). For z in (1), Cauchy–Schwarz gives |zⱼ|≤√(2−δⱼ²) by projecting eᵢ−eⱼ perpendicular to q. Intersect these intervals with [−uδⱼ,vδⱼ], rounded out over the whole tetrahedron. If u+v<0, the inequalities are impossible because at least one gap is positive.

**Lower-norm test.** If one cap b is negative, one sign of y would satisfy (eᵢ−eⱼ)·y≥|b|δⱼ for all j. For any λⱼ≥0 let W=Σλⱼ, S=Σλⱼ², G=Σλⱼδⱼ. Then |b|G≤√(W²+S−G²), by testing y against the projected nonnegative combination of these four normals. Thus (1+b²)G²>W²+S excludes it. The choice of multipliers from interval midpoints is heuristic only; the inequality is checked outward for these fixed nonnegative multipliers.

**Upper-norm test.** F is convex. On the intersection of the enlarged z-box with the hyperplane in (1), its maximum occurs at a corner or an intersection of the hyperplane with a box edge. If the hyperplane contains an edge, its endpoints suffice for that edge. Thus test all 16 corners and 32 edges, excluding edges whose endpoints give the same strict sign. If both endpoints have F<1 skip by convexity. Otherwise solve the remaining coordinate by interval division. An ambiguous denominator or surviving edge is counted as possible, not as impossible. Using the unnormalized projection of q in the homogeneous hyperplane equation does not change it. Monotonicity in u,v permits group rejection of frontier entries by their componentwise enclosing cap.

Call the sum of surviving pole flags P₀. Every true diameter in a cell contributes to one of these flags; thus B≤P₀ almost surely. With w⁺ using the support upper bounds and w⁻ the width lower bounds,

    (B−1)w ≤ w⁺·1{P₀=2} − w⁻·1{P₀=0}.                              (3)

No positive measure is assigned to exact axis ties, and all unresolved subcells are charged at the adverse bound.

## 5. Integrating the signed bound

In the sum-zero space parametrize the sorted chamber by q=Px/|Px| for x=(0,a,b,c,1), 0≤a≤b≤c≤1. The determinant for radial projection is 1/√5: the four nonzero-coordinate columns of P have Gram determinant 1/5. Thus the sorted-axis law has density 120/(2π²√5) times |Px|⁻⁴. The numerical checker uses six times the parameter integral (initial tetrahedron volume 1/6), so multiply its signed numerator divided by the common dyadic denominator by **10/(π²√5)** to recover a Haar upper bound.

For vertices xⱼ all 10 dot products Pxⱼ·Pxₖ, **including all diagonals**, bound |Px|² by expanding a convex combination. The coordinate range 1 also implies |Px|²≥1/2. Enclose poles, gaps and support cosines using that norm interval and unnormalized coordinate ranges. If exactly one pole survives, charge zero. Otherwise multiply the applicable endpoint of (3) by the density with outward rounding. The clipped exponential is monotone, so 1/512 grid brackets on [−4,4] suffice; at nonnegative grid points the first 25 Taylor terms have remaining tail at most (4²⁵/25!)·26/22<2⁻²⁶. Use reciprocals on the negative side. Outside [−4,4] the weights saturate.

**Implementation caution.** Use only the corrected checker below. The preliminary implementation omitted three diagonal Gram entries in the norm lower bound; its numerators are invalid. [Counterexample and code review](../helpers/rotintervalqa/RESULT.md).

## 6. All remaining radii

For .300≤R²≤.314 the same two-ring calculation applies: replace the upper-band radius cuts by .300,.307,.314 and split each of α,λ into quarters. The coarser eight-tile attempt left tiles 1 and 5 unresolved. On the finer 32 tiles at depth 16 the largest numerator is −3013106662350159505568825344 (tile 1), hence the expectation is <−.152·.452<−.068. The contact-angle bounds are widened for θ≤1.2 radians; the normalization and pole tests are unchanged. [Generator and audit](../helpers/rotlow/AUDIT.md), [fixed replay](../helpers/rotlow/replay.sh), [integer table](../helpers/rotlow/fixed32.log). This covers equality at .300 and .314.

### Small-radius elementary endpoint

For R²<.30 the true B vanishes for **every** body in that ball. Indeed the largest angle in a closed simplex cone has cosine −2/3. Here is a proof. Minimize x·y between two unit vectors in Cᵢ. Write x=−Pa, y=−Pb, with aᵢ=bᵢ=0 and the other coefficients nonnegative. At a negative minimum −λ, 0<λ<1 since the cone is pointed. For every j≠i the directional derivative of the normalized dot product in generator −Peⱼ gives

    (bⱼ−b̄)+λ(aⱼ−ā)≥0,    (aⱼ−ā)+λ(bⱼ−b̄)≥0,

with equality in the first when aⱼ>0 and in the second when bⱼ>0. Thus none of the four positions is unused, and in a common positive position both centred coefficients vanish. Write p,q for the counts supported only by a and only by b respectively. Summing the centred coefficients gives p b̄=λ(q+1)ā and q ā=λ(p+1)b̄. Therefore λ²=pq/((p+1)(q+1))≤4/9 since p+q≤4. Equality is attained for disjoint two-sets. Thus any cell has squared diameter at most (10/3)R²<1, independently of symmetry.

### Corrected fixed-depth certificate

[Corrected source](../helpers/rotfix/integral.cpp) with [audit notes](../helpers/rotfix/AUDIT.md). Each tile uses the same 65,536 equal-volume tetrahedra (longest-edge bisection, depth 16). The dyadic chart scale 2²³ represents all vertices exactly. The interval evaluation assumes strict IEEE binary64 with gradual underflow and no reassociation or contraction. Basic operations are enlarged outward; roots are checked against outward squares. Each density times signed upper score is rounded up in units 2⁻⁴⁰. The sum weights every leaf at depth d by 2⁵⁴⁻ᵈ, so the common denominator is 2⁹⁴. Signed 128-bit accumulation suffices since the density is ≤4 and w≤20. The input band order is that of the strip generator.

| Tile | Upper numerator |
|---:|---:|
| 1 | −5921459035346099396266688512 |
| 2 | −40736452108019390871897112576 |
| 3 | −43135339565729215004622716928 |
| 4 | −57576078342247516537062686720 |
| 5 | −58825599228376222550542254080 |
| 6 | −69119085477643082007870177280 |
| 7 | −68444041241010762972879912960 |
| 8 | −73729148200298224330794336256 |

All eight normalized sums before Haar scaling are <−.2989. Since 10/(π²√5)>.452, (3) gives E[(B−1)w]<−.135. For the primary claim only this fixed-depth checker is needed; no adaptive priority arithmetic is used. Replay the [strip checks](../helpers/rotstrips/replay.sh) and [fixed integral](../helpers/rotfix/replay.sh).

### Quantitative ratio on the original band

The sharper target is E[(B−ρ)w]<0 for 0<ρ<1. Use (P₀−ρ)w⁺ on one- and two-flag subcells, −ρw⁻ on zero-flag subcells. Call the weighted density sums Z,L,M in the zero, one and two classes (rounded down for Z and up otherwise), in units 2⁻⁹⁴. Then

    10⁴(L+2M)−8459(Z+L+M)<0

proves E[Bw]/E[w]<.8459. [Ratio checker](../helpers/rotratio/ratio.cpp), [method](../helpers/rotratio/METHOD.md). The limiting tile 1 at depth 26 has Z=27772269757235199401254715392, L=118399341679464833316867276800, M=4545870472992595455770624000 and signed numerator −8353219589699438872392368128. The other seven tiles at depth 19 have respective strict upper ratios .5826, .5667, .3250, .2451, .1617, .1632, .1204. These use [corrected masks](../helpers/rotratio/integral.patch): an impossible pole at depth 16 stays impossible on every descendant. Cost for the first tile is 67,108,864 leaves. Recheck the integer sums in the ratio directory by `node check.mjs fixed19.log fixed26-tile1.log`. This supplementary result does not assume the orbit LP or the sparse local conjecture.

Thus below .30, B vanishes and w≥.05 suffices. Together the three bands give the claimed uniform sign.
