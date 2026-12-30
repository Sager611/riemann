# Small radii: a sharp two-phase window in dimensions 5–8

**Theorem for review; exact arithmetic checked twice.** Let X⊂ℝⁿ have diameter one and lie in a ball of squared radius at most r below. Some rotation of the centred regular simplex fan cuts X into n+1 parts of squared diameter <1−10⁻¹⁴. Any tie rule works for that rotation. Compactness may be assumed by taking the closure.

| n | [Previous](../borsukfix678/PROOF.md) | r | Labels L | Classes p | h · 10¹⁵ | b |
|---|---:|---:|---:|---:|---:|---:|
| 5 | [.295](../borsukmid5/PROOF.md) | .295044765950 | 60 | 3 | 34906585039886 | 1.546 |
| 6 | .286 | .287082854132 | 70 | 4 | 22439947525641 | 1.410 |
| 7 | .28182 | .282120412599 | 280 | 4 | 5609986881410 | 1.350 |
| 8 | .27783 | .278083074241 | 315 | 4 | 4986655005698 | 1.270 |

All entries are exact decimals. The proof generalizes the [five-dimensional window](../borsukmid5/PROOF.md). It retains the quadratic radial interaction and takes a square-root coordinate for the angular leakage. All four endpoints are within 10⁻¹² of the ceiling for this particular packing test (§5). No three-phase certificate is used; see [pre-certificate pilot](PILOT.md).

## 1. Labelling long chords

Let N=n+1, R=√r, ε=10⁻¹⁴, H=√(1−ε), M=H²/(2r)−1. Use the sum-zero hyperplane of ℝᴺ, with orthogonal projector P. The closed fan cones specify a maximal coordinate i. Set

    l=⌊n/2⌋,  j=n−l,  c²=lj/((l+1)(j+1)),  w=√(1−c²),  k=w/c.

Two points in one cone at distance ≥H have directions x,y with −x·y≥M: neither is zero and squared distance is separately convex in their lengths, so only the corner R,R can reach H. To enclose x write x=−Pp/|Pp| with p≥0 and pᵢ=0 (here p denotes a vector, not the class count). The following is the [projection argument](../borsukfix678/PROOF.md) with a different leakage estimate.

Choose h₁>0 with Nh₁=Σ(p+q), qᵢ=0, qⱼ=(h₁−pⱼ)₊ off i; existence and uniqueness follow from slopes ≤N−1 on the right. Rescale so h₁=1. The residual P(p+q) is nonnegative off i and zero on supp q, hence polar to the cone and perpendicular to −Pq. Thus −x·y≤ν=|Pq|/|Pp|. Let T=supp q, S the other off-i positions, s=|S|, t=|T|. We have t≥1 and Σ_S p=s+1, so s≥1. Put D=(s+1)/s, B=|Pq|² and V_S,V_T the sums of squared deviations of p from its respective block means. Squaring the residual gives

    |Pp|²=D+V_S+B,       B/D ≥ M²/(1−M²).

Convexity bounds B on the cube [0,1]ᵗ by the maximum of d−d²/N for 0≤d≤t integral. The exact checks show B/D≤c²/w², with B/D≥M²/(1−M²) possible only for {s,t}={l,j}. Also, fixing one coordinate of q in [0,.8] gives an upper bound below the required minimum by checking the corners again. Hence β=mean_T p<.2, M≤ν≤c. The same holds for y. If λ denotes either radius divided by R then λ>.98 since r(1+.98²+2c·.98)<H². Its own original partner gives

    λ²+1+2λν ≥ 2+2M.                                              (1)

Write a,f for the normalized vectors −P1_S,−P1_T, with a·f=−c. Use plane coordinates a=(1,0), f=(−c,w), e=(w,c), e′=(0,1). Put Y=|Pp|²/D, z=cβ/√Y. The components of x are

    plane: A a+(z/c)e,        block S length U,      block T length V,
    V²=V_T/(DY) ≤ κ z²,      κ=t²−1,
    A=√(ν²−V²)/c,            U²=1−A²−2kzA−z²/c²−V².               (2)

Indeed the plane projection is (a+βc f)/(w√Y); the projection of −Pq/|Pp| is cA f. Use V_T≤t(t−1)β². Since Y≥1/(1−M²), z<.102.

### Sharp leakage bound

Set A₀(z)=√(M²−κz²)/c and

    F(z)=1−M²/c²+(κw²−1)z²/c²−2kzA₀(z).

Thus A≥A₀(z)+(ν−M)/c and U²≤F(z) by (2). F is convex on [0,.102]: κw²≥1 and zA₀(z) is concave. The following Z (indexed by secondary block size t) have F(Z)<0 and F(.102)<0. Consequently z≤Z. The table gives Z·10¹⁴ in label order.

| n | First endpoint (t=j) | Second endpoint (t=l) |
|---|---:|---:|
| 5 | 1891111587068 | 1794471558828 |
| 6 | 1314011495422 | 1314011495422 |
| 7 | 371949278973 | 367884872665 |
| 8 | 334965577133 | 334965577133 |

In particular A>.979, V<.055, and |x−a|<.21. The normalized projection −Pq/|Pq| lies within .08 of f (its transverse length V/ν≤.055/M) and within .19 of y by its dot ≥M/ν. Applying (2) to y puts y within .21 of its own primary vector. Distinct normalized negative centred indicators of l- or j-subsets have dot ≤.8: the dot for sizes s₁,s₂ meeting in d places is (Nd−s₁s₂)/√(s₁s₂(N−s₁)(N−s₂)). Their distance exceeds .48. Thus the primary block of y must be T.

A label consists of i and the **unordered** split of the remaining n positions. Take S of size l, breaking equal sizes by the least available index. Swap endpoints to match. For y interchange S,T and a,f in (2), and use e′ instead of e. There are L=N·binom(n,l) labels for l≠j, half that for l=j. Use the closed enclosures (1)–(2), λ∈[.98,1], M≤ν≤c and 0≤z≤Z and their primed versions, including cone membership and chord length ≥H. This defines compact events in the rotation group by projection from compact parameters and X². The enclosures may include extra witnesses, which is harmless.

## 2. Two phases of one label

Rotate a toward f through φ in their plane, fixing both deviation spaces. Compare an earlier x with the later rotated y′, not necessarily its own partner. Write J for their negative dot. By (2) and the orthogonality of the block spaces,

    J ≥ K AA′ + I(Az′+A′z) + D₁ zz′ − UV′ − VU′,                (3)
    K=c cos φ+w sin φ,    I=sin φ/c,    D₁=(w sin φ−c cos φ)/c².

The angular part has positive sine and cosine coefficients (the cosine coefficient is cAA′−zz′/c>0), hence is concave on [h,b]⊂(0,π/2). It suffices to check h,b.

Put d=ν−M, d′=ν′−M and X₀=√(1−z/Z)∈[0,1]. By convexity of F and concavity of A₀, replace

    A ≥ A₀(Z)+(M/c−A₀(Z))X₀² + d/c,
    V ≤ √κ Z(1−X₀²),          U ≤ √(1−M²/c²) X₀.

Likewise for the second endpoint. At either angle K min(A₀(Z),A′₀(Z′))>c and K/c²>1.2. Hence (3) is bounded below by the substituted expression at d=d′=0 **plus d+d′+1.2dd′**.

The residual expression at zero is biquadratic on the unit square. On each half interval the degree-two Bernstein coefficients for (X₀,X₀²) are respectively

    (0,0), (1/4,0), (1/2,1/4);     (1/2,1/4), (3/4,1/2), (1,1).

Each term is a product of quantities from different endpoints, so substituting the 5×5 pairs gives all tensor coefficients. [Exact outward evaluation](check.py) gives the following strict lower bounds on the smallest coefficient **minus M**, in units 10⁻¹⁵, over both angles:

| n | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|
| Lower bound | 3706 | 2119 | 2793 | 1116 |

The Bernstein weights are nonnegative and sum to 1. Thus J>M+2ε+d+d′+1.2dd′ throughout.

## 3. Radial loss and packing

By (1), the cross distance squared r(λ²+λ′²+2λλ′J) exceeds 1 if

    J > ν/λ′ + ν′/λ − M/(λλ′) + ε/(2rλλ′).

With x₀=1/λ−1 and x′₀=1/λ′−1, the first three terms equal M+d+d′+dx′₀+d′x₀−Mx₀x′₀. By (1), (1−λ)(1+λ+2M)≤2λd, so x₀≤.6d and similarly x′₀≤.6d′. Also 2rλλ′>.5. The bound just proved on J therefore excludes **every phase difference in [h,b]**.

Fix any base frame. On the label's circle, the event phases form a compact set avoiding these differences. Circular distance <h is an equivalence relation there because 2h<b. Every class lies in a single arc of length ≤h (unwrap about one member and use 2h<b<π); successive classes are separated by gaps >b. Since 5b>2π, there are at most four classes. For n=5 with four classes the measure is at most 2π−4b<2π/L. Otherwise it is at most ph<2π/L with p from the table. These uniform strict bounds imply by right invariance of Haar probability that the probability of one label is <1/L. Sum over L labels; a frame remains. Closed fan cells are compact, so exclusion of lengths ≥H proves the theorem.

## 4. Replay

From this directory run

    python3 -B check.py
    python3 -B verify.py
    shasum -a 256 -c SHA256SUMS

[check.py](check.py) uses fractions, integer-root enclosures of width 10⁻²², alternating Taylor bounds through terms 13 and 14 (indices start at 0), and Machin's identity. It rejects 16 mutations (radius, angle, class gap, leakage). [verify.py](verify.py) independently enumerates every projection cube corner, uses bisection and half-angle Taylor bounds doubled with error <10⁻²¹, and covers the two leakage variables by 439 closed boxes instead of Bernstein coefficients. It also checks the counterexamples below using π=4(arctan(1/2)+arctan(1/3)). The checks verify arithmetic, not the geometric deductions.

## 5. Ceiling of this window test, not of Borsuk

Increase any tabulated r by 10⁻¹² to r₊, set m=1/(2r₊)−1 and take θ=2π/(pL). At radius √r₊ we exhibit a **single set of diameter one** with the label at phases 0 and θ. This precludes the particular packing test requiring h<θ<b. It does not preclude a multi-phase test or exploiting other labels.

Use the same notation as (2), now with m instead of M. Let z be the rational bisection value from verify.py (59 steps on [0,.02], left endpoint, tested with outward rounding); A=√(m²−κz²)/c, V=√κ z, U=√(1−A²−2kzA−z²/c²−V²) is real. Let g_S,g_T be the negative normalized contrasts between the first coordinate in each block and that block's mean. Use these four unit directions:

    x₁=Aa+(z/c)e+U g_S+V g_T,      y₁=(cA f−V g_T)/m,
    x₂=a,                          y₂=(m/c) f+√(1−m²/c²) g_T.

The second pair is rotated by θ. All directions belong to the designated cone before rotation. Indeed a,f correspond to constant nonnegative coefficients on S,T respectively. The plane of x₁ is (A+z/(cw))a+(z/w)f. On T its constant coefficient z/(w|P1_T|) equals V/√(t(t−1)), exactly cancelling the negative coefficients of Vg_T. On S the constant coefficient is ≥.979/√s and exceeds U/√(s(s−1)) since U<.21. For y₁ the constant coefficient before division by m is ≥c·.979/√t>.055>V; for y₂ use m/c>.98 and √(1−m²/c²)<.2.

The projection of −x₁ onto the cone is my₁: x₁+my₁=(A+z/(cw))(a+cf)+Ug_S vanishes on T and is nonpositive on S, so its negative is polar and perpendicular to y₁. Indeed a+cf has value −1/((s+1)|P1_S|) on S, and .21/√(s(s−1))<.979/((s+1)√s). For either y=Bf+qg_T the projection of −y is cB a by the same test. For y₁, B>.99 and −.08<q<0, so qg_T has maximum ≤.08√((t−1)/t)<.99/((t+1)√t). For y₂, B>.98 and 0<q<.2, so the maximum is ≤.2/√(t(t−1))<.98/((t+1)√t). Finally −x₂ projects to cf. These projections have positive coefficients exactly on the complementary blocks, so the original projection labels agree, not just the cone indices.

The two within-pair negative dots are m, so the two chords have length 1. The earlier-first/later-second cross negative dot is exactly

    K(θ) A m/c + sin(θ) z m/c² − V √(1−m²/c²) < m.

The reverse cross negative dot is ≤c cos θ−w sin θ<m. These two strict estimates are checked in verify.py. Like-type pairs have direction distance <1 by proximity to a,f (errors <.21,.09,0,.2 respectively plus rotation <.035, using the norm formulas). Scaling by √r₊ therefore gives the required example.

Thus a single forbidden interval [h,b] with h<θ<b for these projection labels cannot work at r₊. This ceiling is deliberately specific to the stated counting method.