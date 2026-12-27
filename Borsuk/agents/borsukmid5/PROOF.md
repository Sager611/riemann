# Six parts in dimension five

**Theorem (paper proof for review).** If compact X⊂ℝ⁵ has diameter 1 and squared circumradius r≤.295, there is an orientation of the six regular simplex cones giving parts of diameter ≤H=.999999. This enlarges the reviewed endpoint .2933 by .0017, uniformly in contact type. The frame may depend on X. A bounded nonclosed set follows by restricting the partition of its closure.

## Two-phase exclusion

The idea from [Xiang in dimension four](https://zenodo.org/records/25246007) is to control the measure of bad phases separately for each label. Here two phases suffice: the correction to the angular bound at the **far** end of the forbidden interval makes four clusters harmless, leaving a larger width allowance for three. Keeping track of radial loss and the two different transverse error spaces is also essential to this estimate.

### 1. Endpoint shape

Centre the minimum ball at zero. Put R²=.295, m=.69491, M=H²/(2R²)−1∈(m,.69492), c=1/√2. Work in the sum-zero space of ℝ⁶ with projector P. For the cone where coordinate i is maximal, suppose a pair Rλx,Rλ′y in the cone has distance ≥H with x,y unit, 0<λ,λ′≤1 (the origin cannot participate). Separate convexity in the radii shows −x·y≥M: only the corner λ=λ′=1 can reach H.

As in [the earlier proof](../borsukfix5/PROOF.md), write x=−Pp/|Pp|, p≥0,pᵢ=0. Project Pp onto this cone: the projection is −Pq with qᵢ=0 and qⱼ=(h−pⱼ)₊ off i, 6h=Σ(p+q). The equation has a unique positive root by slopes; the residual P(p+q) has nonnegative entries off i and vanishes on the support of q, so is polar and orthogonal to the projection. Thus

> ν:=|Pq|/|Pp| ≥ −x·y ≥ M, λ²+1+2λν ≥ H²/R². (1)

For the second inequality use λ′≤1. Rescale p,q to h=1. Write T=supp q, S the other off-i indices, s=|S|, t=|T|. Then Σ_S p=s+1 (so s≥1), t≥1 by (1). Put A=(s+1)/s, B=|Pq|², V_S,V_T the within-block sums of squared deviations of p. Squaring the residual gives |Pp|²=A+V_S+B. Consequently

> B≥m²(A+V_S)/(1−m²)>.933(A+V_S).

By convexity on [0,1]ᵗ the maximum of B is max_{0≤j≤t} j(6−j)/6. Dividing by A gives 2/3,1,1,3/4 respectively for t=1,2,3,4. Hence ν≤c and {s,t}={2,3}; in both cases |P1_T|²=A. Also λ>.992 since .992²+1+2·.992c < H²/R². Constraining a qⱼ on T to [0,.8] gives by the same corner check B≤1.10 for t=2 and B≤4/3 for t=3, impossible. Hence β=mean_T p<.2. Now B/A=(1−β)²+V_T/A≤1−2β+5β² since V_T≤t(t−1)β²≤4Aβ². This decreases on [0,.2] and is <.933 at .037. Thus β<.037.

Let a,f be normalized −P1_S,−P1_T; a·f=−c. Use a and the perpendicular pointing toward f as plane axes. For x write plane coordinates (C+z,z), and let U,V be lengths of its components in the mutually orthogonal within-block zero-sum spaces on S,T respectively. With Y=|Pp|²/A≥1.933, the plane component is (√2a+β f)/√Y. This gives

> z=cβ/√Y∈[0,.019], V²=V_T/(AY)≤κ z², κ=8 if s=2, 3 if s=3.
>
> C=√(2ν²−2V²)≥.979, U²=1−2ν²+V²−2z(C+z). (2)

Indeed C=√2(1−β)/√Y; use ν²=B/(AY) for the first identity on the second line.

The primary block of y must be T. To see this, −Pq/|Pq| is within .08 of f: its off-plane component has length V/ν≤√8·.019/m and its plane projection points along f. Its dot with y is at least M/ν by the polar residual, hence it is within .19 of y. By applying (2) to y, its own primary vector is within .21 of y. Distinct normalized negative centred indicators of two- or three-subsets among the five indices have dot ≤c by counting intersections, hence distance >.76. The total error .48 excludes any other primary vector. Order the endpoints so x has the 2-block. Use primes for y, interchanging S,T and f,a as appropriate. In particular κ=8, κ′=3.

### 2. A two-variable angular bound

For the fixed label (i,S) rotate a toward f through angle φ, fixing both deviation spaces. Compare an earlier x with a later y of that label, **not necessarily from the same bad pair**. In the plane the unrotated y has coordinates (−cC′,c(C′+2z′)). Thus their negative dot J(φ) is bounded below by

> k(φ)(CC′−2zz′) + d(φ)(Cz′+C′z+2zz′) − UV′−VU′, (3)
>
> k(φ)=c(cos φ+sin φ), d(φ)=√2 sin φ.

The swapped errors are from the fixed orthogonal spaces. On [h,b]=[.0349,1.545] the right side is concave (both trigonometric coefficients are concave and their multipliers nonnegative). Use the following lower bounds at the two ends, obtained by alternating Taylor series:

| φ | k | d |
|---|---:|---:|
| h | .7313 | .0493 |
| b | .725 | 1.4 |

For the column κ define

> C₀(z)=√(2m²−2κz²), U₀(z)²=1−2m²+(κ−2)z²−2z C₀(z).

Then C≥C₀+√2(ν−m) by the derivative in ν, C₀>.979, and U²≤U₀². Negative U₀² is infeasible. Write J₀(φ) for (3) after using C₀,U₀,√κ z and their primed analogues for C,U,V. Since .725·.979√2>1, we have at either endpoint

> J(φ) ≥ J₀(φ)+(ν−m)+(ν′−m).

Here are linear bounds for the remaining quantities:

| κ | z at most | C₀ at least | U₀ at most | V at most |
|---|---:|---:|---:|---:|
| 8 | .01852 | .98275−.152z | .185−4.98z | 2.829z |
| 3 | .01765 | .98275−.055z | .185−5.2z | 1.733z |

Indeed 0≤U₀²≤1−2m²+(κ−2)z²−1.958z. The right side decreases through .019 and is negative at the stated cutoff. Rationalize √2·m−C₀=2κz²/(√2·m+C₀) and use √2·m>.98275 for the second bound. For the third, on [0,.019] substitute z²≤.019z into the upper bound for U₀² and compare with the square of the stated positive linear function.

Substitute the two tables into (3), with z′ using the second row. The resulting lower bound for J₀ is affine in each variable separately. Its minima over the rectangle therefore occur at corners. All eight values exceed .6954 (smallest >.69546). By concavity of (3) this gives throughout the forbidden interval

> J(φ) > .6954+(ν−m)+(ν′−m). (4)

### 3. Radial loss and the exact cross-pair test

Let λ,λ′ now be the radii divided by R of the two endpoints being compared. Each satisfies (1) with its **own** original partner. The squared cross distance divided by R² is λ²+λ′²+2λλ′J. Substituting (1) twice, it exceeds 1/R² if

> J > ν/λ′ + ν′/λ − M/(λλ′) + (1−H²)/(2R²λλ′). (5)

Since λ,λ′≤1, 1/λ+1/λ′−1/(λλ′)≤1. Subtracting (ν−m)+(ν′−m), the right side of (5) is at most
.69492 + 2(.70711−m)(1/.992−1) + (1−H²)/(2R²·.992²) < .6952.
Thus (4) excludes any two such phases, including both endpoints of [h,b].

### 4. Haar measure and the partition

There are 6·10=60 labels: cone i and primary 2-block S. For each label use the closed endpoint enclosures above: for both positions in X take λ∈[.992,1], m≤ν≤c, (1) with weak inequalities, (2) with the appropriate block dimensions and the indicated plane coordinates, and distance ≥H. The corresponding frame event is compact by projection (all parameters bounded, radii bounded away from zero). Every bad frame belongs to at least one such event.

For any frame, right translate by this label's circle rotations. Phases of the event form a compact subset of the circle with no circular distance in [h,b]. Distances <h define equivalence classes by the triangle inequality and 2h<b. Each class fits in an arc of length ≤h: lift around a representative, then the two extremes differ by ≤2h and hence by <h. Distinct classes are separated by gaps >b. There are at most four since 5b>2π. With ≤3 classes the total length is ≤3h; with four, subtract the four gaps to bound it by 2π−4b. Both bounds are strictly below 2π/60. Haar averaging over frames and over the label's circle shows that its event has probability <1/60. The union leaves a frame with no pair of distance ≥H in a common cone. Assign ties arbitrarily. ∎

## Pilot: rotations

Numerical decision before the exact check: use an asymmetric two-phase exclusion. A forbidden phase interval [h,b] with b>2π/5 and 2h<b suffices for the 60 labels if

> 60·max(3h, 2π−4b) < 2π.

For h=.0349, b=1.545 this passes. The equal-width 61-phase spacing π/122 used in [the earlier proof](../borsukfix5/PROOF.md) is unnecessary. The estimated limit of the two-phase endpoint relaxation is about .29504. To reproduce the estimate only, take unit normalized radii, reset m=M=1/(2r)−1, h=π/90, z′=0 and the smallest positive z with 1−2M²+6z²−2z√(2M²−16z²)=0. Evaluate the left endpoint expression J₀(h) above minus M. At .295 it is about +.000662 and at .2951 about −.000826; bisection gives .2950448. This is a pilot for that test, **not** a barrier to a sharper argument. We target the round endpoint .295.

## Pilot: three-contact fans

Use the equilateral three-contact lens; failure there already prevents a full-row theorem for the family. Write r∈[.2933,1/3]. Scale by 1/√r, so the contacts pᵢ are unit vectors in a plane spaced by 120°. Write (u,v) for the plane and transverse ℝ³ coordinates, t=|u| and M=1/(2r)−1. The scaled lens is the unit ball cut by the three balls of radius 1/√r about pᵢ. On its outer sphere, u·pᵢ≥−M. In particular every transverse bearing survives for every plane vector of length ≤M.

**One-bend family (exact minimax within this family).** Choose orthonormal transverse axes eᵢ paired with contacts, and a∈[0,M]. Use six labels ±i, sign from vᵢ. If t<a choose the largest |vᵢ|; otherwise choose the closest contact bearing to u. Break ties arbitrarily. This sends pᵢ to its own group and excludes it from the opposite fibre at u=−M pᵢ. Then the least maximum part diameter in original units is

> T=√(r(4−min(M²,(8−2√13)/3))).

Indeed the outer-outer squared bound in scaled units is 4−a²: the two plane bearings differ by ≤120°, and the maximal negative dot is bounded by
tt′/2+√(1−t²)√(1−t′²) ≤1−(t²+t′²)/4.
It is sharp at t=t′=a on the two sector boundaries with opposite transverse vectors perpendicular to eᵢ. Take limits from inside the sector with the prescribed sign; even at a=M, moving the plane bearing off the negative-contact boundary into the sector leaves the sphere feasible. At a=0 use t↓0.

An inner bearing of label ±i has signed coordinate ≥1/√3. Against a like-labelled outer point the negative dot is ≤tt′+√(2/3)√(1−t²)√(1−t′²) ≤√((2+a²)/3) by Cauchy. It is sharp for a>0: take inner t↑a on −pᵢ, outer t′=a/√((2+a²)/3) on pᵢ, both on the sphere and with extremal transverse bearings (limits of a cube diagonal and the opposite normalized projection onto the other two axes). Both are feasible. Inner-inner negative dot is at most tt′+√(1−t²)√(1−t′²)/3≤(1+2a²)/3, smaller. Balance 4−a² against 2+2√((2+a²)/3), clipping the crossing to [0,M], to get T.

**Broader obstruction.** Allow any closed axial cap apertures on each transverse sphere, with ±i centred at ±eᵢ and equal radii, including absence. Require reflection symmetry swapping the other two groups on the fibre u=−M pᵢ and exclude the own group there. This exclusion is necessary for diameter <1 if pᵢ has one of the own labels: that entire fibre lies at distance one in original units. The other four caps must cover both ±eᵢ; by symmetry they are all at least hemispheres. Two such fibres share a group. Opposite transverse vectors perpendicular to its axis (or limits with the same strict sign) force the bound T≥√(r(4−M²)) **on the closed covering cells**. This does not rule out more general assignments on overlapping caps, asymmetric fans or set-dependent rules.

| r | least one-bend T | symmetric opposite-cap floor |
|---|---:|---:|
| .2933 | 1.04693 | 1.01367 |
| .30 | 1.05882 | 1.03280 |
| .31 | 1.07633 | 1.05998 |
| .32 | 1.09355 | 1.08570 |
| .33 | 1.11050 | 1.11015 |
| 1/3 | 1.11803 | 1.11803 |

These pilots favour rotation, which applies to all supports.

## Six sectors as a necessary condition

Here use original units. Let x=(u,b), y=(v,c) in V⊕V⊥, p=|b|, q=|c|, B=max(p,q). For **every** plane V, cut V into six closed 60° sectors. Alternatively, for **every** 3-space with any orthonormal frame, use the six signed largest-coordinate cones. Include zero projection in every part. Failure to split into six parts of diameter <T forces a pair at distance ≥T in one of these closed cells, by compactness.

| V | u·v at least | b·c at most | B² at least |
|---|---|---|---|
| plane | ½‖u‖‖v‖ | r−T²/2−½‖u‖‖v‖ | (T²−r)/3 |
| 3-space | −‖u‖‖v‖/3 | 4r/3−T²/2−pq/3 | max(0,3T²/4−2r) |

The projected inequalities use respectively cos 60° and a coordinate ≥1/√3 in each normalized projection with common sign. For the plane the squared distance is at most U²+W²−UW+(p+q)², U=|u|, W=|v|. Maximize separately at 0 and the allowed maxima √(r−p²), √(r−q²). One zero gives at most r+3B²; both maxima give ≤2r−(r−B²)+2B², the same. In the 3-space case use UW≤r−(p²+q²)/2≤r−pq; the stated transverse dot bound follows, and b·c≥−pq gives pq≥3T²/4−2r. In the plane case pq≥T²/2−r as well.

At T=1,r=1/3 the respective B² bounds are 2/9 and 1/12. At T=.99 and r≤1/3 the plane gives B²≥19403/90000 and b·c≤−9403/60000. This is a restriction on a forced pair, not a simultaneous colouring. For example, a unit segment perpendicular to a prescribed V already defeats that first cut.

## Exact checks

- [check.py](check.py) uses fractions for projection estimates, trigonometric lower bounds, the eight bilinear corners (minimum .695469196551722), radial compensation and phase lengths, using 3.14159<π<3.14160. The sine and cosine truncations end at degrees 11 and 10. It also checks the fan table rounding and sector constants.
- [verify.py](verify.py) bypasses the linear approximations to C₀,U₀ and the derivative estimate. Use the exact M, projection lengths ν,ν′ in [M,.707107], and subdivide [0,.019]² for z,z′. For z∈[a,x] use C≥D(ν)=√(2ν²−2κx²), U²≤1−2M²+(κ−2)x²−2aD(M). Discard negative upper bounds. In (3) use those bounds, upper endpoints in negative terms and lower endpoints in positive terms. Subtract the upper bound
  M+(ν+ν′−2M)/.992+(1−H²)/(2R²·.992²)
  for the right side of (5). The resulting difference is separately concave in ν,ν′ because each D is concave and has positive multiplier. Thus it suffices to check their four endpoint combinations at each end of the phase window. Roots are rounded outward to multiples of 10⁻¹⁴ by integer square roots and sine/cosine use alternating series through degrees 15/14. All four closed children are required on a split. The check proves margin >.0002 in 25 leaves, maximum depth 5.
- [Envelope.lean](Envelope.lean) checks only the bilinear inequalities, the algebraic implication of (5) after clearing denominators and the final length arithmetic. No geometric or Haar step is claimed formalized.
- Required failures: substitute r=.2951, h=.035, b=1.544 or corner target .6955 in the first check. In the second, extend the forbidden window to the left endpoint .02617 or right endpoint 1.57 even with zero required margin. These are negative controls for the certificates, not impossibility results.

Replay from the repository root:

```sh
python3 Borsuk/agents/borsukmid5/check.py
python3 Borsuk/agents/borsukmid5/verify.py
lake env lean Borsuk/agents/borsukmid5/Envelope.lean
(cd Borsuk/agents/borsukmid5 && shasum -a 256 -c SHA256SUMS)
```
