# Contact-dependent six-covers by moving transverse patches

## 2+2+2 · family and finite lower test

Take r to be the original squared circumradius of a unit-diameter set and translate the minimum centre to zero. For the three normalized contacts pᵢ∈ℝ² of unit length, scale space by 1/√r. Write M=1/(2r)−1. The outer body is the unit ball cut by ‖x−pᵢ‖²≤1/r. A unit ray n=(u,v)∈ℝ²⊕ℝ³ has last permitted radius

> L(n)=min(1,minᵢ(u·pᵢ+√((u·pᵢ)²+1/r−1))).

Use the regular triangle at angles 0,±120° and the extreme gap vertex at 0,±arccos(−M). The latter has two long sides of original length 1; at r=1/3 these coincide. In the gap parametrization gaps≤arccos(−M), sum 360°, these are the barycentre and a vertex.

At each base point (u,‖v‖) on the unit sphere allow **arbitrary** subsets of S² assigned to ±0,±1,±2. Each coordinate flip swaps its own pair and leaves the other four colours unchanged. A contact symmetry simultaneously permutes contact indices, transverse axes and colour pairs. For a regular triangle these are all six permutations; the extreme nonregular one retains only the swap of 1 and 2. At pᵢ use pair i; on the unit-distance cap opposite pᵢ forbid pair i. If the diameter threshold is strictly below one, the latter condition follows already from the former. The constraints concern the **cover** before breaking ties. We may include either sign on its own zero hyperplane by including both in the cover.

Represent a ray by w=abs(v) in the positive octant and a choice of group i. In the orbit under sign changes, the worst squared distance to another representative in group i is, in original units,

> r(‖Lu−L′u′‖²+(Lwᵢ−L′w′ᵢ)²+Σⱼ≠ᵢ(Lwⱼ+L′w′ⱼ)²). (1)

Indeed signs outside i may be reversed independently, and matching the sign in coordinate i is optimal. A choice which assigns the opposite sign on some positive representatives can be straightened: for matching labels across two sign orbits the i term previously used either the same difference or the larger squared sum. Relabelling each orbit to match never increases the worst distance. For all triangle symmetries apply (1) after transforming **one** representative and its label. Include pairs of a representative with itself. This is equivalent to checking all orbit pairs, by simultaneous isometry and relabelling. The formula also covers shrinking the points along their rays for thresholds ≥√r by separate convexity.

Thus on any finite set of representatives one Boolean variable per (site,group) suffices. Require a disjunction of its allowed groups and forbid each pair whose transformed worst distance exceeds the trial threshold. A negative clause may forbid a single variable. There is no need for an at-most-one condition: deleting surplus choices never hurts. This is a necessary test for the full equivariant cover. No finite success alone is a continuum proof.

## A forced pair without any round-cap assumption

In a regular triangle put u=−M p₀ and w=√((1−M²)/6)·(2,1,1). This is on the outer sphere and opposite p₀, hence must use group 1 or 2. Say 1. Reflect the contact plane interchanging 0 and 2 while fixing 1, interchange the transverse axes accordingly, and flip transverse coordinates 0,2. The common colour is unchanged. The plane squared difference is 3M² and the transverse squared difference is 18(1−M²)/6. Thus **T≥√(3r)**. For group 2 swap the roles of 1 and 2. In particular at r=1/3 this symmetry cannot prove strict diameter reduction, even for arbitrarily shaped angular cells. This obstruction does not rule out a choice breaking the contact symmetry.

The [finite numerical optimization](MAP.md) tests arbitrary choices on these orbits. The following continuum obstructions, not the numerical optima, are the claims for review.

## Stronger forced pair: cap vs adjacent bisector

At a regular triangle, let Aᵢ have u=−M pᵢ and w=√(1−M²)eᵢ. Group i is forbidden, so by swapping the two other axes *both* their groups occur. Let B₀ have u=−t p₀, w=√((1−t²)/2)(e₁+e₂), with t=M/√(2−M²)≤M. All these points are in the outer body. Whatever group B₀ uses, one of A₁,A₂ shares it, and that index is different from the chosen group. Independent signs force the transverse contributions to be opposite. Thus the negative dot in normalized units can reach

> Mt/2 + √((1−M²)(1−t²)/2) = √(2−M²)/2.

This t maximizes the displayed expression. Consequently

> **T≥√(r(2+√(2−M²)))**, i.e. .976398, .986998, 1.007519, 1.027235, 1.052438 approximately at the five requested radii.

This uses explicit exclusion of own colours from the opposite cap even when testing T above one. Without that constraint it implies at least min(1,the stated bound) provided the own pair labels the contact.

## Second forced chain (regular only)

Here is a stronger lower bound at the two low radii. Use normalized unit rays. In folded notation D=(0,0;1,1,1)/√3 belongs to all groups by permutation symmetry. Consider the four types D, Aᵢ as above,

> C=(−M,t;0,b,c), B=(−z/2,√3 z/2;p,0,p),

where t,b,c≥0, t²+b²+c²=1−M², z²+2p²=1, z,p≥0. Write P=√(1−M²), H=√3 M/2. Then for k=T²/(2r)−1 the following three simultaneous strict inequalities give a contradiction:

> 2p/√3>k, M²/2+Ht+Pb>k, Mz+(c−b)p>k. (2)

All four types lie on the sphere and inside all contact balls for these parameters: C has u·p₀=−M, u·p₂=M/2−√3t/2≥−M as P≤√3M; B has minimum projection −z/2≥−M. The first inequality prevents B from using group 1 by conflict with D. The second prevents C from using group 2 by conflict with A₁ (which uses group 2). C cannot use 0 because it is opposite 0. So C uses 1. B uses one of groups 0 or 2, hence both, by reflection. Apply the permutation of C taking its group 1 to 0 and its cap index 0 to 1. This transformed C conflicts in group 0 with B by the third inequality, including the loss bp from the common sign. This proves (2).

To find a near-tight obstruction numerically, use equality in the first two conditions. Thus p=√3k/2 and z=√(1−3k²/2). Among Ht+Pb=s=k−M²/2 put n=H²+P² and maximize c−b. Writing (t,b)=s(H,P)/n+λ(P,−H)/√n leaves λ²+c²=P²−s²/n; Cauchy gives
c−b=√((P²−s²/n)(1+H²/n))−sP/n
at the maximum when both t,b are nonnegative. Substitution and bisection predict regular lower bounds .982879 at .295 and .988459 at .30. Rational test cases will suffice; this does not assert optimality.

## Five-site obstruction for extreme triangles

**Certified conditional obstruction.** For the 2+2+2 family defined here, covering **all** three-contact shapes at a fixed r with T≤.99 is impossible throughout [.29553,1/3]. Even strict T<1 is impossible throughout [.305,1/3]. The five-site argument below gives [.29553,.31] and [.305,.31]; the regular obstruction √(r(2+√(2−M²))) exceeds one at .31 and increases thereafter. No conclusion for arbitrary six-partitions or for X-dependent selections follows.

Let P=√(1−M²), p₀=(1,0), p₁=(−M,P), p₂=(−M,−P). These yield valid unit-diameter triples after restoring the √r scale: p₀ is joined to both others by unit edges, the third edge is ≤1 and the origin is strictly enclosed. Use eight nonnegative parameters z,b,x,a,h,u,v,e from the table SITES in [witness.py](witness.py), first column r·10⁵, remaining entries in 10⁻⁷ units, interpolated linearly in r. Put

> y=M(1−x)/P, w=1−Ph/M,
>
> 2c²=1−z²−b², d²=1−x²−y²−a², g²=1−w²−h², f²=1−u²−v²−e²,

taking nonnegative roots. Consider five unit directions in folded coordinates:

| point | plane | transverse | forced group(s) in a putative cover at target T |
|---|---|---|---|
| A | (−M,0) | (P,0,0) | 1 and 2 |
| B | (z,0) | (b,c,c) | 1 and 2 |
| U | (x,−y) | (a,0,d) | 0 |
| V | (w,−h) | (g,0,0) | 2 |
| W | (−u,v) | (e,0,f) | none left |

All plane projections on contacts are ≥−M. For A,B this is immediate. U,V have projection exactly −M on p₁; it remains to check w≥−M. W requires u≤M and M+Mu−Pv≥0. The checker verifies these inequalities and reality of all roots. Since the symmetry swapping 1 and 2 fixes A and B in folded coordinates, either label of the swapped pair forces both. A lies opposite p₀. B cannot use 0 since sign flips on axes 1,2 would give squared distance 8rc². Hence the first two rows.

U and V cannot use 1, being on the opposite cap. U cannot use 2 by comparison with A. V cannot use 0 by reflection swapping 1,2, since their plane coordinates alone differ by 2h. Now W conflicts with U in group 0, with B in group 1 and with V in group 2. In order B/B, V/V, U/A, W/B, W/U, W/V the six required strict inequalities on negative dots are

> min(4c²−1, 2h²−1, Mx+Pa, zu+be+cf, xu+yv−ae+df, wu+hv+ge) > T²/(2r)−1.

Each follows by (1) with the appropriate sign flips. Contact assignment and independent sign equivariance are used essentially; full round-cap assumptions are not.

[The rational checker](witness.py) evaluates these six inequalities on closed subintervals of interpolation segments, recursively accepting both halves or failing. It uses exact fractions and outward square roots rounded to multiples of 10⁻¹⁴. It needs 49 leaves for T=.99, 18 for T=1. At .295, .30, .31, .32 the same proof checks respective lower bounds .989327, .995448, 1.006058, 1.015593. These are lower bounds under explicit cap exclusion even for target T≥1. Extending the .99 certificate down to .29552 or .295 fails the checks. No global barrier at the latter two values has yet been inferred.

## Refinements of the regular lower bound

1. **Three sites.** In (2) put b=0 and replace Ht+Pb+M²/2 by (t+√3 M)²/2−1. For if C uses 2, reflection fixing index 2 and interchanging 0,1 preserves its label group. The **own** transverse component c stays unchanged. Reflection of the plane across the p₂ line has planar distance t+√3 M since the unit normal is (−√3/2,1/2), so twice the projection equals √3M+t. The forced negative dot is therefore (t+√3M)²/2−1. All other implications are unchanged. At .295 the optimizer predicts .984314.
2. **Near-cap instead of cap.** For M≥√(2/5), replace Aᵢ's M in the stronger forced pair by √(2/5) and choose t=1/2 there. The previously forbidden own group would conflict with the contact pᵢ at squared distance 2r(1+√(2/5)). The comparison to B₀ gives exactly the same number. Thus T≥√(2r(1+√(2/5))), in particular .98968344… at .30.

## 1+2+3 · a stronger obstruction

**Claim.** For the regular triangle, the following split cannot achieve T≤.99 at **any** r∈[.295,1/3]. Even strict T<1 fails on [.3012,1/3].

Assign p₀ the singleton, p₁ the pair and p₂ the triple. All choices of the contact roles are equivalent here. Use transverse coordinates (s,X,Y) with C₂ reversing s and swapping pair labels, and D₃ rotating or reflecting the XY plane with the corresponding permutation of three labels (directions 0°,120°,240°). Each factor fixes the other labels. Impose **only** equivariance of the six covering sets under these twelve actions and use of the assigned labels at the respective contacts. Patches at any base point are otherwise arbitrary and may overlap. The result does not address broken equivariance. By a global change of coordinates, any orthogonal axial pair and regular perpendicular triple are covered.

### Certificate details

The proof is finite with algebraic points varying over closed intervals. [points19.dat](points19.dat) contains 17 blocks. Each header is a left endpoint r·10⁵; the next header, or 1/3, is the right endpoint. Both ends are included. Each block gives 19 records

> j, tag, σ, u, v, t, X, Y.

The last six entries are integers in billionths. Let J denote +90° rotation on the contact plane, pⱼ its unit contact of angle 2πj/3. Normalize the 4-vector (⟨(u,v),Jpⱼ⟩,t,X,Y) to obtain (λ,w) with w∈ℝ³. Set a=M when tag=j, else a=min(M,σ) for tag=−1. Use the site

> xᵢ=(−a pⱼ + √(1−a²) λ Jpⱼ, √(1−a²) w).

These are unit rays in the clipped body: their projection on pⱼ is −a≥−M; the other two are a/2±(√3/2)√(1−a²)λ. The checker verifies the latter inequalities when tag=−1; for tag=j they are automatic because M≥1/2. All images under the twelve actions are included.

Index colours 0,1,2,3,4,5 (singleton, pair, triple). For action index k=4d+2f+h, d=0,1,2, f,h∈{0,1}, apply the reflection Y↦−Y when f=1, **then** rotation by 2πd/3; reverse s when h=1. Thus triple index 3+b maps to 3+(d+(−1)ᶠb mod 3); swap pair labels when h=1. A line (i,A,j,B,k) in [cedges.dat](cedges.dat) always has k(B)=A.

- With j<19, forbid xᵢ=A and xⱼ=B simultaneously. In the actual cover, equivariance would put xᵢ and k(xⱼ) together in A. The checker proves 2r(1−xᵢ·k(xⱼ)) strictly exceeds the squared target. For i=j these are self-exclusions.
- With j≥19, j−19 is the contact bearing A. Forbid xᵢ=A. The checked site uses this contact as its index, and its squared distance to the contact is 2r(1+a). With tag=j−19 it equals one. Otherwise this is the minimum of 1 and 2r(1+σ), both sufficient for the indicated threshold; such non-forced tags are used only below the strict-diameter test.

If there were a cover, select any one label for each representative. Its images have the corresponding labels, even if a point is fixed and hence covered by multiple colours. The 146 necessary clauses have **no selection**. Thus no such six-partition exists.

[check19.py](check19.py) propagates singletons and branches over all remaining choices at a least-domain variable (15,031 nodes). Outward fixed-point enclosures in units of 10⁻¹² verify the geometric premises using the 17 closed intervals and 63 accepted leaves; both children of every bisection are required. Sines and cosines are algebraic; all square roots use integer floor and a one-unit enlargement. A right-end ceiling at 1/3 is used only for the interval arithmetic; the geometric M≥1/2 argument is restricted to the true domain. The local optimizations used to discover these directions are not trusted.

## Independent checks

- [recheck5.py](recheck5.py) recomputes the 2+2+2 argument by actual coordinate differences with the indicated sign changes and reflection. It uses 81 and 32 closed boxes, not the first check's dot bounds. Input parameters alone are shared with [witness.py](witness.py); fixed-point operations come from the separate 19-site verifier. Damaged starting radii .295 and .30 respectively fail as required.
- [recheck.py](recheck.py) independently verifies the 1+2+3 argument. It composes label permutations from generators, checks the finite clauses by Glucose4 and verifies distances at block midpoints by integer arithmetic with a Lipschitz bound, in 95 leaves. It rejects removing all contact clauses and rejects raising the first block target to .991 or 1.

Here is the error justification for the second 1+2+3 check. In each block a is constant or M, joined continuously, 0≤a≤.7. Thus each unit site has Lipschitz constant ≤ (1/(2·.295²))/√(1−.7²)<8.1. For the squared distance r‖x−y‖²=2r(1−x·y) the constant is at most 4+2(8.1+8.1)/3<16. Thus enlarging by 8 times the subinterval length from the midpoint suffices. For contact feasibility, a is nonincreasing, so the hardest projection test is at the right endpoint.

Rounding in [recheck.py](recheck.py) uses scale S=10¹⁴. Direction parameters are exact to this scale, basic sine/cosine errors are ≤1/S, and each floor contributes ≤1/S. In the 4-vector before normalization the only error is ≤3/S in the tangent component. The rounded squared norm is checked between 1/2 and 2, so the exact and rounded input lengths exceed .70. Normalization changes the unit vector by at most 2(3/S)/.70 < 9/S. Scaling by √(1−a²) uses an exact rational radicand with the rounded length and a square-root floor; each component error after scaling is ≤12/S. The final planar reconstruction has error ≤20/S per coordinate including the angle errors, and applying one more transverse isometry gives error ≤50/S per coordinate. Consequently both the contact-projection and squared-distance rounding effects are below the 10⁻⁹ allowance used there. All 17 blocks use the supplied coefficients as data, not floating-point optimizer output.

From this directory (only the independent SAT replay uses python-sat):

```sh
python3 witness.py
python3 recheck5.py
python3 check19.py
python3 recheck.py
shasum -a 256 -c SHA256SUMS
```

These are **obstructions to prescribed equivariance on enlarged bodies**, not obstructions to general six-partitions, contact-dependent cells with weaker symmetry, or Borsuk's conjecture. The narrow residue [.295,.29553) for the first family is not resolved by the 2+2+2 proof. Failed covering attempts are not negative certificates.
