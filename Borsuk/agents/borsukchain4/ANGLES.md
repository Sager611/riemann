# Exact least free angle (pending review)

Let R=√r, .322≤r≤1/3, T=.9999, .27≤g≤.30. Define A=acos(1−1/(2r)), q=(.5−r)/R, H²=r−q², M=√(H²−g²), B=2A−π and δ=atan(M/q). Then the **infimum over all triangles** of transverse angles of long pairs with both heights ≥g is

> φ = acos C,   C = [r−T²/2 + (r−g²) cos(2δ−B)] / g².

All bearings and gaps below are radians. Contacts are planar, centred at 0, of common norm R with the origin in their convex hull. Every gap between successive contact rays, hence between their negatives, is at most A. Indeed every such gap is ≤π by convexity and the chord length is ≤1. We have π·2/3≤A<124°, B≥60°, and q/R=−cos A.

**Envelope.** We adapt the negative-ray argument of [the active-angle estimate](../borsuklevel4/PROOF.md#uniform-active-angles-for-322r13) and optimize the cosine quotient also when it is negative. At height h and planar length x (x²+h²≤r) the planar direction must stay at least
> d=acos min(1,(1−r−x²−h²)/(2Rx))

from every negative contact ray by the contact distance bound. Take d=0 at x=0, assigning an arbitrary direction there. We have d≤acos(q/R)=π−A≤60°. For a second point use k,y,e instead of h,x,d. The planar angular separation is ≤min(π,2A−d−e). Indeed any two of three distinct chambers share a boundary ray; each point is within A minus its exclusion angle of this ray. For points of the same chamber even A−d−e suffices. Thus half the squared distance at transverse cosine c is at most
> (x²+h²+y²+k²)/2 + xy cos θ − hk c,   θ=max(0,d+e−B).

**Saturation.** This expression increases with x and y at fixed heights. Outside θ>0 this follows directly. Inside, 0<θ≤d,e and x cos d=(1−r−x²−h²)/(2R), so
> ∂ₓ(x cos θ)=sin(d−θ)/sin d − (x/R) sin θ/sin d ≥ −x/R.

The derivative of the full bound is therefore at least x(1−y/R)≥0. Continuity handles transitions. Set x=√(r−h²), y=√(r−k²) in the upper bound.

**Heights.** Write D=T²/2−r>0. Now the cosine of a long pair must be smaller than (xy cos θ−D)/(hk). Suppose x≤y, so d≤e and h≥k. If θ=0, increasing x along the sphere increases this last quotient whenever x>0 and y>0: the derivative has sign ry−Dx>0. When θ>0 put X=√(x²−q²), Y=√(y²−q²), so h²=H²−X² and k²=H²−Y². Then
> xy cos θ = (q²−XY) cos B + q(X+Y) sin B.

The derivative of the quotient with respect to X has the sign of
> H²(q sin B−Y cos B)+X(q² cos B+qY sin B−D).

This is affine in X on [0,Y]. At 0 it is nonnegative since e≤B. At X=Y it equals
> q sin B (H²+Y²) − [(H²−q²) cos B+D]Y.

It suffices to have 2Hq sin B≥(H²−q²)cos B+D. Write t=q/R=−cos A∈[1/2,89/161]. Then H=R√(1−t²), sin B=2t√(1−t²), cos B=1−2t². The inequality reduces to
> r[8t²(1−t²)−1] ≥ D.

In fact the left side is ≥r/2, which suffices at r=1/3; for the full band use D/r=T²(1+t)−1<t and 8t²(1−t²)−1≥t (equality at 1/2 and derivative 16t(1−2t²)>1 on the interval). Thus increasing the smaller projection to the larger never decreases the quotient. On the diagonal increase both together by the same derivative argument, including the zero-projection case by continuity. This proves the claimed upper bound C since at x=y=√(r−g²) we have 2δ>B (equivalently q/√(r−g²)<cos(B/2)=√(1−t²), immediate from the parameter ranges).

**Sharpness.** Choose the two-maximal-gap extreme contact triangle, with consecutive gaps A,A,2π−2A. About the negative ray common to the two largest chambers choose planar directions ±(A−δ), lengths √(r−g²) and heights g. Each lies at least δ from every negative ray (δ≤A/2). Their separation is 2A−2δ<π. The envelope is attained. Choosing c=C gives distance T, and decreasing c slightly gives long pairs of length ≤1. The extreme contacts attain diameter one; the ball and contact constraints hold by construction. Indeed −1<C<1: by the monotonicity below, .90≤2t(H+M)<.96 (check at t=.5,g=.30 and t=.553,g=.27 by squaring), so T²−4g²<4t²(H+M)²<T².

## Exact least common-owner angle (pending review)

Let t=q/R, η=(1−T²)/2<.0001, L=−cos(3A/2), U=q/L, K²=r−U². The infimum of the transverse angle for a long pair sharing its nearest contact with both heights ≥g is
> ψ = acos(−t+η/K²).

Here L>.99 (180°≤3A/2<186°), .28<q≤U<.33 and K²>.21. For planar lengths x,y and heights h,k let u=r−x²−h², v=r−y²−k². Their planar separation β is at most A: both projections belong to the owner's sector bounded by the adjacent contact bisectors, each at most A/2 away. Assign zero projections a direction in this sector. Write z=A−β. For transverse cosine at least −t+η/K², the half squared distance is at most
> 1/2 − (1+t)(u+v)/2 − t[(x−y)²+(h−k)²]/2 − (cos β−cos A)xy − ηhk/K².

Suppose it exceeds 1/2−η. Then hk<K², u+v<.0002, |x−y|<.02. Since one of h,k is <K, one of x²,y² exceeds U²−.0002, so x,y>.25. Therefore cos β−cos A<.0016. This forces β>π/2; then cos β−cos A≥.8z by the sine bound on [π/2,A], whence z<.002.

The projections must now be on opposite sides of the owner ray with deviations ≥A/2−z. Each of the two neighboring contact gaps is at least A−2z. The angle measured via the owner from the first site to the opposite-side contact is in [3A/2−3z,3A/2]. The same holds for the second site. By the 1-Lipschitz bound on cosine, the contact inequality gives
> x(L−3z)≤q+u/(2R),   hence   x−U≤u+2z,

using L−3z>.984, R>.567, U<.33 (in the z coefficient one needs 3U≤L−3z; use q<.315 and U<.319). Likewise y−U≤v+2z. Since x+U<1, K²−h²≤2u+2z, and likewise for k. By hk≥min(h²,k²), η(1−hk/K²)≤.001(u+v+z). This cannot strictly exceed (1+t)(u+v)/2 + .8xyz, a contradiction.

For sharpness take the two maximal gaps adjacent to the owner, the two projections of length U on its two bisectors at ±A/2, and heights K. The opposite-side contact tests are equalities, and the owner formula above attains equality at the indicated cosine. First move the cosine slightly down for distance strictly between T and 1. Then shrink both planar lengths slightly, keeping heights fixed. Every contact distance becomes strictly below one by convexity (at zero projection its square is K²+r<1); keep the designated length in (T,1) by continuity. Only now turn the projections toward the owner by a sufficiently small positive amount to preserve all strict inequalities. This gives strict ownership with angle arbitrarily close to ψ. The extra perturbation resolves ties even for fixed priority.


## Monotonicity

For fixed r, increasing g shrinks the admissible set, so φ cannot decrease. With t=1/(2r)−1 we have H²=(1−t)/2 and
> C=1+[4t²(H+M)²−T²]/(2g²),

because the half planar chord in the sharp configuration is √(r−g²) sin(A−δ)=t(H+M). Differentiating t(H+M) in t gives (H+M)(1−t/(4HM))>0 since H>.47, M>.36, t<.553. Thus φ increases with r **at fixed g**. For ψ, L²=(1+3t−4t³)/2 and U²=rt²/L². On [1/2,89/161], |dr/dt|<.23, |(L²)′|<.4, L²>.98. Hence |(K²)′|<2 by the product rule and d(−t+η/K²)/dt<−1+2η/.21²<0. Thus ψ decreases with r.


## Certified bounds and implications

[Exact rational table](../helpers/arctable/TABLE.md) and [checker](../helpers/arctable/check.py). Angles in degrees rounded outwards. For the [safe gates](../helpers/arclow/PROOF.md):

|r|g|φ|ψ|lower bound on triples in a failure|
|---|---:|---:|---:|---:|
|[.322,.3277]|.300|(77.36,84.23)|(121.69,123.53)|5|
|[.3277,.331]|.290|(82.81,88.47)|(120.67,121.70)|5|
|[.331,1/3]|.285|(88.08,92.74)|(119.97,120.68)|6|

Each row imposes the lower count by summing the three edge advances in [the winding formulation](PROOF.md#winding-formulation-proved-reduction). The choice of g can be made from either adjacent slab at a common endpoint. These are sharp individual infima, not joint infima on a compatible collection. Even the upper endpoints in each row give 2φ+ψ<360°, so the three separate angles alone cannot settle C.

