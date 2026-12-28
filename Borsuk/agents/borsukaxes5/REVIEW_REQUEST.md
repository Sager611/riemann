# Review request · barriers for signed transverse cells

Please review the two **family-specific** lower theorems below. The full proofs, including coordinates, group actions, sign conventions, rounding bounds and certificate replay, are in [PROOF.md](PROOF.md). The [map](MAP.md) is numerical and not an input. T is a diameter target in original units and r is squared circumradius. The rules apply to the entire outer body, not only to a diameter-one subset.

Work at unit circumradius scale, with contact vectors pᵢ∈ℝ² and transverse ℝ³. The body is cut out by the unit ball and the three balls of radius 1/√r at the contacts. A unit vector (u,v) belongs iff u·pᵢ≥−M for all i, where M=1/(2r)−1. Use equivariant covering cells, allowing overlapping memberships and arbitrary angular patches.

## 2+2+2

**Claim.** With pair i used at pᵢ, omitted on the opposite unit-distance cap, independent transverse sign flips swapping their own colour pairs, and contact permutations acting simultaneously on axes and labels, T≤.99 cannot hold for all shapes at any r∈[.29553,1/3]. Even strict T<1 is impossible throughout [.305,1/3].

Proof. Two sites sharing a group can be compared after sign flips to make the group's colour agree while all other transverse signs are opposed. Thus even if the group coordinate has opposite sign to the chosen label on one site, replacing its contribution to squared distance by the **squared difference of magnitudes** gives a lower bound.

Use the extreme triangle p₀=(1,0), p₁=(−M,P), p₂=(−M,−P), P=√(1−M²). The parameters z,b,x,a,h,u,v,e from [witness.py](witness.py) vary linearly on closed intervals. Take y=M(1−x)/P, w=1−Ph/M. Set c,d,g,f nonnegative so the following are unit vectors:

> A=(−M,0;P,0,0), B=(z,0;b,c,c), U=(x,−y;a,0,d), V=(w,−h;g,0,0), W=(−u,v;e,0,f).

U,V are opposite 1, A is opposite 0. Membership of the other points follows from the parameter signs and w≥−M, u≤M, M+Mu−Pv≥0. The checker verifies these and that

> min(4c²−1, 2h²−1, Mx+Pa, zu+be+cf, xu+yv−ae+df, wu+hv+ge)>T²/(2r)−1.

A uses both 1 and 2 by the swap symmetry. B cannot use 0 by its own sign images (first term), so it too uses 1 and 2. V cannot use 0 by its contact reflection (second term), so uses 2. U cannot use 2 by A (third term), so uses 0. Finally W cannot use 1,0,2 by B,U,V respectively (last three terms). The rational check requires 49 leaves for .99 on [.29553,.31] and 18 for 1 on [.305,.31]. [recheck5.py](recheck5.py) checks the same intervals via actual coordinate differences.

Above .31 take a regular triangle. Sites Aᵢ=(−M pᵢ,P eᵢ) must use both other groups by contact symmetry. B₀=(−t p₀,√((1−t²)/2)(e₁+e₂)) with t=M/√(2−M²) shares a group with A₁ or A₂. The attainable negative dot between them is at least Mt/2+P√((1−t²)/2)=√(2−M²)/2. Thus T≥√(r(2+√(2−M²)))>1 at .31 and thereafter. This proves the claimed all-shape obstruction, with [.295,.29553) still unresolved.

## 1+2+3

**Claim.** At the regular triangle, T≤.99 is impossible throughout [.295,1/3]; even strict T<1 is impossible on [.3012,1/3]. The singleton, pair and triple are used at their respective contacts. Only require equivariance under reversal of the pair axis and the independent dihedral action permuting the triple in the perpendicular plane. Every assignment of the three roles to regular contacts is equivalent.

Proof. Select one label in each of 19 representatives whose orbits are in the body. A representative assigned A has all its group images in their corresponding labelled cells, regardless of ties. [cedges.dat](cedges.dat) gives 146 necessary prohibitions. Each either excludes a label by the distance to the associated contact, or excludes simultaneous assignments at two representatives because a given group action sends the second label to the first and brings their site distance above the allowed diameter. The finite list has no satisfying assignment: [check19.py](check19.py) propagates units and tries every surviving label at a least-domain site (15,031 search nodes).

For existence, [points19.dat](points19.dat) gives explicit coordinates varying with r on 17 closed intervals. For each row, normalize the specified rational tangent data in the four-dimensional orthogonal space to contact pⱼ. Call the resulting unit vector v. Set the site to −a pⱼ+√(1−a²)v, where a is either M or the lesser of M and the indicated constant. It is unit, its projection on pⱼ is −a and the other two projections are bounded below by a/2−(√3/2)|y|, with y the plane-tangent component of the site. These are ≥−M by direct interval tests (automatic when a=M). All assigned group actions preserve the body. Contact comparisons reduce to 2r(1+a); the opposite case is exactly one and forbids sharing for T<1. The other comparisons use 2r(1−x·y) after applying the indicated action to y. Outward fixed-point arithmetic verifies all prohibitions in 63 closed leaves. The independent [recheck.py](recheck.py) uses midpoint evaluation, a derivative bound of 16 on squared distances, different label-permutation logic and Glucose4; it needs 95 leaves. Damaged threshold and contact checks fail.

**Review focus:** verify the precise symmetry assumptions, sphere/contact scaling, five-site forcing, all 19-site orbits including stabilizers, and the change from ≤.99 to strict <1. None of the claims excludes weaker symmetries or arbitrary six-colourings.
