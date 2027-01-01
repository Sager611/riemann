# Ten support points do not suffice

**Theorem for review, finite inequalities checked by integer intervals.** Let K be the solid of revolution of a Reuleaux triangle of side 1 around a median in ℝ⁴, and Kₐ=aK+(1−a)B(0,1/2). Let U count, for a centred regular simplex frame, the closed winner cones that individually admit a unit chord compatible with the **ten support points** in the frame and opposite directions and the containing ball. Let J count the largest number that admit such chords *simultaneously*, imposing all pairwise distance constraints.

- **Blend, a=4/5:** U≥2 for every frame, hence J≥1 for every frame. Squared radius (.1+.8/√3)²≈.315709376.
- **Pure, a=1:** Pr(U≥2)>1100 Pr(U=0). Squared radius 1/3.

Thus for the blend **every** positive integrable weight satisfies E[w(1−U)]<0 and E[w(1−J)]≤0. For the pure body the first assertion holds whenever sup w≤1100 inf w, including weight C, clipped to [.05,20]. This closes the ten-point test, even with arbitrary dependence on the tangent vectors. It says nothing against W for the true number B of bad cells, or against stronger local data including prescribed contacts.

## Body and witnesses

K has constant width one: by meridian reflection and convexity the projection onto each meridian is the original constant-width triangle of arcs. Its squared circumradius is 1/3 since the generating vertices force the circumball and their arcs lie inside. Minkowski averaging preserves width one. The outer radius R=a/√3+(1−a)/2 is attained along the same three radial directions whose sum is zero, so it remains minimal. Centre at 0, with unit axis q pointing to a generating tip. Work in the sum-zero space of ℝ⁵; P subtracts the mean of the five coordinates. Take pᵢ=Peᵢ/√.8. The closed cone Cᵢ consists of vectors attaining their maximum coordinate at i. For every pᵢ the two support points in opposite directions differ by pᵢ since width and diameter both equal one.

For prescribed axis q and p equal to the sign of pᵢ having t=p·q≥0, the pair of support points is z,z−p where

    t≥√3/2:  z=q/√3;
    t≤√3/2:  z=p−q/√12−(p−tq)/(2√(1−t²)).

Indeed these are the axial vertex with its opposite circular arc, or the opposite rim vertex with its unit arc in the meridian of p,q. They agree at the switch and give the same unordered pair at t=0. These formulas give the pure body supports. For Kₐ replace z by az+(1−a)p/2 and retain z−p as its opposite. Write X(q) for all ten points. For a feasible chord in Cᵢ it suffices to find two points in

    Cᵢ ∩ B(0,R) ∩ ⋂_{x∈X(q)} B(x,1)

more than one apart. Move one along their segment until the distance equals one. This preserves all inequalities by convexity. The extended set has diameter one and can even be completed inside this ball by first adjoining the concentric radius-(1−R) ball. This argument does not assert preservation of the *minimum* radius under such a completion. The test only prescribes the ten support points and containing ball.

**Continuity estimate.** At fixed pᵢ both support points vary by at most a·angle(q,q′)/√3. In a meridian containing p the angular derivative has norm √(1/12+1/4) in the second branch (orthogonal components); transverse to that plane its norm per unit speed is |−1/√12+t/(2√(1−t²))|≤1/√3. These images are orthogonal. The first branch has derivative norm 1/√3. Integrate along a shortest arc, matching endpoints by their fixed maximizing signs across t=0; the ball summand is constant for each fixed sign, so velocities acquire the factor a. Arcs lying in switch loci follow by continuity.

## Reduction to three parameters

The body is invariant under every orthogonal transformation fixing q. With frame fixed and q uniform on S³, sorting its five coordinates does not change U. The sorted chamber is parametrized by

    s=(0,a,b,c,1),   0≤a≤b≤c≤1,   q=Ps/|Ps|.

This covers every sorted axis by shifting and rescaling. Haar measure pulls back to constant times |Ps|⁻⁴ da db dc. Indeed the Jacobian of radial normalization in dimension four uses the determinant of Ps and its three derivatives, divided by |Ps|⁴. That determinant is constant and nonzero (the last coordinate before projection is 1, the first is 0). The common factors, chamber multiplicity and initial tetrahedral volume cancel.

Split the parameter tetrahedron at the midpoint of its longest edge, ties lexicographically by larger vertex index first then smaller (both ascending). Each child has half its parent's volume. For a leaf of depth d with vertices sⱼ, let q₀ be the normalized projection of the affine centroid. Define

    L=minⱼ q₀·Psⱼ,    H=maxⱼ |Psⱼ|²,     c₀=minⱼ q₀·Psⱼ/|Psⱼ|.

By convexity and triangle inequality L≤|Ps|≤√H and q₀·q≥c₀>0 throughout the leaf. The support points therefore move from their central values by at most

    δ=a√((c₀⁻²−1)/3),

using angle≤tan(angle). Each leaf claiming one or two distinct labels gives two rational vectors per claimed label. The checker verifies membership in the cone and ball, distance >1 between vectors, and distances <1−δ from every central support point. Thus those labels count over the **entire** leaf.

## Certificate

[search.cpp](search.cpp) proposes the partition and witnesses by floating-point cuts. It is not trusted. [verify.cpp](verify.cpp) reads the preorder tree, reconstructs the tetrahedra and checks the inequalities from scratch. Tags 0,1,2 denote unclaimed, single, double leaves. Tag 3 bisects. For each label k store four nonnegative coordinate gaps in units 10⁻⁹ (unsigned little-endian 32-bit); place zero at k and project the negative gaps to the sum-zero space. A double claim must use distinct labels.

All interval endpoints are integers in units 2⁻⁴³; division is rounded outwards and square roots use integer bisection. The input coordinates are dyadics, exact up to depth 23. Intermediate fixed-point products fit signed 128-bit arithmetic (operands capped at 10⁵·2⁴³); the centroid's sign and switch comparisons use integers before normalization. The verifier rejects truncation, appended bytes, depth or node overruns and malformed witnesses. The reproducer regenerates the tree rather than trusting a stored search log.

The blend certificate has 7,567 nodes and **3,784 double leaves**, no exceptions. The verifier rejects any unclaimed or single leaf in this mode. For the pure body we only need the mass comparison:

| Bound | Leaves | Sum in units 2⁻⁴³ |
|---|---:|---:|
| Unclaimed, upper mass Σ 2⁻ᵈ/L⁴ | 4,615 | ≤8,451,776,624 |
| At least one, no reward counted | 16,704 | — |
| At least two, lower mass Σ 2⁻ᵈ/H² | 4,537 | ≥9,343,214,883,346 |

Dropping the common normalizing constant, the last row exceeds 1100 times the first. Since only unclaimed leaves can have U=0, this proves the theorem. To reproduce, run `bash certify.sh`. Exact numerical totals can vary with proposal order; only the checked inequalities matter.