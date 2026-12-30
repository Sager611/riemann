# Three obstructions to a strict diameter from convex equipartition

**Proved, pending review.** Write n≥4, m=n+1, diameter one, squared circumradius r. [Equalization](REDUCTION.md) does not by itself give a strict split. The examples below give **a bad equalizer**, not a failure of Borsuk. They do not rule out more asymmetric tests or selecting a good equalizer.

### 1. Shared chord, arbitrary mass

Fix any unit chord in K, an affine (n−2)-plane L containing it, and any absolutely continuous probability on K. Project perpendicular to L and take the angular law about its image, a point. The law has no atoms. All closed semicircles of mass ≤1/m contain a common ray in their interiors: otherwise their inward normals (a compact set) contain zero in their convex hull. By planar Carathéodory at most three such semicircles then cover the circle, impossible since 3/m<1.

Starting at that ray (arbitrary if there are no light semicircles), cut successive sectors of mass 1/m. Each angle is <π, else the sector contains a light semicircle, necessarily containing the starting ray strictly inside. These rays are the outer normals of a polygon: intersect the half-planes tangent to the unit disk with those normals. Gaps <π give boundedness and every inequality is active. The vertex normal cones are the sectors. Their pullbacks are power cells (maxima of affine functions) and all share the prescribed chord. In particular ten distinct endpoints cannot be assumed.

### 2. Symmetric choices, even with strict separation

For **every 1/4<r<(m−1)/(2m)** there is a width-one K with a cyclically symmetric full-rank power diagram, each cell strictly winning both ends of a different unit chord. Every invariant mass and every symmetry-preserving test equalize on these congruent cells.

Use the sum-zero space of ℝᵐ, qᵢ=eᵢ−**1**/m, cyclic shift T and reflection S:i↦1−i modulo m. Let P project onto the plane of cos(2πj/m), sin(2πj/m). Put

    w=(I−P)(e₀−e₁),   b=P(q₀+q₁),   z=w+εb.

Sw=−w and Sb=b. We have w₀=−w₁=1−4sin²(π/m)/m>4sin(π/m)/m≥|wⱼ| for j≠0,1. Thus no nonidentity shift sends w to ±w (negation would exchange 0 and 1). In the orbit of ±w only matching opposite pairs attain diameter. For sufficiently small ε>0, z₁ is still uniquely smallest and the two orbits of z,Sz still have only matching diameters 2|w|, with |z|²/(4|w|²)<r.

Set x=(1−t)q₀+tz, y=Sx. For 0<t≤1, subtract any competing squared distance from |x−y|². The result is (1−t)²A+2t(1−t)B+t²C with A≥0 by the simplex and C>0 as above. Expanding, B=zⱼ+z₋ⱼ−2z₁ for |x−Tʲx| or its reflected counterpart, and B=2(z₁₊ⱼ−z₁) for |x−Tʲy|, j≠0. Both are positive. As |x−y| never vanishes, choose 0<t<1 by continuity with |x|²/|x−y|²=r. Divide both orbits by |x−y|. They lie on the radius-√r sphere and average to zero, proving minimality.

The normal cone of b in the regular polygon Tⁱb lies between Pq₀ and Pq₁. Both Px=(1−t)Pq₀+tεb and Py=(1−t)Pq₁+tεb lie strictly inside it. The scores with slopes Tⁱ(b+ηq₀), intercepts zero, still win strictly for the matching pairs when η>0 is small. They have full rank since P(I+T)+ηI is invertible: on the first plane T has nonreal eigenvalues, elsewhere the map is ηI.

Adjoin the concentric ball of radius 1−√r and take a maximal diameter-one extension, of constant width one by the Euclidean completion theorem. The inner ball forces containment in the outer ball. Its Minkowski mean over the m shifts preserves the endpoints, containment and width (support functions average). This is K. At r=1/4 use the ball and equal sectors sharing a diameter. At the Jung endpoint use the simplex pairs qᵢ,qᵢ₊₁ scaled to unit length and slopes Tⁱb, completing as above. These endpoint examples allow ties.

### 3. Up to n−3 arbitrary marks

For **1/4≤r≤1/3**, rotate the unit Reuleaux triangle around a median in ℝⁿ and interpolate by Minkowski means with a concentric radius-1/2 ball. Every meridian projection of the solid is the triangle of arcs by reflection symmetry and convexity, hence width is one. The generating triangle forces radius 1/√3 and its circumball contains the arcs. Continuity gives every stated r.

After fixing any n−3 points, a transverse two-plane remains perpendicular to all their transverse components. Regular m sectors there, extended constantly along the complement, share the axial unit chord and are transitively permuted by a rotation fixing all marks. Thus all choices intrinsic to the marked body admit δ=1, including a mass near a single chosen contact and distances or centroid norms relative to it.

**Dimensions 5–8.** The same constructions work for 6, 7, 8, 9 pieces respectively, with strict symmetric upper endpoints 5/12, 3/7, 7/16, 4/9 and 2, 3, 4, 5 marks at 1/3. For six pieces the arbitrary-count theorem supplies four masses and one functional, not necessarily a single power diagram; our bad diagram itself is a power diagram. For the other three prime powers one has one mass, diameter and respectively 4, 5, 6 further tests.