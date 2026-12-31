# 1 · A sharp cutoff for counting large normal cones

**Proof for review.** For a Euclidean constant-width-one body K in ℝ⁴ write N(x)⊂S³ for the outward unit normals at x∈∂K. Radius means the least angular radius of a spherical ball containing N(x), not its inradius. Put α=arccos √(2/3)≈35.264°.

- At any ε≤α, one such K can have continuum many disjoint N(x) of radius ≥ε.
- At any α<ε≤arccos √(5/8) their number is at most 3π/(2√(5/8)·(2/3−cos²ε)^{3/2}).
- Larger radii are impossible.

**Example.** In orthogonal planes take a radius-1/2 circle C about zero and two points y,z of norm √3/2 and mutual distance 1. Their union has diameter one. Extend to a maximal diameter-one body (the Euclidean completion theorem gives constant width). For each x∈C the three unit normals 2x, x−y, x−z have pairwise dot 1/2. Their average has norm √(2/3), so any enclosing cap has radius ≥α by dotting its centre with the average. Width makes the support point of any direction unique: its distance to an opposite support point is at least one, so equality forces their difference to be that unit vector. Distinct N(x) are disjoint.

**Upper bound.** For u∈N(x), x−u belongs to K by width. Thus u·v≥1/2 for normals in the same cone. Let q be nearest to 0 in conv N(x); q≠0 and q·u≥|q|² for every u. The least enclosing radius equals arccos |q| by testing q/|q| and averaging. Its exposed contact face lies in the affine three-plane q·u=|q|². Thus q is a convex combination of at most four normals there; with weights λᵢ,

    |q|² ≥ (1+Σ λᵢ²)/2 ≥ 5/8.

For radius ≥ε>α, four affinely independent normals are necessary. Their tetrahedron lies in the three-plane. Every point z of its boundary uses at most three normals, so |z|²≥2/3 and |z−q|²≥2/3−cos²ε. The tetrahedron contains the three-ball of that radius's square root about q. The cone from 0 to this ball lies in the unit four-ball and consists, off 0, of positive multiples of normals in N(x). Its volume is at least √(5/8) times the three-ball volume divided by four. Sum the disjoint volumes and use π²/2.

**Opposite ends.** Suppose u=x−y is a unit chord. Write v∈N(x), w∈−N(y). Since x−v and y+w belong to K,

    |u−v−w|≤1  ⇔  (v−u)·(w−u)≤0.

For angles θ,φ>0 from u the projected unit tangent directions therefore have dot at most −tan(θ/2)tan(φ/2). This constrains opposite cones locally; it does not bound the number of large thin cones.

**Cover equivalence.** A partition into five strictly smaller-diameter sets gives five closed antipode-free sets on S³ by taking unions of N(x) on the compact closures of the boundary classes. Conversely thicken such closed sets slightly to antipode-free open sets. By closedness of the normal graph the points whose entire cone lies in each open set form an open cover of ∂K; shrink to a finite closed refinement indexed by the same five labels. Each compact class excludes diameter one by the opposite-normal test. Assign the interior to the same five labels by radial extension from an interior point o: the diameter of each cone over a class is bounded by the maximum of the class diameter and the farthest distance from o, both <1. This avoids assuming that containment in a closed spherical set is closed under limits of singular points.