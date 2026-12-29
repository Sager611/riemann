# Six-deficit mesh gate

[Exact shape region](../borsukanchor4/REGION.md). Write b for the sum of six **squared** edge deficits, S for the anchors' own squared minimum radius and a=16(.375−s), B=a/(1−a/2). At s≥.357, b≤a suffices for S≥s and b≤B is necessary. A high-radius shape has all four weights positive. Radius is derived; it is not a seventh coordinate. The caps use the anchor centre as origin, but the lens has **no ball at √S**. Only τ≥−.5 after choosing the sign from X.

## First count

[Count script](count.py). Grid cells [w kᵢ,w(kᵢ+1)] with kᵢ≥0 and full side w, identified under vertex permutations. Let N=Σkᵢ. A tile intersecting .357≤S≤.363 must have Nw≤B(.357) and (N+6)w≥a(.363). Conversely, Nw≤a(.357) and (N+6)w≥B(.363) suffice for intersection: the straight diagonal crosses the shell. Indeed along a ray in b up to B(.357), the inverse matrix is positive definite with positive balance and S is continuous; beyond that bound it suffices to truncate at the bound. Count orbits exactly for either integer range via Burnside: each permutation fixes vectors constant on its edge cycles, with generating function ∏(1−x^length)⁻¹. Boundary tiles count, including stabilizers.

| Full w | At least | At most | Allowable CPU s/tile for 50 CPU days |
|---:|---:|---:|---:|
| .040 | 120 | 195 | 22154–36000 |
| .030 | 304 | 689 | 6270–14211 |
| .020 | 1963 | 3668 | 1178–2201 |
| .015 | 8191 | 17286 | 250–527 |
| .010 | 57174 | 141470 | 30.5–75.6 |
| .005 | 2655338 | 7068246 | .61–1.63 |

This is a count for *uniform* subdivision. It overprices easy cells when the tolerance is strongly nonuniform. The shell's labelled volume alone, ≈8.32·10⁻⁷ from subtracting radial estimates, does not account for boundary overhead.

## Eliminate all 64 corners

Use **site-affine coordinates**. Let pᵢ be the four anchors and take their unweighted centroid as the mesh origin. For any horizontal vector use four coefficients u with sum zero, representing Σuᵢpᵢ, and one vertical height h. The inner product of two such vectors is

    B_D((u,h),(v,k)) = hk − ½ Σ_{i<j} Dᵢⱼ(uᵢvⱼ+uⱼvᵢ),

where Dᵢⱼ=1−δᵢⱼ. This follows by cancellation of squared norms. The Gram depends **exactly linearly** on the six distances. No trigonometry, square roots, interpolation remainder or 64-fold check is needed. A vertex at squared distance ≤T² from every other vertex of its colour and from zero throughout the tile is sufficient. A piece at a site p is outside its unit ball if a fixed coefficient normal e satisfies

    2B_D(e,y−p) ≥ 1 + B_D(e,e)

for all its vertices y, by completing the square or Cauchy. The cap just needs height ≤−.5. Every test is affine; choose each scalar endpoint by sign of the coefficient. If Cartesian motion performs better, a rigorously bounded alternative is needed; these tests are sufficient, not necessary. Centre-only distances may be used for optimization but not proof. For a fixed complex, the coefficient map carries the same degree across all feasible shapes by invertible linear change of coordinates.
## Measured gate

**No run.** The one-short-edge point S=.357 does not admit any passing whole-body box, even of zero width, by [BARRIER.md](BARRIER.md). Hence the requested full-shell coverage is mathematically impossible under this method. The entire family 1/3 < S ≤ .359028 is blocked, including lower .003 steps .354, .351, .348, .345, .342, .339 and .336. This does not block a method using more information about X.

Largest regular pilot closed box attained: **.0002985 per coordinate each side**, full w=.000597. Replacing the nominal .02 margin with this width makes the uniform grid 646,978,586,980–1,852,643,761,051 orbits. This is a sensitivity calculation, not an assertion that all shapes have the same tolerance. An independent replay of the archived pilot costs ~.15 CPU s per checker here; even just ~.30 s per tile is ~2.25–6.43 million CPU days. Search and initial mesh fitting were orders of magnitude slower than checking. At w=.020 the same two-checker cost would have been only .007–.013 days; it is the assumed tolerance that fails.

### What the sample missed

Both pilots start from the [archived 16,000-point labels](../borsukanchor4/MAP.md). Those labels achieve .970 and .982 on their **finite** sets at S=.357. The regular one was transported to .360 and smoothed on the full spherical mesh. For the one-short case the closest tested zero-width residual was still about 1.0076. Explicitly sampling intersections of unit spheres revealed adjacent long-edge anchors with a high-chromatic common neighbourhood. Those intersections have zero measure under ordinary sampling. Their exact obstruction supersedes mesh fitting failures. Only the regular mesh is a positive certificate.

