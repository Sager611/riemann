# 4 · Two arbitrary fans, and a reduction for three

**Proof for review.** For every two centred regular fans in ℝ⁴ there is a diameter-one set in the .3 squared-radius ball with a unit chord in a closed cell of each. This also holds for three fans unless **every** pair of their codebooks satisfies the density condition below. A common rotation cannot change this obstruction (rotate the set too). This tests the existence of a compatible family, not the choice of a good rotation for a fixed set.

A codebook consists of the ten vectors −P1_A/2 in the sum-zero space, A a pair of the five coordinates. Here P is orthogonal projection. Their squared norms are .3, and two are at unit distance iff their index pairs are disjoint. They then share a closed winner cell at the omitted index. Thus the chord graph in each codebook is Petersen. For the normalized codewords, distinct dots are 1/6 and −2/3. Mark cross-book **conflicts** for distances >1, equivalently normalized dot <−2/3.

- Any point of one book conflicts with at most two of another. Three would give a sum of norm >2 by projecting, but squared norm ≤3+6/6=4. Two conflicting neighbours of a point cannot be a chord because their sum would have norm √(2/3)<4/3.
- No cross conflict graph contains K₂,₂: each pair-sum has norm at most √(7/3) but their dot would be <−8/3.
- After choosing any chord in one book, at least six vertices of a second survive, inducing at least 15−4·3=3 chords. This proves the two-fan claim. If a centred support is required, adjoin three equilateral contacts of squared norm .3 **only when compatible**; this argument by itself asserts containment, not prescribed contacts.

### Three books

Suppose a chord of A conflicts with at most two vertices of C. At least six vertices T of B and eight vertices U of C survive; trim to exactly six and eight. Suppose no compatible chord pair remains. For every chord in T its neighbours in U must meet all U-chords. Thus exactly four distinct neighbours are hit: at most four by degree, at least four since an independent set in Petersen is an intersecting family of pairs of size ≤4. Equality in the latter occurs only for a star (if there is no common index one has at most a triangle).

At most two full stars lie in U since their centres must avoid the two deleted pairs. Hence the four neighbours are the complement in U of one of at most two stars. These complements, if two, meet in exactly one vertex since the stars have union of size seven. A vertex of T in two chords forces the *same* complement on both, since its own two neighbours belong to both. The other endpoints would then have the same two neighbours, an impossible K₂,₂. Thus the chords of T form a matching, necessarily of size three. One vertex of U lies in every chosen complement, forcing conflict degree at least three, also impossible.

So in an unblocked triple, in every ordered pair of books every chord must exclude ≥3 vertices. In particular every vertex has degree ≥1 and degree-one vertices form an independent set. This forces at least 16 conflicts in each of the three cross graphs. The remaining dense case is open.

### Numerical test

[Reproduce](fans.py) with NumPy and SciPy: `python3 -B fans.py 1000` finds simultaneous rigid blockers in 1000, 1000, 1000 and 77 out of 1000 independent frame families of sizes 2,3,5,12. Rigid enumeration is exhaustive within its menu; distances use floating point. `python3 -B fans.py menu` uses the first 16 twelves of a separate panel and [tilted chords](../borsukrot4/phases.py), with 5,000 nodes per case. It finds blockers in 0 at r=.30001 and all 16 at .305, .30922 and .32. A miss is inconclusive. The additional 12-fan witnesses are numerical, not claims about arbitrary families. The .305 examples are consistent with the small-radius theorem: an adversary can hit a fixed short list while other rotations remain good.