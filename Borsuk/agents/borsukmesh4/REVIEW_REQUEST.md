# Review request: whole-lens obstruction and one regular pilot

Please prioritize the elementary obstruction. Audit the one-short family, signs under the two squarings, the reduction from five labels to a circular 3-colouring, monotone extension and the distinction between Ω and X. Test the positive-volume perturbation separately. For the regular pilot, check the common face subdivision, mod-two ray degree, interpolation of supports, integer bounds, deficit endpoint signs and mutations. Neither assertion relies on numerical mesh fitting.

- Negative scope: the *whole* four-anchor unit-ball intersection cut only by a half-space, not the diameter-one problem or a body additionally cut by an enclosing ball.
- Positive scope: a single six-parameter grid box at .360, not shell coverage. See [COUNT.md](COUNT.md) for the conditional cost calculation.

Full arguments:

---

# Fixed four-anchor mesh obstruction through S = .359028

**Theorem.** For every $1/3<S\le .359028$ there is a tetrahedron of four anchors of squared minimum enclosing radius S, five edges of length 1, for which
$$
 \Omega=\{(x,y,z,t): t\ge -1/2,\ \operatorname{dist}((x,y,z,t),p_i)\le1\quad(1\le i\le4)\}
$$
cannot be covered by five sets of diameter **strictly below one**. In particular no mesh resolution, seam optimizer or parameter subdivision can give the requested fixed-body pilot at the one-short-edge shape S=.357. The conclusion also holds for the opposite choice of sign by reflection. It is not a counterexample to Borsuk: Ω contains pairs at distances greater than one, whereas X does not.

## Shape and dimension reduction

Let $h^2=1/(16S-4)$, $a^2=3/4-h^2$, both positive. Take the four sites
$$
 A_\pm=(\pm a,0,h,0),\qquad B_\pm=(0,\pm1/2,0,0).
$$
All edges have length one except the A pair, whose squared deficit is $1-4a^2$. The centre $(0,0,1/(4h),0)$ is strictly between the two edge midpoints and equidistant from all sites with squared distance $1/4+1/(16h^2)=S$. The positive balance proves minimality by averaging. At .357 the deficit is 36/107, hence the short squared edge is 71/107.

The sites B₊ and B₋ are themselves in Ω. A point on both their unit spheres has y=0 and $x^2+z^2+t^2=3/4$. For z positive the two remaining constraints are exactly
$$
 hz\ge 1/4+a|x| .
$$
For fixed x,z this is easier at lower S, as h increases and a decreases. All points below have t≥−1/2. Neither the radius of X nor coordinates of its enclosing centre enter.

## Two explicit finite witnesses

For $k=5$ use [polygon5.txt](polygon5.txt) at S=.357. For $k=24$ use [polygon24.txt](polygon24.txt) at S=.359028. In each file there are $n=3k+1$ rows giving $(10^9 x,10^9 t)$ as integers, in cyclic order. Set $z=\sqrt{3/4-x^2-t^2}$ exactly. The verified inequalities are the shape constraints above and
$$
 |P_i-P_j|>1\quad\text{for}\quad k\le j-i\le 2k+1,\quad 0\le i<j<n .
$$
These are respectively 56 and 949 inequalities. All n points have distance **exactly one** to each B site by construction.

Thus the conflict graph contains the join of an edge and the circular complete graph $K_{(3k+1)/k}$. The edge takes two colours unavailable to all n points. Each of the remaining three colours contains at most k points: put one of them at index 0. Every other index of that colour is in the k−1 positions on either side. The two furthest such positions, at offsets i and −j (zero allowed), have $i+j\le2k-2$ and hence must have $i+j<k$. They enclose at most k positions. This gives at most 3k points, not 3k+1. The proof applies to covers by breaking ties.

**Exactness.** [rigid.py](rigid.py) tests the two sites by squaring twice with the signs checked and tests separations by moving the cross term $2z_i z_j$ to the right before squaring with the sign checked. [barrier.py](barrier.py) independently brackets all square roots to 30 decimal places via integer comparisons and verifies strict inequalities by rational intervals. Only the exact construction is used for the unit equalities. Both use unbounded integers. The search was numerical; these tests are not.

## A positive-volume obstruction at T=.9998

For any squared deficits differing entrywise from the .357 example by ≤.000024, the fixed lens still does not admit five parts of diameter ≤.9998. Use the horizontal affine map L taking the reference anchors to the new ones, leaving t unchanged. For zero-sum site coefficients u the horizontal squared norm is $u^T(I+\Delta)u/2$. In the reference metric it is ≥$(1-36/107)\|u\|^2/2$, and the matrix perturbation has operator norm ≤3·.000024 by row sums. Thus all lengths are changed by factors between .999945 and 1.000055, including in the vertical extension. Contract the entire finite witness (including the two B points) first about the reference centre by .99986. Site distances become ≤$.99986+.00014\sqrt{.357}<.99986+.00014\cdot .6$, so their L-images are strictly within all four unit balls. Heights still satisfy the cap. Every graph edge remains longer than $.99986\cdot .999945>.9998$. This also blocks covering only the strict interior of the lens at the target. The shell's intersection with this neighbourhood has positive volume, for example by slightly reducing the sole positive deficit then perturbing all six into the interior.

## Implication

The obstruction uses the *whole* four-ball intersection, not points that can all belong to one diameter-one set. In particular, if diameter-one X contains both B anchors, its points on their two unit spheres cannot realize the long circular edges. A second-level witness or a rule that uses the actual enclosing centre would be a different method. The limit .359028 is a certified interval endpoint, not a sharp transition or an upper bound on the actual four-contact problem.

### Replay

From this directory with Python ≥3.10 and assertions enabled:

```sh
python3 -B rigid.py
python3 -B barrier.py
```

[mutate.py](mutate.py), after compiling the independent mesh checkers as in [PROOF.md](PROOF.md), also checks actual five-colourability by exhaustive branching and rejects three deliberately damaged point lists (cap, repetition and impossible height) per construction in both checkers. The search for coordinates is optional: [cyclic.py](cyclic.py) varies k, interpolates a cyclic starting configuration from the larger witness and numerically maximizes a subject to the sphere, height and separation constraints. Floating computations are not used in acceptance.



---

# A coloured mesh for a neighbourhood of the regular four-anchor shape

For the one-short-edge shape a full-lens mesh is **impossible**, even with arbitrarily many cells. See [the obstruction](BARRIER.md). This page proves the positive pilot only.

**Claim.** If X ⊂ ℝ⁴ has diameter one and four anchors in its closed convex hull satisfying
$$
 \big|\,\|p_i-p_j\|^2-.96\,\big|\le .0002985,\quad i<j,
$$
then X is covered by five sets of diameter ≤.9998. At the tile centre the anchors' own squared minimum radius is S=.360. Their status as contacts of X is not assumed.

### 1. Body and affine coordinates

Work at the centroid o of the four sites. Write $\Delta$ for their hollow symmetric squared-deficit matrix, $D_{ij}=1-\delta_{ij}$ off the diagonal, $D_{ii}=0$. A vector has coordinates $(u,t)$ where $u\in\mathbb R^4,\ \sum_i u_i=0$, with image $\sum u_i p_i+t\nu$ for a unit normal ν. For horizontal coefficients the product is $-u^TDv/2=u^T(I+\Delta)v/2$. Because each row sum of Δ is <1, this is positive definite, so the sites are affinely independent. The vertical contribution is tk for heights t and k. Denote the full product by $B_D$ and its norm by $\|\cdot\|_D$. In these coordinates the site j itself has $u=e_j-\tfrac14\mathbf1$, t=0. All products used for testing fixed vectors are **exactly affine** in the six edge variables, so optimize each by sign at the interval endpoints, without a 64-corner loop.

Every point of X is at distance ≤1 from each site by convexity and continuity. Choose ν so all its heights are ≥−1/2: otherwise two heights would differ by more than one. Thus X is contained in the compact convex lens Ω bounded by the four unit-ball constraints and this height cap. The centroid lies in its interior since the distance from it to each site is ≤3/4. There is no assumption of a fifth constraint by a ball at radius √S.

### 2. Source cycle and covering argument

Adapt the [published mesh method, §§3–4](../borsukfour4/PROOF.md) to a full sphere of directions and a flat fifth type. The source is a list of abstract tetrahedra with indexed corners. Each triangular face occurs an even number of times; summing the tetrahedra over $\mathbb F_2$ is a cycle. The reference map is affine on each tetrahedron and uses a common assigned four-vector at every corner. The four reference vectors in each tetrahedron are linearly independent. Its radial projection therefore never hits zero and covers a fixed ray exactly once if the ray's coefficients in this basis are all positive, not at all otherwise. The ray is checked to have no zero coefficient in any tetrahedron. An odd count shows nonzero mod-two degree on this cycle.

To specify the final map, give each corner a type 0–4. In a tetrahedron with barycentric coordinates λ, let $s_j$ be the total weight of the corners of type j. For every present j take its convex piece $s_j\ge s_i$ for all i. Its vertices are the barycentres of all nonempty subsets of corners with distinct types including j. Indeed a vertex can use at most one corner per type (otherwise transfer a small mass in either direction). The positive weights must all agree: if any is below the maximum it can exchange a small amount with the set of tied maxima in both directions. Conversely, fixing zero coordinates and equating all positive totals forces that barycentre. These pieces form a polytopal subdivision compatible on shared faces because their definition uses only corner types.

For each such subset the certificate gives a single final point, identical wherever this subset occurs. Extend affinely over a consistent triangulation of the pieces, for instance the pulling triangulation using one global order of subset keys. Equivalently one can barycentrically subdivide each polytope and send new face centres to the average of their vertex images. All interpolated images of a piece lie in the convex hull of its assigned vertices.

For each parent, one linear functional (dot product in stored coordinates with the sum of its reference vectors) is strictly positive on all reference corners and all final subset vertices. Thus the straight homotopy between the reference map and the final one misses zero on every parent. The projected final cycle has the same nonzero mod-two degree and hits every ray: missing one direction would put it in a punctured 3-sphere with zero third homology. These statements also hold after the affine-coordinate identification, which is invertible. No floating approximation to a sphere, local injectivity of the final mesh, nor manifold recognition is a premise.

### 3. Supports and diameter

A piece of type 4 is required to have t≤−1/2 at all final vertices. For type j<4 the piece has a common certificate vector e satisfying, for every vertex y and every allowed shape,
$$
 B_D(e,2(y-p_j)-e)\ge1.
$$
This suffices since the squared distance to site j is the left side plus $\|y-p_j-e\|_D^2$. Both inequalities extend to the whole piece by linearity in y. Thus each final point lies outside or on the boundary of Ω. Every ray out of o hits such a point; convexity and the strict interior of o imply the segment to that point covers the portion of the ray in Ω.

Each parent has one of five colours. Assign every incident final vertex the parent's colour (possibly several colours). For each colour take the convex hull of the origin and all its assigned vertices. These five hulls cover Ω by the preceding ray argument. It suffices to check vertex pairs sharing a colour and every vertex against zero, since passing to the convex hull preserves diameter. Direct interval tests give distance ≤.9998, including equality. A cover gives a partition by assigning overlap points consistently.

### 4. Replay and integer bounds

[regular.mesh](regular.mesh) uses a whitespace-delimited header (base count, final vertex count, parent count, piece count). Each reference row contains three horizontal coordinates, height and type. Each final vertex row contains three horizontal coordinates and height. The omitted horizontal coordinate is minus the sum of the three. Reference rows have arbitrary common scale; final rows and vectors e are in units of 10⁻⁷. Next are parents (four zero-based corner indices and colour). Finally read one support vector e per piece, in parent order then ascending type (ignored for the flat face). Final vertex indices start with the base corners, then the subset keys of §2 on first encounter, scanning the four-bit corner masks from 1 to 15 within each piece. Keys are sorted global corner lists. All length limits and incidence checks are recomputed by the verifiers.

From this directory:

```sh
clang++ -O3 -std=c++20 -Wall -Wextra -Wpedantic -Werror check.cpp -o check
rustc --edition 2021 -D warnings -O -C overflow-checks=yes verify.rs -o verify
./check regular.mesh regular 2985
./verify regular.mesh regular 2985
python3 -B width.py
python3 -B mutate.py
```

[check.cpp](check.cpp) uses signed 4×4 determinants, sorted face counts and lower products in deficit coordinates. [verify.rs](verify.rs) uses signed hyperplane cofactors, parity toggling and centre/radius arithmetic on the six squared distances. Both obtain one positive ray hit, 11,561 final points and 19,935,723 pairs sharing a colour. The test ray has coordinates (17,41,97,−348,193). Both accept the box with grid radius 2,985 and reject 2,986; success is monotone as the box shrinks. [width.py](width.py) bisects the accepted grid range. This is the **largest verified grid box for this certificate**, not a universal mesh limit.

Arithmetic is integral. Component bounds include the reconstructed coordinate. Before any multiplication, reference entries are bounded by 50,000, final rows by 20,000,000 and support rows by 30,000,000. The sum of three input components fits even before checking the reconstructed fourth. A determinant is bounded by 24·50,000⁴, so products and accumulation are in signed 128-bit, not 64-bit. A carrier sum is componentwise ≤200,000. Vertex differences are ≤40,000,000. The support combination 2(y−p)−e is bounded by 90,000,000. All component products, sums of up to six such products and integer norm tests before scaling fit signed 64-bit: even 6·90,000,000² < 2⁶³. Interval terms involving the scale 10⁷ are promoted **before** multiplication to signed 128-bit; 100·10⁷·90,000,000² < 2¹²⁷. Loop limits are checked (at most 120,000 vertices and 200,000 parents, with pair counts in 64 bits). The cheap distance exclusions use the operator bound by maximum row sum of Δ, at most the sum of all upper deficits, checked <1. No roots, trigonometric functions or floating decisions enter acceptance.

### Optional regeneration, not trusted

[seeds.py](seeds.py) uses the [prior sample archive](../borsukanchor4/MAP.md). [fit.cpp](fit.cpp) initializes from a [subdivided 600-cell](base.inc) adapted from [the earlier generator](../borsukfour4/gen/complex.h); smooths labels on its parent tetrahedra; alternates support placement, radial projection and smooth maximum-distance optimization. Only the rounded output matters. Floating-point changes can produce a different result.

```sh
uv run --no-project --with numpy python -B seeds.py
clang++ -O3 -std=c++20 -Wall -Wextra -Wpedantic -Werror fit.cpp -o fit
./fit regular0.in 4 .00025 .108 1600 .045 .009 start.mesh
./fit regular0.in 4 .00024 .108 450 0 .00013 mid.mesh start.mesh
./fit regular0.in 4 .00028 .108 1200 0 .0001 warm.mesh mid.mesh
./fit regular0.in 4 .000298 .108 1200 0 .00007 replay.mesh warm.mesh
./check replay.mesh regular 2985
./verify replay.mesh regular 2985
```

