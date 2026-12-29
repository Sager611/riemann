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

