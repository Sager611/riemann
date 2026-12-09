# Square screen excludes doubled Clebsch in ℝ⁵

**Status:** [Fresh review](review/R1_2026-12-09.md) found no gaps in the exclusion or its consequences after the pairwise character correction below. No priority claim.

**Theorem.** Let `C` be the graph of even subsets of `[5]` with edges at symmetric difference 4. The lexicographic product `C[K₂]` is not a diameter subgraph of ℝ⁵: no map of its vertices into ℝ⁵ takes every edge to distance 1 and all pairs to distance ≤1, even allowing coincidences. Hence the same exclusion holds for `Cay(F₂^m,S)[K₂]` whenever `S` contains five distinct nonzero vectors summing to zero.

## 1. Square of segments

**Square lemma.** Four unit segments in ℝ⁵ have all endpoint distances ≤1. Number them cyclically and assume all four endpoint distances between consecutive segments are 1. For their midpoints `c_i`,

\[ |c_1-c_3|^2+|c_2-c_4|^2\le 1/2. \tag{1} \]

**Planar pair.** Two unit segments with endpoints on a common circle and all endpoint distances ≤1 either agree or have circle radius squared ≤1/3. Indeed if the radius exceeds `1/√3`, the minor angle `θ` of a unit chord is <120°. With one endpoint at angle 0, use representatives in `[−θ,θ]`. The extreme difference is ≤2θ<2π−θ and must then be ≤θ. Only the extreme pair can be at distance 1. Also the two segments intersect: for distinct endpoints, otherwise they are opposite sides of their convex quadrilateral. Triangle inequalities via the diagonal intersection would make the sum of their lengths strictly less than the sum of the two diagonals, at most 2. With a shared endpoint intersection is automatic. Reflect an intersection point across each midpoint; the reflected points lie on the two segments, so their distance is ≤1 by convexity of the endpoint diameter bound. Their difference is twice the midpoint difference. Thus the squared midpoint gap is ≤1/4, including shared endpoints.

**Spherical pair.** Two unit segments on a sphere of squared radius `R²≥2/3` in ℝ³, with all endpoint distances ≤1, have squared midpoint gap ≤1/4. Write their endpoints as `x±u/2`, `y±v/2` relative to the sphere centre. Then `|u|=|v|=1`, `x·u=y·v=0`, and `|x|²=|y|²=R²−1/4≥5/12`. Put `Δ=x−y`, `δ=|Δ|²`, `A=Δ·u`, `B=Δ·v`, `k=u·v≥0` (reverse `v` if needed). The mean of the four cross distances squared is `δ+1/2`, so `m=1/2−δ≥0`. The four individual bounds are equivalent to

\[ |A-B|\le m+k/2,\qquad |A+B|\le m-k/2. \]

Suppose `δ>1/4`. Then `m<1/4`, `k≤2m<1/2`, `|A|,|B|≤m`. Put `q=k²` and let `P=span(u,v)`. The squared lengths of the projections of `x,y` to `P` are `B²/(1−q), A²/(1−q)` respectively (use `x·u=y·v=0`). Thus their coordinates `z_x,z_y` along the unit normal have squares ≥`5/12−(1/16)/(3/4)=1/3`. They have the same sign: opposite signs would give `δ≥4/3`, contrary to `δ≤1/2`. Decompose the squared gap into `δ_P+δ_Z`. Since `u+v` and `u−v` are orthogonal and have squared lengths `2(1+k)` and `2(1−k)`,

\[
\begin{aligned}
\delta_P&\le \frac{(m-k/2)^2}{2(1+k)}+\frac{(m+k/2)^2}{2(1-k)}
=\frac{m^2+(m+1/4)q}{1-q}\\
&\le \frac{1/16+q/2}{1-q}=\frac14-\frac34 t,
\quad t=\frac{1/4-q}{1-q}\in[0,1/4],\\
\delta_Z&=\frac{(A^2-B^2)^2}{(1-q)^2(z_x+z_y)^2}
\le\frac34\left(\frac{m^2-q/4}{1-q}\right)^2\le\frac{3}{64}t^2.
\end{aligned}
\]

Here `|A²−B²|≤(m−k/2)(m+k/2)` and `(z_x+z_y)²≥4/3`. Summing gives `δ≤1/4`, a contradiction. No distinctness assumption.

**Proof of (1).** Let `U,V` be the direction subspaces of the affine hulls of the two opposite-pair endpoint unions. Expand the unit cross distances to get `U⊥V`. Each union has a circumcentre **in its affine hull**: project any endpoint of the other union to it. Hence if the centres are `o_U,o_V`, their difference is perpendicular to `U+V` (projection is the same for each endpoint of the other union). Each dimension is 1, 2 or 3. If either dimension is 1 its two segments agree (collinear unit segments with union diameter ≤1); the other squared midpoint gap is ≤1/2 by averaging its cross distances. If both dimensions are 2, use the planar bound twice. Otherwise dimensions are 2 and 3, since they sum to at most 5. The centres coincide, so the unit cross distances equal the sum of the squared circumradii. The planar radius squared is ≤1/3, leaving ≥2/3 for the spherical pair in the 3-flat. Use both midpoint bounds. This proves (1), including all degeneracies. The sum bound is sharp on a regular unit 5-simplex with repeats: let one opposite pair be the same segment on two vertices, and the other pair be disjoint segments on the remaining four; the gaps squared are 0 and 1/2.

## 2. Clebsch: the square bound forces all five centre directions

Use the sign representation `t∈{±1}⁵`, `∏t_i=1`. Let `g_i` flip all signs except `i`; each vertex has these five neighbours. Every nonadjacent distinct pair `t,tg_i g_j` has exactly the two common neighbours `tg_i,tg_j`: the difference flips `i,j`, and only those two generators can multiply to it. This is one square with that pair opposite, so all 80 unordered nonedges occur once as opposite pairs.

Assume a map of `C[K₂]`. Write block endpoints as `c_t±u_t/2`, with `|u_t|=1`, translate to `∑c_t=0`. For each base edge `t∼s`, averaging four squared distances gives `|c_t−c_s|²=1/2`; subtracting the two equal squared distances from the endpoints of `t` to each endpoint of `s`, then averaging over the endpoints of `s`, gives `u_t·(c_t−c_s)=0`.

Sum (1) over the squares: the total of the 80 nonedge squared gaps is ≤20. The 40 edge gaps contribute exactly 20. Because `∑_{t<s}|c_t−c_s|²=16∑_t|c_t|²`, it follows that `∑_t|c_t|²≤5/2`.

The orthogonal character basis on the even sign group consists of `1`, the five `t_i` and the ten `t_it_j` (`i<j`): the product of any two distinct listed characters is nontrivial since their index sets differ by a nonempty proper subset of `[5]`. Their adjacency eigenvalues are `5,−3,1` respectively (count flips). Thus the Laplacian has maximum 8, with eigenspace spanned by the five `t_i`. The 40 edge gaps give `20≤8∑_t|c_t|²≤20`. Equality forces `c_t=∑_i t_i v_i` with `v_i∈ℝ⁵`.

Edge lengths now give `|∑_{j≠i} t_j v_j|²=1/8` for each `i` and every `t`. Orthogonality of the degree-two characters implies `v_j·v_k=0` for each `j≠k` (choose `i` outside that pair). The constants give `∑_{j≠i}|v_j|²=1/8` for all `i`, hence `|v_i|²=1/32`. At each vertex the five vectors `c_t−c_{tg_i}=2∑_{j≠i}t_jv_j` span ℝ⁵: in the basis `(t_jv_j)_j` the coefficient matrix is `2(J₅−I₅)`, which is invertible. This contradicts their common perpendicular unit vector `u_t`.

For the Cayley corollary, a five-element distinct nonzero set with zero sum has no proper dependence: lengths 1,2 are impossible and lengths 3,4 would leave a dependence of length 2,1. It spans a copy of `F₂⁴` with the five generators `g_i` above, up to linear isomorphism. Restrict any realization to the doubled subgroup subgraph; no assumptions on extra edges.

## 3. Transfer: square–Laplacian screen

Let `F` be a noncomplete `k`-regular graph on `n` vertices, every nonedge occurring as an opposite pair in the same positive number of induced squares. A map of `F[K₂]` into a diameter graph in ℝ⁵ requires

\[2nk\le (k-\lambda_{\min})(n+k-1),\]

where `λ_min` is the least adjacency eigenvalue. Indeed summing (1) bounds the average nonedge midpoint gap squared by `1/4`; the edge gaps squared are `1/2`. With zero mean this bounds `∑|c_v|²≤(n+k−1)/8`. Edge energy is `nk/4` and at most `(k−λ_min)∑|c_v|²`. At equality, every centred coordinate lies in the least adjacency eigenspace. Clebsch attains equality in the test, so exclusion requires the local span argument, not the inequality alone.

## 4. Why this screen matters; exact scope

- Counting: translate an independent set of `C` to contain `∅`. Its other vertices are pairwise intersecting 2-subsets; they form a star of size ≤4 or lie in a triangle. A full star gives `α(C)=5`, so `|C[K₂]|=32>6·5`; clique number is 4 since `C` is triangle-free. Thus neither the ≤2-independence nor the clique exclusions apply.
- Geometry: set `c_t=t/√32` in ℝ⁵. Adjoin an orthogonal ℝ¹⁶; use one distinct coordinate unit vector as `u_t` per block. This realizes `G=C[K₂]`, with squared circumradius `13/32` (equal norms, barycentre zero) and distinct nonedges at squared distance `3/4`. Thus the spectral radius threshold leaves room below Jung `5/12`. Rank cannot be imposed on a symmetry average; the proof acts on the original coordinates.
- Exact theta: use the primal `ϑ(H)=max⟨J,Z⟩` over `Z⪰0`, `tr Z=1`, zero on edges of `H`. For `H=overline(G)`, the Gram matrix of the above realization gives `0≤⟨Gram,Z⟩=1/2−(3/32)⟨J,Z⟩`, bounding theta by `16/3`. Weighted adjacency `W` (internal weight 3, cross-edge weight 1) has eigenvalues `13,−3,5` on the block-constant spaces and `−3` on the antisymmetric space. `(W+3I)/96` attains `16/3`. For `H=G`, `M=(J−D)/32` of the realization is feasible (squared-distance matrix `D`; PSD by cosphericity and `13/32<1/2`) with objective 6. Since `W+3I−J/2⪰0` by the same spectrum and `⟨W,Z⟩=0`, theta is at most 6. Hence `ϑ(G)=6>α=5`.
- An infinite counting subfamily: take `S={g_i}×F₂^k` in `F₂⁴×F₂^k`. The core is the independent-twin expansion of `C` by `2^k`, so the doubled graph has `32·2^k` vertices and `α=5·2^k`. Pull back the Gram realization for the same complement-theta upper bound, and restrict to one copy of `C[K₂]` for the lower bound. The clique number stays 4. The rank obstruction applies for every `k`.
- Bridge: these exclude finite candidate maps, not all finite or bounded sets. No compact margin is required for this exclusion; no dimension is settled. Edge/vertex deletions that destroy every doubled Clebsch core are not covered.
