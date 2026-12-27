# Review request: five parts down to squared radius 0.3659

Please review the exact theorem and proof below. In particular:

1. Check the multiplier sign and geometric tail for d, the moment contractions in both replays, and the range of all bounded integers.
2. Check both cases of the fifth-ball cap, translation to τ, coverage near S = 0.36384 and direction choice for the four-anchor criterion.
3. Check vertex completeness (including possible degeneracies), the two permutations, the diameter scaling and the six negative controls. Replay commands are in §5.
4. Distinguish the self-contained result from the extension above 0.36635 using Xiang. The numerical map is not evidence for the theorem.

The proof below is reproduced from [PROOF.md](PROOF.md).

---

# Radius-coupled bounds for five parts in four dimensions

**Theorem (exact certificates; independent review pending).** A bounded set X ⊂ ℝ⁴ of diameter 1 has a partition into at most five parts of diameter ≤ **0.99999** if either

1. the squared minimum enclosing radius r of X satisfies **0.3659 ≤ r ≤ 0.36635**, or
2. four points of its closed convex hull have squared minimum enclosing radius **S ≥ 0.36384**.

Thus with [Xiang, Theorem 1](https://zenodo.org/records/25246007) ([review](../radius4/REVIEW.md)), the same diameter works for **all r ≥ 0.3659**. This note does not need that external theorem for 1 or 2. All decimals are exact. No Lean check is claimed.

**Method.** Use Xiang's light contact, tetrahedral polar frame, ordered gaps, sixth-order polynomials, fifth-ball cap and polytope method (§§2–4 there, following Peng–Wu). The change in §3 below is to bound a score **minus a multiple of the radius defect polynomial**, using the same six draws. This excludes adverse edge patterns that consume too much of the prescribed radius defect. We also take height relative to the tetrahedral plane. The anchor case uses information about X beyond its contacts.

## 1. Reduction and exact five-contact shape space

Take the closure; it is compact with the same radius and diameter. The closed convex hull still has diameter 1 by convexity of distance. The minimum ball centre lies in the convex hull of its contacts: otherwise strict separation gives a shift decreasing all contact distances, hence the maximum distance by compactness (uniform strict improvement near the contacts and uniform slack off that neighbourhood). Take a minimal positive balance of contacts, affinely independent by linear elimination, so at most five. For k balanced sites of squared radius r with weights λ of sum one, averaging squared pair distances gives 2r ≤ 1−Σλᵢ² ≤ 1−1/k. Thus in case 1 we have four contacts, already giving case 2, or five.

For five contacts translate the centre to zero and put g = 1 − 2r. The contacts pᵢ have squared norm r. Up to isometry the complete domain is

* G = I + Δ₅ positive definite with symmetric Δ₅, zero diagonal, ten entries (Δ₅)ᵢⱼ ≥ 0 (i < j);
* λ = g G⁻¹1, 1ᵀλ = 1 and g ≥ λ₁ ≥ ⋯ ≥ λ₅ > 0.

Indeed (Δ₅)ᵢⱼ = 1 − |pᵢ−pⱼ|² and G is the Gram matrix of (√2 pᵢ, √g). Affine independence gives definiteness; balance gives Gλ = g1 and hence λᵢ ≤ g. Conversely G − g11ᵀ is positive semidefinite of rank four (conjugate the orthogonal projection off √g G⁻¹ᐟ²1 by G¹ᐟ²). Half this matrix realizes the contacts with the required distances, dependence and affine independence. The λ-weighted mean squared distance to any centre u is r + |u|²; no proper subset can balance. This parametrizes contact data compatible with diameter **at most** 1; extensions to diameter exactly 1 are not assumed. The outer body is the intersection of the centred radius-√r ball and the five closed unit balls about these contacts.

Write μ = λ₅. With the last axis normal to the first four contacts write pᵢ = (bᵢ,−h), p₅ = (Y,H), H = h(1/μ−1) ≥ 4h > 0. Then |bᵢ|² = S = r−h² and h ≤ √r/4. The row sums of Δ₅ are ≤ g/μ−1. These bounds eliminate parameters without discarding any shapes, including arbitrarily small μ. This is the face choice of [Xiang, §2](https://zenodo.org/records/25246007).

## 2. The tetrahedron and its deficit budget

Put L = 0.3659, U = 0.36635, K = 0.36384, G₀ = 1−2L. In the five-contact case let Δ be the first four rows and columns of Δ₅, δᵢⱼ its entries and s₀ = Σ δᵢⱼ (i < j) over these four vertices. First **s₀ < 1**. With c = (1−μ)/4, expansion of λᵀGλ = g using Σᵢ₌₁⁴ λᵢ(Δ₅)ᵢ₅ = g−μ gives
$$
  \tfrac12\sum_{i=1}^4(\lambda_i-c)^2+\sum_{i<j\le4}\lambda_i\lambda_j\delta_{ij}
   =(1-2\mu)(3/8-r)+3\mu^2/8 .
$$
If s₀ ≥ 1, write the two smallest of the four weights c−z±v. The others have mean c+z, so the left is ≥ 2z²+v²+(c−z)²−v² ≥ 2c²/3 ≥ 2/75. The right is ≤ 0.02046 by substituting L then maximizing the convex quadratic at 0 and 1/5. Contradiction.

Since Δ has row sums < 1, (I+Δ)⁻¹1 = (I−Δ²)⁻¹(I−Δ)1 > 0 by geometric series. Normalizing gives weights α of sum one. For B with columns bᵢ, the equality 2BᵀB = I+Δ−(1−2S)11ᵀ shows Bα orthogonal to all horizontal differences, so Bα = 0. Therefore S really is the squared minimum radius of these four contacts.

In the separate four-anchor case take their own ball centre as origin. All four must support it with positive weights α by the k-site bound, and S ≤ 3/8. Use their three-dimensional span as horizontal space, the anchors as bᵢ and the same deficit notation. By balance αᵢ ≤ 1−2S and thus αᵢ ≥ 1−3(1−2K). In either case
$$
 d:=3/8-S=\tfrac12\sum(\alpha_i-1/4)^2+\sum_{i<j}\alpha_i\alpha_j\delta_{ij}.
$$
This gives s₀ ≤ (3/8−K)/(1−3(1−2K))² < 1 for the anchors too. Writing the two smallest α as 1/4−z±v gives d ≥ 2z²+s₀(1/4−z)²+(1−s₀)v² ≥ s₀/(16+8s₀).

Use the anchor calculation whenever S ≥ K, even in case 1. Otherwise h² > L−K and 16h² ≤ U. For a row a ≤ h ≤ b let u = min(U,K+b²), S₋ = L−b². Then r ≤ u and S ≥ S₋. For anchors put a = b = 0 and S₋ = K. Define

* D = 3/8−S₋, s = 16D/(1−8D) ≥ s₀;
* n = s for anchors; otherwise n = min(s, G₀(1+√u/a)−1).

The maximum row sum of Δ is ≤ n, using 1/μ = 1+H/h. We check 0 < n ≤ s < 1 in every row.

## 3. Coupling each horizontal inequality to the radius

Identify horizontal space with the sum-zero hyperplane in ℝ⁴. Put e = 1/4 times the all-ones vector, P = I−1eᵀ, M = PΔP, A = (I+M)¹ᐟ² and v = PΔe. Then ‖M‖ ≤ n, ‖v‖ ≤ n/4 by the variance bound for four row sums in [0,n]. From 2PBᵀBP = P+M we may rotate or reflect to get √2 BP = AP. Since 2PBᵀBe = v, we have √2 Be = A⁻¹v. In particular

$$
 \sqrt2 Bw=APw+A^{-1}v\quad(1^Tw=1),\qquad
 d=s_0/16-\tfrac12 v^T(I+M)^{-1}v .
$$

The second identity follows by computing 2‖Be‖² from BᵀB. Sort horizontal coordinates x₁ ≥ ⋯ ≥ x₄, permuting contact indices as well. Write zⱼ = xⱼ−xⱼ₊₁, Xⱼ = P times the indicator of the first j entries, x = Σ zⱼXⱼ. For j,k from 1 to 3 take X = Xⱼ and w uniform on the last k entries. With $c_i=\binom{1/2}{i}$ let

$$
 p_6=X^Tw+\sum_{i=1}^6 c_i X^T(P\Delta)^i(w+(2i-1)e),
 \qquad
 d_6=\tfrac12\sum_{i=1}^6(-1)^{i+1}e^T\Delta(P\Delta)^{i-1}e .
$$

These are the degree-six truncations of √2 XᵀBw and d: use $\binom{-1/2}{i-1}=2ic_i$ and $e^T\Delta e=s_0/8$. The respective absolute errors are bounded by

$$
 E=\sqrt{j(4-j)/4}\left[\sqrt{1/k-1/4}
 \left(1-\sqrt{1-n}-\sum_{i=1}^6 |c_i|n^i\right)
 +\tfrac n4\left((1-n)^{-1/2}-\sum_{i=1}^6 2i|c_i|n^{i-1}\right)\right],
 \qquad E_d=\frac{n^7}{32(1-n)} .
$$

Indeed bound both scalar tails at −n for the first formula; for the second use the geometric tail starting at $v^TM^5v/2$ in absolute value.

**Radius constraint.** For any β ≥ 0,

$$
 \sqrt2 X^TBw \le p_6-\beta d_6+\beta(D+E_d)+E .
$$

To bound the coupled polynomial, draw six independent symmetric edge matrices. Each has ones on a pair of transposed off-diagonal entries ij with probability δᵢⱼ/s for that edge, and is zero with the remaining probability. Replace every degree-i product's Δ factors from left to right with s times the first i draws. Independence recovers the polynomial in expectation, without commuting the matrices. Conditional on the counts of the seven possible draws, all orders are equiprobable. Take the largest mean of **the difference** $p_6-\beta d_6$ among the 924 multisets, including those of probability zero. Adding β(D+E_d)+E yields a bound W. Hence any $C_{kj}\le-\sqrt2 W$ works as a lower bound for $-2 X_j^T B w$. This is uniform in the sorting permutation. The certificate uses separate β for each coefficient.

## 4. Enclosures in the tetrahedral frame

Let τ be signed height above the plane of the four sites, y = (z₁,z₂,z₃,τ) and q = ‖x‖²+τ². Each point of X is within 1 of every site. Average these inequalities squared over the last k to obtain three restrictions

$$
 q+\sum_j C_{kj}z_j+S_- -1\le0 .
$$

For anchors choose the sign so τ ≥ −1/2 throughout X; otherwise its height range exceeds 1. Averaging with α gives q ≤ 1−S. No fifth ball or global radius restriction is needed in this case.

In the other rows set t = τ−h, q₀ = ‖x‖²+t² ≤ r. Then |τ| ≤ √U+0.152 < 0.76. Write ε = 0.76(b−a). Since q = q₀+2hτ−h²,

$$
 q-(a+b)\tau-\min(K,u-a^2)-\varepsilon \le 0 .
$$

For the fifth ball we give the cap argument explicitly. First
$\mu\le g/2+h^2/(g+2h^2)$.
This is automatic for μ ≤ g/2. Otherwise ρ = g/μ−1 < 1 and the spectrum of Δ₅ lies in [−ρ,ρ]. The inequality $1/(1+x)\le(1-x)/(1-\rho^2)$ there and the zero diagonal give $(G^{-1})_{55}\le1/(1-\rho^2)$. This inverse entry is the reciprocal of the squared distance of the fifth lifted vector in §1 from the span of the first four, by eliminating its orthogonal projection. The horizontal differences span three dimensions, so the distance reduces to that of (√2 H,√g) from the line through (−√2 h,√g). Thus
$(G^{-1})_{55}=\mu^2(g+2h^2)/(2gh^2)$,
giving the bound since $1-\rho^2=g(2\mu-g)/\mu^2$.

Put
$$
 \mu_*=\min(1/5,G_0/2+b^2/(G_0+2b^2)),\quad
 m=a(1/\mu_*-1),\quad Y_*=\sqrt{u-m^2}.
$$
The bound increases with g and h since $2(0.152)^2<(1-2U)^2$. Therefore H ≥ m, $\|Y\|\le Y_*$. Put
$$
 Z_0=\tfrac{\sqrt3}2 Y_*,\quad
 Z_1=(G_0/\mu_*-1)/(4\sqrt2)+Z_0(1-\sqrt{1-n}),\qquad
 Z=\min(Z_0,Z_1).
$$
We claim
$$
 q_0-2mt-\sqrt3Y_*z_1-2Y_*z_2-2Zz_3\le1-L .
$$
For Z₀, apply the fifth unit ball and Cauchy–Schwarz when t ≤ 0; when t ≥ 0 use q₀ ≤ U. For Z₁, let w′ be the first four entries of column five of Δ₅. Then Pw′ = √2 AY by the Gram formula. Its unprojected entries are nonnegative with sum ≤ ρ. Since the largest coordinate of X₃ is 1/4 and ‖I−A‖ ≤ 1−√(1−n),
$$
 X_3^TY\le\rho/(4\sqrt2)+Z_0(1-\sqrt{1-n})
 \le Z_1+\gamma(H-m),\qquad \gamma=G_0/(4\sqrt2 a)
$$
by $1/\mu=1+H/h$. If t+γz₃ ≤ 0 this extra term is absorbed by replacing H by m. Otherwise the left side in the claim is ≤ $U+2(m\gamma-Z_1)z_3\le U+U\sqrt{4U/3}/\sqrt2<1-L$, because $m\gamma-Z_1\le(1-G_0)/(4\sqrt2)$ and $q_0\ge3z_3^2/4$. Here all pairwise inner products of the Xⱼ are nonnegative. Substituting t and q₀ proves our final restriction

$$
 q-\sqrt3Y_* z_1-2Y_*z_2-2Zz_3-(2m+a+b)\tau
 +L-1+a^2+2ma-\varepsilon\le0 .
$$

## 5. Partition and finite check

Take the central label if
$\tau\ge\theta_1 z_1+\theta_2 z_2+\theta_3 z_3+\theta_4$;
otherwise take the original index of a largest horizontal coordinate, breaking ties by least index. For upper bounds include equality on both sides. The previous restrictions apply to every sorted point. We may start with 0 ≤ zⱼ ≤ 1 and −0.8 ≤ τ ≤ 1 (−0.5 ≤ τ ≤ 1 for anchors), since $q\ge3z_j^2/4$ and q ≤ 1−S from the four sites. Write
$$
 F(y)=(3z_1+2z_2+z_3,-z_1+2z_2+z_3,-z_1-2z_2+z_3,-z_1-2z_2-3z_3,4\tau).
$$
Thus F(y)/4 is the point in sorted coordinates and $q(y)=\|F(y)\|^2/16$. For two central points, squared distance is at most $\|F(y)-\sigma F(y')\|^2/16$ where σ reverses the four horizontal entries. For a common noncentral label, match the chosen largest coordinates first, then reverse only the last three horizontal entries. Both bounds follow by minimizing the scalar product by rearrangement, even at ties.

**Certificate format.** Each [cells.json](cells.json) row contains the following integer arrays, in order.

1. a,b in millionths and the four θ in units of $10^{-8}$. The first row (0,0) is for anchors. The other 50 have consecutive closed height intervals from 0.045387 to 0.151320, with $0.045387^2\le L-K$ and $16(0.151320)^2\ge U$. Thus no height or contact shape is omitted.
2. Nine values 2β in k-major, j-minor order.
3. Three (anchors) or five (remaining rows) vectors f of length five in units of $10^{-8}$. These give $q+f_{1:4}\cdot y+f_5\le0$ in §4 order. Rounding is checked: the z coefficients are no larger than their bounds; any change in the τ coefficient is paid for by decreasing the constant by at least its absolute change.
4. Two flat lists, central then noncentral, of groups of five: the zero-based f index and a four-vector v in units of $10^{-5}$. For each, impose
$$
 F(v)\cdot F(y)/8-q(v)+f_{1:4}\cdot y+f_5\le0 .
$$
This is necessary because subtracting its left side from that of the quadratic gives q(y−v) ≥ 0. The v need not be feasible.

For each label type intersect the initial box with its score half-space and its listed half-spaces. On the resulting polytope the squared distance bound is convex in the pair, so checking every vertex pair suffices (the reversal is an involution, so unordered pairs including the diagonal suffice).

**Replays.** Both independently verify coverage, coefficients, cuts and all vertex bounds with exact arithmetic. Square roots are bracketed by integer squaring or reciprocation. In evaluating n, an upper bound on √u is used; any enlarged n < 1 is valid throughout the estimates. The first uses vectorized signed 64-bit integers only for small moment tables: each matrix factor 4P times an edge has maximum absolute row sum ≤ 6, at most 720 summands per multiset, and all final contraction factors combined are < 10000. Thus even $720\cdot6^6\cdot10000<2^{63}$. Other integer operations on unbounded quantities use arbitrary precision.

* [check.py](check.py) sums over distinct orders by removing the first edge type, multiplying it onto shorter prefix products of the remaining multiset. It clips in homogeneous coordinates. Every new vertex is retained or lies on a cut edge; the endpoints of every edge share ≥ 3 active planes in dimension four. Extra chord intersections are harmless, and their active sets are the common ones plus the new plane, since the crossings are strict.
* [cross.py](cross.py) traverses all $7^6$ ordered words directly using left row vectors. It starts at the intersection of the score plane with the height axis, checked feasible. From each vertex it takes all independent triples of tight normals, tries the feasible sign of their null direction and goes to the first blocking plane. All edges occur: the normals active along an edge span its three-dimensional annihilator (otherwise a relative interior point admits another two-sided motion). Vertices have tight normals spanning dimension four, so both signs cannot be feasible. The edge graph of a bounded polytope is connected, e.g. by monotone edge walks for a generic linear functional. This argument also permits nonsimple vertices.

Both give **51 rows, 102 polytopes, 8,693 total vertices**, all pair bounds ≤ 0.99999 in distance. This establishes the asserted uniform margin directly for all points of X, with no passage from finite samples. The two computations share certificate data, not code. [mutate.py](mutate.py) tests six changes: a height hole, deleting the radius multipliers, increasing a horizontal coefficient, tightening the cap constant, changing the score and deleting cuts. Both reject all six. From the repository root, with assertions enabled:

```sh
for f in check cross mutate; do
  uv run --no-project --with numpy python Borsuk/agents/borsukfive4/$f.py || exit 1
done
```

The numerical [map](MAP.md) is not used in the proof. For design, optimize θ numerically on a slab, add tangent cuts at the current worst vertex pair, and narrow the slab if needed. The certificate stores all choices; neither optimizer nor floating-point geometry needs to be trusted.
