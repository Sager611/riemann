# Review request: five well-separated sites and the Gram box limit

Please attack these claims separately:

1. Entire [0.845,1]¹⁰ cube, without balance or radius. Check secant error, choice of translation, support maximization, gap order and paired vertices. Compare Yu's near-regular premise without assuming priority.
2. Small-box obstruction. Check multiplicities, sign and scale in both determinant codes, width quantifier and the hull-anchor exclusion.
3. Ten certified templates. Check distance-to-Gram conversion, the two frame gauges and inherited vertex routines.
4. Conditional small-weight reduction. Distinguish the three-site outer-body hypothesis from a theorem on four-contact sets. Review the [numerical count](COUNT.md) separately, not as evidence for a theorem.

The four full arguments and their replay instructions follow, in that order. Claims are pending review.

---

# Five well-separated points suffice in dimension four

**Theorem (exact arithmetic, independent review pending).** Let X ⊂ ℝ⁴ have diameter one. If its closed convex hull contains five points with every squared distance **≥ 0.845**, then X admits a partition into at most five parts of diameter **≤ 0.9999**.

In particular this covers the whole ten-dimensional squared-distance cube [0.845,1]¹⁰ in the five-contact problem, not only a fixed-radius slice or a set of independently sampled neighbourhoods. No contacts or weights are required. The only use of the hull is that every point of X is within distance 1 of every site. In fact the proof covers the whole intersection of those five unit balls. Diameter one for the hull follows by convexity and closure.

## 1. One common frame

Write D for the hollow symmetric squared-distance matrix of the five sites, $d=169/200$, $J=I-11^T/5$, where 1 is the column of ones. Work on $1^\perp$ in ℝ⁵. The centred Gram operator is $H=-JDJ/2$. Every eigenvalue there lies in [0.314,0.6085]. Indeed for unit z of sum zero put $s=\sum z_i^+$. By Cauchy, with p positive and q negative entries,
$$
 1\ge s^2(1/p+1/q),\qquad s^2\le6/5 .
$$
The sum of same-sign products over unordered pairs is $s^2-1/2$ and the sum of opposite-sign ones is $-s^2$. Thus
$$
 z^THz=d/2-\sum_{i<j}(D_{ij}-d)z_i z_j
 \in [d/2-(1-d)7/10,\ d/2+(1-d)6/5].
$$
In particular the sites span four dimensions. Put $B=\sqrt H$ on $1^\perp$, extended by zero on the constant line, and $b=-JD1/10$. The sites are congruent to
$$
 p_i=BJe_i+\tfrac34 b ,
$$
since the centred Gram is H. Use this placement also for X. The translation is **chosen**, not a hypothesis on the sites' circumcentre.

With $L=0.560,\ U=0.781$, define
$$
 E={(U-L)^2\over8(U+L)},\quad \alpha={LU\over L+U}+E .
$$
Then $\|B-\alpha J-H/(L+U)\|\le E$ in operator norm. In fact for each root eigenvalue $t\in[L,U]$ the error above the secant is $(t-L)(U-t)/(L+U)\in[0,2E]$; shift it by E.

**Extent of the region.** The cube actually consists of valid shapes. For any of its hollow matrices D, $H>0$ on $1^\perp$ yields five affinely independent sites with these distances: the centred Gram fixes the hollow distances, by evaluating on the differences of coordinate vectors. Each has positive weight in the minimum enclosing ball balance. Indeed maximize the variance over weights. Separating one weight s from a normalized combination of the other four gives
$$
 s(1-s)\ell+(1-s)^2v,\quad \ell\ge d,\qquad v\le3/8,
$$
where ℓ is a convex average of the four incident squared distances and v the variance of the other sites. The maximum is not at s = 1. Its value of s for the optimal combination is $(\ell-2v)/(2\ell-2v)\ge(d-3/4)/(2d-3/4)=19/188>0.1$. This applies to every site.

The cube meets the interior of the requested residual radius range (e.g. all squared sides .86 give r = .344). Yet its **total** labelled volume is only $0.155^{10}<8.1\cdot10^{-9}$, before radius exclusions. It is not representative of the full volume at μ ≥ 0.1.

## 2. A linear bound on support

For any probability vector w, if x lies in all five unit balls, then
$$
 |x-\textstyle\sum_i w_i p_i|^2
 \le 1-\sum_{i<j} w_i w_j D_{ij}
 =1-V_D .
$$
This is obtained by expanding the weighted sum of the five unit-ball inequalities. Therefore any n of sum zero and any $t>0$ give
$$
 n^T x\le
 \alpha n^T w-\frac{n^T D Jw}{2(L+U)}-\frac{3 n^T D1}{40}
 +\|n\|\left(E\|Jw\|+\frac{1+t^2-V_D}{2t}\right).
$$
Here we used Cauchy and the tangent bound $\sqrt z\le(z+t^2)/(2t)$. The right side, including the centre translation, is affine in the ten squared distances. Upper approximations to both norms are safe because $V_D\le 2/5$.

The six support records in [supports/](supports/) are each [[n, integer weights, 1000t], 10⁷ times the chosen upper bound]. Normalize weights by their sum. The first check maximizes each coefficient independently at d or 1. The second explicitly evaluates the rational upper bound at every corner. The same bounds hold after any relabelling of the sites, since the cube is permutation invariant.

## 3. Five colours

Give x the index of its largest coordinate in this placement, breaking ties arbitrarily. Sort its coordinates in decreasing order, chosen coordinate first. Relabelling preserves the support bounds, so every sorted point lies in the same outer polytope. In the four nonnegative gaps $g_i=x_i-x_{i+1}$ the linear form $n^Tx$ has coefficients $\sum_{j\le i}n_j$. In particular the fourth support direction (1,1,1,1,−4) gives $\sum i g_i < 4$, so $\sum g_i\le4$ is a valid starting bound.

For two points of the same colour put their common label first, then reverse the last four entries of the second sorted point. This maximizes distance over permutations of those four entries by the rearrangement inequality. Squared distance is convex in the two points together, so it suffices to check vertex pairs, including each vertex against its own reversal. Both exact checks give 21 vertices, maximum squared distance < 0.996709, below 0.9999².

One placement and one label rule per shape suffice; no enumeration of the input set X is needed. The labels depend only on the sites. The proof covers boundaries and nonclosed X directly.

## 4. Replay

From the repository root with assertions enabled:

```sh
cd Borsuk/agents/borsukgram5
for f in span corners; do
  uv run --no-project --with numpy python "$f.py" || exit 1
done
```

[span.py](span.py) with --run writes missing support records atomically, resuming after each, then verifies them. It clips the initial gap simplex with homogeneous integer vertices. [corners.py](corners.py) instead enumerates feasible intersections of all independent sets of four boundary planes in gap coordinates. It uses no clipping or candidate generation code. Each compares rational vertex pairs exactly. Both reuse only the relevant independent vertex utilities from [the previous certificates](../borsukcell5/PROOF.md). No floating-point optimization enters either acceptance test.

---

# An exact cost obstruction for small axis-aligned boxes

**Claim (two exact counts, review pending).** Consider the shapes of five affinely independent balancing contacts with minimum weight μ ≥ 0.1, 0.30922 < r < 0.3659, and no four anchors reaching S ≥ 0.36384. After arbitrary contact permutations, at least **107,221,275** axis-aligned boxes of side at most **0.040 in each squared distance** are needed to cover them.

This is a packing statement, not a lower bound for all proof strategies. It uses precisely the exclusions in [COUNT.md](COUNT.md), not later improvements to those exclusions. It does not exclude adaptive, larger, or coupled cells. In particular [SPREAD.md](SPREAD.md) certifies an entire 0.155-side box in a different way.

## Witness and counting

Let each squared distance independently be $(967-41k)/1000$ for $0\le k<12$. Check definite rank, positive balance, minimum weight and r. The exact labelled count is 12,866,552,949. The side constraint allows at most one labelled grid point per box since the step is 0.041. A box allowed all 5! permutations therefore covers at most 120 labelled grid points. Divide and round up; stabilizers cannot weaken this lower bound.

These are shapes of actual sets of diameter 1. Given the five sites $p_i$ of radius R = √r about zero, add $q=-(1-R)p_1/R$. It is strictly inside the ball since R > 1/2, gives one distance 1 and preserves all five contacts. The squared distances $|q-p_j|^2=1-(1-R)D_{1j}/R$ for j ≠ 1 are at most 0.967 since R < 0.61 and all squared distances among the five are ≥ 0.516. If qp₁ is absent among the four vertices, their squared minimum radius is ≤ $3\cdot0.967/8<0.36384$. Otherwise two incident edges from q have squared length ≤ $1-0.39\cdot0.516/0.61 < 0.671$. For arbitrary probability weights α on these four vertices, call those two indices j,k. Their weighted variance is at most
$$
 \frac38\cdot0.967-\frac{0.967}{2}\sum_i(\alpha_i-1/4)^2
 +\frac14\cdot0.033-0.296\,\alpha_q(\alpha_j+\alpha_k)<0.36384.
$$
Indeed if one weight is ≤ 0.128 the squared-deviation term alone suffices. Otherwise the final negative term alone suffices. Taking the maximum over weights gives the squared minimum radius (the minimizing centre is a convex combination of active sites). Repetitions use at most three sites. The bound extends to any four points of the closed hull: minimum enclosing radius is convex as a function of the ordered tuple, since the same convex combination of enclosing centres works with the averaged radii. Thus the four-anchor exclusion is genuine. 

## Exact replays

- [pack.cpp](pack.cpp), edge system. Work in units of 0.001 for squared distances. From a distinguished vertex 0 let b be the four incident squared distances. Twice the Gram of the four edge vectors is M with $M_{ij}=b_i+b_j-d_{ij}$. Check positive definiteness by leading minors, solve $Mx=b$ by cofactors. Circumcentric weights are x and $1-\sum x_i$, and $r=b^Tx/2000$. [packing.txt](packing.txt) gives the cumulative cutoffs j/100, labelled counts, and lower bounds after the symmetry quotient, one row per j.
- [pack_x.rs](pack_x.rs), lifted system. With $A_{ij}=1000-d_{ij}$, solve $Ay=1$ by eliminating vertex 0. Write $a=1000\cdot1-b$. Test the scaled Schur complement $1000A_{1:4,1:4}-aa^T$ for positive definiteness, solving with right side b by an independent two-row minor expansion. Then $y_0=(1-a^Ty_{1:4})/1000$, $\lambda=y/\sum y$, and $r=(1-1/(1000\sum y))/2$. Check the radius and weight cuts by multiplication.

Both exploit label symmetry, but the first chooses the vertex of **minimum** incident sum and the second the **maximum**. Break ties by averaging. Sort the four incident edges; run over all six remaining edge indices. If v is the number of vertices tied at the chosen extreme and the sorted incident list has multiplicity factor $f=\prod_\ell n_\ell!$, each retained line contributes $5\cdot(24/f)/v$ labelled objects: 5 choices of distinguished vertex, 24/f incident permutations, and division by v for counting the same labelled shape from several distinguished vertices. For repeated incident values only the *sum over all remaining assignments* needs this multiplicity; each permutation reindexes that sum bijectively. Both accumulate in twelfths and check the unfiltered mass $12\cdot12^{10}$.

All three- and four-row minor sums in the first program are bounded by $6\cdot2000^3$ and $24\cdot2000^4$ respectively. Each weight numerator is bounded by $24\cdot1000\cdot2000^3$, hence even the final numerator dot b fits signed 64 bits. Radius cross-products widen before multiplication. In the second program two-row minors fit 64 bits ($2\cdot10^{12}$), and remaining products use 128 bits (scaled determinants ≤ $24\cdot10^{24}$, replaced-column determinants ≤ $24\cdot10^{21}$, final comparisons < $10^{32}$).

```sh
cd Borsuk/agents/borsukgram5
c++ -std=c++20 -O3 -Wall -Wextra -Werror pack.cpp -o pack
rustc -C opt-level=3 -D warnings pack_x.rs -o pack_x
./pack 12
./pack_x 12
```

For a quick test, 8 levels instead of 12 give 975,972,978 labelled at μ ≥ 0.1 and at least 8,133,109 boxes. These results concern the particular ten-coordinate packing, not all shapes with small μ or arbitrary parameterizations.

---

# Closed boxes of five-contact shapes

## Claim and coordinates

Use diameter one. For each data file in [cert/](cert/), write D₀ for the symmetric hollow matrix of the ten **squared** distances in lexicographic pair order (units 10⁻⁸). Write w for the stored halfwidth (units 10⁻⁶).

**Claim, exact checks pending review.** Every affinely independent five-contact shape in the closed box $|D_{ij}-(D_0)_{ij}|\le w$, after any relabelling, admits five parts of diameter **≤ 0.9999**. The parts cover the whole intersection of the centred minimum ball and the five unit balls about the contacts. This is one partition per box up to isometry, not a sampled colouring. The boxes do not form a cover of the full domain.

The coordinates are ten-dimensional when r varies and generically nine-dimensional at fixed r. Here r is squared radius. Set $A=11^T-D$ and $J=I-11^T/5$, with 1 the all-ones vector. In the relevant range the lifted contacts $(\sqrt2 p_i,\sqrt{1-2r})$ have Gram A, which is positive definite by affine independence. Thus
$$
 \lambda={A^{-1}1\over 1^TA^{-1}1},\qquad
 r=(1-(1^TA^{-1}1)^{-1})/2,\qquad
 G=r11^T-D/2.
$$
The λᵢ are positive and sum to one. Conversely for A positive definite with $A^{-1}1>0$, G is positive semidefinite of rank four (conjugate the projection perpendicular to $A^{-1/2}1$), realizing these sites with positive balance. For feasible coordinates require also $0<D_{ij}\le1$ off diagonal. The weighted mean squared distance to any point x is $r+\|x\|^2$, proving minimality. At positive weights $\partial r/\partial D_{ij}=\lambda_i\lambda_j$ for i < j. Differentiating is unnecessary for the following **nonlocal** bound:
$$
 r=\max_{\alpha\ge0,\ 1^T\alpha=1}\frac12\alpha^T D\alpha,
 \qquad |r-r_0|\le(2/5)w .
$$
Indeed the quadratic is r minus the squared norm of the weighted site sum; $1-\|\alpha\|^2\le4/5$. This also works for zero balancing weights.

## Transfer without a least-weight denominator

The subscript 0 refers to D₀. On $1^\perp$ let $H=JGJ=-JDJ/2$, and write B for its positive square root. In this fixed Euclidean four-space the sites have the form
$$
 p_i=BJe_i+u,\quad Bu=b=JG1/5=-JD1/10,
 \qquad \|u\|^2=1^TG1/25 .
$$
This follows by centring the rows of a realization, then rotating the centred rows to those of B. Matrices and vector norms below use the Euclidean operator norm and Euclidean norm respectively.

A stored bound m satisfies $H_0>mI$ on $1^\perp$, m > 2w. The row sum bound on $D-D_0$ gives $\|H-H_0\|\le2w$. Two row sums of a symmetric hollow perturbation differ by at most 6w because the common edge cancels. Their centred vector thus has norm ≤ $3\sqrt5 w$ (variance ≤ range²/4), so $\|b-b_0\|\le 3w/4$. Set
$$
 \tau=\sqrt{m-2w},\quad
 d={2w\over\sqrt m+\tau},\quad
 \eta=\sqrt{4/5}\ d+10^{-5},\quad
 \zeta={3w/4+d\|u_0\|\over\tau},\quad U=\sqrt{r_0+2w/5}.
$$
Then $\|B-B_0\|\le d$: the difference Z satisfies $BZ+ZB_0=H-H_0$. Test this equation on a unit eigenvector of symmetric Z attaining its norm in absolute value. Also $B(u-u_0)=b-b_0-Zu_0$, proving $\|u-u_0\|\le\zeta$.

Let Pᵢ be the rounded template sites (each within $10^{-5}$ of $p_{0i}$); write R,C for the encoded rational bounds. We impose
$$
 |x|^2\le R,\qquad |x|^2-2P_i\cdot x\le C .
$$

* Mode 0: keep the original centre. It suffices that $R\ge U^2$, $C\ge 1-r_0+2w/5+2U(\eta+\zeta)$. Indeed $|p_i-P_i|\le\eta+\zeta$ and $|x|\le U$.
* Mode 1: translate everything by $u_0-u$. It suffices that $R\ge(U+\zeta)^2$, $C\ge(1+\eta)^2-r_0+2U\,10^{-5}$. Indeed the corresponding translated sites are within η of Pᵢ, since $\|Je_i\|=\sqrt{4/5}$, and $|P_i|^2\ge r_0-2U\,10^{-5}$.

There is no denominator involving a weight. Rank loss of H and loss of positive balance are different phenomena. In particular a small fifth weight alone need not make a box narrow.

## Certificate format and verification

Each JSON array comprises name, D₀ upper triangle in units $10^{-8}$, w and m in millionths, mode, P in units $10^{-5}$, R and C in millionths, 30 junctions, 120 cut lists, and high-precision reference rows Y in units $10^{-13}$. Roundoff in the **search** is immaterial.

1. [check.py](check.py) derives the exact centre by the inverse above; it tests $H_0>mI$ on $1^\perp$ by adding $11^T$ to $H_0-mJ$. To orient the rounded P, let W be the first four rows of Y and set $Z=W^{-1}G_{0,1:4,1:4}W^{-T}$. The check $\|Z-I\|_\infty<10^{-9}$ in absolute row sum gives $\|\sqrt Z-I\|_2<10^{-9}$. Recreate row five of Y from λ and multiply all rows by $\sqrt Z$. These exact sites differ from P by ≤ $10^{-5}$ by the explicit distance and norm checks.
2. [cross.py](cross.py) forms the edge Gram at vertex five. Solving for the circumcentre by determinants verifies positivity and r. Test m on the basis $e_i-e_5$ of $1^\perp$. The second orientation check uses $Y^TY>10^{-3}I$ and the [alignment lemma](../borsukcell5/PROOF.md): there is an exact realization within Frobenius norm $\sqrt{2000}\|YY^T-G_0\|_F$ of Y. Both scripts verify the stored R,C using rational root bounds.

**Cover and diameter.** The bent-cell construction and exact vertex primitives are those of [the preceding certificates, §3](../borsukcell5/PROOF.md). Junctions $v(S)$, in units of $10^{-5}$, are indexed by nonempty proper subset masks 1 through 30. Each permutation of the five labels (in lexicographic order) gives one cone on its four proper prefixes, coloured by its first label. The two checks verify nonzero determinants with opposite signs across all adjacent swaps. The common facet of each adjacent pair therefore has cones on both sides. A segment from an interior point to a missed open set can be chosen to avoid the finitely many faces of dimension ≤ 2. First exit from the finite closed union cannot occur in a cone interior or a facet interior. Thus the cones cover.

Restrict to sums of nonnegative ray coefficients ≤ 3. This follows from R by dotting with the sum of the four rays in the first check, and by bounding the norm of the coefficient-sum functional in the second. For each cut $(i,z)$, z in units $10^{-4}$, impose $2(z-P_i)\cdot x\le |z|^2+C$, or for i = 0 take $P_i=0$ and use R for C. Necessity follows from $|x-z|^2\ge0$. Every vertex pair in the union of clipped polytopes of each colour is checked, sufficient by convexity. One check clips exactly in coefficient space, flooring on the $10^{-5}$ Cartesian grid and charging $4\cdot10^{-5}$ per pair; the other solves ambient four-plane intersections and charges $2\cdot10^{-6}$ per pair for nearest rounding. All arithmetic affecting acceptance is rational or integer. Signed 64-bit distance products are used only below $10^7$ in absolute coordinates.

Choosing the least available label on overlaps gives a partition; restriction to any X in the lens, even nonclosed, preserves the uniform diameter margin. No sample-to-continuum inference is used.

## Measured boxes

The following widths are **certified lower bounds on achievable tolerance**, not claims of maximality. Mode 1 recentres the partition with the sites. Miss = smallest larger attempted width not passing that search (either mode), not an obstruction. The timing column measures continuation including failed fits, not initial seeding or the two replays. The inputs named al_* round previously studied squared distances; [points.py](points.py) gives every construction. These were successful examples, not random draws. Four more pilots at w = .0005 (regular .31 and .318, near-face .31, archived .040) did not pass the initial search. In particular these data cannot justify uniform extrapolation to unsampled shapes.

| Centre | r | min λ | m | w | mode | first larger miss | CPU s |
|---|---:|---:|---:|---:|---:|---:|---:|
| [triple](cert/triple.json) | 0.310000 | 0.03623 | 0.14283 | 0.001976 | 0 | 0.002000 | 9.59 |
| [equal](cert/equal.json) | 0.324000 | 0.20000 | 0.40500 | 0.001937 | 1 | 0.001997 | 7.37 |
| [mild](cert/mild.json) | 0.330000 | 0.18248 | 0.35163 | 0.003375 | 1 | 0.003480 | 7.90 |
| [pairs](cert/pairs.json) | 0.337000 | 0.19305 | 0.35786 | 0.004750 | 1 | 0.004898 | 8.10 |
| [al_cont_d0.140](cert/al_cont_d0.140.json) | 0.348475 | 0.19943 | 0.29206 | 0.003996 | 0 | 0.004000 | 8.55 |
| [short](cert/short.json) | 0.350000 | 0.14641 | 0.17860 | 0.003875 | 1 | 0.003996 | 7.49 |
| [light](cert/light.json) | 0.355000 | 0.06291 | 0.32341 | 0.013000 | 1 | 0.013406 | 11.37 |
| [al_cont_d0.100](cert/al_cont_d0.100.json) | 0.357786 | 0.17506 | 0.18764 | 0.002784 | 0 | 0.002905 | 6.82 |
| [flat](cert/flat.json) | 0.360000 | 0.00332 | 0.28992 | 0.011500 | 1 | 0.011859 | 10.48 |
| [upper](cert/upper.json) | 0.366000 | 0.19399 | 0.39857 | 0.020000 | 1 | 0.020625 | 11.69 |

## Replay and scope

With assertions enabled, from the repository root:

```sh
cd Borsuk/agents/borsukgram5
for f in check cross span corners light mutate stress outcomes count; do
  uv run --no-project --with numpy python "$f.py" || exit 1
done
```

The checkers import selected primitives from [borsukcell5](../borsukcell5/), not data from a local search. No solver or special arithmetic package is required for verification. Both box checks pass all ten templates. [mutate.py](mutate.py) independently rejects changes to width, eigenvalue bound, frame, orientation, tangents and radius cap, and rejects two changes to the common support proof. [stress.py](stress.py) is only a numerical falsification test: 1,024 corners of the shared cube, 9,812 balancing template corners and 52,936 additional shapes for the deletion estimates.

Candidate generation: [design.py](design.py) tries 18 separation passes at w=.0005, [optim.py](optim.py) increases w and brackets the first loss by warm continuation, in both alignment modes. These fits are nonconvex; a miss is not an upper bound. For reproduction use a **copy** with empty cert/ and results/, NumPy and SciPy installed, run design.py on the ten names above, then optim.py without arguments. Keep neighbouring data in place. The archive is the authority for exact checks, not numerical reproducibility. [count.py](count.py) --run and [holdout.py](holdout.py) resume their own numerical experiments.

[SPREAD.md](SPREAD.md) covers a full squared-distance cube by six common supports. [PACKING.md](PACKING.md) gives the packing obstruction to using only boxes as small as those measured here. [COUNT.md](COUNT.md) estimates broader workload; [LIGHT.md](LIGHT.md) addresses small weights and weak rank.


---

# Small weights cost quadratically; small rank can be treated separately

Use diameter one and the notation of [the box proof](PROOF.md). Let the five contacts be pᵢ with centre zero, radius R = √r and minimum balancing weight μ. Write $m_*=\lambda_{\min}(H|_{1^\perp})>0$. No unproved cover is assumed in the geometric estimates below.

## 1. Find a large four-anchor radius

Let h be the distance to the boundary of the contact simplex. Its nearest point u belongs to a facet perpendicular to u and is the orthogonal projection of zero to its plane. Indeed the largest centred ball in the simplex has radius the least distance to a supporting facet hyperplane. Its tangency point belongs to the simplex and hence to that facet. Its four vertices are at radius $\sqrt{r-h^2}$ about u and balance there (nonnegative weights suffice). The minimum squared radius of those four vertices is therefore exactly $S=r-h^2$.

We have
$$
 h^2\le\min\left(r\frac{\mu^2}{(1-\mu)^2},\frac{m_*}{2}\right).
$$
For the first bound discard a site of weight μ, leaving normalized barycentre $-\mu p_i/(1-\mu)$ on a facet. For the second, the barycentric coordinate functions have gradients $v_i=B^{-1}Je_i$ in the centred frame. Their sum is zero. For a unit eigenvector z of H at $m_*$, $\sum_i(v_i\cdot z)^2=1/m_*$. For numbers of sum zero the squared ℓ¹ norm is at least twice the squared ℓ² norm (separate signs). Thus $\sum\|v_i\|\ge\sqrt{2/m_*}$. Since each facet distance is $\lambda_i/\|v_i\|$, their least is at most $1/\sum\|v_i\|$.

**Application.** Whenever $r-\min(r\mu^2/(1-\mu)^2,m_*/2)\ge0.36384$, invoke the [four-anchor criterion](../borsukfive4/PROOF.md) subject to its review status. This incurs no loss. More generally a four-contact **whole-lens** result at S with target T gives target
$$
 T\frac{R+h}{\sqrt{r-h^2}} .
$$
Indeed shrinking the set about u by $\sqrt{r-h^2}/(R+h)$ puts it in that ball and preserves all four unit-ball cuts by convexity. This is a linear loss in h/R, not automatically harmless. A theorem only on true four-contact sets can also be used: add the four unshrunk vertices to the shrunken set, which has diameter ≤ 1 and minimum radius √S. If that theorem assumes diameter exactly one and does not apply to such an augmented set, do not silently rescale r.

## 2. A better transfer to a three-site body

Put $\gamma=h/R\le\mu/(1-\mu)\le1/4$. Among the four vertices at u, delete the lightest in their new convex balance. Its weight ≤ 1/4, so the normalized combination of the other three is within $\sqrt{r-h^2}/3$ of u. By orthogonality the distance bR of their plane from zero satisfies
$$
 b^2\le\frac{1+8\gamma^2}9.
$$
The plane foot F lies in the triangle's interior for r ≥ 0.30922. Otherwise the segment from the normalized combination to F meets a side at distance at most $R/\sqrt6$, whereas all sides are at distance at least $\sqrt{r-1/4}>R/\sqrt6$. The inequality is tight for an axial apex over a regular tetrahedron, in the sense that all triples from its base give equality.

If b ≤ 1/3, the triple already fits the transverse height condition of [the three-site body](../borsukfour4/PROOF.md) §1, region B. If b > 1/3 let $a=R\sqrt{1-b^2}$ be its circle radius. Choose a new centre c on the segment from zero to F, with $|F-c|=a/\sqrt8$. Then
$$
 |c|=bR-a/\sqrt8,\qquad
 R'=3a/\sqrt8,\qquad
 r(1-\gamma^2)\le(R')^2\le r .
$$
The **same** three sites are at radius R′ about c with normalized plane distance 1/3. They are still pairwise within one, and their circle gaps are unchanged and < π. Shrink X about c by $R'/(R+|c|)$; it stays inside the three unit balls since c belongs to each. Any five-cover of that three-site body of diameter T therefore yields diameter at most
$$
 T\frac{R+|c|}{R'}\le T\left(\frac{3+\sqrt{1+8\gamma^2}}{3\sqrt{1-\gamma^2}}-\frac13\right)
 = T\,(1+2\gamma^2+O(\gamma^4)).
$$
The inequality uses monotonicity in b. **This needs the whole three-site body result**, not just the four-contact theorem for actual sets, since the shifted triple need not balance at c.

**Conditional numerical consequence.** The [current status](../borsukfour4/STATUS.md) reports T = 0.9997 for region B over [0.30922,0.31675], pending review. If that full input holds, for $0.314\le r\le0.31675$:

- μ ≤ 0.0099 **or** $m_*\le0.00005$ gives diameter ≤ 0.9999.
- μ ≤ 0.012 gives diameter strictly below one.

[light.py](light.py) checks the endpoints by rational root bounds including the lower radius. In particular this targets the near-singular tail in [COUNT.md](COUNT.md), not only the lightest weights.

## 3. What remains

For two small weights of sum s, simply keeping the other three already gives a triangle point of distance ≤ $Rs/(1-s)$ from zero. When $s\le1/4$ this fits region B without any radius or margin loss. More exactly the squared distance after deleting i,j is
$$
 \frac{rs^2-\lambda_i\lambda_j D_{ij}}{(1-s)^2}.
$$
For small rank or one light weight away from either established radius range, the algebra alone does not supply a cover. Extending the **body** certificate B up the radius axis or proving a four-anchor criterion with smaller S would give concrete new ranges by the formulas above. Whole three-site bodies cannot work indiscriminately: no fixed set is asserted to contain all points of such a relaxation simultaneously.

---

