# Review request: S ≥ .363, arbitrary four hull anchors

Please check the new **sign and minimum** lemma in §2, the shared multiset compensation in §4 and the relative rank permutations in §5. In particular scrutinize orientation when one height exceeds .5, equality and ties, the direction of all one-sided root errors and the use of fixed-width intermediates in the inherited moment routine. Compare [clip.py](clip.py)/[mixed.py](mixed.py) against [walk.py](walk.py)/[direct.py](direct.py); [mutate.py](mutate.py) should reject all seven changes twice. The claimed result is about X, not every point of an unconstrained one-sided outer body at once.

Full proof and shape-space derivation follow. Neither the sampled graph brackets nor the numerical optimizer are premises.

---

# Four anchors by choosing the sign and protecting one minimum

**Claim for review.** Let X ⊂ ℝ⁴ have diameter one. Suppose four points of its closed convex hull have squared minimum enclosing radius $S\ge .363000$. Then X is covered by five sets of diameter **≤ .9998**.

Here S refers to the four anchors, not X. The previous [reviewed certificate](../borsukfive4/PROOF.md) had .36384. The new selection depends on X, not just on the anchors. In particular this is **not** a partition of the entire one-sided relaxation for an arbitrary choice of sign. The labelled data in [MAP.md](MAP.md) are not used in the proof.

## 1. Coordinate reduction

[REGION.md](REGION.md) proves the shape characterization. All four sites must be active and positively balance about their own minimum centre. Move this centre to zero and choose a unit normal to their span. Identify the horizontal three-space with the sum-zero hyperplane in ℝ⁴. Use $e=1/4$ times the vector of ones, $P=I-11^T/4$, $M=P\Delta P$, $A=\sqrt{I+M}$, $v=P\Delta e$, and let B have the four horizontal site vectors as columns. As in [the earlier proof, §3](../borsukfive4/PROOF.md), choose the frame so
$$
 \sqrt2 BP=AP,\qquad
 \sqrt2 Be=A^{-1}v,\qquad
 d=3/8-S=b/16-v^T(I+M)^{-1}v/2 ,
$$
where b is the sum of the six deficits. Indeed $2PB^TBP=P+M$, and multiplying the Gram by e gives the other identities. Thus the frame exists independently of which permutation is used to sort a point.

Write a point as $(x,\tau)$ with horizontal coordinates in **decreasing** order, simultaneously relabelling anchors. Put $z_i=x_i-x_{i+1}$, $X_j=P\mathbf1_{\{1,\ldots,j\}}$ and $y=(z_1,z_2,z_3,\tau)$. Then $x=\sum z_jX_j$ and
$$
 q(y)=\|x\|^2+\tau^2=y^TGy,\qquad
 4G=\begin{pmatrix}3&2&1&0\\2&4&2&0\\1&2&3&0\\0&0&0&4\end{pmatrix}.
$$
Each point of X is at distance at most one from every anchor. Averaging the squared inequalities with the positive balance gives $q\le1-S$. By $q\ge j(4-j)z_j^2/4$, all gaps are in [0,1] and $|\tau|\le1$. This uses neither a contact assumption for X nor the position of its enclosing centre.

## 2. Choose a sign and a privileged index

Call a point of absolute height h exceptional if
$$
 (h+1/2)^2+z_3^2/2>1 .
$$
For distinct horizontal minima at two points with last gaps g and g′, the horizontal distance is at least $(g+g')/\sqrt2$: project onto the normalized difference of the two minimum axes.

We can orient the normal and designate an original coordinate L so **all** points satisfy $\tau\ge-1/2$ and **every negative-height exceptional point has unique minimum L**.

1. If some point has height magnitude >1/2, orient it positive. Its vertical separation from any negative point at height −h is > h+1/2, so h < 1/2. For an exceptional negative point the horizontal distance to that positive witness is strictly less than $z_3/\sqrt2$. Moving that little from a point with gap $z_3>0$ preserves its unique minimum. Therefore L can be chosen as the witness's minimum. If no such exceptional point exists choose L arbitrarily.
2. Otherwise all absolute heights are ≤1/2. If either side has no exceptional points of nonzero height, take it negative and choose any L. Else take exceptional points on opposite sides, and write $u=(h+1/2,g/\sqrt2)$ and $v=(h'+1/2,g'/\sqrt2)$. Distinct minima would give squared distance at least $\|u+v-(1,0)\|^2$. Subtracting one gives
$$
 (\|u\|^2-1)+(\|v\|^2-1)+2(1-u_1)(1-v_1)+2u_2v_2>0,
$$
a contradiction. Both gaps are positive; fixing one witness on the upper side forces a common minimum below.

Thus, for any point at which L is **not last**, the following six linear inequalities hold. For $\ell\in\{.150,.255,.300,.320,.350,.400\}$ let $u$ be $\sqrt{1-\ell^2/2}$ rounded down to six decimals by integer comparison. Then
$$
 \ell z_3/2+u(1/2-\tau)\le1 .
$$
For negative heights this follows by Cauchy from the circle, and for nonnegative heights from $z_3\le1,\ u\le1$. The certificate uses these cuts only on peripheral parts. Ties in sorting are harmless, since any exceptional negative point has a strict minimum.

## 3. Shared radius-coupled bounds

Here $s=.363$, $D=3/8-s$ and $N=16D/(1-8D)$; then $b\le N<1$ by [REGION.md](REGION.md). We have $\|M\|\le N$ by the row sum bound, and $\|v\|\le N/4$ since the four row sums lie in [0,N]. For k = 1,2,3 let $w_k$ put equal masses on the last k coordinates. Averaging the corresponding unit-ball constraints gives
$$
 q(y)+S-1-\sqrt2\sum_{j=1}^3 z_j\,p_{kj}\le0,
 \qquad p_{kj}=\sqrt2\,X_j^TBw_k .
$$
Use the [previous §3 expansion](../borsukfive4/PROOF.md) with $c_i=\binom{1/2}{i}$:
$$
 p^6_{kj}=X_j^Tw_k+\sum_{i=1}^6c_i X_j^T(P\Delta)^i(w_k+(2i-1)e),
 \quad d^6=\tfrac12\sum_{i=1}^6(-1)^{i+1}e^T\Delta(P\Delta)^{i-1}e .
$$
These are the degree-six series of $p_{kj},d$ by §1 and $\binom{-1/2}{i-1}=2ic_i$. Evaluate absolute tails at −N: $|d-d^6|\le E_d=N^7/(32(1-N))$ by the geometric series starting at $v^TM^5v/2$, and $|p_{kj}-p^6_{kj}|\le E_{kj}$ with
$$
 E_{kj}=\sqrt{j(4-j)/4}\left[
 \sqrt{1/k-1/4}\left(1-\sqrt{1-N}-\sum_{i=1}^6|c_i|N^i\right)
 +\tfrac N4\left((1-N)^{-1/2}-\sum_{i=1}^6 2i|c_i|N^{i-1}\right)\right].
$$

Draw six independent matrices, each the unit symmetric edge ij with probability $\delta_{ij}/N$, or zero with remaining probability. Replace every degree-i product's Δ factors in order by N times the first i draws. Their expectations recover the products entrywise; no commutation is assumed. Conditional on the multiset m, every ordering is equiprobable. Denote the conditional averages of the two resulting polynomials by $p^m_{kj}$ and $d^m$. There are $\binom{12}6=924$ multisets. Define conservative coefficients
$$
 f^m_{kj}=-\sqrt2(p^m_{kj}+E_{kj}),\qquad h^m=d^m-D-E_d .
$$
It suffices to round each coefficient down, since $z_j\ge0$. In particular $\mathbb E[h^m]\le0$. For any nonnegative prices $\beta_{kj}$ we may take
$$
 C_{kj}\le\min_m(f^m_{kj}+\sqrt2\,\beta_{kj}h^m).
$$
Then $q+C_kz+s-1\le0$ by taking expectations for each coefficient. The nine prices and three rows of coefficients are stored in the certificate. For any proposed rational tangent point u we use
$$
 (2Gu+(C_k,0))^Ty+s-1-u^TGu\le0,
$$
which follows by subtracting $q(y-u)\ge0$.

## 4. A mixed support without a gap subdivision

Maximizing each coefficient separately loses information about which edge is short. For a common mixture $0\le w\le1$ and $k=2$ or 3 set $F^m=(wf^m_1+(1-w)f^m_k,0)$. For any nonnegative price λ, by linearity
$$
 \mathbb E[q(y)+F^m\cdot y+s-1+\lambda h^m]\le0.
$$
This time use a **single price on the full constraint**. For a proposed plane $u\cdot y+c\le0$ require for **every** m
$$
 c\le s-1+\lambda h^m-\tfrac14 (F^m-u)^T G^{-1}(F^m-u).
$$
The plane's left side then minorizes the integrand by completing the square, hence the plane is valid. For $(a,b,c,t)$ the inverse quadratic form is $a^2+(b-a)^2+(c-b)^2+c^2+t^2$. No choice of weights depending on an unknown draw or on the point is made. The two retained mixed planes tighten the bound near the first-gap axis. Rounding F down coordinatewise before the square test is valid because the resulting *integrand* is still necessary when the gaps are nonnegative; no monotonicity of the inverse quadratic form is assumed.


## 5. Partition and finite comparison

The chosen sign and L define a five-label rule. Let i be the rank of L under sorting (1 = largest, 4 = smallest). For row $(p_i,q_i,r_i,t_i)$ of the certificate use the **central** label if
$$
 \tau\ge p_i z_1+q_i z_2+r_i z_3+t_i;
$$
otherwise use the original coordinate index with largest x as the **peripheral** label. Break all sorting ties by index. The test uses closed comparisons on both sides of each interface; continuity of labels is not required.

For each of four ranks and two types start at the box $[0,1]^3\times[-1/2,1]$. Intersect with the appropriate central cut or its opposite, all recorded §3 and §4 planes and, for peripheral rank 1–3, the six §2 constraints. This yields eight bounded outer polytopes. For two central points any relative permutation of the horizontal coordinates matching the rank of L is allowed. For two peripheral points in the same part the two first ranks must also match. With one rank fixed at each end, reverse the remaining free ranks to maximize the squared distance (rearrangement inequality), or just test all admissible permutations. In either case it suffices to check vertex pairs by convexity, including both vertices of a pair coinciding before the relative permutation. These are inequalities on the **whole polytopes**, including boundary ties.

The supplied [rule363000.json](rule363000.json) verifies the target .9998. Use the same rule for every S ≥ .363; the frame depends on the sites and the sign and L on X. Every point belongs to one of the checked cells. Restricting them back to X and assigning overlap points consistently therefore proves the claim, including for nonclosed X. If five nonempty parts are desired, subdivide when X has at least five elements.

## 6. Certificate and exactness

The array contains:

- Header [s in millionths, 0, 0, T in millionths]. The two zeros identify circle mode.
- Nine twice-prices $2\beta_{kj}$ in row order, then three rows of coefficients [C₁,C₂,C₃,0,s−1] scaled by $10^8$ (rounded down).
- Four interface rows in rank order scaled by $10^8$.
- Flattened tangents, each [zero-based support row, four coordinates of u in millionths].
- Each subsequent row is [k−1, w, λ, four components of the normal, constant], with all but the first entry scaled by $10^8$.

[clip.py](clip.py) and [mixed.py](mixed.py) use multiset recursion, homogeneous integer clipping and maximum-distance rearrangement. The inherited [integer routines](../borsukfive4/check.py) sum orderings by their leading factor. The sole fixed-width products in the acceptance calculation are there: each scaled $4P$ has row 1-norm 6, an edge switch has norm ≤1, six factors and at most 720 summands give ≤$720\cdot6^6$. The remaining row and column factors, including the sum over four entries, cost less than $10^4$, so signed 64-bit products and partial sums fit before conversion to arbitrary-precision integers. All other acceptance calculations use arbitrary-precision integers or exact rationals. A clipping edge is the intersection of at least three common supporting hyperplanes; testing all pairs sharing three active indices is a superset and any extra points remain in the clipped polytope. The first check has 1,327 final vertices, maximum squared distance rounded for display 0.999426853504.

[walk.py](walk.py) and [direct.py](direct.py) use the independent [ordered expansion](../borsukfive4/cross.py) over all $7^6$ words, lower roundings before the inverse quadratic calculation, a walk on the vertex-edge graph and every admissible relative permutation. The point $(0,0,0,t_i)$ is a checked vertex by the three lower gap facets and the interface. Enumerating all active triples of normals includes each incident extreme edge direction; moving to the next tight constraint recovers its other endpoint. Connectivity of a polytope's vertex graph completes the enumeration. Flooring five ambient coordinates to a $10^{-9}$ grid costs less than $5\cdot10^{-9}$ per pair by the triangle inequality. This check also finds 1,327 vertices; the largest rounded squared distance is $999426854336263701/10^{18}$ before charging for rounding.

Both root bounds use integer comparisons or integer square roots and one-sided rational enclosures. There is no library trigonometric or floating square-root value in a proof inequality. The search and the numerical map are not part of acceptance.


## 7. Replay, controls and remaining gap

From the repository root with Python ≥ 3.10, assertions enabled and NumPy installed:

```sh
cd Borsuk/agents/borsukanchor4
for f in clip walk mutate; do
  uv run --no-project --with numpy python -B "$f.py" || exit 1
done
```

The checkers import the two distinct earlier integer kernels in [borsukfive4](../borsukfive4/). They need the certificate only, not the graph data, optimizer, or sampling code. [mutate.py](mutate.py) independently tests seven corruptions: lowering the asserted threshold S to .3625, lowering T to .9995, tightening a support coefficient, tightening a mixed plane, moving a rank boundary, inserting an unsupported vertical term, and dropping both mixed planes. Failures mean the proposed **certificates** no longer verify, not that those bounds are impossible.

**Discovery path.** [search.py](search.py) is an optional untrusted numerical reconstruction of the rule. It starts with a tuned rank-dependent interface. Each pass clips candidate polytopes at active vertices, adds mixed supports after optimizing the worst multiset compensation, and uses local linear programs on the active diameter constraints to improve the four interface rows. It produced [rule363000.json](rule363000.json); another run can differ across platforms. The replay uses the stored rational data. Run with NumPy and SciPy to write a separate candidate.

The change relative to the old ordered rule is **not** to relabel all sorted sectors. The rank of the protected minimum changes where the upper colour begins, and the circle cuts on the other three ranks exclude potential long pairs near the bottom face. Using the same rank for every boundary or imposing the circle in all four ranks is not justified by this proof.

The attempted shared rules at .3625 still permit a near-antipodal pair of upper points close to the first gap axis, in tension with a low witness of near-zero horizontal norm. Reassigning just the near-bottom centre did not repair the numerical pilot. This is a remaining design problem, not an obstruction for unrestricted partitions. No claim is made for .357 ≤ S < .363.



---

# Exact domain for four anchors

Let X ⊂ ℝ⁴ have diameter one and choose four sites of its closed convex hull. Every point of X is within distance 1 of every site, and the sites are pairwise at most 1 apart by convexity and continuity. Use squared distances throughout. Write $D_{ij}=1-\delta_{ij}$ for i≠j, and Δ for the symmetric hollow matrix of deficits. Put $A=I+\Delta$, $b=\sum_{i<j}\delta_{ij}$, and S for the sites' own squared minimum radius.

## Shape space

At s ∈ [.357,.375), set $a=16(3/8-s)$ and $B=a/(1-a/2)$. The exact region S ≥ s is

$$
 \delta_{ij}\ge0,\quad b\le B,\qquad
 1^T A^{-1}1\le 1/(1-2s).
$$

All matrices in the indicated simplex are positive definite by strict diagonal dominance. The region is convex by the Schur complement. It has six independent parameters; the radius is determined, not an extra parameter. At fixed S it has five dimensions. Permuting the four sites acts by the induced permutations of six edges, preserving opposition; the generic orbit has size **24**, not 720. Reflection adds no new edge permutations. Boundary stabilizers do not affect volume.

**Necessity.** The weighted variance of k points of diameter ≤1 is at most $(1-1/k)/2$. At the minimum ball centre a balancing subset of active points exists by separation, so if S > 1/3 all four must balance with positive weights α and are affinely independent. Let pᵢ be their coordinates relative to that centre. Then $2G=A-(1-2S)11^T$, where G is their Gram. Consequently $A\alpha=(1-2S)1$ and

$$
 3/8-S=\tfrac12\sum_i(\alpha_i-1/4)^2+\sum_{i<j}\alpha_i\alpha_j\delta_{ij}.
$$

In particular $\alpha_i\le1-2s$ and $\alpha_i\ge1-3(1-2s)\ge.142$. Hence $b\le.018/.142^2<1$. Writing the two least weights as $1/4-z\pm v$ and using the other two's mean,
$$
 3/8-S\ge 2z^2+b(1/4-z)^2+(1-b)v^2\ge b/(16+8b).
$$
Solving gives b ≤ B. Inverting A now gives the last condition.

**Sufficiency.** Since Δ is nonnegative with row sums <1, $A^{-1}1=(I-\Delta^2)^{-1}(I-\Delta)1>0$. Normalize it to α. With $S=(1-1/(1^TA^{-1}1))/2$ the formula for G yields a positive semidefinite matrix of rank three with kernel α: conjugate the projection perpendicular to $A^{-1/2}1$. The constructed sites have the required distances, radius and balance. They force the minimum ball by averaging squared distances with α. A diameter-one realization if needed is obtained by adding a point at distance $1-\sqrt S$ in the opposite direction to one site.

**Extrema.** All deficits can be zero, and equality b = B is attained on a single short edge: for deficit t on that edge, $1^TA^{-1}1=2+2/(1+t)$. Every edge ranges exactly from $\sqrt{1-B}$ to 1. The inner simplex b ≤ a follows by taking uniform variance $(6-b)/16$ as a lower bound for S. Thus at fixed S = s the sum lies in [a,B], and equality at a occurs for any equal row sums, including regular or two opposite short edges.

## Volume in the six squared distances

For X uniform on the 5-simplex of unit-sum edge deficits let Δₓ be its matrix, $P=I-11^T/4$, $M=P\Delta_XP$, $v=P\Delta_X1/4$. The exact labelled volume is
$$
 V(s)=\frac{1}{720}\,\mathbb E[t(X)^6],\qquad
 t-8t^2 v^T(I+tM)^{-1}v=a,\quad t\in[a,B].
$$
Indeed the scalar equation follows by taking the Schur complement in the constant direction. For deficits $tX$, S is strictly decreasing along a nonzero ray up to B: the derivative is $-\sum\alpha_i\alpha_j X_{ij}<0$ by differentiating the inverse formula. The root exists by the two simplex bounds (or their equality argument at b=B). The radial volume formula uses the Jacobian $t^5$ and the ordinary unit-simplex volume. Divide by 24 for unlabelled shapes.

Let $U=8\|v\|^2$. The row sums lie in [0,1] and average 1/2, so $0\le U\le1/2$. Each is beta(3,3) with variance 1/28; hence $\mathbb E U=1/14$. Since $\|M\|\le1$,
$$
 \frac{a^2 U}{1+a}\le t-a\le \frac{B^2 U}{1-B}.
$$
Therefore exact bounds on 720V are $a^6+6a^7/(14(1+a))$ below and $\min(B^6,a^6+\sum_{j=0}^5B^ja^{5-j} B^2/(14(1-B)))$ above. The numerical estimates from [volume.py](volume.py) are independent scrambled integrations, not accepted inequalities.

## Anchor plane and height

Work at the four anchors' own centre, put their span in the horizontal plane, and denote signed height by τ. Choose one sign so that τ ≥ −1/2 throughout X: otherwise heights differ by more than 1. Every X then lies in the four unit balls cut by that half-space. Weighted averaging also gives horizontal squared norm plus τ² ≤ 1−S. No assumption on the actual enclosing centre of X is needed. In particular there is **no** ball of squared radius S available here. If the enclosing centre is c, its squared radius r obeys $\|c\|^2\le r-S$ by averaging the constraints on the anchors. This can only strengthen the above lens; do not identify r with S unless they coincide.

## Numerical ranges

| s | B | Smallest edge squared | Smallest length (approx.) | Rigorous bounds on labelled V |
|---|---:|---:|---:|---:|
| .3625 | 2/9 | 7/9 | .881917 | [9.52,10.49]·10⁻⁸ |
| .360 | 3/11 | 8/11 | .852803 | [2.87,3.34]·10⁻⁷ |
| .357 | 36/107 | 71/107 | .814587 | [8.68,11.00]·10⁻⁷ |

Scrambled estimates in the same order: 9.73736·10⁻⁸, 2.96554·10⁻⁷ and 9.07462·10⁻⁷ (between-scramble standard errors 2.2·10⁻¹², 8.2·10⁻¹², 3.1·10⁻¹¹). Each uses eight scrambled 2¹⁵-point Sobol sets with uniform simplex spacings and 36 bisection steps. These agree with, but do not replace, the rational bounds.
