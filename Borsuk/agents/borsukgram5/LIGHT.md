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
