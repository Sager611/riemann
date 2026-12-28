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
