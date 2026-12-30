# Ball-cut four-contact meshes

**Claim for review.** Four regular contacts with squared minimum radius $.35625\le r\le .363$ suffice to cover a diameter-one X in ℝ⁴ by five parts of diameter ≤.9998. The same holds for the six-dimensional neighbourhoods in [tiles.json](tiles.json). Only an **oriented** half-space cut is used besides the contact constraints and enclosing ball; the circular-graph and [symmetry obstructions](BARRIER.md) do not contradict this.

More precisely, take four sites of the closed convex hull on the boundary of X's minimum enclosing ball. Require that their affine span contains its centre and that all six squared distances belong to **one** accepted interval in that file. The span condition is automatic for balancing contacts. There is no separate radius test. Let the horizontal space be their affine span. Orient the normal so all points have height $\tau\le1/2$, possible since otherwise two heights differ by more than one. In these coordinates the body Ω is the intersection of this half-space, the four unit balls about the contacts and their true enclosing ball. This Ω, not the larger sign-free lens, receives a single partition.

## 1. Affine model and sector

Write D for the hollow matrix of squared site distances, which all lie in $[d-e,d+e]$ off diagonal. The stored endpoints obey $d-3e>1/2,\ e\ge0,\ d+e\le1$. In the horizontal affine span use the centroid as origin and write a point as $\sum m_i p_i$ with $\sum m_i=1$. The sum-zero vector $x=m-\mathbf1/4$ measures displacement from that centroid in coefficient coordinates. Its horizontal squared length is
$$
 -x^TDx/2=\tfrac12\left(d\sum x_i^2 - x^TE x\right),\quad E_{ij}=D_{ij}-d\ (i\ne j),\quad E_{ii}=0.
$$
Since $\|E\|\le3e$ by row sums the form is positive on the sum-zero space. Sort the four coefficients x decreasingly and relabel sites accordingly. Put $z_i=x_i-x_{i+1}\ge0$, $X_i$ the centred indicator of the first i entries, so $x=\sum z_i X_i$. All points in Ω have horizontal displacement of norm ≤1 by averaging distances to the sites and convexity of the norm. Thus $\|x\|^2\le2/(d-3e)<4$. For each gap, $\|x\|^2\ge i(4-i) z_i^2/4$. We will use the stronger direct bound
$$
 \left\|\sum x_i p_i\right\|^2+\tau^2\le 1-\tfrac1{16}\sum_{i<j}D_{ij}\le 1-\tfrac38(d-e),
$$
by averaging all four squared distances to the sites. In the actual file $d-3e\ge.9$; therefore these bounds give $z_i<2$ and $-1\le\tau\le1/2$. This supplies the starting box for the mesh.

## 2. A plane valid throughout a six-dimensional box

For a candidate point of the sector use $m=\mathbf1/4+\sum z_iX_i-b$, with b either 0 or the fourth standard basis vector. Let k be respectively 0 or 1. Every point satisfies
$$
 F_D(m,\tau)=-m^TDm/2+\tau^2-k\le0 .
$$
For k=1 this is the fourth site constraint. For k=0, expansion about the actual ball centre uses $\sum m_i=1$ and equal site norms √r about that centre, giving horizontal squared distance to the centre minus r. This is the essential benefit of affine coordinates: **both** sphere inequalities are affine in D, with no interpolation of r.

At each proposed mesh node $(m_0,\tau_0)$ let L be the tangent of $F_{D_0}$ with all off-diagonal entries $D_0=d$. Then at every feasible point
$$
 L-e\sum_{i<j}|m_{0i}m_{0j}|-
 \frac{9e^2\|m_0\|^2}{2(d-3e)}\le0.
$$
Indeed expand at $m=m_0+u$, $\sum u_i=0$. The constant uncertainty is bounded by the first correction, the linear error by $3e\|m_0\|\|u\|$, and the positive horizontal second-order term is at least $(d-3e)\|u\|^2/2$. Complete the square and discard the nonnegative vertical remainder. Thus every rational mesh node, whether feasible or not, supplies a common half-space. The adaptive mesh is the boundary of the clipped outer polytope, not a sampled approximation to a sphere.

## 3. Partition and diameter

A row in the certificate is [d,e,[a,b,c,h],nodes], the scalar data in units of $10^{-7}$. Each node is [k, three gaps, height] in the same units except k. Use a central colour if $\tau\le a z_1+b z_2+c z_3+h$; otherwise use the index of the largest coefficient x. Sort with any consistent tie-break. Both verifiers include the separating plane on both sides. For each of the two cases build the bounded outer polytope from the initial box, the corresponding interface and all §2 planes. For two points of a common colour every relative permutation of their horizontal coefficients is possible in the central case, and the largest index must match in a peripheral part.

If u is the difference of the two horizontal coefficient vectors, and v the height difference, a uniform squared distance bound is
$$
 v^2+\tfrac12(d-e)\|u\|^2+\tfrac12e\|u\|_1^2 .
$$
This is obtained by maximizing the six edge contributions individually by sign, valid for *all* allowed D. It is also a convex function of u,v, so checking vertex pairs suffices. For each pair, match the free ranks in reverse order to maximize both norms: exchanging two co-ordered entries cannot decrease either the sum of absolute differences or the sum of squared differences. This follows for each convex function $f(t)=|t|$ or $t^2$ from monotonicity of $f(t+c)-f(t)$ for fixed $c\ge0$. Check both pairs of distinct vertices and each vertex against itself after permutation. This outer-polytope construction proves coverage directly, without a numerical topological-degree premise. Intersect the checked sets with Ω and then X.

## 4. Replay and exact region

From this directory with assertions enabled:

```sh
uv run --no-project --with numpy python -B replay.py
```

[clip.py](clip.py) uses rational support planes, [homogeneous clipping](../borsukfive4/check.py) and the displayed norm. Intersect every old vertex pair sharing at least three active support indices when their signs differ. This includes all crossing edges and can keep extra points, still inside the polytope. [walk.py](walk.py) independently constructs integer half-spaces, uses an [edge walk](../borsukfive4/cross.py) from the interface at zero gaps, and maximizes each metric coefficient by its own sign. Every edge direction occurs as the null direction of three independent tight rows; walk to the first newly tight constraint. Connectivity yields every vertex. Coordinates are rounded down at $10^{-10}$ in the second replay only: the pairwise length error is < $6\cdot10^{-10}$ since $\sqrt{(d+3e)/2}\le1$ and $2\sqrt5<6$. All acceptance calculations use arbitrary-precision integers or rationals. No roots, eigensystems or floating optimization enter acceptance.

Both checkers passed 34 tiles at .9998. Each accepted interval [d−e,d+e] represents an entire **six-dimensional cube**, not six independent choices of intervals. Examples:

| d | halfwidth e |
|---:|---:|
| .952 | .0003744 |
| .960 | .0018232 |
| .9666666 | .0030246 |

[replay.py](replay.py) checks contiguous coverage by shrinking each interval at both ends by the indicated guaranteed halfwidth. For **every** centre in a row below, all six squared distances may differ independently from that same centre by at most the right column:

| Centre range | Guaranteed halfwidth |
|---|---:|
| [.950,.968] | .0000155 |
| [.952,.968] | .0001933 |
| [.960,.968] | .0005135 |
| [.965,.968] | .0014747 |

Regular contacts have all six squared distances 8r/3, giving the stated radius interval. The union is exactly specified by [tiles.json](tiles.json). Its six-dimensional labelled volume is approximately $5.29548\cdot 10^{-14}$ in squared distances. This is a neighbourhood, not general radius-band coverage.

The optimizer uses [fan.py](fan.py), [tile.py](tile.py), [chain.py](chain.py) and [boost.py](boost.py) to add candidate support planes near extremal pairs and enlarge tiles until the interval tests nearly fail. Reproduction of the optimizer is not needed to verify the result.

