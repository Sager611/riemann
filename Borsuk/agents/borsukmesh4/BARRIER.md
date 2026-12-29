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

