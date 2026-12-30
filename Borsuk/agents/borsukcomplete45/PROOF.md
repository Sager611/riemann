# Five Voronoi sites for families of four- and five-contact completions

**Certified statement.** Each [certificate](cert/) gives a rational squared radius r, a set P of 51–154 explicit witnesses in the centred ball of radius $R=\sqrt r$, and five affine scores. Write
$$
 L(P,R)=B(0,R)\cap\bigcap_{p\in P} B(p,1).
$$
Each of the five closed winner cells in this **whole continuum** has diameter ≤.9499. This holds in each of 189 cases. The statement covers all completions containing the prescribed points and supported by the prescribed ball. Neither density of the sample nor quality of a numerical search enters the proof. [§4](#4-robust-extension) allows arbitrary witness displacements up to .020, with an explicit diameter bound <.9998.

The five scores implement a single rule: **assign to the nearest of five sites**. In each complete body to which the certificate applies the sites can be chosen in its interior. Their positions adapt to the body. The missing general statement is in [CLAIM.md](CLAIM.md); no finite list of configurations is asserted to cover all bodies.

## 1. Why these are actual completions

[GENERATOR.md](GENERATOR.md) proves that each archived lattice sample and the corresponding unrounded sites jointly extend to at least one complete body with that minimum ball. [receipts.py](receipts.py) performs the admission checks; the archived true sites are defined by rational Gram matrices. Each P is a subset of its lattice sample, checked by [clip.py](clip.py). Thus the assertion is nonvacuous. The centre and radius for any such completion agree with the prescribed ones. For other sets X, only $X\subset L(P,R)$ is needed. In particular P need not be included in X if the distances can be proved separately. The selected witnesses, not the contacts alone, are the extra information about X.

## 2. Ordinary Voronoi representation

For stored scores $f_i(x)=a_i\cdot x+b_i$, the four differences $a_i-a_0$, $1\le i\le4$, are independent. Solve
$$
 (a_i-a_0)\cdot z=b_0-b_i.
$$
The verifiers check $\|z\|<1-R$. This z is the common apex. Let d be the unique circumcentre of the five coefficient points $a_i$ (solve the same difference matrix against $(\|a_i\|^2-\|a_0\|^2)/2$) and write $\rho=\|a_i-d\|$. Use the five distinct sites
$$
 c_i=z+\eta(a_i-d),\qquad 0<\eta<(1-R-\|z\|)/\rho .
$$
They lie in $B(0,1-R)$, contained in every diameter-one complete body inside $B(0,R)$: every point of the smaller ball could be adjoined without increasing diameter. Subtracting squared distances to the sites gives
$$
 \|x-c_j\|^2-\|x-c_i\|^2=2\eta\,(f_i(x)-f_j(x)).
$$
The cells coincide, ties included. Completeness is only needed to ensure sites in the body, not for the diameter test. For a fitted regular simplex the normals themselves are regular; the present argument does not require that restriction.

## 3. Exact exterior bounds

The certificate format is [r numerator, r denominator, 9499, five integer score rows, witness rows in units of $10^{-7}$, five cut lists]. A cut [j, four integers] specifies a vector n in units of $10^{-5}$. Use $p=P_j$ and $s=1$ for j≥0, or $p=0$ and $s=r$ for j=−1. For every $x\in L(P,R)$,
$$
 2n\cdot(x-p)\le s+\|n\|^2
$$
by subtracting $\|x-p-n\|^2$ from $\|x-p\|^2$. No normalization of n is necessary. For each label, intersect $[-.64,.64]^4$ with the four inequalities for winning the label and with its listed cuts. The cube contains the ball as r<.4. This bounded polytope contains the entire winner cell. By convexity it suffices to check all distances between its vertices, not only nearby pairs. Check at ≤.9499 includes all boundaries and implies a partition by arbitrary consistent tie-breaking.

- [clip.py](clip.py) uses the [homogeneous clipping kernel](../borsukfive4/check.py). Test every crossing pair sharing at least three active planes. These include all crossing edges; extra points lie in the clipped polytope. Exact unbounded integer squared-distance comparisons, with positive denominators.
- [walk.py](walk.py) independently derives the plane rows by rational products, computes the apex by minors and enumerates the vertex-edge graph using [integer null directions](../borsukfive4/cross.py). The apex is feasible and a vertex because of its four independent equalities. Every incident edge appears among directions from triples of tight independent facets; follow a feasible orientation to the next tight constraint. Connectivity yields every vertex. Coordinates rounded down at $10^{-10}$ perturb the distance between two four-vectors by < $4\cdot10^{-10}$; the checker charges $5\cdot10^{-10}$.
- Both compute using Python integers or rationals. The five stored score rows are small enough for signed 64-bit storage; the first checker converts them back to Python integers before forming determinant or inverse products. Bounds for the separate lattice checks are in [GENERATOR.md](GENERATOR.md).

Each replay counted 136,372 vertices across 945 cells. Maximum squared upper bound rounded for display: .90230878882, below $.9499^2=.90231001$. The cut count is at most 234 per certificate. [outer.py](outer.py) and [repair.py](repair.py) are untrusted numerical synthesis. Nine cases required moving the original fitted affine planes for this full-body check. Replaying a certificate needs no optimizer.

## 4. Robust extension

Fix one of the certificates, $e=.020$, $\lambda=39/41$. Let X have diameter ≤1 and lie in $B(0,R+e)$. For every witness $p\in P$ suppose some point of the closed convex hull of X is within e of p. More generally it suffices that every x in X has distance ≤1+e to every p. Independent witness displacements and a common change of Euclidean frame are allowed. As $1/2\le R<.61$,
$$
 \|\lambda x-p\|\le\lambda(1+e)+(1-\lambda)R\le1,\qquad
 \|\lambda x\|\le\lambda(R+e)\le R.
$$
Thus $\lambda X\subset L(P,R)$, giving five parts of diameter
$$
 .9499/\lambda=389459/390000<.9998 .
$$
Use scores $f_i(\lambda x)$. The apex is $z/\lambda$ and [stability.py](stability.py) checks $\|z\|<\lambda(1-.61-e)$ in all cases. For a complete X the new sites may still be chosen inside X. For the unperturbed result, use λ=1 and e=0. The perturbation result is sufficient, not a necessity statement or a covering theorem for the ambient space of all completions.
