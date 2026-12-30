# Review request: five ordinary Voronoi centres for 189 witness families

Please prioritize the exact continuum result, not the numerical search. The point-cloud margin suggested a movable regular simplex but the proof uses the more general five-site Voronoi rule. **The universal statement is open.**

1. Check [PROOF.md](PROOF.md) including the affine-score circumcentre construction, guaranteed inner ball, perturbation (.020 witness tolerance, simultaneous .020 radius increment), and the difference between conditional continuum verification and dense sampling.
2. Run [REPLAY.md](REPLAY.md). Compare clipping with the independent edge walk, checking scale factors, ties, active faces and exact realized radius. The standalone walk needs only Python and a sibling integer kernel. Check seven pairs of negative controls.
3. For nonvacuity, inspect [GENERATOR.md](GENERATOR.md), including positive balance/Gram placement, unrounded contacts and exact inward rounding. For the numerical evidence see [MAP.md](MAP.md), [TABLE.md](TABLE.md), [RULES.md](RULES.md), continuations and polar near-tie strips.
4. Check [CLAIM.md](CLAIM.md) only as a formulation of the missing input; constant-width duality does not prove a universal choice of sites.

Full arguments:

---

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


# Saturated finite samples, not finite complete sets

Use [the completion lemma](../borsuksector4/PROOF.md#1-balanced-diameters). Let R=√r≥1/2 (all archived cases have r≥.32). Given sites on the sphere of radius R about 0 with positive balance, any diameter-≤1 subset inside that ball containing the sites extends to a constant-width-one body with exactly the same enclosing ball. Adjoin the closed ball of radius 1−R at 0: within itself the diameter is ≤1 and every old point is within 1 of every new point. Every diameter-one extension now lies within R by testing the opposite point of the inner ball. Take a maximal extension. Positive weights force its squared minimum radius ≥r by averaging the squared distances from any proposed centre, giving r plus its squared offset.

[grow.cpp](grow.cpp) retains the greedy ray saturation of the [three-contact sampler](../borsukcomplete4/grow.cpp), in √3-scaled units. It fixes a key specialization: the radial cap is √(3r), not 1. The revolved three-site branch is removed. After the compatible core, propose successive unit directions u. In physical units take the smallest of R and
$$
 u\cdot p + \sqrt{(u\cdot p)^2+1-\|p\|^2}
$$
over all earlier points p. This is the exact radial endpoint by the quadratic formula. Later insertions cannot open up that ray or invalidate earlier insertions. Mode 0 is isotropic; mode 1 enriches coordinate planes; mode 2 biases early directions towards contact antipodes; mode 3 also forces antipodes of recent insertions.

**Two checks.** [core.py](core.py) recomputes all occupied ray endpoints against the entire final pilot sample. At 8,192 points each, four pilots (.32 regular, .355 adjacent, .363 simplex, .363 thin) had absolute residuals <2·10⁻¹⁴. Minimum sampled width on 256 fresh directions was .9867–.9905. Floating checks are diagnostics; they do not prove completeness between rays. A finite set is not literally a complete body.

Every accepted sample is rounded inward to nearest lattice points after multiplication by 1−2·10⁻⁶. The lattice scale is 10⁷. [audit.cpp](audit.cpp) rechecks every pair, central radius and saturation: each rounded point either lies within 50 grid units of the cap or has a neighbour at distance ≥1−50·10⁻⁷. It guards |coordinate|≤10⁷ before subtraction or squaring; four squares are bounded by 16·10¹⁴. [core.py](core.py) checks the exact rational Gram, rank, positive balance and distance to **unrounded** sites. Write W for the first independent rounded site rows in dimension m=3 or 4 and G for their exact Gram. The row-sum deviation of W⁻¹GW⁻ᵀ from I is checked below 10⁻⁹. Multiplying the rows by its positive square root therefore changes their norms by less than 10⁻⁹ in displacement and realizes G. Balance recovers the last row with <10⁻⁹ additional error. Flooring site entries to the 10⁻⁹ grid costs at most 2·10⁻⁹ more, covered by the 6·10⁻⁹ safety margin. Before squared site distances are summed, each scaled difference is checked <1.3·10⁹ in absolute value; four squares fit signed 64 bits. All exact radii are rounded down by integer square root.

The finite samples **together with** the true sites are feasible subsets of actual complete bodies; lower bounds consequently apply to some such bodies. Upper bounds from finite colourings are not continuum results.

# Open claim and an exact inequality to prove

**Conjecture (not proved).** For every Euclidean complete body K of diameter one in ℝ⁴ whose minimum enclosing ball is supported by four or five balancing contacts and has squared radius $.31675<r<.363$, there exist five affinely independent sites in K such that each closed nearest-site cell of K has diameter ≤.95. Here “complete” means inclusion-maximal at diameter one. Larger radii and other support sizes would require their own argument. Replacing .95 by any uniform T<1 is enough for the partition application. [PROOF.md](PROOF.md) verifies .9499 on 189 families, not the conjecture.

## Exact support test

Let the ball have centre 0, radius R. Choose affinely independent normals $a_i$, apex z with $\|z\|<1-R$, and use the winner of $a_i\cdot(x-z)$. As in [PROOF.md §2](PROOF.md), this is ordinary Voronoi for five interior points. This normalization of the apex is a **sufficient** strengthening of the conjecture. Define the support function $h(v)=\max_{x\in K}v\cdot x$, so $h(v)+h(-v)=\|v\|$ by constant width. Write
$$
 D_i=\operatorname{cone}\{a_j-a_i:j\ne i\},\qquad
 H_i(u)=\min_{d\in D_i}\big[h(u-d)+d\cdot z\big].
$$

For the closed cell $K_i$, $H_i=h_{K_i}$. Indeed $d\cdot(x-z)\le0$ on $K_i$, giving ≤ for its support. Conversely the four affine constraints admit a strict feasible point in the interior of K: start at z and step a small distance in a direction solving $(a_j-a_i)\cdot v=-1$. The apex condition puts z inside K with a positive buffer. Convex Lagrange duality with this strict feasibility gives equality and attained multipliers. Alternatively separate the compact convex image of K under the map of four constraint slacks and objective from the open set with all four slacks positive and objective above the optimum; strict feasibility forces a positive objective multiplier.

Thus the **missing inequalities** are: find one z and one set of normals such that for every unit u and every label i, there are $d_+,d_-\in D_i$ with
$$
 h(u-d_+)+h(-u-d_-)+(d_++d_-)\cdot z\le .95 .
$$
They are necessary and sufficient for these fixed cells, since diameter is maximum directional width. Equivalently the two support losses $h(\pm u)-H_i(\pm u)$ must sum to at least .05 for every direction. This is the role of X: require that the upper and lower supports of the *same* complete body are paired, rather than choosing an independent extremal point of a relaxed outer body for every direction.

## Two finite proof routes

1. **Metric net.** For a Euclidean δ-net of the unit 3-sphere, prove the displayed inequalities with $.95(1-\delta^2/2)$ on the right, using the *same* five cells throughout. A farthest pair projects to at least this fraction of its length along some net direction. At each tested direction use $h(v)\le R\|v\|$ or $h(v)\le v\cdot p+\|v\|$ for a selected $p\in K$; constant width also converts a lower support witness at −v into an upper bound at v. It remains to produce the common five cells and bounds for every body, not merely for a finite set of directions on one example.
2. **Finite witness cover.** Prove that for each K there exist unit-ball centres in K and five scores whose certified outer polytopes all have vertex diameter ≤T. This is precisely the check in [PROOF.md §3](PROOF.md), with one finite list of support planes per label. A finite library suffices if each K, in a suitable frame, admits one listed witness pattern within the [proved tolerance](PROOF.md#4-robust-extension). No such exhaustive library or bound on its size is established here.

The first route is an exact characterization for a fixed choice; the second is only a sufficient certificate. Neither is proved feasible uniformly. In particular compactness does not turn 189 examples into a universal result.


