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
