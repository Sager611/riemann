# Certified: 105 indispensable pairs for five affine cells

**Conclusion.** On each of two rational diameter-one sets in ℝ⁴, the least possible largest cell diameter over all five affine scores equals the unrestricted five-colouring optimum $\delta$. At threshold $\delta$, **every infeasible subset of the long-pair constraints includes the same 105 distinct pairs incident with 48 points**. Thus 20 pairs cannot suffice for a general finite obstruction theorem based on the 19 effective diagram parameters. This does not refute a bound specific to thresholds .95 or .9999, or a local bound conditional on a fixed labelling.

| Contacts | Points | Certified interval for $\delta$ (upper endpoint excluded) | Pairs ≥$\delta$ | One optimal diagram's unique tight pair |
|---:|---:|---|---:|---|
| 4 | 49 | [.903583791343, .903583791344) | 498 | 6,27 in cell 4 |
| 5 | 50 | [.903583791320, .903583791321) | 520 | 5,7 in cell 4 |

Both have $.314<r<.366$ for the **squared** circumradius r, here just below $1/3$. Neither defeats five cells at .95. The numbers describe specific sets, not a supremum over all sets. All indices start at zero.

## Definitions

A score is $f_i(x)=u_i\cdot x+b_i$. Its closed cell consists of sample points at which $f_i$ is maximal. This is equivalent to a power diagram: take sites $u_i/2$ and squared-distance weights $b_i+\|u_i\|^2/4$. The common addition of any affine score changes nothing, and a common positive scale changes nothing. Hence the generic parameter dimension is $25-5-1=19$.

For a prescribed list of pairs P the requirement is to avoid putting both endpoints of any pair into any one closed cell. On finite X, if a diagram meets this requirement, an arbitrarily small generic perturbation makes all winners strict while retaining feasibility: each excluded cell already loses strictly on at least one endpoint, and there are only finitely many inequalities to protect. Allowing arbitrary assignments on ties cannot improve the unrestricted graph lower bound below.

## Exact proof

1. **Admissibility.** The two records in [hard.json](hard.json) contain the contacts (coordinate numerator/denominator pairs), remaining points (integers divided by $10^{12}$), two endpoint indices, and five integer score vectors (normal followed by intercept). The first k points are the contacts. Their common squared norm is r; every other point is strictly inside. Exact balancing weights are positive, sum to one and have weighted centre zero. The k−1 horizontal coordinates and affine unit row have rank k. Averaging the squared distances to a putative centre z gives $r+\|z\|^2$, proving minimality. All pair distances are ≤1, with equality for the first two contacts.
2. **Lower bound.** Take $\delta$ to be the distance at the displayed endpoint indices. Form the graph with edges at distance ≥$\delta$. It has no proper five-colouring. [hard.py](hard.py) tests the clauses for covering each point by at least one label and forbidding common labels on every edge. Independently, [audit.py](audit.py) scales the geometry to one integer denominator, checks determinant signs and every distance, then exhausts the graph colouring problem by branching on an uncoloured vertex with maximum saturation, then uncoloured degree. Introduce labels in order of first use. This exhausts colourings modulo label permutations; no timeout or approximate predicates enter this checker. It visits 579 and 733 nodes respectively.
3. **Upper bound.** For the stored integer scores the winner at every point is strict. The only monochromatic edge at distance ≥$\delta$ is the listed one. The integer checker verifies each comparison. Thus equality holds for all affine diagrams, arbitrary tie assignments and arbitrary partitions alike.
4. **Indispensability.** In [essential4.json](essential4.json) and [essential5.json](essential5.json), each record gives a pair e and five integer scores. On the *entire same X*, those scores select unique labels and the **only** monochromatic pair at distance ≥$\delta$ is e. In each file there are 105 distinct such e. Consequently deleting any one of these pairs from the full requirement makes it feasible. Every infeasible sublist must contain every one of them. The 105 are a certified lower bound, not an asserted exact count of indispensable edges.
5. **Point bound.** The endpoints of the 105 pairs form a set Y of size 48. A point subset missing any point of Y is feasible at the strict threshold: use the diagram isolating an incident edge. Independently the long-pair graph induced on Y is not five-colourable (545 search nodes for each case). Thus 48 is the exact minimum obstructing point count inside each X; removing even one of those 48 points destroys that obstruction. The omitted points are contact 2 for k=4 and contacts 2,3 for k=5. Y itself need not retain the same minimum ball.

This proves a lower bound on the number of **constraints needed to certify infeasibility**. It does not bound the number of active inequalities on a chosen convex branch. [STRESS.md](STRESS.md) explains the distinction.

## Scope and transfer

The starting graph derives from the earlier [cb_r333_f numerical cloud](../cex4/aws/cb_r333_f.jsonl), not a claim of a new extremal construction principle. Splitting one pole gives the prescribed contact counts. The optimized noncontacts were rounded inward; the rational certificates, not the numerical search or the limiting geometry, are authoritative.

The examples themselves are compact. Their negative strict-threshold conclusions persist on any superset retaining them. A diameter-one completion in the same minimum ball exists by adjoining the concentric ball of radius $1-\sqrt r$ and taking a maximal diameter-one extension, as in [the completion lemma](../borsukcomplete45/GENERATOR.md). Such a completion may acquire additional contacts. A positive conclusion on these finite examples does not transfer to arbitrary compact sets without a uniform margin or a separate compactness argument. That bridge remains open here.
