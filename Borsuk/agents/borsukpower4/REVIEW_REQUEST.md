# Review request: the 20-pair reduction fails

Please check the following in order. **No all-affine obstruction at .95 or .9999 is claimed.**

1. [BARRIER.md](BARRIER.md). Verify both rational geometries, the exact minimax equality, and that each of 105 distinct long pairs can individually be isolated by a five-score diagram. Check that the 48-point lower bound is an induced-subset claim, not a universal bound.
2. [STRESS.md](STRESS.md). Check the 21-comparison bound versus 20 diameter pairs, and the exhaustive exact partition classification only for the 50-point input. Point-space equilibrium is numerical.
3. [MAP.md](MAP.md). Check the fixed-normal tie qualification, near-degenerate offsets and what the sample bank does not imply. [REPLAY.md](REPLAY.md) has the independent checks.

Full arguments:

---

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


# Balanced stresses: three different systems

**Proved.** For finite X a fixed winner labelling has a comparison-stress test with ≤21 rows. A global infeasibility certificate need not reduce to 20 long-pair constraints; [the two exact obstructions](BARRIER.md) require ≥105. At both optimal diagrams in hard.json, all winner inequalities are strict and only one pair attains the largest diameter. Hence neither diagram carries a nonzero balanced comparison stress. There is no contradiction.

## 1. Exact finite system for the minimax question

For fixed T and n unknown points $x_v\in\mathbb R^4$ introduce a graph E of designated long pairs. Impose squared norms ≤r, all squared pair distances ≤1, and $\|x_u-x_v\|^2\ge T^2$ on E. Require at least one pair at distance 1. The first k points must have squared norm r and positive weights summing to one that balance them at zero; their affine rank is k−1. Use $.314<r<.366$, $k\in\{4,5\}$, and strict interior inequalities for other points if exactly k contacts are required. These are polynomial conditions, using positive determinants of the Gram matrix of affine differences for rank.

For every proper five-labelling c of E, let $z_v=(x_v,1)$ and fix $w_4=0$ by subtracting a common score. The branch is feasible iff
$$
 A_{vj}w=(w_{c(v)}-w_j)\cdot z_v>0\quad (j\ne c(v)).
$$
The strict inequalities can equivalently be scaled to ≥1. To demand a **counterexample**, append to each branch the following existential system:
$$
 \lambda_{vj}\ge0,\quad\sum\lambda_{vj}=1,\quad
 \sum_{v,j}\lambda_{vj} A_{vj}=0 .
$$
If the graph itself has no proper labelling there are no branch obligations. Conversely, if all proper branches fail, no successful diagram exists; a closed-cell success can be made strict on finite X. This is an exact finite disjunction over graphs, with a conjunction over their proper labellings. One may take E to be the entire long graph, or a subgraph for a negative witness. There is **no claim of a universal n bound**.

Why this alternative holds: zero in the convex hull of comparison rows precludes strict separation from zero. Otherwise the nearest point of that compact convex hull has positive inner product with every row. In dimension 20 a positive dependence needs at most 21 rows, by eliminating an affine dependence if more are used. With h participating cells the rows span at most $5(h-1)$ dimensions, giving $5(h-1)+1$ rows. Removing the positive-scale redundancy in the feasible diagram does not decrease this homogeneous certificate count. The rows are **winner-versus-rival comparisons, not diameter pairs**.

Equivalently each colour receives and emits exactly the same total mass and first moment. A comparison from colour i to j transports a positive weight at the point labelled i. For h=2 this is simply the meeting of two convex hulls; six comparison points suffice. For any number of colours, the finite decision procedure learns a clause excluding the particular prescribed labels in a failed stress support, then searches again. An individual stress does not exclude alternative labels on its support.

## 2. Certified branch counts on the hardest examples

Use the graph of pairs **strictly longer** than $\delta$, since now we ask which partitions attain the optimum rather than beat it. Quotient by label permutations. [balance.py](balance.py) independently enumerates the five-contact graph in the prescribed restricted-growth order and verifies integer witnesses. [all5.jsonl.gz](all5.jsonl.gz) stores one strict score solution or one positive dependence per branch, never an optimizer's infeasibility flag.

| Input | Proper partitions studied | Strict affine | Two-cell 2:4 | Two-cell 3:3 | Three-cell |
|---|---:|---:|---:|---:|---:|
| 5 contacts, exhaustive | 2,176 | 1,078 | 268 | 830 | 0 |
| 4 contacts, sampled | 152 | 132 | 10 | 9 | 1 |

**Certified consequence for the five-contact graph only:** a proper optimal partition is strictly affine-realizable iff its five colour hulls are pairwise disjoint. The forward direction uses each pair of scores as a strict separator. For the reverse direction each of the 1,098 remaining branches has a two-colour hull-intersection certificate. There are 40 distinct selected supports. The table counts one certificate per branch; other stresses may coexist. This is not a universal equivalence for multiclass classification.

The four-contact graph has 12,160 proper partitions modulo relabelling ([count.py](count.py)); the second row describes only the exact subsample in [hardstress.json](hardstress.json). Its three-cell witness has 11 comparisons at 9 points, directed multiplicity matrix up to relabelling
$$
\begin{pmatrix}0&1&2\\2&0&3\\2&1&0\end{pmatrix}.
$$
It does not prove that three cells are necessary in that branch. [balance.json](balance.json) records the canonical directed counts. On the wider rounded control bank [circuits.json](circuits.json) records 41 rejected intermediate branches with exact positive dependence and full rank after deleting the last participating comparison. They include 6-, 11-, 16- and 21-row supports. These are **not** certificates that the underlying control clouds defeat every diagram.

## 3. Numerical geometric stress, not diagram stress

Within the open region of any strict winner assignment the finite-sample diameter is constant as a function of scores. A tight-pair KKT balance in the 19 diagram degrees of freedom therefore does not follow. A different optimization **moving the points**, holding the contacts and one non-five-colourable graph F fixed, does have natural multipliers. Maximize q subject to
$$
 \|x_i-x_j\|^2\ge q\ ((i,j)\in F),\quad
 \|x_i-x_j\|^2\le 1,\quad \|x_i\|^2\le r .
$$
At a regular stationary point, for every free vertex i the long-edge forces $\sum_j\lambda_{ij}(x_i-x_j)$ equal $\sum_j\mu_{ij}(x_i-x_j)+\nu_i x_i$. All multipliers are nonnegative and $\sum_{i<j}\lambda_{ij}=1$. Contact vertices are pinned. A single bound on the number of comparison rows has no bearing on the support of these forces.

[forces.json](forces.json) and [forces.py](forces.py) replay approximate multipliers for the two optimized placements. Each has 80 positive long-edge terms, 77 diameter terms and 11 radial terms, residual below $2\cdot10^{-12}$ per free coordinate, displayed-length slack below $6\cdot10^{-11}$. In the stored optimal diagrams, 79 of the 80 long-edge terms cross cells. Counts for unordered cell pairs 00,01,02,03,04,11,12,13,14,22,23,24,33,34,44:

| Contacts | Counts |
|---|---|
| 4 | 0,11,11,3,7,0,10,10,4,0,8,10,0,5,1 |
| 5 | 0,8,12,8,7,0,13,7,8,0,5,7,0,4,1 |

These are numerical stationarity diagnostics for one graph, not a proof of local or global geometric optimality.


# All-affine five-cell minimax attack

**No obstruction at .95 or .9999 found.** This does not prove that five cells suffice at either threshold. The strongest verified optimum reached in this search is .903583791343… with four contacts and .903583791320… with five. [BARRIER.md](BARRIER.md) gives exact examples. Each has ≥105 indispensable constraints at its own threshold, disproving the proposed general reduction to 20 diameter pairs. [STRESS.md](STRESS.md) gives the correct fixed-branch reduction and an exhaustive two-type classification for the hardest five-contact example.

## What freedom mattered?

The first two columns below are exact minima on the two rational examples, rounded **down** to 12 decimals. Add $10^{-12}$ for strict upper bounds. The diagnostic columns count how many of the 664 in-range, four- or five-contact **grid controls** attained their own graph optimum with the displayed fit. Except for the all-affine row these counts are lower bounds on successes, not impossibility results.

| Five scores | Four contacts | Five contacts | Grid 4 (552) | Grid 5 (112) |
|---|---:|---:|---:|---:|
| Fixed contact-based normals, zero offsets | .999999999980 | .999999999980 | 10 | 5 |
| Same normals, free offsets | .903583791343 | .989148557309 | 264 | 9 |
| Free normals, offsets zero | .903583791343 | .903583791320 | 552 | 108 |
| Free normals and offsets | .903583791343 | .903583791320 | 552 | 112 |
| Unrestricted five-colouring | .903583791343 | .903583791320 | 552 | 112 |

On both hard examples **free normals needed no offsets**. At four contacts the fixed-normal optimum with offsets is strictly above the unrestricted optimum but differs by less than $10^{-12}$. At five contacts it loses over .0855. On the exact four-contact input, “fixed” means the best of the [ten lifted frames](../borsuklift4/BARRIER.md). The grid controls use just the positive axial frame, so their counts do not test all ten. For five contacts the five normals are the five contacts.

[contrast.py](contrast.py) verifies the hard-case distinctions exactly. For fixed normals the lower bound uses five simultaneous pairs, one per closed cell, all coexisting at one offset vector. At any other offsets choose the cell with largest offset increase. Its designated pair remains there, weakly. A second offset vector gives a matching upper bound by direct closed-cell scoring. These weak blockers do **not** preclude a rule permitting arbitrary reassignment of fixed-normal ties. The **stored** unrestricted optimal diagrams have no ties.

## Attacks and scope

- **Controls.** [TABLE.tsv](TABLE.tsv) has 707 grid cases: 21 [cap witnesses](../borsukcap4/), 405 maximal compatible subsets of [the 28-point stencil](../borsukball4/BARRIER.md), 29 [lift blockers](../borsuklift4/), 36 [open5b](../open5b/certs/) and 12 [open5](../open5/kkm/) cases, 12 [arc4](../borsukarc4/) controls, three crux controls, and 189 eighty-point farthest-first cores of [the complete-set archive](../borsukcomplete45/). The full 28-point stencil is not diameter-compatible. Three-contact controls and 31 out-of-range five-contact controls are excluded from the diagnostic columns. These are comparison samples, not independent trials. All 707 have explicit closed-cell affine solutions at their grid graph optimum.
- **Alternation.** [game.py](game.py) ran 36 turns from each of eight seeds. Each turn accumulated a library of affine responses, chose one current longest within-cell pair per retained frame, then moved compatible noncontacts under squared hinges penalizing excessive diameter, squared radius and insufficient lengths. Periodically it forced the entire threshold graph. The response used seven permuted SAT colourings as warm starts, strict multiclass separation and local affine updates. Across 288 turns no verified gap appeared between free and affine. The 58-point lift obstruction rose from about .7394 to .8469 in this experiment. [counter.py](counter.py) separately used the whole 8,192–16,384 point clouds for eight difficult complete-set controls, injecting the longest full-cloud pairs from each current response into a subset capped at 80. The largest attained subset optimum was under .795. A poor full-cloud response does not imply the subset is hard or the full cloud resists refitting.
- **Geometry optimization.** The strongest responses came from fixing a non-five-colourable graph on a split-pole version of [cb_r333_f](../cex4/aws/cb_r333_f.jsonl), pruning redundant edges, and optimizing its minimum edge subject to **all** diameter and radius constraints. This yields a lower bound against *every* diagram. Separate score solutions show the graph bound is tight on each final rational set. The previous numerical cloud and [the other 46-point control](../cex4/out/tstar_r333_cert.json) are prior work. No priority claim.
- **Precision.** The controls are grid instances after projection/rounding at $10^{-9}$; they are not used to certify input geometry. [receipts.py](receipts.py) verifies their closed-cell upper diameters with integer comparisons and independently rejects a strictly smaller five-colouring by SAT. Displayed TSV lengths are integer square roots plus one, in $10^{-9}$ units. All squared distances fit signed 64 bits by $4(1.28\cdot10^9)^2<2^{63}$. The fitted score normals have coordinates ≤$10^8$ and offsets ≤$10^8$ in their integer grid. Fixed-normal offsets are bounded by $2\cdot10^9$, with normal coordinates ≤$6.4\cdot10^8$. Both score accumulators fit signed 64 bits. Only [hard.json](hard.json), not rounded sample transfers, supplies the claimed extremal examples.

The universal question remains open. Even for a fixed finite set a failed optimization is not a certificate. No compact-set success follows from these controls, and no global list of all possible comparison stresses is claimed.


