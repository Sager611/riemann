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
