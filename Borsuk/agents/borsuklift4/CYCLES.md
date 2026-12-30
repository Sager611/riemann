# What fails on a fixed frame?

**Two to five arcs, using at most ten endpoints.** A cycle can reject a proposed assignment of inequalities, not automatically a whole frame. For one frame the correct complete obstruction is **five long pairs** (one per label) and **all 84** simple cycle tests. There are two useful difference-constraint formulations.

Let the five fixed scores be $s_i(x)$ before adding offsets $w_i$. A closed cell includes ties. A pair is long at T if its distance is ≥T.

## 1. Direct assignment

For every long pair $e=\{x,y\}$ and every i, a successful diagram must satisfy
$$
 \bigvee_{j\ne i} w_i-w_j<\max_{z\in e}(s_j(z)-s_i(z)).
$$
Choose one rival j for each such constraint. The branch is feasible iff every directed cycle of chosen inequalities has positive sum of right sides. Parallel arcs can be replaced by the tightest bound. A nonpositive cycle rejects that branch, with at most five labels, five long pairs and ten endpoints. **To disprove every choice of weights one must reject every branch.** A single bad branch does not suffice.

## 2. Simultaneous blockers

For each i choose one long pair $e_i$. Set
$$
 c_{ij}=\min_{z\in e_i}\left(s_i(z)-s_j(z)\right),\quad i\ne j.
$$
Both endpoints win weakly in their own label precisely when
$w_j-w_i\le c_{ij}$ for every arc. Feasibility is equivalent to every simple cycle sum being **nonnegative**. Replace “weakly” by “strictly” and “nonnegative” by “positive” for tie-robust failure. Necessity follows by summing. For sufficiency, under strict positivity subtract a sufficiently small common ε from every arc; with no negative cycle take shortest-path potentials from an auxiliary zero source. The non-strict version needs no subtraction.

One feasible tuple suffices: for other offsets take the largest change as in [BARRIER.md](BARRIER.md). Conversely, on a compact set if every offset choice leaves a long pair in some closed cell, such a weak tuple exists by [KKM](../open5/KKM.md). On the probability simplex use offsets $M\alpha_i$ with M greater than five times the maximum absolute pairwise score difference at a point. A zero coordinate cannot win. For each cell the existence of a long pair is closed by compactness, and these loci cover each face using only its indexed labels. KKM gives a common point of the five loci. Thus this second system avoids an exponential branch enumeration. A strict tuple is sufficient, not asserted necessary, for arbitrary tie-breaking.

## 3. Sharp lengths

There are no self-loops. The simple cycle counts, identifying cyclic shifts but not reversals, are:

| Length | Cycles | Maximum pair endpoints in a cycle |
|---:|---:|---:|
| 2 | 10 | 4 |
| 3 | 20 | 6 |
| 4 | 30 | 8 |
| 5 | 24 | 10 |

The minimum possible length is 2. The worst-case shortest rejecting cycle really can have length 5, even for compatible geometry. [cycle.json](cycle.json) gives four exact 14-point examples at T=.95 with four contacts, one axial frame and five **specified** long pairs. For $k=2,3,4,5$, [cycles.py](cycles.py) checks all 84 sums: one length-k sum is strictly negative and every shorter sum strictly positive. Thus triangles alone, or all cycles up to length four, are not a complete check for the specified tuple. These examples reject proposed simultaneous tuples; they are not counterexamples to the existence of a successful diagram. Zero cycles and rejection of the strict system alone need separate care.

A fixed-frame obstruction therefore uses ≤10 points beyond the contacts. Testing ten frames requires up to 100 endpoints simultaneously, plus the same contacts; all cross-distances matter. The [58-point witness](BARRIER.md) shares pairs between frames. The small cycle bound by itself does not make different frames' obstructions compatible.
