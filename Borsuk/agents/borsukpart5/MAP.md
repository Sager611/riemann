# Which contacts to use?

**Decision.** Six contacts near Jung. Among 5,000 sites for the regular six-contact body at squared radius .40 the labels of the six contact seeds are distinct. Ordering the labels by distance to their respective seed, the assigned label has ranks 1–6 with frequencies 4017, 839, 119, 19, 6, 0. At .37 the corresponding counts are 3969, 882, 126, 23, 0, 0. This suggests centring the rule on contact labels, allowing overlap and using distance information, rather than expecting nearest-contact assignment to reproduce the colouring. The [proof](PROOF.md) does not assume these patterns persist.

## Calibration and limits

Adapted the [four-dimensional sampler and SAT compression](../borsukcell5/MAP.md) and tabu search to six labels. On n equally spaced sites of the unit circle, n a multiple of 6, the exact finite optimum is 2 sin(π(1/6−1/n)); the continuum optimum is 1. Indeed any set of diameter <1 lies in an arc of angle <60° (lift around one member); count points or arc lengths, with equal consecutive blocks for equality. The same argument at any smaller diameter gives the finite lower bound. Rounding moves distances by <.0000003. The 60- and 120-site optima undershoot 1 by about .0920 and .0457. Both local and exact searches locate the correct .005 grid step (.910 and .955). This calibration is **not** an error bar in dimension five.

For each m,r use a regular support of m points centred at zero in the first m−1 dimensions. Four contacts at .40 are inadmissible (maximum 3/8). For 1,500 sites take slightly shrunken contact seeds, exposed points found by enumerating active spheres, then clipped random rays. For 5,000 retain that entire sample and add 3,500 fresh sites. Samples are geometry diagnostics, not nets with a guaranteed covering radius.

- Thresholds are multiples of .005. Tabu binary search reports its lowest successful threshold along the tested path, not a proof of failure below. Edge comparisons and final label checks use integer coordinates in units 10⁻⁷.
- “Impossible” is monotone **downwards**. Thus the useful number is the **highest** threshold at which the exact solver proved impossibility (the literal least nonnegative one is zero). The lower bound on 1,500 sites carries to 5,000. It does not imply the smaller-set optimum is near the continuum optimum.
- Join pairs strictly farther than the threshold. CaDiCaL gets six indicators per retained vertex, at least one true; each edge forbids equal colours. A binary tree compresses complete cross-joins: each active leaf colour implies the same ancestor colour, which may not occur across such a join. An actual colouring extends by unions, so even a partial set of these constraints is safe for UNSAT. Dropping vertices, using an induced 1,050-site subgraph or stopping edge addition only weakens exclusions. A greedy clique gets distinct initial colours, later vertices use only the first one plus their index by first-occurrence symmetry. Limited solves returning unknown are not counted. Every SAT colouring used as an upper bound is rechecked on the full integer graph. Numerical placement, solver evidence and the continuum proof are distinct.

## Replay

From this directory with NumPy and python-sat available:

```sh
clang++ -std=c++17 -O3 local.cpp -o local
trial() {
  python3 map.py "$@" emit > points.in &&
  ./local < points.in > answer.out &&
  python3 map.py "$@" < answer.out
}
trial 0 60
trial 0 120
for pair in '3 .30' '3 .31' '3 .32' '3 .3333333333333333' \
            '4 .31' '4 .34' '4 .37' '5 .31' '5 .34' '5 .37' '5 .40' \
            '6 .31' '6 .34' '6 .37' '6 .40'; do
  trial $pair && trial $pair dense || exit 1
done
```

The dense run uses the first sample's contact labels for comparison. Numerical outcomes may depend on numerical libraries and solver cutoffs.
