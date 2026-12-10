# Seven-label star: full cut inventory, exact separation and a rank-rule barrier

**Decision.** `(M)` at `433/625` remains open. Certified: all pairs + 451 inherited cuts + every five-cut and single fold at `693499/10⁶`; a different assignment passes **full `(M)`** at `2831/4000`. Neither assignment works at `433/625`. The direct regular order-chamber rule fails on the compact star even with arbitrary nonextremal labels.

## 1. Cut orbits (exact)

Use omitted masks. The 238 distinct typed caps are `z_A` for all proper nonempty `A` and `w_A` for `2≤|A|≤5`; take singleton and six-face duplicates as in §2. A full union is inclusion-minimal iff every row has a private label. No row can duplicate a mask, even across types.

For `k` rows, represent each of the seven labels by the nonzero `k`-bit vector of rows omitting it. Start with one copy of each singleton column, and add an arbitrary multiset of `7−k` nonzero columns. This is exact: coverage excludes zero columns, and private labels require and suffice for all singleton columns to occur. Mark each row `z` or `w`, with `w` allowed precisely when its column count is 2–5. Two cuts are label-permutation equivalent iff their (sorted column multiset, radial row mask) profiles agree up to a row permutation; the lexicographic minimum gives representatives. For column multiplicities `n_a` and typed-profile row stabilizer `H`, the labelled orbit has `7!/(|H| ∏ n_a!)` cuts. Indeed a stabilizing label permutation induces a unique row permutation, and for each such row permutation the equal-incidence label fibres can be bijected in `∏ n_a!` ways. Ordered-profile totals independently give `k!` times the labelled counts.

A single fold of any five-cut replaces two rows by their union, using either allowed type. One private label per original row survives; in particular the merged row has at least two. Conversely split any row with at least two private labels, allotting distinct private labels to each child and distributing the remaining bits with the same union. This recovers a minimal five-cut. Thus the broad five/fold family is exactly `k=5`, or `k=4` with at least five singleton columns. For a **mixed** five-cut parent, a four-cut additionally needs a splittable row with a radial row outside it or with size ≥3: in the latter case one child can take a second bit and be radial. In the absence of either, both children must be Boolean singletons. This includes every two-core five-cut and the original one-common-bit mixed five-cut.

| Size | All orbits / cuts | Mixed orbits / cuts | Five/fold orbits / cuts | Mixed parent only |
|---:|---:|---:|---:|---:|
| 2 | 32 / 2,996 | 14 / 1,484 | — | — |
| 3 | 309 / 260,582 | 216 / 195,426 | — | — |
| 4 | 565 / 1,054,130 | 458 / 921,445 | 293 / 379,610 | 283 / 372,470 |
| 5 | 235 / 309,442 | 196 / 287,525 | 235 / 309,442 | 196 / 287,525 |
| 6 | 27 / 5,054 | 20 / 4,627 | — | — |
| 7 | 1 / 1 | — | — | — |

## 2. Exact feasibility and rejection

| File | Certified scope | Certified `c` | At `433/625` |
|---|---|---:|---|
| `five_6935.json` | All pairs, 451 inherited, all 689,052 five/fold cuts | `693499/10⁶` | Fails `z126,z119` |
| `full_70775.json` | All pairs and all 1,632,205 typed minimal cuts | `2831/4000` | Fails `z126,z123` |

The first file fails full `(M)` already at `1387/2000`: `z124,z122,w89` have strict common hit at the normalized integer probe `(933289,1095260,1656603,−849112,−778936,−581133,−1475971)`. Private bits are `4,2,1`; union 127. Exact signs and squared normalized-dot comparisons prove the hit. The second file rationalizes the inherited numerical homotopy checkpoint; the new result is its all-cut exact replay, not the floating-point fit. Above `1/√2` this is a feasibility certificate for the algebraic system only, not a new necessity result for star covers.

**Replay logic.** Integer rays are normalized, Boolean complements negated, and radial rows positive combinations of raw axes. The rational axis dependence checked by elimination has strictly positive coefficients, so `w_{[7]−i}` can equal `−v_i=z_{[7]−i}`; singleton radial caps also duplicate Boolean ones. The integer pair tests certify signed normalized dots `≥−c` for a shared label and `≤2c²−1` for full pair unions. The latter bound also prunes every extension of any disjoint pair of open caps. An empty common cap intersection is certified by one nonnegative weighted combination of outward unit rays of norm `≤c`. For raw norms, multiply lengths by `2³²` and bracket by integer square-root floor and floor plus one; use lower denominators for nonnegative dots and upper for negative dots, then round the upper bound up at scale `2³⁰`. Nonnegative weights give an upper bound on the exact squared norm. The numerical projection only proposes weights; exact integers decide each prune. Every minimal full union has all its sorted prefixes nonredundant, pair-compatible unless already certified empty, and coverable with its own remaining rows. The DFS retains these prefixes, prunes any certified-empty prefix and rejects every unverified in-scope full union or exhausted budget. Thus a pass accounts for cuts not explicitly visited; no float or timeout can certify them.

**Search, numerical only.** The pinned 451-cut starting point at working `c=.69279` had 487 five/fold conflicts, worst squared gap `.0877653`; eight whole-batch rounds reduced it to `.000860619` with a remaining pair miss `.000693683` and inherited gap at most `.001547802`. The local target LP had no step; it is not a Farkas certificate for free nonlinear geometry. The one-common-label subfamily also missed target after batch fitting and local LP. For full `(M)`, the bounded continuation below `1/√2` at `.70709` still missed pair/cut constraints; no lower bound from this. Feasibility is monotone **increasing** in `c`, so the informative endpoint is the *smallest* feasible `c` (or infimum), not the largest. The table gives upper bounds on infima, no optimality or obstruction at target.

## 3. Direct rule fails: regular order chambers, with arbitrary labels

Use the reviewed contact star `K={p}∪{−p/2+u/2:u∈S⁵⊂p⊥}` with `‖p‖²=1/3`. Its apex consumes one label at any subunit cap. Consider a rule assigning one of the other seven labels per strict order of **seven regular homogeneous linear scores**, with arbitrary table and ties; it may use any rank. Rotation identifies the scores, up to shared positive scaling, with coordinates on `H={x∈ℝ⁷:Σx_i=0}`.

The closure of a descending order chamber contains the unit ray of `7·1_A−|A|·1` for every nontrivial top prefix `A`. Approach it from inside by perturbing scores in that order. For two such rays the unit dot is `(7|A∩B|−|A||B|)/√(|A|(7−|A|)|B|(7−|B|))`. Their star chord has squared length `(1−dot)/2`. Each set of cyclic rotations of an ordering is a 7-clique of conflicts at any subunit cap: for two start positions, their complementary blocks up to the other start are antipodal prefix rays.

Take rotations of `0123456` and `0124563`. Rotation index is the left shift, starting at 0. The following cross entries are pairs of prefix **masks**. In every entry the dot is `≤−√(8/15)` (eight antipodal pairs, four dots `−3/4`, four dots `−√(8/15)`).

| Left \ right | 0 | 1 | 5 | 6 |
|---:|---|---|---|---|
| 2 | 124,3 | 125,2 | 60,75 | 124,11 |
| 3 | 8,119 | 121,6 | 56,79 | 120,15 |
| 4 | 112,7 | 113,6 | 48,79 | 112,15 |
| 5 | 96,23 | 97,22 | 32,95 | 96,31 |

Any cap below `√((1+√(8/15))/2)>23/25` forces each clique to use seven distinct labels. The four listed left rotations must match their labels to the three *unlisted* right rotations: impossible. Boundary assignments are irrelevant; the strict conflicts persist for interior points. This also excludes frames whose displayed normalized prefix rays move by at most `1/100` from the regular ones at target: cross dots increase by at most `1/50`, and the antipodal edges are unchanged for invertible score maps. The proof does not exclude general irregular frames or rules that split a chamber, and uses no `(M)` assumption.

## Replay

```sh
p=Borsuk/agents/n7M2
clang++ -std=c++17 -O3 -shared -fPIC Borsuk/agents/n7M/scan.cpp -o "$p/scan.dylib"
python -O "$p/cut_family.py"
python -O "$p/check_orders.py"
python -O "$p/verify_family.py" "$p/five_6935.json" --c 693499/1000000 --scope five
python -O "$p/verify_family.py" "$p/full_70775.json" --c 2831/4000 --scope full
python -O "$p/verify_family.py" "$p/five_6935.json" --c 1387/2000 --scope full  # reject
```

NumPy required for projection proposals only. Positive replays: 74,707 and 54,393 prefixes, 26,892 and 28,841 hull prunes. Both assignments also reject at target. No arbitrary-colouring or Lean settlement. Literature screen: [LITERATURE.md](LITERATURE.md).
