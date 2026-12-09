# Adaptive Open3 — exact gap reduction, sparse selector, controls

**Decision.** No obstruction to all adaptive choices. Below the inclusive loan-free cutoff, a fixed pair is decided by two maximum gaps, with ≤5 witness bearings per failed order. A first-pair rule still has to make one gap strictly larger than 120°. On the full radius row, the selector succeeds if each owner has at most two patch vertices. Two exact lower-band examples exclude fixing an arbitrary pair and using a pure common partition, respectively. Fresh review requested.

Use the geometry and actual-list setup of [REVIEW_REQUEST.md](REVIEW_REQUEST.md), reviewed in [R1](review/R1_2026-12-09.md). Keep owners fixed, including at ties. Angles below are circular; set \(L=120^\circ\).

## 1. Gap reduction, \(1521/5000\le r\le226000/679999\)

Fix any two reserve-compatible owner fans. Let \(A,B\) be the distinct third-owner bearings of far neighbours of their reserve-3 and reserve-4 vertices, respectively. A bearing may be in both. Start reserve 3 at \(s\) and reserve 4 at \(s+kL\), \(k=1,2\). Put \(D_k=A\cup(B-kL)\). The third fan works iff some half-open sector \([s,s+L)\) misses \(D_k\) for at least one \(k\). Indeed these are exactly the cross-reserve exclusions, and every same-owner sector is independent by the reviewed inclusive cutoff. All contact colours used are actual own colours; no active loans.

- Empty \(D_k\): every start works. Otherwise for consecutive cyclic bearings \(a,b\), unwrapped with \(b>a\), allowable starts in that gap are exactly \((a,b-L]\). A singleton has a full-turn gap. Thus some gap must be **strictly** larger than \(L\), with at most two nonempty windows per order. Equality never supplies a start.
- If \(D_k\) blocks, take an inclusion-minimal subcover: each bearing \(d\) forbids \((d-L,d]\). All cyclic gaps are ≤\(L\). In a minimal cover each pair of successive gaps sums to **more** than \(L\) (otherwise delete their common bearing). Summing gives \(mL<2\cdot360^\circ\), so \(m\le5\). Each selected bearing lifts to one tagged third vertex and one far edge to a first reserve vertex. A frozen-pair failure needs ≤10 tagged edge witnesses in total; **this does not bound an adaptive obstruction**. `window.py` also checks an irredundant five-ray cover.
- With at most three tagged bearings \(|A|+|B|\le3\), both orders fail only if one label alone is an exact equilateral triple. To see this, a covering set of ≤3 distinct bearings must be equilateral by the gap bound. If both labels are present and both orders block, one label is singleton and the other a pair. In each order all three rays must be distinct and on the same equilateral orbit determined by any unchanged ray. The singleton's two distinct shifts cannot both supply the sole missing ray (translate the two unions to put the fixed pair first if needed).

**Orientation-free sufficient condition.** Let \(\sigma_A,\sigma_B\) be shortest closed-arc spans (empty/singleton: 0). If \(\sigma_A+\sigma_B<2L\), one order works. For nonempty sets, a largest gap supplies respective legal-start arcs of lengths \(u=2L-\sigma_A\), \(v=2L-\sigma_B\). The two shifts of the second arc by \(-L,-2L\) have longest complementary gap \(2L-v\), whether the arcs overlap or not. Since \(u>2L-v\), the first arc meets one shift. Empty sets are immediate by the gap bound. Strictness is sharp on admissible inputs: `window.py --mutate` uses [F7](MINIMAL_FAILURES.md#f7--tight-reserve-fork-7-total-points), where both spans are exactly \(L\), both leaves must use contact and their bearings differ by exactly \(L\). Both orders fail despite full actual lists. With those fans frozen, each patch deletion repairs. All adaptive choices are not obstructed: 7 of 9 first-pair masks have some legal third mask.

**Remaining uniform step.** Choose a compatible first pair so at least one translated union \(D_k\) avoids all its 3–5-tag covers (equivalently leaves a gap >\(L\)). F6 and F7 show that compatibility of the first pair alone, full actual lists, or triangle-freeness cannot justify arbitrary first choices. The span-sum condition is sufficient, not shown attainable uniformly. Above the cutoff add the reviewed within-owner reserve and local loan tests; the gap test alone cannot certify that band.

## 2. A full-row sparse selector

Suppose each assigned owner has at most two patch vertices. If they fit in one contact sector and are nonfar, give them that sector (likewise an empty owner or singleton). Otherwise either their b-angle is ≥\(L\), or they form a same-owner far pair whose b-angle exceeds 118.9° by the reviewed bound. In either case the two bearings differ and any prescribed one can be the sole reserve vertex: a suitably rotated fan splits the two bearings, then relabel the containing sectors contact and the desired reserve. There is no same-owner contact clash. The two candidates have squared b-distance >\(1/8\), since their angle exceeds 90° and both b lengths exceed \(1/4\).

Choose one reserve vertex for each owner requiring one. They need only be bipartite. The only possible failure is a far triangle. For a shared far pair \(y,z\), two far triangles \(x,y,z\) and \(x',y,z\) satisfy \(|x-x'|^2\le4(9r-3T^2)\le23988/10^6<1/8\), by the variance identity and triangle inequality; if \(9r<3T^2\), even one triangle is impossible. Switching to the other candidate of one owner thus destroys the triangle. Two-colour the at most three reserve vertices, assign the resulting fan labels, and use no loans. The proof includes half-open boundaries, radius endpoints and arbitrary closed-owner choices. `sparse.py` gives a three-owner pole triangle where the first reserve picks really can fail, with an exact adaptive repair.

## 3. Exact replay and scope

| Input | Reserve-compatible mask triples | Valid with loans | Valid without loans |
|---|---:|---:|---:|
| F2: prescribed-order failure, 9 total | 228 | 178 | 66 |
| F3: fixed-sector failure, 10 total | 266 | 178 | 58 |
| F1: packed-pin failure, 7 total | 42 | 41 | 14 |
| F4: shared-axis failure, 101 total | 9,488 | 9,488 | 9,488 |
| F5: three stars, 12 total | 232 | 232 | 232 |
| F6: reserve-only fork, 7 total | 18 | 18 | 18 |

The first three have a common pure 120° b-partition; F4 and F5 do not. F5 still admits a relabelled shared axis. These are **mask** counts, not angular-bin lengths. Replays verify every reported extension against actual lists and all patch far edges. `window.py` independently compares determinants to gap arithmetic over all 4,096 subsets with tags on six tied rays and compares its pair test to the full fan census on F5–F7. `--mutate` tests refreezing, the sharp boundary and/or one-vertex repairs; no adaptive-UNSAT checker is claimed.

Set the environment in `../COMMON.md`, `PYTHONPATH=Borsuk/agents/x3list`, then run `bash .scratch/memcap.sh 290 60 uv run --no-project --with numpy python -B -O Borsuk/agents/x3sel/SCRIPT.py [--mutate]`. Main replays: `adaptive`, `stars`, `fork`, `window`, `sparse`. `skew`, `harmonic`, `adversary` record stopped exact pilots, not exclusions of parameter families. The mixed-lift screen is only at raw diameter cap 1, not for a rescaled subset that acquires extra far edges.

**Compactness.** The finite sparse theorem extends under the same fixed-owner sparsity hypothesis: fix owner ties globally and adjoin contacts to each finite subset; use compactness of finite proper colourings at one \(T\) to get five classes of diameter ≤\(T<1\). For unrestricted Open3 this bridge still needs a uniform finite selector or another finite PLE proof. The finite barriers remain compact, but are only to the stated restricted rules.
