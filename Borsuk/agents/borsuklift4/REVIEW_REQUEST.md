# Review request: exact unit obstruction to ten lifted frames plus four repairs

Please review the following independently, in order. **The negative result concerns the specified score families only. The new repair is experimental.**

1. [BARRIER.md](BARRIER.md): verify the compact-1 row of [tests.json](tests.json), especially simultaneous compatibility, true positive balance, shared pairs, strict margins for every frame and arbitrary tie-breaking. Compare direct offsets with independent directed-cycle verification.
2. [CYCLES.md](CYCLES.md): distinguish rejecting a proposed tuple with one negative cycle from disproving all offsets with a feasible simultaneous tuple. Check the four sharp shortest-cycle examples.
3. [TABLE.md](TABLE.md), [RULE.md](RULE.md): independently verify free diameter .7394009–.7394010, and the 3-, 4- and 5-contact finite controls. [REPLAY.md](REPLAY.md) has the commands.

Full arguments:

---

# One 58-point set defeats the ten lifted frames, even at unit distance

**Theorem for review.** In ℝ⁴ there exists a diameter-one set of 58 rational points, with four strictly balancing contacts on its minimum ball and squared radius
$$r=(56280636101/10^{11})^2,\qquad .31675<r<.363,$$
for which none of the following five-cell winner diagrams works, even after arbitrary additive offsets and tie-breaking. In coordinates $(a,b)\in\mathbb R^3\times\mathbb R$, write $p_i$ for the four horizontal contacts and $e$ for the unit height direction. Use normal vector v to mean score $v\cdot x+w_v$.

1. Four contact normals and $q+\sigma(3/5)e$, with $q=0$ or any one of the four contacts and $\sigma=\pm1$.
2. Any three of the four contact normals and the two axial normals $\pm(3/5)e$.

The point set is **one common obstruction**, with all cross-distances checked. It is not a counterexample to Borsuk's conjecture. The cell test fails also on every superset, with the original contact frame. At least one completion exists with precisely the same enclosing ball: adjoin the concentric ball of radius $1-\sqrt r$, then take a maximal diameter-one extension as in [the completion lemma](../borsukcomplete45/GENERATOR.md).

## Proof

Use the entry **compact-1** of [tests.json](tests.json). Its four contacts are on the sphere and lie in the horizontal hyperplane, affinely independent. Strictly positive coefficients sum to one and balance the four contacts at zero. Every other point lies strictly inside. Averaging the squared distances to a putative centre z with those coefficients gives $r+\|z\|^2$, proving minimality. The 54 other points form 27 designated pairs at distance exactly 1. Every pair of points in the entire set has distance ≤1. See the rational checks below.

For each list of normals the following table gives, in normal order, five of the 27 pairs (zero-based). The certificate supplies offsets putting both endpoints of pair i strictly into cell i. A baseline can depend on the frame; no baseline must be shared between rows. The minimum pairwise strict score gap across all rows is >$10^{-8}$.

| Frame | Pair indices |
|---|---|
| 0 + | 0 1 2 5 3 |
| 0 − | 14 1 4 5 6 |
| p₀ + | 7 8 11 9 25 |
| p₀ − | 10 1 11 12 13 |
| p₁ + | 14 1 15 16 17 |
| p₁ − | 18 1 19 5 6 |
| p₂ + | 20 8 24 21 22 |
| p₂ − | 14 23 2 18 24 |
| p₃ + | 7 8 11 9 25 |
| p₃ − | 0 8 15 12 26 |
| Drop p₀ | 1 2 5 3 6 |
| Drop p₁ | 0 2 9 3 6 |
| Drop p₂ | 0 1 12 3 6 |
| Drop p₃ | 0 1 2 3 6 |

For any different offsets in that frame choose a cell whose offset increased the most. Its two designated endpoints remain strict winners against every competing score. Thus that cell has diameter at least one. This argument also applies if all offsets decrease, or several share the maximal change. This proves the theorem, with no numerical optimization premise.

## Exact data

Each entry is [radius numerator, contact records, pair records, frame codes, pair indices, offset rows]. Let $D=10^{11}$. A direction record has a list of integers divided by D to form t, then an insertion index and sign. Insert $\pm(1-\|t\|^2)/(1+\|t\|^2)$ into $2t/(1+\|t\|^2)$ at that zero-based index. This has norm 1 exactly. Contact records encode three-dimensional directions multiplied by the radius, followed by height zero. Nine-integer pair records encode the midpoint (first four integers divided by D) and a four-dimensional unit difference; add and subtract half this difference. In other entries eight integers encode the endpoints directly on the same grid. Offsets are signed integers in units of $1/D$. The code [j,σ] with j=0,…,4 gives q=0 or q=$p_{j-1}$. A code [−j,0] drops $p_{j-1}$, retaining the remaining contacts in order followed by the positive and negative height normals.

[exact.py](exact.py) uses rational elimination, direct norms and strict scores. [cycles.py](cycles.py) reconstructs the coordinates separately, checks balancing via determinant signs, checks all cross-distances by polarization, ignores supplied offsets, and checks all 84 simple directed cycles per frame. Thus the main example has 1,176 independently positive cycle sums. See [CYCLES.md](CYCLES.md) for what the cycle test proves. The source of a numerical warm start is **not** a claim of symmetry of the final sites.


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


# Next rule: keep three contact normals, lift two scores independently

**Finite evidence, not a theorem.** On the 58-point unit obstruction, the optimal unrestricted five-colouring has diameter in $[.7394009,.7394010)$. Its contact labels are (0,2,3,0). In 24 of 29 stored optima at least two contacts share a colour. These are selected optimal colourings, not a uniqueness or necessity statement. This suggests using one fewer contact direction, leaving two extra scores. Using *plain opposite* lifts already fails on the same unit obstruction. Independent horizontal components matter.

## One template

Let the contact span be H; use diameter-one coordinates. Keep three selected contact normals. Each of the two remaining normals has form
$$
 q_j+u_j,\qquad q_j\in\{0,\pm p_i:\ i\text{ a contact}\},
 \qquad u_j\in H^\perp,\quad \|u_j\|\in\{0,.6\}.
$$
Choose one frame for the whole set and add four effective offsets (one per label modulo a common constant). Use only the following choices, which make a finite menu after fixing a transverse basis. The finite-system test is [CYCLES.md](CYCLES.md), with every endpoint constrained to lie in the same diameter-one body.

| Contacts | Extra normals tested | Exact finite outcomes |
|---:|---|---|
| 3 at r=1/3 | Both q zero; transverse angle 120° on ring cores and 90° on fills | Four [arc4](../borsukarc4/corpus.tsv) cores ≤.90617660; eight fills ≤.94946486 |
| 4 | $q_++ .6e,\ q_- - .6e$, independently $q_\pm\in\{0,p_0,\dots,p_3\}$ | All 29 four-contact witnesses ≤.9490217 |
| 5 | Keep a fourth contact; replace the fifth by 0 or a negative contact | 12 prior power blockers ≤.9098547 |

No sixth colour is introduced. In particular five contact scores with offsets alone were already refuted on every listed five-contact input. Adding a normal here means substituting one, not adding a sixth winning region.

## Four-contact receipts

[tests.json](tests.json) is the growing exact counterexample bank; [TABLE.md](TABLE.md) gives individual thresholds. [free.py](free.py) orders all pair lengths exactly and binary-searches the graph-colouring boundary using direct five-colour SAT. At the critical distance d the graph of pairs strictly longer than d is 5-colourable, but the graph of pairs at least d is not. [dsatur.py](dsatur.py) independently checks the colouring and rejects the second graph by exhaustive branching, introducing colours in order of first use. Neither check assumes unsatisfiability from a timeout. The indices in [free.json](free.json) count the four contacts first.

In [repair.json](repair.json), read the **replace** field: [dropped contact, positive lift base, negative lift base], integer offsets in units of $10^{-9}$, upper length in units of $10^{-7}$. The dropped index is zero-based; base 0 is the origin and base j>0 means $p_{j-1}$. In the compact-1 case drop contact 0; take the positive lift of the origin and negative lift of contact 1. The five offsets are $(0,-40635898,97963733,-16817194,-41579689)/10^9$. This gives diameter ≤.9488605. [table.py](table.py) checks all pairs of all closed cells, not just assigned labels. A null record from a heuristic search is not an impossibility result. The 100-frame replacement family remains open. Its KKM test allows up to 1,004 points before exploiting sharing. The earlier barrier closes only the original ten frames and the four plain-drop fallbacks.

## Three- and five-contact controls

[three.py](three.py) and [scan3.py](scan3.py) read the four actual [arc4 lists](../borsukarc4/corpus.tsv), including the exact ring cores and their two separate continuations of 16,384 points each, and reuse [their grid checks](../borsukarc4/verify.py). The ambient diameter convention is √3, so transverse normals have length $.6\sqrt3$ there. The stored t and h (degrees) are the first bearing and second-minus-first bearing. Every reported successful core uses t=0, h=120. The eight successful fill rules take t=0, h=90; **offsets are refitted per set**. Transferring the core offsets unchanged reached .99999983 in one fill. Opposite directions on the dense cores gave only .99985524 in this search. Neither is a lower bound.

The grid scale for normals and points is $10^8$. Exact seed coordinates are enclosed within one unit per coordinate, using the original rational trigonometric bounds. Normal rounding, including trigonometric and √3 error, is <1 unit per coordinate. Hence each score error is below $10^9$ in the $10^{16}$ product grid (four terms, input coordinates ≤$10^8$, normal coordinates ≤$1.1\cdot10^8$). The $25\cdot10^8$ winner strip includes all ambiguous labels. Offsets in units of $10^{-9}$ scale exactly. [width.cpp](width.cpp) compares every possible same-label pair with the original squared-distance allowance $20\cdot10^8$: for exact points within one grid unit per coordinate, a length ≤$\sqrt3$ times grid scale incurs squared error < $8\sqrt3\cdot10^8+16$. The guards before multiplication bound all squared distances by $16\cdot10^{16}$ and scores by $1.5\cdot10^{17}$, fitting signed 64 bits. Integer square roots round up the ratios.

[five.py](five.py) replays the twelve [prior strict power blockers](../open5/kkm/) named certx_pow_*.json, then directly checks the substitute on each rational set. The stored [five.json](five.json) codes [i,0] and [i,−j−1] drop i and add respectively zero or $-p_j$, in the same offset/length units as the four-contact tests.

None of these tests asserts a result on an entire unsampled completion. Each negative example, unlike a positive sample, transfers to any superset retaining the specified contact frame.


