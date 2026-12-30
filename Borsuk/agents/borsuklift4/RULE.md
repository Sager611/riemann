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
