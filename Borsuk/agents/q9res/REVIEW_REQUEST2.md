# Q9 wave 4 — actual frozen-neighbour patch fails

**Exact obstruction.** There is a 72-point diameter-1 set containing the eight anchors, in the residual of both inherited extensions, for which `REVIEW_REQUEST.md` §3 fails at **every eligible threshold** \(D_\eta+\epsilon<T<1\). Its ordinary diameter graph is 8-colourable. Item 5 of the first review is repaired in §2 of that file, with both predicates and a gate for each orientation.

## Construction and certificate

Use the reviewed 16-point core of [§2](REVIEW_REQUEST.md), in uncentred barycentrics. Let \(J\) permute coordinates by \((0\ 4\ 6\ 2)(1\ 5\ 7\ 3)\) and negate height. Let \(L_0=(\mathbf1/8+p_S,h)\) and \(G_0=(\mathbf1/8+M_S+U_S,-b)\). Their four-point orbits \(L_k=J^kL_0,G_k=J^kG_0\) are the layers and gates, with respective unique nearest labels \(0,4,6,2\). In checker order they have indices 8–11 and 12–15.

For each \(x=L_0,G_0\) and \(j=1,\ldots,7\), `patch_block.py:ROWS` gives a rational endpoint \(z\) (last nine integers divided by \(10^7\)). Add the positive contact on the segment

\[
 y=v_j+t(z-v_j),\qquad d(x,y)^2=1,\quad 0<t<1,
\]

and its full \(J\)-orbit. The quadratic \(d(x,v_j+t(z-v_j))^2-1\) is negative at 0 and positive at 1. Its leading coefficient is positive, so it has exactly one positive root, in \((0,1)\). The isometry gives the other three contacts to the corresponding rotated targets.

**Replay.** The checker evaluates the core over its quadratic field, encloses its square root by scaled integer square root, and bisects each contact parameter 44 times with rational interval sign tests; a midpoint not separated from zero fails closed. Squared-distance enclosures then check every other pair, all unique nearest labels, all 56 target/label deletions and the exact orbit identities. Results:

- All 72 points distinct; all heights strictly between \(-1/2\) and \(1/2\). Thus the whole witness is in \(W_\eta\) for every \(0<\eta\le1/4\); the inherited exclusions persist from the core.
- Exactly 94 unit edges: the original 38 plus one incident to each new point, to its target. All other pairs have distance strictly below 1. Every equal-label pair involving an anchor or new blocker has squared distance below \(47/50\) (upper bound \(889430/10^6\) when a blocker is involved).
- The lower bound \(D_\eta^2>47/50\) uses two height-zero points of the **same closed prism**. Their barycentrics are \(\mathbf1/8+a(\mathbf1_S-\mathbf1/2)\) and \(\mathbf1/8+c(\mathbf1_{S^c\cup\{0\}}-5\mathbf1/8)\), where \(a=27/50,c=509/1000\). Both are in \(W_\eta\) by the moment bound, with shared max label 0. Their squared distance is \(a^2+15c^2/16+3ac/2>47/50\).

## Contradiction and scope

Fix any eligible \(T\). The eight core off-anchor points are active via the four unit matches \(L_kG_k\); every new point remains frozen, since every same-label pair involving it has distance \(<D_\eta<T\). For each active point and every other base label, its unit neighbour of that label is a frozen blocker. Thus each active list is exactly its own label plus reserve. The unit layer edge on each wing forces at least one layer endpoint in a base label. Each then forces its matching gate into reserve. These gates lie on opposite wings; all four opposite gate pairs are unit. Contradiction. This uses the actual frozen-neighbour lists, including the same-sign layer edges, without a displacement or reserve-width cap.

**Rule only.** Keep the unrestricted core 8-colouring and colour each blocker 0 unless its target already has colour 0, then use 1. A blocker has no other unit neighbour, so this gives eight parts of diameter below 1 on the finite witness. No disproof of Borsuk or of the residual nine-colour implication. A successor must permit changing some initially frozen labels (or change the initial colouring).

**Command:** `bash .scratch/memcap.sh 290 40 uv run --no-project --with numpy python -O Borsuk/agents/q9res/patch_block.py` with the common environment. `--mutate` removes a blocker orbit and fails the coverage check.
