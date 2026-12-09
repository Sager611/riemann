# Minimal failed extensions — Q9

## F0: inherited frozen lists (not a swap failure)

Exact points: `../q9res/prism_block.py` (core), `../q9res/patch_block.py:ROWS` (56 segment roots and their orbits). At any eligible \(T\) with \(T^2\ge998446394/10^9\), the \(d>T\) graph is exactly the unit graph. Anchors 0–7 are pinned; vertices 8–15 are active. Active edges: layer pairs 8–10 and 9–11, matches \(i-(i+4)\) for \(8\le i\le11\), and all four even–odd gate pairs. Active vertices have no unit anchor edge. Each has one exterior neighbour for each of the seven base colours other than its own, with own labels \((0,4,6,2,0,4,6,2)\). Those, and only those, are the actual deletions. Each blocker has only its target as unit neighbour.

Frozen rule: leave the exterior untouched; recolour active vertices arbitrarily within the actual lists. Each wing's layer edge forces a base endpoint, hence a matching reserve gate; opposite gates conflict. `replay.py` verifies a successful frozen extension after deleting any one non-anchor vertex, recomputing the patch and lists. Thus inclusion-minimal relative to the displayed anchors at these thresholds.

Swap rule: unrestricted finite sequences on two base colours in the exterior are already enough. Swap singleton 44 from 3 to 0 and singleton 53 from 5 to 4. Gates 12 and 13 can then use 3 and 5 simultaneously. Active colours in order are \((0,4,8,8,3,5,6,2)\); reserve 8 is not used in the exterior. This is a repair on F0, not a uniform lemma.

## Fₘ: minimal exhaustion of an m−1 move budget

Exact coordinates: same core, `relocated.tsv`, and the arc formula and rational sample parameters in `REVIEW_REQUEST.md`. For each of the same 56 (target, foreign-label) pairs, use m distinct copies on the arc of exact unit contacts. At every eligible threshold all groups are frozen; each active vertex loses exactly the seven foreign base colours initially. No two non-anchor exterior points are adjacent. Any permitted two-colour component swap preserving pinned anchors is singleton, even if the reserve participates. After fewer than m moves every deletion persists, so the same opposed-reserve contradiction applies. At high eligible thresholds \(T^2\ge99999/100000\) deletion of any one non-anchor vertex admits extension within the m−1 budget (checker on the prototypes plus the lift in the proof). The arrested sets have unrestricted eight-colourings at that margin.

Replacing each finite group by its entire contact arc bars even countably many single-component swaps, at all eligible thresholds. This compact obstruction is **not** a finite minimal obstruction to unbounded swaps: m moves, or one whole-group batch, repair the finite family, and one batch repairs all arcs. There is no obstruction here to the unrestricted finite-set formulation.

## Fᴰ: exact opposite demands for one prescribed pair

`demand_conflict.py:sample()` gives the 14 exact points; all eligible graphs are the unit graph (65 edges, other d²≤3/4). Active vertices 8–11. Anchors restrict base lists to 0246, 1357, 03, 12 respectively. Exterior singleton 12 has initial colour 4 and deletes 4 at both layers (redundant at layer 9); point 13 only witnesses the residual and makes no patch deletions. Target loans 8→4, 9→5 in pair {4,5} require opposite states of singleton 12. Each loan alone extends with 10,11 in reserve. Removing 12 destroys both demands; removing a layer or its activating partner destroys at least one. Removing 13 leaves the same conflict but leaves the residual. Moving 12 to reserve instead, or choosing just one loan, repairs. Not a full-batch failure.
