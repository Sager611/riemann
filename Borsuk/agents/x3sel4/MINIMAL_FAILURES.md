# Minimal failures — x3sel4

No admissible input defeating all menus found. The inherited two-\(K_{2,2}\) core has no coordinates: [chain exclusion](REVIEW_REQUEST.md#2-three-edge-chain-exclusion) contradicts its A–B cap before lists are formed. There is no actual deletion/recolouring to record for that core.

## Mixed abstract core (not geometry)

Index rays 0–2 in A, 3–5 in B, 6–8 in C. Exact transverse directions are \((\cos(\pi d/180),\sin(\pi d/180))\) for degree rows `(0,120,240);(58,178,298);(5,135,202)`. Exact required edges: `08 18 27 36 37 38 46 56 57 58`. W coordinates, depths and actual exterior deletions are **not** provided; use full hypothetical lists. 6 must use contact (far to all three B rays); 7 and 8 cannot share its 120° sector. They can only go to B₁'s reserve, but every A ray is far to at least one of them. This blocks all 432 half-open fan tuples, not unrestricted five-colouring.

The obstruction is edge- and vertex-minimal in this graph/fan model. `mixed_check.py` gives a permitted recolouring after **each** edge deletion, with fixed ray indices; e.g. delete `36` → `(0,3,4,3,1,4,3,2,2)`, or delete `27` → `(0,3,4,1,4,3,2,4,4)`. Every vertex meets an edge, so its deletion inherits that edge's repair. The sole ≤60° far edge is `36` at 53°; it obeys the aligned-pair and chain bans. No triangle or ≤arccos(−1/11) cross-owner star. The saturated pair-angle tests alone allow squared radius 31/100 and contact gaps 127.5°, 109.5°, 123° (A–B, B–C, C–A); the exact checker verifies both nonvacuous comparisons. Those scalar allowances are not a lift.

**Now excluded geometrically.** The three-edge subsystem `56 58 18` alone is impossible: the 67° `56` caps vertex 5's depth, making `58` at 96° force vertex 8 away from B; `18` at 82° forces it away from A. See [RR3 §1](REVIEW_REQUEST3.md#1-depth-limited-directional-turns). No actual list/deletion witness exists for this core.

## Further abstract controls, excluded

Full hypothetical lists, no W coordinates, depths or exterior deletions. `mixed_check.py --controls` verifies both obstructions and prints a permitted fan after each abstract edge deletion. Every vertex meets an edge, so each vertex deletion also repairs the abstract obstruction.

| Degree rows | Far edges | Exact exclusion | Example edge-deletion fan |
|---|---|---|---|
| `(0,120,240); (43,163,283); (187,311)` | `05 06 16 17 26 27 37 47` | `27 37` at 71°,92° violate the reviewed >95° star bound. | delete `37` → `(3,0,4,3,1,4,2,3)` |
| `(0,120,240); (56,176,296); (131,256,344)` | `07 18 28 36 37 38 46 47 48 56` | `46 38` at 45°,72° are same-signed in the frame B₁→B₀, with sum 117°; [RR3 §4](REVIEW_REQUEST3.md#4-same-signed-near-to-middle-matches-at-a-hard-gap). | delete `36` → `(0,3,4,3,1,4,3,2,2)` |

## Actual near conflict; one reserve-order switch

[RR4 §1](REVIEW_REQUEST4.md#1-exact-c-to-a-nearest-conflict-reserve-order-switch) gives all 11 exact coordinates. At \(r=4761/15625\), the only far patch edge is `06`, the nearby C-to-A match (bearing <60°). Frozen contact 2 deletes colour 2 at index 0; contact 0 deletes colour 0 at index 6. No other colour deletions. The failed menu `(3,0,4,3,1,4,3,2)` uses 3 on both endpoints. Swapping C's reserve labels gives `(3,0,4,3,1,4,4,2)`, with identical sectors and half. `nearest_witness.py` checks every ordered first pair and all event menus (10,752/13,824 successes per pair). This is a failure of a menu, not the adaptive selector.

## Nearest-conflict controls (abstract)

- Degree rows `(0,120,240);(53,173,293);(-60,72)`, far edges `06 07 13 15 16 26 27 47`. `nearest_witness.py --abstract` checks minimality and all 216 half-open label triples; e.g. deleting `26` permits `(0,3,4,1,3,4,4,2)`. No W coordinates or actual deletions. Impossible: `26` at 60° and `07` at 72° have the crossed pair `27` at 168°; [RR4 §3](REVIEW_REQUEST4.md#3-near-moderate-and-long-off-diagonal). The joint eight-start numerical fit topped out at .956973630 in squared far distance; this is not the proof.
- Removing the split-leaves option from the hard–hard-risky certificate admits an abstract model with `(d,x,y,z)=(56.2,56.8,179.2,244.8)°`, far edges `03 04 07 13 18 23 26 46 48 56 57`. Split gives `(0,3,4,1,3,4,2,3,4)` on that model. `forced_pole.py --mutate` reproduces this nonminimal control; not an admissible lift or exterior-list failure.

## Earlier abstract controls, excluded

Same numbering, no W coordinates/depths/deletions. For two C rays use 6,7. Both edge-minimal abstract pilot graphs failed even with full lists; the new star bound already excludes them geometrically.

| Degree rows | Far edges | Impossible star | Example permitted edge-deletion fan |
|---|---|---|---|
| `(0,120,240); (50,170,290); (100,316)` | `04 05 17 27 36 37 46 56` | 7 to 2 and 3 (76°,94°) | delete `36` → `(0,3,4,3,1,4,3,2)` |
| `(0,120,240); (42,162,282); (118,309,330)` | `05 17 27 36 37 46 47 56` | 7 to 2 and 3 (69°,93°) | delete `36` → `(0,3,4,3,1,4,3,2,2)` |

## Empty pole domain, not empty adaptive menu

Two exact 12-point placements at \(r=4761/15625\): distinct leaves and a co-bearing competitor at \(270^\circ<y<285^\circ\) with nearest \(B_0\). Coordinates: [RR5 §1](REVIEW_REQUEST5.md#1-exact-gate-controls-before-exclusions). Each has all 66 pair distances checked in one placement and complete far patch graph `06 16 26`. Actual deletions: `{2}` at each of 0 and 1, `{0}` at 6, none elsewhere. The pole-reserve menu `(0,3,4,1,3,4,3,2,2)` fails on `16`; all pole-reserve menus fail because 6 hits all three A rays. Deleting `16` repairs this menu, and by permuting A's labels any one edge deletion repairs the pole rule. With no deletions, `(0,3,4,1,3,4,2,3,3)` contacts the pole and shares the leaves. Both geometries: 13,824 of 41,472 event menus succeed per ordered first pair, with 144 (distinct) or 72 (co-bearing) successful distinct label tuples. No adaptive blocker.

Omitting the pole-contact rows in the distinct-leaf certificate yields fifth-degree variables `(0,107,-218,656,752)` and far edges `06 16 26`. The shared-leaf row repairs it with the same tuple; this Boolean model is abstract, with no actual lists or position asserted. Raising the first co-bearing gap floor from 108° to 109° leaves an undecided angular/radius box; this mutation is not a geometric witness.
