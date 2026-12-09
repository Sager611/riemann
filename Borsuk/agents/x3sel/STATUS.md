WORKING
UTC: 2026-12-09 16:39
Node: Open3, T=999/1000, r∈[1521/5000,1/3]. Adaptive selector and PLE remain open.
- [x] @x3sel Exact 98-point patch test: all 9,488 reserve-compatible mask triples pack and pass; none has active loans.
- [x] @x3sel Exact 7-point packed pin edge: both domains {2}; flipping both halves or deleting any one patch point repairs.
- [x] @x3sel Exact 9/10-point obstructions: all third choices fail for two prescribed patterns; at 10 points even both first reserve orders and halves may vary with their contact sectors fixed. Full actual lists; single-patch deletions and moving the sectors repair.
- [x] @x3sel Third-axis criterion, awaiting fresh review: project loan paths onto owner 2. Close first ends remove that graph's arcs for every third angle; two local tests suffice. No loan terms for r≤226000/679999.
- [x] @x3sel QA: `packed.py` and `third.py` exact optimized replay green, ≤37 MB; Ruff ALL green. Files + scopes: `REVIEW_REQUEST.md`, `MINIMAL_FAILURES.md`. No child, commit or push.
Dispatch 2:
- [x] @x3sel Exact adaptive census (`adaptive.py`, mutation re-freezes the first fans): 178/178/41/9,488 successful masks on 9/10/7/101 total points. Pure common bearing sectors separate all far edges on the three small fixtures, not the 98-point tube.
- [ ] @x3sel Loan-free falsifier pilot: a skew product of two six-ray planar parents has three maximal chord matches (no triangles), while retaining angular seam effects of the endpoint tube. Prediction: at r<226000/679999 it can defeat the shared-axis fallback; check also independent phases. Stop after two named parent widths and one fixed mix set; no grid expansion.
- [ ] @x3sel Submit exact replays with mutation, scope and remaining obstruction.
TREE: P17* — two-owner path projection; close ends make the remaining third-axis tests local. Missing: jointly choose the first pair so a reserve-legal third angle survives.
NOGO: Packing does not remove opposing pins (7 points). Arbitrary fixed first contact sectors need not admit any third axis, even with free reserve orders and halves (10 points). Neither kills fully adaptive selection, PLE or Open3.
