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
- [x] @x3sel Exact skew-tube pilot below cutoff: two widths, both have a common pure angular partition; no enlargement.
- [x] @x3sel Isoclinic harmonic pilot: both exact tilts at r≈.323 have zero short b-edges; their geometry avoids the suspected angular obstruction.
- [x] @x3sel Anisotropic test: (3/5,7/25) produces 23 exact short far edges at r≈.323, but both swaps still have a common pure axis.
- [x] @x3sel Pool stop: one common pure angle works on the entire 381-point pair-filtered union, so every compatible subset works. No SAT/independent cuts needed.
- [x] @x3sel Exact 12-point lower-band barrier: r=11936615077/37284141073, three patch stars; no pure common b-partition, every patch deletion repairs. Fully adaptive and shared-axis relabellings survive.
- [x] @x3sel Seven-point reserve-only fork: two twins prescribed reserves 3/4 force both leaves into 120°, impossible. All four single deletions repair; 18 adaptive reserve triples pass (all pure).
- [x] @x3sel Gap test: ≤2 windows/order and ≤5 bearing tags to certify a failed order. Exact equality fork at span sum 240°; all 4,096 tied-ray tag inputs match direct determinant sweep.
- [ ] @x3sel Full-row sparse selector: ≤2 patch points/owner, keep at most one reserve vertex per owner, swap one if first choices form a triangle. Prediction: near-unit triangle-twin bound forbids a second triangle after the swap. Replay on an exact three-owner triangle with all owners forced to split.
- [ ] @x3sel Submit exact replays with mutation, scope and remaining obstruction.
TREE: P17* — two-owner path projection; close ends make the remaining third-axis tests local. Missing: jointly choose the first pair so a reserve-legal third angle survives.
NOGO: Packing does not remove opposing pins (7 points). Arbitrary fixed first contact sectors need not admit any third axis, even with free reserve orders and halves (10 points). Neither kills fully adaptive selection, PLE or Open3.
