DONE
UTC: 2026-12-09 17:47
Node: Open3, T=999/1000, r∈[1521/5000,1/3]. Adaptive selector and PLE remain open.
- [x] @x3sel Exact 98-point patch test: all 9,488 reserve-compatible mask triples pack and pass; none has active loans.
- [x] @x3sel Exact 7-point packed pin edge: both domains {2}; flipping both halves or deleting any one patch point repairs.
- [x] @x3sel Exact 9/10-point obstructions: all third choices fail for two prescribed patterns; at 10 points even both first reserve orders and halves may vary with their contact sectors fixed. Full actual lists; single-patch deletions and moving the sectors repair.
- [x] @x3sel Third-axis criterion (R1: all no gaps): project loan paths onto owner 2. Close first ends remove that graph's arcs for every third angle; two local tests suffice. No loan terms for r≤226000/679999.
- [x] @x3sel QA: `packed.py` and `third.py` exact optimized replay green, ≤37 MB; Ruff ALL green. Files + scopes: `REVIEW_REQUEST.md`, `MINIMAL_FAILURES.md`. No child, commit or push.
Dispatch 2:
- [x] @x3sel Exact adaptive census (`adaptive.py`, mutation re-freezes the first fans): 178/178/41/9,488 successful masks on 9/10/7/101 total points. Pure common bearing sectors separate all far edges on the three small fixtures, not the 98-point tube.
- [x] @x3sel Exact skew-tube pilot below cutoff: two widths, both have a common pure angular partition; no enlargement.
- [x] @x3sel Isoclinic harmonic pilot: both exact tilts at r≈.323 have zero short b-edges; their geometry avoids the suspected angular obstruction.
- [x] @x3sel Anisotropic test: (3/5,7/25) produces 23 exact short far edges at r≈.323, but both swaps still have a common pure axis.
- [x] @x3sel Pool stop: one common pure angle works on the 381-point pair-filtered union at raw cap 1; no SAT cuts. Does not exclude counterexamples after subset rescaling.
- [x] @x3sel Exact 12-point lower-band barrier: r=11936615077/37284141073, three patch stars; no pure common b-partition, every patch deletion repairs. Fully adaptive and shared-axis relabellings survive.
- [x] @x3sel Seven-point reserve-only fork: two twins prescribed reserves 3/4 force both leaves into 120°, impossible. All four single deletions repair; 18 adaptive reserve triples pass (all pure).
- [x] @x3sel Gap test: ≤2 windows/order and ≤5 bearing tags to certify a failed order. Exact equality fork at span sum 240°; all 4,096 tied-ray tag inputs match direct determinant sweep.
- [x] @x3sel Full-row sparse selector (R2: all no gaps): ≤2 patch points/owner. One reserve candidate each; a triangle is broken by switching one candidate, by the triangle-twin bound. Exact pole triangle replay, six single-deletion repairs.
- [x] @x3sel All final exact replays with mutation green, peak ≤38 MB; Ruff ALL and scoped diff check green. `REVIEW_REQUEST2.md` and `MINIMAL_FAILURES.md` give proofs, exact scopes, replays and the finite-to-compact bridge.
TREE: Below cutoff, choose a compatible first pair such that one translated tagged-neighbour union has a gap strictly >120° (equivalently no 3–5-ray cover for one order). Above cutoff, also need the reviewed local loan and within-owner reserve tests. No proof of joint selection in general.
NOGO: Fixed pairs can fail already below cutoff with full lists and at exact angular equality; pure common b-partitions also fail below cutoff. Packing alone still fails on opposing pins. None refutes fully adaptive selection, PLE or Open3.
R2: `REVIEW_REQUEST2.md` §§1–3 and F5–F8 reviewed, all no gaps.

Dispatch 3:
- [x] @x3sel Falsify first: ten F6/F7 unions, five admissible with all 12 edges. All repair; exact tie branch and constructive repair verified. Common leaf reserve works except exact centre/leaf coincidences, repaired by one reserve-order change.
- [x] @x3sel Bounded numerical screens: original K₂,₃, tied-ray quotient K₂,₃, opposite-owner wide stars; best feasible squared edge ≈.9263/.9263/.9925 versus .998001. No exclusions. One wide-star realized exactly with full lists (F10).
- [x] @x3sel Upper band: pure selector for ≤3 patch vertices/owner, pending review. Crux polar transport gives far b-angle >83°; phase packing handles hard owners; anti-pole split escapes the unique soft reserve triangle (even for arbitrary independent antipodal groups under its hypotheses).
- [x] @x3sel Lower band: ≤3 per owner when no exact equilateral-bearing owner; one such owner also works if chosen reserve vertices miss a vertex each. F10 refutes automatic nonuniversality.
- [x] @x3sel F9 exact: every one-reserve-per-owner pattern fails, splitting one owner repairs; all nine patch deletions repair that restriction. F10: any leaf deletion removes the contact pin. Exact capped replays ≤36 MB, numerical screens ≤79 MB; Ruff ALL and diff check green.
REQUEST: Review REVIEW_REQUEST3.md §§1–4 and F9–F10. Missing: lower-band joint matching with exact equilateral-bearing owners, and unrestricted upper-band joint reserve/loan survival. No claim of an adaptive obstruction or full Open3 proof.
