WORKING
UTC: 2026-12-09 17:35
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
- [x] @x3sel Full-row sparse selector (fresh review pending): ≤2 patch points/owner. One reserve candidate each; a triangle is broken by switching one candidate, by the triangle-twin bound. Exact pole triangle replay, six single-deletion repairs.
- [x] @x3sel All final exact replays with mutation green, peak ≤38 MB; Ruff ALL and scoped diff check green. `REVIEW_REQUEST2.md` and `MINIMAL_FAILURES.md` give proofs, exact scopes, replays and the finite-to-compact bridge.
TREE: Below cutoff, choose a compatible first pair such that one translated tagged-neighbour union has a gap strictly >120° (equivalently no 3–5-ray cover for one order). Above cutoff, also need the reviewed local loan and within-owner reserve tests. No proof of joint selection in general.
NOGO: Fixed pairs can fail already below cutoff with full lists and at exact angular equality; pure common b-partitions also fail below cutoff. Packing alone still fails on opposing pins. None refutes fully adaptive selection, PLE or Open3.
REQUEST: Fresh review of `REVIEW_REQUEST2.md` §§1–3 and F5–F8.

Dispatch 3:
- [x] @x3sel Ten F6/F7 unions tested: five pass exact admissibility with all 12 intended edges, 18–310 valid masks; one kills all pure common axes but not the adaptive selector.
- [x] @x3sel Numerical K₂,₃ screen: 12 starts, best feasible squared far edge ≈.9263, not an exclusion.
- [x] @x3sel Tied-ray quotient K₂,₃ screen: best feasible squared edge again ≈.9263, no exact exclusion.
- [x] @x3sel Abstract three-wide blocker found: two vertices in owner A are respectively universal to B and C (disjoint 3-leaf stars); both must take C_A. No far triangle or cross K₂,₃.
- [x] @x3sel Two-wide-star screen: best feasible d²≈.99246, below .998001; no exact exclusion.
- [ ] @x3sel Exact QA for the hard upper case: three poles at equilateral bearings, each with one near-equilateral safe pair of leaves. Prediction: every single-reserve-per-owner fan triple fails even after arbitrary contact choices; independent split of one safe pair repairs. Test all nine patch deletions and all masks.
- [ ] @x3sel Exact lower control: one wide-star with asymmetric contacts may force a foreign centre to contact; certify one rational template, not a parameter sweep.
- [ ] @x3sel Prove upper-band >83° bound by near-equilateral transport, then use phase packing for hard owners and a forced-triangle test for soft triples.
- [ ] @x3sel Prove or falsify the three-per-owner extension; fork-family lemma: shared leaf reserve works except exact centre/leaf coincidences, which can be repaired via reserve-order changes.
- [ ] @x3sel Review packet, mutation replay, final Orca report.
