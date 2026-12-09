WORKING
2026-12-09 11:06 UTC — Open3 / PLE(1/4,0.999), wave 2. R1: ALL NO GAPS; compact class diameter ≤T.

- [ ] @xcross Falsify arbitrary short-edge covers + odd-cycle clauses. Start with the smallest forced-out wire: z–a (same owner), a–b (short), b–c (same owner), c–d (short), d–z (same owner). Try to attach it to a shallow odd cycle. Decision: an exact obstruction, or geometry barring this wire.
- [ ] @xcross If a split fails, test actual frozen-exterior lists on the exact set. Otherwise derive a uniform clause/rounding theorem or isolate the first unsupported geometric lemma.
- [ ] @xcross Exact replay, compact scope, REVIEW_REQUEST2.md.

Wave 1:

- [x] @xcross Outcome B: exact 24-vertex obstruction excluded even with free b-angles/owners. Three shared-edge triangle steps force its required edge below T. One step excludes the literal b-angles by patch depth.
- [x] @xcross Whole-row capacity: deep points (|u|² ≥ 179/300−7r/5) of one owner fit in a ball of radius <T/2. Every far edge with cos(b-angle) ≥ −7/40 has a deep endpoint. 36 rational endpoint checks; analytic reduction submitted for review. PLE follows on instances with bipartite shallow graph.
- [x] @xcross Exact 12-point set: every deep-only cover of short edges fails the V2 extension; allowing a shallow endpoint works. C15* separately refutes freezing all deep points even with actual lists. Neither refutes PLE(1/4,0.999).
- [x] @xcross Actual-list filter: rigidity at a common owner excludes far triangles uniformly (analytic, submitted). Compact bridge scoped in review packet.
- [x] @xcross Replay `check.py`, `selective.py` under `-O`: pass (peak 37 MB). Ruff ALL green. Bad triangle edge / owner tie mutations rejected.

Reviewed in `review/R1_2026-12-09.md`.

TREE: P17* — 24-angle obstruction has no realization; W/depth cap forces ≥1 deep endpoint on every short edge. Remainder: choose shallow own colours adaptively (or use extra actual list colours) to hit odd cycles.
NOGO: Requiring a deep endpoint kept in its own colour on every short edge is too strong for V2_Q at T=0.999 (12 exact points, r=1/3). It does not bar arbitrary short-edge covers, V2_Q or PLE. Files: `Borsuk/agents/xcross/{REVIEW_REQUEST.md,check.py,selective.py}`.
