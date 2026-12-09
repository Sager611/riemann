DONE
UTC: 2026-12-09 10:45
Node: D7 / n = 7. Family exclusion written; fresh reviewer pending. No Borsuk counterexample or dimension settlement.

- **Claim for review:** the graph replacing each vertex of the circular complete graph \(C(p,q)\) by a triangle admits a unit-edge, diameter-≤1 map in ℝ⁷ **iff \(p/q\le8/3\)**. At equality every image contains a unit \(K_8\). Coincidences allowed. Two joined pairs of disjoint triangles need ≥8 dimensions; collisions + simplex intersection force incompatible shifts. Above threshold the forced clique triggers Theorem B.
- **Screened:** the 33-vertex \(C(11,4)[K_3]\) is 9-vertex-critical, α=4, ω=6, theta and signed Hoffman <51/7, box index ≤6 (exact arguments in `NOMINEE.md`). Stress count gives ≥28 stresses, not infeasibility. Distinct exact counterexample to count-only logic in `SCREENS.md`.
- **Certified diagnostic checks:** `check.py` under `-O` verified offsets at 8/3, 11/4, 19/7, 30/11, the exact boundary placement, vertex-deletion colouring and rational theta bounds. Mutant using shift 1 in place of t failed; restore passed. Ruff strict check passed; checker ≤37 MiB measured. No coordinate optimization or expanded search.
- **Scope:** intact clique blow-ups only, not arbitrary edge-deleted subgraphs. A finite witness would disprove Borsuk directly; no uniform finite margin or bounded-set proof here.

REQUEST: Fresh reviewer on `Borsuk/agents/n7crit/REVIEW_REQUEST.md` (especially coincidence bounds and the equality shift); classify as proved only after verdict.
REQUEST: Forward `Borsuk/agents/n7crit/SCREENS.md` to q11stress; share reusable join/link and overlap screens, not nominees.

Suggested TREE: D7/n=7, circular complete triangle blow-ups — exact classification, pending review; other 9-critical families open.
Suggested NOGO after review: \(C(p,q)[K_3]\), \(p/q>8/3\), cannot map to a diameter graph in ℝ⁷ even with coincidences; the \(8/3\) boundary forces \(K_8\) (`agents/n7crit/REVIEW_REQUEST.md`).
