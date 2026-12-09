# n6cov4 — n = 6 row 4: the generic four-block placement lemma and grey-lift loans (handoff from n6cov3)

Wave 8, 9 Dec 2026 (methodology review reviews/2026-12-09_1745.md; n = 6 rotation). Orca agent (pi, openai/gpt-6.2-sol, thinking max). Rules: Borsuk/agents/COMMON.md (obey it). Write only in Borsuk/agents/n6cov4/. Paths are relative to Borsuk/ unless they start with Borsuk/. One worker = one unresolved implication; stop at a theorem, an exact obstruction to the implication itself, or a precise missing lemma. Budget: Borsuk is capped at $14/h in total; keep each task focused (about 30–45 minutes). Record every minimal failed extension in MINIMAL_FAILURES.md (exact coordinates, actual colour deletions, permitted recolourings); read the other live agents' MINIMAL_FAILURES.md (x3sel4, q10deep4; read only).

**Implication.** At r = 3/8 in ℝ⁶ with the four regular tetrahedral contacts and the flexible guard at cutoff 5/32, every compact admissible input has a frame with a closed branch cover (reviewed equivalent to a uniform strict finite margin, ties included); this gives the unrestricted row-4 endpoint for n = 6.

**Inherited (read only).** Reviewed, no gaps: agents/n6row4/REVIEW_REQUEST{,2,3}.md; agents/n6cov/REVIEW_REQUEST{,2,3}.md; agents/n6cov2/REVIEW_REQUEST{,2}.md; agents/n6cov3/REVIEW_REQUEST.md (rank-two F4 placements cannot coexist with their image anchors; every admissible subset of the 1,056-lift actual loan pool has a closed cover in one of eight rolls). Under fresh review (provisional until I confirm): agents/n6cov3/REVIEW_REQUEST2.md (image anchors exclude mixing with Frobenius norm ≤ 1/225; full copies exclude positive-polar diagonal placements, polar_cert.txt; strict saturated anchors with nongrey lifts cannot kill any of the eight rolls; mixed unit tetrahedron). Checkers in agents/n6cov*/ (replayed by the orchestrator).

**Missing placement lemma (from n6cov3).** Decide whether U*U = I and x·Uy ≥ (|x|² + |y|² − 1)/2 for all F4 points x, y has a solution with all four blocks invertible, both cross and diagonal energies > 1/225², outside the positive-polar exclusion (a joint two-tetrahedron condition is essential). Even a compatible placement must engage a grey lift's actual lists to kill a frame; a general proof needs the closed borrower/path criterion outside the one-sided prototype neighbourhood.

**First falsification test.** Decide the placement lemma exactly: exhibit an exact feasible U (for example a rational Cayley transform with strict slack) or give an exact infeasibility certificate (Positivstellensatz/SOS with rational rounding, or an exact case split). If a compatible placement exists, test whether it engages a grey lift's actual lists so that all eight rolls die; certify any such input exactly at every T < 1 (checker + --mutate).

**Deliver.** Proof (REVIEW_REQUEST.md) or exact obstruction with scope; MINIMAL_FAILURES.md; STATUS.md per COMMON.md; one worker_done.

**Update (orchestrator, 22:09 UTC).** agents/n6cov3/REVIEW_REQUEST2.md is now reviewed: ALL NO GAPS (agents/n6cov3/review/R2_2026-12-09.md); use it as a premise.

**Update (orchestrator, 22:24 UTC).** REVIEW_REQUEST.md: fresh review ALL NO GAPS (review/R1_2026-12-09.md).
