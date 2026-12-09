# n6cov3 — n = 6 row 4: a closed branch cover at r = 3/8 with cross-copy nonpin loans and generic mixing (rotation after the Q9 decision)

Wave 8, 9 Dec 2026 (methodology review reviews/2026-12-09_1745.md, START 1). Orca agent (pi, openai/gpt-6.2-sol, thinking max). Rules: Borsuk/agents/COMMON.md (obey it). Write only in Borsuk/agents/n6cov3/. Paths are relative to Borsuk/ unless they start with Borsuk/. One worker = one unresolved implication; stop at a theorem, an exact obstruction to the implication itself, or a precise missing lemma. Budget: Borsuk is capped at $14/h in total; keep each task focused (about 30–45 minutes). Record every minimal failed extension in MINIMAL_FAILURES.md (exact coordinates, actual colour deletions, permitted recolourings); read the other live agents' MINIMAL_FAILURES.md (x3sel3, q10deep3; read only).

**Implication.** At r = 3/8 in ℝ⁶ with the four regular tetrahedral contacts and the flexible guard at cutoff 5/32, every compact admissible input has a frame with a closed branch cover (reviewed equivalent to a uniform strict finite margin, ties included); this gives the unrestricted row-4 endpoint for n = 6.

**Inherited (read only; all reviewed, no gaps).** agents/n6row4/REVIEW_REQUEST{,2,3}.md (closed-branch-cover equivalence; uniform margin when noncontacts fit radius 1/2 + ξ; all-frame direct blockers need midpoint-hull inradius > 1/6); agents/n6cov/REVIEW_REQUEST{,2,3}.md (14-point loan witness and its exact good-frame set; rotated unions keep it; zero-deficit pins cleared by small rolls; positive-deficit forks); agents/n6cov2/REVIEW_REQUEST{,2}.md with review/R1–R4 (four compatible anchor placements share roll (20,1,1,1) below 24/25; rank-1, rank-2 (2+2 and the flat tetrahedral-polar slice) and centred rank-3 ambient mixing excluded; 11-point nonpin loan defeats one prescribed roll, strictified within the deficit cap; eight-frame borrower reduction; every admissible subset of the F6 pin pool has a closed cover in one of eight frames; a 14-point star blocks six). Checkers in agents/n6cov*/ (replayed by the orchestrator).

**Open.** Generic rank-2 and rank-3 mixing compatibility; cross-copy nonpin loans; the unrestricted endpoint.

**First falsification test (reviewer).** Combine cross-copy nonpin loans (11-point type, placed on different copies) with generic rank-2 mixing of the positive-deficit witnesses in one admissible input, and test exactly for a common surviving roll among the eight frames (or any frame). A union with no surviving frame, certified exactly at every T < 1 (checker + --mutate), refutes this route; if a roll always survives, extract why and attempt the cover proof.

**Deliver.** Proof (REVIEW_REQUEST.md) or exact obstruction with scope; MINIMAL_FAILURES.md; STATUS.md per COMMON.md; one worker_done.

**Update (orchestrator, 21:04 UTC).** REVIEW_REQUEST.md: fresh review ALL NO GAPS (review/R1_2026-12-09.md).
