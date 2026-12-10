# n6cov5 — n = 6 row 4: a frame clearing residual borrower paths for unrestricted compact inputs (handoff from n6cov4)

Wave 9, 9 Dec 2026 (methodology review reviews/2026-12-09_2210.md, rank 2). Orca agent (pi, openai/gpt-6.2-sol, thinking max). Rules: Borsuk/agents/COMMON.md (obey it). Write only in Borsuk/agents/n6cov5/. Paths are relative to Borsuk/ unless they start with Borsuk/. One worker = one unresolved implication; stop at a theorem, an exact obstruction to the implication itself, or a precise missing lemma. Budget: Borsuk is capped at $14/h in total; keep each task focused (about 30–45 minutes). Record every minimal failed extension in MINIMAL_FAILURES.md (exact coordinates, actual colour deletions, permitted recolourings); read the other live agents' MINIMAL_FAILURES.md (x3sel4; read only).

**Implication.** At r = 3/8 in ℝ⁶ with the four regular tetrahedral contacts and the flexible guard at cutoff 5/32, every compact admissible input has a frame with a closed branch cover (reviewed equivalent to a uniform strict finite margin, ties included); this gives the unrestricted row-4 endpoint for n = 6.

**Inherited (read only).** Reviewed, no gaps: agents/n6row4/REVIEW_REQUEST{,2,3}.md; agents/n6cov/REVIEW_REQUEST{,2,3}.md; agents/n6cov2/REVIEW_REQUEST{,2}.md; agents/n6cov3/REVIEW_REQUEST{,2}.md; agents/n6cov4/REVIEW_REQUEST.md (all mixed F4 placements fix the anchors; full-copy unions keep the eight-roll cover). Under fresh review (provisional until I confirm): agents/n6cov4/REVIEW_REQUEST2.md (an exact compact tilted-circle + 3-lender module outside the prototype neighbourhood fails all eight prescribed rolls at every T < 1; one opposite-axis frame covers every compatible union of these modules with squared diameters < 499/500; weakly tilted circle tubes are passive in that frame for arbitrary compatible additions). Checkers in agents/n6cov*/ (replayed by the orchestrator).

**Open.** Select a frame that clears the residual contradictory borrower paths for unrestricted compact inputs.

**First falsification test.** Combine admissibly the anchor-free circle-and-lender module with a module whose escape needs a different frame (for example the 14-point loan witness or an F-type pin pool, oriented so that the opposite-axis frame is one of its bad rolls), and decide exactly whether any frame survives (distinguish one roll, all eight rolls, every admissible frame); certify any all-frame blocker exactly at every T < 1 (checker + --mutate). If a frame always survives, extract the selection mechanism and prove it.

**Deliver.** Proof (REVIEW_REQUEST.md) or exact obstruction with scope; MINIMAL_FAILURES.md; STATUS.md per COMMON.md; one worker_done.

**Update (orchestrator, 23:08 UTC).** agents/n6cov4/REVIEW_REQUEST2.md is now reviewed: ALL NO GAPS (agents/n6cov4/review/R2_2026-12-09.md); use it as a premise.

**Update (orchestrator, 08:40 UTC).** REVIEW_REQUEST.md: fresh review ALL NO GAPS (review/R1_2026-12-10.md).
