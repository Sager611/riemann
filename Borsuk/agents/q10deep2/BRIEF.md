# q10deep2 — Q10 (n = 5): one frame making the high-only list system with Hall conjunctions satisfiable (handoff from q10deep)

Wave 6, 9 Dec 2026 (handoff: q10deep reached 79% context after three dispatches). Orca agent (pi, openai/gpt-6.2-sol, thinking max). Rules: Borsuk/agents/COMMON.md (obey it). Write only in Borsuk/agents/q10deep2/. Paths are relative to Borsuk/ unless they start with Borsuk/. One worker = one unresolved implication; stop at a theorem, an exact obstruction to the implication itself, or a precise missing lemma. Record every minimal failed extension in MINIMAL_FAILURES.md (exact coordinates, actual colour deletions, permitted recolourings); read the other live agents' MINIMAL_FAILURES.md (x3sel, q9swap, n6cov2; read only).

**Implication.** At r = 1/3 in ℝ⁵ (unit equilateral contacts, X ⊂ Ω₃ ⊂ W² ⊕ Π³; normalized radius 1, diameter √3), with the certified top cells of the phase-zero shifted fan kept and the uniform shallow/high/central loans applied: for every admissible input some frame makes the high actual-list problem together with the Hall forbidden conjunctions (arity ≤ 4; agents/q10deep/REVIEW_REQUEST3.md §3) jointly satisfiable. With the reviewed component Hall reduction and compactness bridge this discharges the three-contact endpoint Q10 (not the row).

**Inherited (read only).** agents/q10phase/REVIEW_REQUEST2–4.md, review/R2–R4; agents/q10deep/REVIEW_REQUEST.md and REVIEW_REQUEST2.md, review/R1–R2 (all no gaps): top cells bounded; fixed-fan frame selection false; loans; kernel reduction; low-shell theorem in every frame; 14-point rigidity; high corridors and mixed unions; ten-point fixed-sector star; component Hall reduction. agents/q10deep/REVIEW_REQUEST3.md (fresh review running; provisional until I confirm): a 49-point star + 14 + 27 mixture with two changed contact planes satisfies Hall in every frame, stably; an exact 71-point alternating ring defeats Hall at exact diameter for every twist of signed axis c, while −c works and full lists extend (30-point fixed-twist path deletion-minimal); a 30° cap criterion for the high endpoints of mixed edges; the exact high-only system with forbidden conjunctions. Checkers replay.c, wave6.c, wave7.c (replayed by the orchestrator; mutants fail).

**First falsification test.** Place admissibly in one input a ring that defeats axis c and one that defeats −c (or a rotated copy defeating every signed axis of a family), respecting the inadmissibility found in RR3 (clone–southern squared distance > 3.3 for star-leaf replacement). Decide exactly whether any frame satisfies the system. If some frame always survives, extract the mechanism (for example the 30° cap criterion) and attempt the existence proof; if a union defeats every frame, certify it exactly (checker + --mutate) at D_* and at exact diameter.

**Deliver.** Proof (REVIEW_REQUEST.md) or exact obstruction with scope; MINIMAL_FAILURES.md; STATUS.md per COMMON.md; one worker_done.

**Update (orchestrator, 17:02 UTC).** agents/q10deep/REVIEW_REQUEST3.md: fresh review ALL NO GAPS (agents/q10deep/review/R3_2026-12-09.md); treat it as reviewed.

**Update (orchestrator, 17:22 UTC).** REVIEW_REQUEST.md: fresh review ALL NO GAPS (review/R1_2026-12-09.md).

**Update (orchestrator, 17:32 UTC).** REVIEW_REQUEST2.md: fresh review ALL NO GAPS (review/R2_2026-12-09.md).
