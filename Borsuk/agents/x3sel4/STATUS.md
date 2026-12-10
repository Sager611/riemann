DONE
UTC: 2026-12-10 08:56:14

- [x] @self Exact soft–hard nearest conflict at r=4761/15625. Actual deletions verified; all six ordered first pairs replayed (10,752/13,824 menus succeed apiece). Swapping C's reserve order repairs the fixed failure.
- [x] @self Submitted `REVIEW_REQUEST4.md`: 97° directional and conditional 122° facing bounds, long off-diagonal exclusion, the full lower hard–hard-risky branch, and the soft–hard-risky switch with two wide singleton candidates. Fresh review requested.
- [x] @self Verified exact replays under `-O`, four intended mutant failures, strict Ruff and diff check. Forced-pole SAT: 12 certified radius cuts; 39,501 clauses; Kissat DRAT independently verified. Geometry and abstract controls with permitted repairs in `MINIMAL_FAILURES.md`.

**Open.** Soft–hard risky, C either a forced pole with distinct leaves or a risky singleton vs two co-bearing opposite-side blockers. Exact remaining compatible-pair tests in RR4 §5. Whole-row ≤3 and unrestricted selector not closed.

**TREE/NOGO.** Advance the two closed lower two-hard branches upon review. Record the nearest-conflict placement as a repaired menu failure; the abstract angular core has no geometric lift.
