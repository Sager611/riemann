WORKING
UTC: 2026-12-09 14:15
Wave 3b: decide the joint centre/face system (M) at c=433/625. Row-3 cap open.

- [x] @n7cap Read brief, routing, and inherited star/cap arguments.
- [x] @n7cap First exact multiway witness found and search stopped: masks 3, 17, 18 have a common cap point but no shared label. Excludes the inherited centre choice, not arbitrary star colourings.
- [x] @n7cap `check_triple.py`: all 7,875 pairs and strict triple overlap replayed under `-O`; opposite probe rejected. Ruff/mypy passed; replay peak 36 MB.
- [x] @n7cap `REVIEW_REQUEST.md`: joint constraints, fractional bound, compact bridge. R1 ALL NO GAPS.
- [x] @n7cap C₇/regular pilot (`fit_triples.py`): 37,226 triple orbits; numerical misses ~0.0294 pair/~0.0233 squared triple. No impossibility.
- [x] @n7cap Free quadratic fit: 260,582 triple cuts, ~0.04735 pair / ~0.00735 squared triple. Max-gap prediction failed; optimizer trades large pair misses to lower triple loss.
- [ ] @n7cap One warm-start minimax pilot on the same constraints: lift cyclic start and use fourth powers to penalize maximum misses, skipping cuts already passed by uniform weights. Predict max gap drops below 0.02; stop at 1 capped run (≤60 s) or fit. No higher-cut search without a candidate.
- [ ] @n7cap Derive exact low-order consequences from exposed conflicts. Do not infer global infeasibility from pilots.
- [ ] @n7cap Replay any candidate against all minimal cuts exactly, or certify an analytic contradiction. Report in `REVIEW_REQUEST2.md`; start rounding only if full feasibility is certified.
