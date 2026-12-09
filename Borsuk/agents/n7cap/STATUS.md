WORKING
UTC: 2026-12-09 14:29
Wave 3b: decide the joint centre/face system (M) at c=433/625. Row-3 cap open.

- [x] @n7cap Read brief, routing, and inherited star/cap arguments.
- [x] @n7cap First exact multiway witness found and search stopped: masks 3, 17, 18 have a common cap point but no shared label. Excludes the inherited centre choice, not arbitrary star colourings.
- [x] @n7cap `check_triple.py`: all 7,875 pairs and strict triple overlap replayed under `-O`; opposite probe rejected. Ruff/mypy passed; replay peak 36 MB.
- [x] @n7cap `REVIEW_REQUEST.md`: joint constraints, fractional bound, compact bridge. R1 ALL NO GAPS.
- [x] @n7cap C₇/regular pilot (`fit_triples.py`): 37,226 triple orbits; numerical misses ~0.0294 pair/~0.0233 squared triple. No impossibility.
- [x] @n7cap Free quadratic fit: 260,582 triple cuts, ~0.04735 pair / ~0.00735 squared triple. Max-gap prediction failed; optimizer trades large pair misses to lower triple loss.
- [x] @n7cap Warm minimax pilot: best misses ~0.01696 pair / ~0.00957 squared triple. Worst constraints: complementary four-sets sharing one label; two triple masks differing by one exchange and a coface witness excluding that exchange pair. No joint fit.
- [x] @n7cap Exact five-cap obstruction for every regular-simplex triple-face assignment with weights 38:38:24, not just the SAT witness. `face_cuts.py` replays all six count cases. No unrestricted obstruction.
- [ ] @n7cap Replay/fix the face SAT diagnostic to include all pair cuts (union-all masks), not just shared-label diameter and singleton bounds. Same template, one capped solve; no template sweep.
- [ ] @n7cap Replay any candidate against all minimal cuts exactly, or certify an analytic contradiction. Report in `REVIEW_REQUEST2.md`; start rounding only if full feasibility is certified.
