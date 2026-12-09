WORKING
UTC: 2026-12-09 14:38
Wave 3b: unrestricted (M) at c=433/625 undecided. Row-3 cap open.

- [x] @n7cap Read brief, routing, and inherited star/cap arguments.
- [x] @n7cap First exact multiway witness found and search stopped: masks 3, 17, 18 have a common cap point but no shared label. Excludes the inherited centre choice, not arbitrary star colourings.
- [x] @n7cap `check_triple.py`: all 7,875 pairs and strict triple overlap replayed under `-O`; opposite probe rejected. Ruff/mypy passed; replay peak 36 MB.
- [x] @n7cap `REVIEW_REQUEST.md`: joint constraints, fractional bound, compact bridge. R1 ALL NO GAPS.
- [x] @n7cap C₇/regular pilot (`fit_triples.py`): 37,226 triple orbits; numerical misses ~0.0294 pair/~0.0233 squared triple. No impossibility.
- [x] @n7cap Free quadratic fit: 260,582 triple cuts, ~0.04735 pair / ~0.00735 squared triple. Max-gap prediction failed; optimizer trades large pair misses to lower triple loss.
- [x] @n7cap Warm minimax pilot: best misses ~0.01696 pair / ~0.00957 squared triple. Worst constraints: complementary four-sets sharing one label; two triple masks differing by one exchange and a coface witness excluding that exchange pair. No joint fit.
- [x] @n7cap Exact five-cap obstruction for every regular-simplex triple-face assignment with weights 38:38:24, not just the SAT witness. `face_cuts.py` replays all six count cases. No unrestricted obstruction.
- [x] @n7cap `face_candidate.json` passes every face-only pair constraint exactly (`face_sat.py --check`); the five-cap obstruction still applies. Opposite probe rejected; Ruff/mypy green.
- [x] @n7cap `REVIEW_REQUEST2.md`: exact signed-triple propagation, bounded face variables, adjugate encoding for full cuts. No global certificate.
- [ ] @n7cap Reopen computation only with a candidate clearing exact low-order cuts or an unrestricted inequality forcing a violated cut. Rounding not started.

REQUEST: Review the five-cap template obstruction, exact pair replay, signed-triple and adjugate tests in `REVIEW_REQUEST2.md`. No claim against unrestricted (M).
