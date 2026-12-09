WORKING
UTC: 2026-12-09 14:03
Wave 3b: decide the joint centre/face system (M) at c=433/625. Row-3 cap open.

- [x] @n7cap Read brief, routing, and inherited star/cap arguments.
- [x] @n7cap First exact multiway witness found and search stopped: masks 3, 17, 18 have a common cap point but no shared label. Excludes the inherited centre choice, not arbitrary star colourings.
- [x] @n7cap `check_triple.py`: all 7,875 pairs and strict triple overlap replayed under `-O`; opposite probe rejected. Ruff/mypy passed; replay peak 36 MB.
- [x] @n7cap `REVIEW_REQUEST.md`: joint constraints, fractional bound, compact bridge. R1 ALL NO GAPS.
- [ ] @n7cap Seek an analytic necessary subfamily with exact infeasibility. In parallel in the same derivation, identify a low-cost feasibility pilot: predict a joint fit can evade the strongest triples; stop the pilot at one bounded solve or a fit. Neither numerical failure nor a relaxed fit decides (M).
- [ ] @n7cap Replay any candidate against all minimal cuts exactly, or certify an analytic contradiction. Report in `REVIEW_REQUEST2.md`; start rounding only if full feasibility is certified.
