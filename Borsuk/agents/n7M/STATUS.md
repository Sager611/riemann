BLOCKED
2026-12-09 16:03 UTC — unrestricted (M) at c=433/625 undecided. Fixed-base and selected-cut claims certified by exact replay, pending fresh review.

- [x] @n7M All radial witnesses + all z₁/z₂ antipodes: `jointpairs_free.json`, 20,692 branches. This fixed base cannot add z₁₁ (mask 11), even relaxing old unit vectors by .001: 27 exact slack products, norm² ≤ .997805. `REVIEW_REQUEST.md`.
- [x] @n7M Free all centres: all cuts on 184 caps pass with eight z₃ pairs (including mask 11), 28,695 branches / 5,543 full prunes. Different full-variable assignment satisfies all pairs + 441 simultaneous cuts (91 radial cofaces, 35 Boolean tetrahedra, 315 common-pair 1+2+2 triples). `REVIEW_REQUEST2.md`.
- [x] @n7M Frozen composition of 3+4 fit with old 2+5 fails pair 7/121 and a minimal triple. Exact probes and releases in `MINIMAL_FAILURES.md`; full 441-cut witness still has a strict mixed five-way failure. Three exact replay tools pass under `-O`; strict mypy + Ruff on checkers. Offline dependency failure rerun with uv Python 3.11.
- [x] @n7M Numerical only: full homotopy passes .70775, fails local repair at .7075; all triple cuts + skeleton miss .01338/.01379; Boolean-only warm start miss .01343/.01540 (pair / squared hull). Twelve-mask repair also fails locally. No inference of infeasibility from misses.
- [ ] @n7M Missing: global obstruction coupling an unlisted cut with three-/four-label antipodal centres, or exact all-cut extension. Reopen on a shape-independent restriction or strict full candidate; no further blind fitting or box enlargement. Full box has 580 free parameters after orthogonal gauge and duplicate six-faces are removed.

REQUEST: fresh review of `REVIEW_REQUEST.md`, `REVIEW_REQUEST2.md`, `MINIMAL_FAILURES.md` and exact replays. TREE: (M) still open; face-only and full pair+441 relaxations feasible. NOGO: fixed-base z₁₁ extension blocked, not the unrestricted system or SNAP⁺. No Lean settlement.
