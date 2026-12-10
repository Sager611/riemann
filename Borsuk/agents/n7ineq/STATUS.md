DONE
2026-12-10 08:43 UTC — Strengthened 238-cap relaxation strictly feasible (exact replay; fresh review pending). First result R1: ALL NO GAPS.

- [x] @n7ineq `strong.json`: all pairs, 441 old cuts and ten pair-fold cuts pass at `692799/1000000 < 433/625`. This enforces (F) and both Boolean orbit cuts `3,5,81,57` and `3,5,25,113`.
- [x] @n7ineq `verify_strong.py` under `-O` rejects the old table at fold `3,5,81,57`, accepts the new table; old checker independently accepts its 441 cuts. Strict mypy and Ruff pass.
- [x] @n7ineq One free warm start, 100 iterations, no restart or other cut search. Proof and SHA in `REVIEW_REQUEST2.md`; release logged in `MINIMAL_FAILURES.md`.

REQUEST: fresh review of the strict certificate. TREE: (F) and the stabilizer orbit do not obstruct the free relaxation. NOGO unchanged for the frozen table only. Full (M), the row-3 cap and SNAP⁺ remain open; no Lean claim.
