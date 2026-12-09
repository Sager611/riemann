BLOCKED
2026-12-09 13:20 UTC — wave 3. R2 ALL NO GAPS. Open4 unchanged.

Target fixed before computation: `T₀=9999/10000`, squared `r∈[17/50,71/200]`, four minimal contacts, weights `≥1/5`, facet distances `≥7/50`. Fixed least-index side ties.

- [x] @xmid4 Exact reductions: contract bipartite same-side components to one bit; classify all ≤5 active vertices and all three-rung matchings in K₄-free G. Checker reproduced 49,848 and 2,827 cases; cross-edge deletion controls pass, mypy strict and Ruff clean.
- [x] @xmid4 Geometric restriction: common far-neighbour diameter `<.8` throughout, `<.48` at `.34`; separate exact constraint on differently labelled monochromatic chord midpoints. A uniform `T₀` on `[.305,T₀²/3]` follows for the stated small graph subclasses only.
- [x] @xmid4 Falsification: fan, prism, same-side odd cycles, diamond-ear, shared guard and the analytic seam-odd-prism release no exact witness. Best new diamond-ear continuation c29 slack −.00295 (numerical). Widened C5 best −.00339. No point-pool or grid refinement.
- [ ] @xmid4 Missing: geometry that excludes arbitrary contradictory implication components, or one exact admissible obstruction. Fixed threshold and starting band undecided; no Lean claim.

REQUEST: review F/G and the seam construction in `REVIEW_REQUEST3.md` (small-core and geometric claims only); exact replay `cycle_core_check.py`.

TREE suggestion: FREECAP exact component quotient and four three-rung cores (separate/shared guards, diamond-ear, prism). Use common-neighbour cap and side-specific chord constraints before growing core size. No NOGO entry for unrestricted FREECAP; stop numerical expansion until a new mechanism.
