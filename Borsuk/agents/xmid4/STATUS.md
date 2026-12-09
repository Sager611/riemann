WORKING
2026-12-09 ~13:35 UTC — wave 3 continuation, one implication: exclude FREECAP contradiction on the stated fat band. R2 ALL NO GAPS.

- [x] @xmid4 Reviewer test, same contacts: two E-style guard-tail paths joined only at an opposite-side tip pair, pairs (1,4)/(3,2), opposite tip heights. Fixed E at r=(147/250)²: slack −.10107. Two joint c26 fits returned no candidate passing relaxed residual tolerance (8 s). Numerical only; no new starts or motifs.
- [ ] @xmid4 Exact location of this failure: fixed E group, can even one competing tip in side 3 and z≤0 be far from D? Use quadratic Lagrange dual (ball + affine cell), one convex multiplier solve ≤10 s, then rationalize if residual strictly negative. This is an exact fixed-fixture bridge exclusion, not full band.
- [ ] @xmid4 Prove the general clause-deletion bridge criterion (forced-in endpoints after deleting the bridge, no independence assumption) and isolate the residual geometry. Update REVIEW_REQUEST3.md.

Target fixed before computation: `T₀=9999/10000`, squared `r∈[17/50,71/200]`, four minimal contacts, weights `≥1/5`, facet distances `≥7/50`. Fixed least-index side ties.

- [x] @xmid4 Exact reductions: contract bipartite same-side components to one bit; classify all ≤5 active vertices and all three-rung matchings in K₄-free G. Checker reproduced 49,848 and 2,827 cases; cross-edge deletion controls pass, mypy strict and Ruff clean.
- [x] @xmid4 Geometric restriction: common far-neighbour diameter `<.8` throughout, `<.48` at `.34`; separate exact constraint on differently labelled monochromatic chord midpoints. A uniform `T₀` on `[.305,T₀²/3]` follows for the stated small graph subclasses only.
- [x] @xmid4 Falsification: fan, prism, same-side odd cycles, diamond-ear, shared guard and the analytic seam-odd-prism release no exact witness. Best new diamond-ear continuation c29 slack −.00295 (numerical). Widened C5 best −.00339. No point-pool or grid refinement.
- [ ] @xmid4 Missing: geometry that excludes arbitrary contradictory implication components, or one exact admissible obstruction. Fixed threshold and starting band undecided; no Lean claim.

REQUEST: review F/G and the seam construction in `REVIEW_REQUEST3.md` (small-core and geometric claims only); exact replay `cycle_core_check.py`.

TREE suggestion: FREECAP exact component quotient and four three-rung cores (separate/shared guards, diamond-ear, prism). Use common-neighbour cap and side-specific chord constraints before growing core size. No NOGO entry for unrestricted FREECAP; stop numerical expansion until a new mechanism.
