WORKING
2026-12-09 ~13:35 UTC — wave 3 continuation, one implication: exclude FREECAP contradiction on the stated fat band. R2 ALL NO GAPS.

- [ ] @xmid4 Reviewer test: a single opposite-side far bridge between two independently forced-in tips creates both paths. Use two copies of E's triangle + tail, with side-label pairs (1,4) / (3,2) and opposite tip heights. Test one fixed E frame with one fixed arm at r=(147/250)², then at most two simultaneous fits of the same motif in c26, all on the same four contacts. Target lengths strictly >T₀ (mid-squared between T₀² and 1), nonbridge cross pairs <T₀. Predict fixed-frame infeasible; continue only to the two stated joint fits (≤35 s). Strict candidate ⇒ exactize; otherwise no further motif sweeps.
- [ ] @xmid4 Prove a bridge-to-geometry reduction, then try a global exclusion implication. Update REVIEW_REQUEST3.md; any partial must leave the full band open.

Target fixed before computation: `T₀=9999/10000`, squared `r∈[17/50,71/200]`, four minimal contacts, weights `≥1/5`, facet distances `≥7/50`. Fixed least-index side ties.

- [x] @xmid4 Exact reductions: contract bipartite same-side components to one bit; classify all ≤5 active vertices and all three-rung matchings in K₄-free G. Checker reproduced 49,848 and 2,827 cases; cross-edge deletion controls pass, mypy strict and Ruff clean.
- [x] @xmid4 Geometric restriction: common far-neighbour diameter `<.8` throughout, `<.48` at `.34`; separate exact constraint on differently labelled monochromatic chord midpoints. A uniform `T₀` on `[.305,T₀²/3]` follows for the stated small graph subclasses only.
- [x] @xmid4 Falsification: fan, prism, same-side odd cycles, diamond-ear, shared guard and the analytic seam-odd-prism release no exact witness. Best new diamond-ear continuation c29 slack −.00295 (numerical). Widened C5 best −.00339. No point-pool or grid refinement.
- [ ] @xmid4 Missing: geometry that excludes arbitrary contradictory implication components, or one exact admissible obstruction. Fixed threshold and starting band undecided; no Lean claim.

REQUEST: review F/G and the seam construction in `REVIEW_REQUEST3.md` (small-core and geometric claims only); exact replay `cycle_core_check.py`.

TREE suggestion: FREECAP exact component quotient and four three-rung cores (separate/shared guards, diamond-ear, prism). Use common-neighbour cap and side-specific chord constraints before growing core size. No NOGO entry for unrestricted FREECAP; stop numerical expansion until a new mechanism.
