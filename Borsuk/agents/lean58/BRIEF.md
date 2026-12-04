# Brief lean58 — n = 5–8: the Lean frame (Borsuk in ℝⁿ ⟺ explicit rows)

## Context
Read agents/lean4/ (Borsuk4Obligations.lean, Borsuk4_Pow.lean, p7lean/), agents/lean6/Route6.lean (Open_m), agents/lean7/src/, agents/t4dep/lean/T4PFinal.lean, agents/crux3/lean/FiniteMargin.lean, Borsuk/lean/BorsukCol.lean, and LEDGER § Shared, § n = 4 (Reductions, Bridges), § n = 5–8.
- For n = 4, Lean proves `Settle4.borsuk4_iff_open_365 : Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8)`. Nothing comparable exists for n = 5–8, so no proof in those dimensions has a Lean target.

## Goal
Lean statements and proofs, dimension-generic where possible, otherwise for each n = 5..8:
1. `BorsukN n : Prop`: every bounded K ⊂ EuclideanSpace ℝ (Fin n) with diam K > 0 splits into n + 1 parts of smaller diameter. Generalise the finite-colouring and FiniteMargin bridges (`splits_of_finite_margin`).
2. **Reductions:** scaling and closure, Jung (r ≤ n/(2(n+1))), contact normal form (m contacts, 2r ≤ 1 − 1/m).
3. **Low regime:** central simplex cones for r < r₀(n).
   - Generalise BorsukCone.low_regime.
   - r₀(n) comes from rows58 (agents/rows58/). Formalise it once its note has a reviewer verdict.
4. **Regular-simplex regime:** Theorem B for n = 5..8 (agents/simplex8/proof.md; certificates cert_phi.py, cert_local8.py). Nearest-vertex cells; for n = 8, the run-end tie-break.
5. **Final:** `BorsukN n ↔ (rows)` for n = 5..8, with the low regime discharged.
   - Standard axioms; native_decide only for certificate runs, with the count reported.
   - Run #print axioms on every final theorem.
- **Decision:** each of n = 5–8 gets an explicit Lean target per row. Later results (rows58, jung8) plug into it.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes; label what fails (rule, relaxation, candidate, family).
- Get fresh reviewer verdicts; use exact or interval certificates.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes, computations only).
- Window: until 2026-12-06 10:00 UTC.

## Gate (review 2026-12-04_1212)
- Formalise only proved inputs: the reductions, Theorem B with its certificates, FiniteMargin for general n.
- Formalise r₀(n) only after rows58's LOW.md has a reviewer verdict. No speculative rows.
