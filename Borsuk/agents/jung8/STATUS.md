WORKING
2026-12-04 12:10 UTC (date -u)

## Claim under work
Near-Jung row, n = 8: every compact K ⊂ ℝ⁸, diam 1, containing 9 points within δ of a unit regular simplex splits into 9 parts.

## Key observation (derived 12:00, proof file pending review)
- Qualitative answer YES by compactness: Hausdorff limits of near-Jung K contain a unit regular simplex → Theorem B (simplex8) → partition with margin η > 0 → transfers to nearby K. So ∃ δ₀ > 0 (non-explicit). Same for the radius form: r ≥ 4/9 − ε₀ ⇒ split.
- Consequence: near Jung there is no disproof region; a counterexample needs contacts ≥ δ₀ from regular. Remaining decision: explicit δ₀.
- Obstacle to explicit δ₀ (first-order local analysis at a critical pair x_S, x_T): fixed-radius cluster tie-breaks fail. Outward rate at x_S in Ω: a = 2|P(d)| = 2/√10 ≈ 0.632; worst in-cell sharpness at x_T: b = 1/√40 ≈ 0.158; a/b = 4 → removal radius must grow ×4 along φ(S) = {f(S)} ∪ Sᶜ, and φ has cycles (every valid orientation: in-degree 1 everywhere). To verify exactly.

## Plan (decision per step)
1. R8 + R8′ proof file (`R8.md`) + fresh reviewer. Decides: LEDGER "possible disproof region" → dead within (non-explicit) δ₀.
2. Exact local constants (`local.py`, exact): a, b, multipliers, linear model "potentials" p_{S,i}. Decides: whether fixed-radius rules are dead (barrier) or a refined rule (K-dependent orientation / Hall matching on tight pairs) is needed.
3. Explicit δ₀: K-dependent orientation rule in the linear model (pure model is always colourable; obstruction only from Voronoi-bound intermediate points + quadratic terms). Decides: explicit margin or exact barrier for this rule family.
4. Falsification at moderate δ (exact finite sets + kissat): only if 3 gives a concrete candidate mechanism.

## Predictions / stop triggers
- P1: R8 passes review (0.9). Trigger: reviewer GAP not fixable in 2 h → park R8 with the gap stated.
- P2: fixed-radius cluster rules dead at first order (0.9); exact check by `local.py`.
- P3: explicit δ₀ ≥ 10⁻⁶ by end of window (0.3). Stop: 10 h measured on step 3 without a complete rule → write barrier + partial result, DONE.
- P4: no non-9-colourable finite near-Jung set at δ ≤ 0.05 (0.95). Step 4 runs only with a named mechanism; stop after 2 h of SAT without UNSAT.

## Files
- STATUS.md (this), R8.md (to write)

## Next
Write R8.md; launch reviewer.
