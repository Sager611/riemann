WORKING
2026-12-04 12:35 UTC (date -u)

## Results
- **R8 (PROVED; reviewer 12:23 UTC: MINOR, no gap in R8; 4 wording fixes applied)** — `R8.md`.
  ∃ δ₀ > 0: every bounded K ⊂ ℝ⁸, diam 1, containing 9 points within δ₀ of a unit regular simplex splits into 9 parts.
  R8′: ∃ ε₀ > 0: squared circumradius r ≥ 4/9 − ε₀ ⇒ split. Corollary U: uniform margin η₈ > 0 of Theorem B; δ₀ < η₈/4 works.
  Decision: the near-Jung neighbourhood is NOT a disproof region (non-explicit δ₀). Explicit δ₀ dropped (redirect 12:12).
- Side (certified, 4 ≤ n ≤ 7): Theorem A(n) cells have |x−y|² ≤ 1 − 1/(4N) (`cert_phi_m.py n 1 2`, 0 failures) ⇒ explicit
  near-Jung bands δ₀(4..7) > 0.0095, 0.0076, 0.0063, 0.0054; radius form r ≥ n/(2N) − ε (ε ≈ 3·10⁻⁵ … 4·10⁻⁶). For rows58.

## Current node (redirect 12:12): K₈-straddling, ℝ⁸
X ⊃ V (regular 7-simplex, edge 1, hyperplane H, apexes a± at height ±3/4), diam X = 1, points strictly on both sides.
Facts so far (derivations → `straddle.md`):
- Any two points adjacent to the same 7 vertices of V are non-adjacent (else K₉ ⇒ Theorem B). Same-arc unit pairs barred.
- Points adjacent to 6 vertices lie on 2-spheres Σ_kl (radius √(7/12)), lists {0,k,l}, triangle-free inside.
- Natural families F± (critical points of V ∪ {a±}) at heights ±1/4, ∓1/8: V ∪ F₊ ∪ F₋ minus 70 far pairs is easily 9-colourable.

## Plan (decision per step)
1. Exact toolkit `straddle.py` (barycentric μ ∈ ℚ⁸, height s; |x−y|² = |μ−μ'|²/2 + (s−s')²). Decides nothing alone.
2. Rigid pools on both sides: Σ_kl / F± / unit-sphere closures with exact coordinates; CEGAR (SAT colourings ↔ diameter-1
   subsets). Decision: an UNSAT subset (DRAT) = disproof of Borsuk(8); else the family's colouring rule → margin/barrier.
3. Proof side: X-dependent rule (Δ₊-cells above, Δ₋-cells below, colour 0 shared) with exact cross-pair analysis.

## Predictions / stop triggers
- P5: no non-9-colourable straddling set in the rigid pools (0.95). Stop: 3 pool families × CEGAR to fixpoint without UNSAT
  (measured), or 10 h on step 2.
- P6: a proof of the straddling case is out of reach this window (0.7); deliverable then = exact barrier/negative for the
  pool families + reopen trigger.

## Files
STATUS.md, R8.md, cert_phi_m.py
