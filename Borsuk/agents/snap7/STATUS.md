WORKING
2026-12-04 12:33 UTC (date -u)

## Claim under work
SNAP(7): rows m = 4..8 of R^7, contact simplex Δ with d = dist(o, relbd Δ) small ⇒ K splits into 8 parts, given a uniform
margin of row m − 1 on the window; δ₀ explicit in the margin 𝒯. Then: which margins the chain needs, tested by certified T*.

## First findings (numerical, snap7num.py; proofs pending)
- ℝ⁴ proof of Lemma SNAP is dimension-free for r ∈ (1/4, 1/2]; for the nearest facet F, o_F ∈ relint F, so K′ is in row m − 1 exactly.
- Complete reduction of row m to row m − 1 needs margin ≤ X_m(r) = 1 − ε*(r, R/(m−1)); at the row top X_m = (1 + √(1 − 2/m))/2:
  X₄ ∈ [0.8536, 0.8683], X₅ ∈ [0.8873, 0.9017], X₆ ∈ [0.9083, 0.9216], X₇ ∈ [0.9226, 0.9348], X₈ ∈ [0.9330, 0.9442] (r ∈ [r₀(7), top]).
- Compounded chain 8 → 3 at the tops needs row-3 margin ≤ 0.5921 < √(2/3) ≤ T*₇(3, 1/3) (K₉: two orthogonal unit triangles + 3 orthonormal radii): barred.

## Predictions and stop triggers (written before runs)
- P1 SNAP(7) proof (dimension-free) passes a fresh reviewer (0.85). Trigger: unfixable gap → state the gap, park.
- P2 Numerical CEGAR (8 colours, ℝ⁷, triangle seed, r = 1/3) reaches β₈ ≥ 0.8536 with ≤ 400 points (0.5); ≥ 0.8683 (0.3).
  Decision: certified T*₇(3, 1/3) ≥ 0.8536 bars the complete reduction of row 4 at its top (fat interior of row 4 = independent
  obligation, as in ℝ⁴); below 0.8536 the complete reduction of row 4 stays open (not refuted).
  Stop: 3 seeds each stuck (no level gain) for 2 CPU-h or 400 points ⇒ record the numerical ceiling, certify the best level, stop.
- P3 Tops of rows 4..7 (regular simplex contacts, 8 colours): numerical β₈ below X_{m+1}(top) (0.8873, 0.9083, 0.9226, 0.9330) (0.7).
  Decision: complete reductions of rows 5..8 not barred by certified sets (open) vs barred. Same stop trigger.

## Files
- snap7num.py — ε*, X_m, δ₀(𝒯), windows (numerical).

## Next
SNAP7.md (statement + proof + chain); cegar8.py (CEGAR-t, ℝ⁷, 8 colours); exact certifier.
