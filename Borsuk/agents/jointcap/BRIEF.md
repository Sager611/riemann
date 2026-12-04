# Brief jointcap — n = 4, all rows: the coupled balanced estimate for the union bound beyond r ≈ 0.31

## Context
Read Borsuk/agents/chords4/LAYER.md and STATUS.md (Theorem L, Proposition VF); agents/capture2/CAPTURE2.md and STATUS.md (Proposition C0, Lemma V, Theorem V); agents/cap2/TL.md; agents/ub/M1.md and MACHINERY.md; agents/crux3/ROUTE.md (PCF, L14).
- **Union bound.** E₁(X) is the expected number of bad cells of a Haar-rotated circumcentred regular-simplex fan. E₁ < 1 ⇒ X splits (PCF), and compactness (L14) gives a uniform margin. This covers all three Open rows, contact-free.
- **Proved:** every set with r ≤ 0.3042 (Theorem L, layer + off-sphere tube capacity).
- **Proved:**
  - Unbalanced vertex–facet chords appear for r ≥ (4 − √6)/5 ≈ 0.3101 (VF).
  - There are none below 0.3101 (C0, certified).
  - Their share of E₁ is small to 0.3121 (Theorem V, certified).
- **The failing step is D4:** the balanced family's Lipschitz cap multiplies separate layer and cap estimates, and the cap factor is trivial from r = 0.31 (proved). The missing piece is a COUPLED balanced estimate.

## Goal (one decision)
- Can one admissible set simultaneously saturate the balanced layer estimate and the cap estimate near r ≈ 0.31? Use exact sets and adversaries.
- If not, prove a coupled inequality giving E₁ < 1 on a range beyond 0.3121, contact-free.
- If yes, certify the saturating family, which bars this route.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes; label what fails (rule, relaxation, candidate, family).
- Get fresh reviewer verdicts; use exact or interval certificates.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes; the box is being booted now and may need ~10 min).
- Window: until 2026-12-06 10:00 UTC.
