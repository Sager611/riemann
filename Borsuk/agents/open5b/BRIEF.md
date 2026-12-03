# Brief open5b — n = 4: certify the aligned fan with per-K apex on the upper five-contact residual (KKM)

## Context
Read Borsuk/agents/open5/NOTE.md, KKM.md, KKM_ALIGNED.md, THEORY.md and STATUS.md; Borsuk/LEDGER.md.
- **Residual R₅:** five contacts, 0.301 < r < r_B ≈ 0.374494. Five contacts with r ≥ r_B split (dr5 band B, re-certified by open5).
- **Theorem KKM** (proved). For a fixed frame with offsets chosen after seeing K, the rule fails on K iff some admissible subset of at most 10 points blocks it. Margin of the rule = 1 − τ, where τ is the supremum level of admissible 10-point blocking sets.
- **Dead rules:**
  - Power diagrams of the contacts (PowK, certified to r = 0.3705).
  - Every canonical regular-fan selection (Theorem EQ, exact).
- **Numerical:** the Procrustes-ALIGNED regular fan with apex chosen per K has room for r ≥ 0.345, with τ = 0.938–0.997 at the hard configurations (fr0345, adv0355, adv036, fr037, drq03705). The map is in kkm/map/*.jsonl.
- Shor+RLT SDP relaxations of the 10-point blocking problem were too weak (open5).

## Goal (one decision)
Can the aligned fan with per-K apex be CERTIFIED on all five-contact configurations with 0.345 ≤ r < r_B?
- That means proving or certifying a uniform τ_max < 1: no admissible ≤ 10-point blocking set at level τ_max.
- Use the structure of 10-point blockers: five far pairs, one per cell, at a common offset b*. Each pair lies in Ω₅ with distance ≥ T and sits in its cell.
- Possible approaches: reduce to per-cell, per-pair geometric bounds (each cell's admissible far pairs must fit; KKM's common b* couples them), interval branch and bound over configuration boxes, stronger SDP levels on reduced variables.
- **Success:** Open5 shrinks to (0.301, 0.345) on paper, certified in a Lean-friendly format.
- **Failure:** an exact admissible blocker at some configuration in the range, which refutes the rule there.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes.
- Get fresh reviewer verdicts.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes).
- Never commit. Keep regenerable outputs under aws/ (gitignored) or files under 5 MB.
