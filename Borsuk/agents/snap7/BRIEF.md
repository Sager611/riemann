# Brief snap7 — n = 7: degenerations of the contact rows, and the margin the chain needs

## Context
Read:
- LEDGER § Shared, § n = 4 (the SNAP row and Open rows), § n = 7;
- agents/low5/SNAP.md (Lemma SNAP, ℝ⁴): five contacts with dist(o, ∂Δ) < δ₀(𝒯) reduce by homothety to 3- or 4-contact sets, with δ₀ = 0.1359 / 0.0684 / 0.0412 for 𝒯 ≤ 0.90 / 0.95 / 0.97. The complete reduction is dead in ℝ⁴ because it needs 𝒯 ≤ 0.887 while T* ≥ 0.902793 (agents/cex4);
- agents/crux/SR_note.md, FS_note.md (Theorem SR: a constant-width body splits iff the closure of its singular set does);
- agents/normal4/SINGULAR.md (normal margin, lower semicontinuity);
- agents/jung8/R8.md (compactness near Jung);
- agents/rows58/LOW.md (rows, r₀(n)), when written.

In ℝ⁷ the rows are m = 3..8 contacts, on r ∈ [r₀(7) ≈ 0.2818, 7/16] (r = squared circumradius, diameter 1). When a contact weight vanishes, row m degenerates into row m − 1.

## Goal (review 2026-12-04_1212, START 1)
1. **SNAP(7).** For each row m = 4..8, prove the following. If a contact weight is < δ₀ (or dist(o, ∂Δ) < δ₀), the set splits into 8 parts, provided row m − 1 at the matching r has a uniform margin 𝒯. Give δ₀ explicitly as a function of 𝒯. Use Theorem SR (work on closures of singular sets) and homotheties.
2. **The chain.** State exactly which margins the chain requires on the lowest rows. Test them with adversarial exact finite sets that give certified lower bounds T*(m, r) for the best 8-colouring margin in ℝ⁷ (the ℝ⁴ analogue is T* ≥ 0.9028 for 5 parts).
- **Decision:** either the degenerate parts of all rows in ℝ⁷ reduce to the lowest row with an achievable margin, so the open part of ℝ⁷ shrinks to the interiors of the rows; or the chain is barred, giving an exact barrier with the failing margin.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes; label what fails (rule, relaxation, candidate, family).
- Get fresh reviewer verdicts; use exact or interval certificates.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes, computations only).
- Window: until 2026-12-06 10:00 UTC.
