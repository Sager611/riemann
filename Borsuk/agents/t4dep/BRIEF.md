# Brief t4dep — n = 4: contact-configuration-dependent T4 rules for four contacts below 0.369

## Context
Read Borsuk/LEDGER.md; agents/crux/T4_note.md and t4vert.c; agents/lean6/T4_LEAN.md (T4Red/T4Chk parametric in (r₀, C, D)); agents/crux3/STATUS.md (B95, K6, Θ6, Θ7, UB₄ numerics); agents/dr5/METHOD.md (how ExPowDR went from a fixed rule to configuration-dependent rules with certified covers).
- **Open4(0.369)** in Lean: every compact K of diameter 1 with four affinely independent contacts, no 3-contact representation, and 3/10 ≤ r < 0.369 splits into 5.
- **T4** (deep cap {⟨x − o, n⟩ ≤ −7/32} + 4 contact cylinders) is certified and Lean-checked for r ≥ 0.369.
- **Ceilings:**
  - At the regular four-contact configuration r = 1/3, no fixed rule has margin ≥ 5.001 % (B95); fixed sign classes fail (K6).
  - Any rule has margin ≤ 12 % at r = 3/10 and at r = 73/200 (Θ6, Θ7).
  - A contact-dependent rule is fixed for each configuration, so at the regular configuration its margin must be < 5 %. A small positive margin still suffices.

## Goal
Extend T4 below 0.369 with parameters that depend on the contact configuration: cap depth, cylinder radii or offsets, and per-contact weights or power shifts. Do it in dr5's style: cover the four-contact configuration space for r ∈ [r₁, 0.369) by boxes, each with a certified rule, and push r₁ down as far as the margins allow, at least to 1/3 (that removes the top of Open4).
- Where contact-dependent rules provably fail, map the region exactly.
- Ownership: crux3 owns set-dependent rules on Open4; you own the contact-dependent T4 family.

## Method
- Run a measured pilot on a few configurations first.
- Write a prediction and a measured stop trigger. Name the decision each experiment changes.
- Use exact or interval certificates in a Lean-friendly format (T4Chk-compatible), and get fresh reviewer verdicts.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes).
