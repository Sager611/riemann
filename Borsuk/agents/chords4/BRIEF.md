# Brief chords4 — n = 4, Open4: joint compatibility of near-diameter chords (the thin-layer route)

## Context
Read Borsuk/agents/cap2/STATUS.md, TL.md, HOPF.md and BARRIER2.md; agents/crux3/ROUTE.md and lemmas.md; agents/ub/M1.md and MACHINERY.md; Borsuk/LEDGER.md and NOGO.md (union-bound entries).
- **Open4** (Lean): four contacts, 3/10 ≤ r < 0.365.
  - Proved below 0.302 (M1).
  - The row reduces to PCF (crux3): some rotation of the circumcentred regular-simplex fan splits every compact admissible X. E₁ < 1 implies PCF, and compactness gives the uniform margin (L14).
- **Barriers:**
  - Single-chord + Lemma M first-moment bounds stop at r ≈ 0.317 (certified Hopf-cap family, R094).
  - Capacity-only bounds fail (B-SMALL); there is no finite-witness theorem (NW).
- **Lemma TL** (proved, cap2): capturable chord directions of a diameter-1 set form a thin layer, of thickness ≈ 4δ/μ along the midpoint.
- **Conjecture Q2** (numerical): E₁ ≲ C·δ² with δ = r − 3/10. C ≤ 340 on every exact project set, ≈ 364.5 on the continuous star. With C ≈ 365 this would give E₁ < 1 for r < 0.352.

## Goal (review 2026-12-03_1613, START 2)
Test whether JOINT compatibility of multiple near-diameter chords (several chords of one diameter-1 set constrain each other through all their pairwise distances ≤ 1) gives the missing bound. Require a QUANTITATIVE implication for Open4, for example:
- a proved δ² law (Q2) or any bound E₁ ≤ f(r) < 1 on part of (0.302, 0.365), for four-contact admissible sets;
- or a precise counterexample showing joint compatibility cannot give it.
Start from the second-order interaction of two capturable chords: TL is first order.

## Method
- Falsify first on the exact sets: the crux star, polar stars, crux3's ub_exact/, the NWC sets.
- Write a prediction and a measured stop trigger. Name the decision each experiment changes.
- Get fresh reviewer verdicts and interval certificates.
- Note: the deadline is 2026-12-03 22:00 UTC, so aim for one decisive result.
