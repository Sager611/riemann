# Brief cap2 — n = 4: the global capacity inequality (the one lemma every fan route needs)

## Context
Read Borsuk/agents/crux3/ROUTE.md (§0, §8 second-order form P3), lemmas.md (L14, L14′); agents/cap/SPHERICAL.md (tube capacity, B-SMALL, B-FOCAL); agents/ub/MACHINERY.md and M1.md (Lemmas M, K, G; local barrier; Hopf field); agents/ub38/STATUS.md (polar stars); agents/fanwit/NW.md (no finite witnesses); Borsuk/LEDGER.md and NOGO.md (parked union-bound entry and its trigger).
- **Reduction.** The rows Open3, Open4 and Open5 below 0.365 would follow from PCF: every compact admissible X is split by SOME rotation of the circumcentred regular-simplex fan.
  - PCF holds if E₁(X) < 1, the expected number of bad cells under a Haar rotation.
  - Compactness (L14) then gives a uniform margin, and Lean's FiniteMargin gives the rows.
  - Proved: r ≤ 0.302 (M1). Numerically: E₁ ≤ 0.699 on all 53 exact project sets in [0.3, 0.365]; E₁ ≈ 0.40 at the three-contact crux; ≤ 0.83 near 0.372.
- **Barriers:**
  - Local union bounds lose 600–800×.
  - Capacity-only bounds fail (B-SMALL); star counting is not a capacity (B-FOCAL).
  - The Hopf field kills Lemma-M methods; Lemma G kills the Hopf field.
  - There is no finite-witness theorem (NW).
- **Parked trigger:** a first-order union bound for 120°-arc families over C^{1,1} surfaces, or an off-sphere capacity. crux3 proposes the second-order form P3 (ROUTE.md §8).

## Goal (one decision)
Prove a global capacity inequality strong enough for E₁ < 1, or the P3 form, for all compact diameter-1 sets in some range r ≤ r₁ with r₁ well above 0.302 (ideally ≥ 1/3, which covers Open3).
- State first, in writing, which barrier hypothesis your approach changes: B-SMALL, B-FOCAL, the local barrier, or NW. Otherwise stop.
- Falsify first on the exact sets: crux star X₀, polar stars, low5/open5 exact sets, and NWC sets.
- **Success:** a reviewed proof with interval-certified constants.
- **Failure:** a precise counterexample to the inequality, or a new barrier.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes.
- Get fresh reviewer verdicts.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes) for numerics only.
