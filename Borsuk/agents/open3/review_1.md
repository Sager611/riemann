# Review 1 of LEMMA_X_FALSE.md + exact_cex.py (fresh review reviewer review, 2026-12-02 ~09:05 UTC)

1. **L2, G⁺/G⁻ = sin θ⁺/sin θ⁻: missing boundary restriction.** For the spherical point y = (0, −√3/6, 1/2, 0) ∈ C_p both angles are zero
   and G⁺ = G⁻ = 1: the asserted equality reads 1 = 0/0. Restrict it to positive angles, or use G⁺ sin θ⁻ = G⁻ sin θ⁺.
2. **L2, edge rule 'for y ∈ C_p, z ∈ C_q': missing exclusions.** Its normalized coordinates require y ≠ q and z ≠ p. State these
   exclusions; they already hold for the certificate's nonzero-b points.

**Severity: minor statement/domain defects; no counterexample-breaking gap found.** L0, L1, L2's parametrization, the quantifier
reduction, arc intersections, finite half-open coverage criterion, Q(√3) sign test, and exhaustive admissibility checks are sound by
inspection. Supplied log supports the certificate; not rerun.

(Both repaired in LEMMA_X_FALSE.md.)
