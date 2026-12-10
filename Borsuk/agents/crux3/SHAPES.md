# Which Open4 contact shapes disappear for each PROVED margin (agent a research track; shared target with a research track, review 1617)

Open4 row: compact sets of diameter 1 with a 4-contact and no 3-contact representation, 0.3 ≤ r < 0.369 (r = R²). Shape = the
contact tetrahedron up to isometry (edges ≤ 1, circumcentre inside). Conditional SNAP coverage is not counted. 2026-12-02 18:53 UTC.

| proved margin (rule; status) | regime | Open4 shapes that disappear |
|---|---|---|
| central cones, every rotation (Lean: BorsukCone.low_regime) | all shapes, r < 0.3; margin 1 − √(10r/3) | none in the row; the margin tends to 0 at 0.3 |
| central fans, Haar-a.e. rotation at r = 0.3 (a research track L4 Theorem T; a research track Theorem E) + compactness | every shape at r = 0.3 and all shapes with r < 0.3 + δ (radius increment δ > 0 not explicit; colouring margin η > 0 not explicit) | every shape at r = 0.3 exactly; no explicit interval above it (explicit δ = agent ub's M1, pending) |
| T4: deep cap + 4 contact cylinders (Lean, native_decide certificate); explicit margins 1/256 for r ≥ 0.369 and 1/100 for r ≥ 0.37 (low5's t4eta.c, reviewer NO GAPS) | all 4-contact shapes, r ≥ 0.369 | none certified: the row stops below 0.369; by continuity the margin 1/256 extends T4 a little below 0.369, but no such transfer is certified (T4's rule fails below ≈ 0.3685 numerically) |
| P7 / P7Pow (Lean) | five contacts, r ≥ 0.3795 / 0.383 | none (outside the row's radius range anyway) |
| SNAP (low5, proved) + an Open3 margin | light fourth contact | conditional on a proved Open3 margin: none |
| ub's Theorem M1-T (contact-free central fan + union bound; PROVED, reviewer PASS WITH FIXES, ub/M1.md) | every shape, every contact type, r ≤ 0.301 | EVERY Open4 shape with 0.3 ≤ r ≤ 0.301 (endpoint included; Open4Fin(0.301, η) asks only r < 0.301), explicit margin 1 − √0.999 ≈ 5.0·10⁻⁴ (E_T ≤ 0.686; reviewer ≈20:50 UTC: transfer CORRECT); Theorem M1 (E₁ ≤ 0.9957) reaches r ≤ 0.302 without an explicit margin |

**Answer today (updated 20:4x UTC): every Open4 shape with 0.3 ≤ r ≤ 0.301 disappears with the explicit margin ≈ 5·10⁻⁴ (ub's
M1-T, proved, reviewed with fixes); nothing proved removes a shape in 0.302 < r < 0.369.** Scope: the finite, diameter-≤ 1 obligations (lean/FiniteMargin.lean).

Constraints any future margin must respect (certified, exact; m4_structure.md §H–J, cert/):
- every uniform Open4 margin is ≤ 9.06 %: Open4Fin(r₄, η) is false for η > 0.0906 (1,206 exact points next to the three-contact
  degeneration, far graph at 0.9094 not 5-colourable); along a two-parameter family reaching the degeneration: ≤ 11.31 %;
- per-configuration FIXED rules: margin < 5.001 % at the regular r = 1/3 configuration (B95), < 3.001 % (band 0.97, VERIFIED),
  already on the circumsphere (sphere-only band 0.97, VERIFIED); at a near-degenerate configuration (weights 0.323/0.333/0.333/0.0099):
  < 2.108 % (Θ1, by reduction to crux's DRAT-verified type-3 band certificate); X-dependent colourings of fixed classes: impossible (K6).
What would make every Open4 shape disappear: UB(1) up to r = 0.369 (agent ub's M3), plus compactness (qualitative margin, provided the
limiting configurations are covered too). Numerical room in the Open4 row, among tested exact sets: max estimated E1 = 0.762
(short-edge vertex, r = 0.368), ≤ 0.21 for r ≤ 1/3 including degenerations (exact adversaries in ub_exact/).
By-product for the Open3 row: Open3Fin(η) false for η > 0.0956 (418 exact points at the type-3 crux, Q(√3) contacts; cert3u.py).
