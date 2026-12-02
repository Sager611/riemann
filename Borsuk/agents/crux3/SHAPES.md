# Which Open4 contact shapes disappear for each PROVED margin (agent crux3; shared target with low5, review 1617)

Open4 row: compact sets of diameter 1 with a 4-contact and no 3-contact representation, 0.3 ≤ r < 0.369 (r = R²). Shape = the
contact tetrahedron up to isometry (edges ≤ 1, circumcentre inside). Conditional SNAP coverage is not counted. 2026-12-02 18:53 UTC.

| proved margin (rule; status) | regime | Open4 shapes that disappear |
|---|---|---|
| central cones, every rotation (Lean: BorsukCone.low_regime) | all shapes, r < 0.3; margin 1 − √(10r/3) | none in the row; the margin tends to 0 at 0.3 |
| central fans, Haar-a.e. rotation at r = 0.3 (crux3 L4 Theorem T; open3b Theorem E) + compactness | all shapes, r < 0.3 + δ | formally all shapes below 0.3 + δ, but δ > 0 is not explicit, so no explicit interval (explicit δ = agent ub's M1) |
| T4: deep cap + 4 contact cylinders (Lean, native_decide certificate) | all 4-contact shapes, r ≥ 0.369 | none: the row stops below 0.369, and the certified slack at 0.369 is ≈ 0 (worst −2.11·10⁻⁶), so nothing transfers below |
| P7 / P7Pow (Lean) | five contacts, r ≥ 0.3795 / 0.383 | none (m = 5) |
| SNAP (low5, proved) + an Open3 margin | light fourth contact | conditional on a proved Open3 margin: none |

**Answer today: no Open4 shape in 0.3 ≤ r < 0.369 disappears by a proved, explicit margin.**

Constraints any future margin must respect (certified, exact; m4_structure.md §H–J, cert/):
- every uniform Open4 margin is ≤ 9.06 %: Open4Fin(r₄, η) is false for η > 0.0906 (1,206 exact points next to the three-contact
  degeneration, far graph at 0.9094 not 5-colourable); along a two-parameter family reaching the degeneration: ≤ 11.31 %;
- per-configuration FIXED rules: margin < 5.001 % at the regular r = 1/3 configuration (B95), < 3.001 % (band 0.97, VERIFIED),
  and already on the circumsphere (sphere-only band 0.97, VERIFIED); X-dependent colourings of fixed classes are impossible (K6).
What would make every Open4 shape disappear: UB(1) up to r = 0.369 (agent ub's M3 minus the Open5 part). Numerical room in the Open4
row: max E(0.999) found 0.67–0.72 (short-edge vertex, r = 0.365), ≤ 0.22 for r ≤ 1/3 including degenerations (exact adversaries in
ub_exact/).
By-product for the Open3 row: Open3Fin(η) false for η > 0.0956 (418 exact points at the type-3 crux, Q(√3) contacts; cert3u.py).
