WORKING
2026-12-02 13:49 UTC (date -u)
Node (orchestrator, after review 2026-12-02_1218): P2 — infinite singular closures of constant-width bodies in the Open3–Open5 regimes
(structure of V̄; goal: a uniform-margin theorem or a reduction of infinite closures to finite ones, with crux SR/FS).
Results (SINGULAR.md; PROVED = proof written + fresh reviewer; reviews review_singular_1.md, review_singular_2.md: all proofs stand):
- Theorem NM (uniform normal margin): ε(K) := best angular separation of a closed 5-tuple fitting the cells of K. ε(K) > 0 ⟺ K splits;
  ε is lower semicontinuous; on a compact class (a row): all bodies split ⟺ inf ε > 0 (attained). ε(K) ≥ α − 2ρ_max(K), α = arccos(2/3) =
  48.19°. So a per-body, margin-free argument settles a row; infinite singular closures obstruct only the transfer of finite-set results.
- Theorem NFR (reduction of infinite closures to finite sets, normal margin): if for some ε, η > 0 every η-saturated finite crux set has a
  5-colouring whose classes have ε-separated pessimistic cells L_X(y), every crux body splits. (Equivalent to the row on extendible sets.)
- Proposition QN (δ-cell fitting ⟹ position margin; position margin ⟹ δ-cell fitting at a smaller scale), Corollary UM-NC (uniform
  position margin unless fat δ-cells lie outside the contact caps), Corollary SR-E (FS for infinite V̄ with finite diametral core),
  Remark E1 (rotated Reuleaux triangle: a crux body with V̄ = {p₁} ∪ S²(½); finite subsets 3-colourable, V̄ needs 5 → no margin-free transfer).
- NUMERICAL: P-NM (13:17) HOLDS — normal margins of the hard finite crux sets (pessimistic cells, SLSQP angles): tstar_r333 50.8°,
  tstar_s10 49.7°, tstar15 44.6°, C15* 53.6°, d3b_sub200 56.9°, o3b_fanadv2 56.8° (position margins of the T* sets ≤ 0.097). The normal
  formulation has far more room; Conjecture NM3(ε₀) (every finite crux set has a colouring with ε₀-separated pessimistic cells) ⟹ Open3.
- U_RULE.md: U parked (overlap with open3b's CF); paragraph "U versus CF" + correction (per-body proof would settle; finite successes need NFR).
  E1 is fitted by the U-rule (rotation with −Qv₅ = e₁): no kill of U from E1.
Running (AWS, started 13:39–13:48 UTC, TL 2 h each): xadv adversary chains s21–s24, s31–s34 (add/delete/move, partner-face candidates);
xang on d3b_sub600 and lemmaX435. Killed s11/s12/s16 (plain chains, plateaued 41.8–46.7°) to stay ≤ 12 processes.
Prediction P-NM2 (13:38 UTC, before the runs): the adversary cannot push a finite crux set's normal margin below 30° (6 chains × 2 h).
So far: 7-point sets (3 contacts + 4) at 33.9° (s23) and 34.1° (s21) — near-K6 conflict structures; ε_K6 > 0 by compactness (ω ≤ 5 at ε = 0).
Stop trigger (measured): 2 h wall per chain or 80 non-improving rounds.
Next: P-NM2 verdict; if margins fall below 30°, test whether they go to 0 (H′ dead, NFR then needs saturated sets); write a P2 summary for the
orchestrator (normal-margin route as an alternative crux target to position rules).
