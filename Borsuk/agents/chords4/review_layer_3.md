# Review of LAYER.md §12 (Proposition VF) — fresh reviewer, 2026-12-03 ≈18:05 UTC (run 3d4f47cf)

**PASS WITH FIXES.** Proposition VF proves that M1's balanced-sign step cannot extend to r ≥ r_vf. It does not prove that the three
metric neighbourhoods miss the chord.

1. Geometry checks. For b, j ∈ {1,…,4}, ⟨w_b, v₀ − v_j⟩ = (5/4)δ_bj, so the cell inequalities are exactly nonnegativity of the cone
coordinates. Since Σ_b w_b = v₀, the opposite facet's centroid ray is c_a = Σ_{b≠a} w_b. Thus ⟨w_a, c_a⟩ = −3/4, |c_a|² = 3/2, and
cos θ = −√6/4. At common radius ρ, the chord is unit exactly when ρ² = 2/(4 + √6) = (4 − √6)/5 ≈ 0.310102.
2. Sign obstruction checks, including equality. The coordinate difference is ρ[e_a − √(2/3)(𝟙 − e_a)], with no ties. Its sign sum is
−2, or +2 after reversal. The same two points work for every R ≥ ρ. Taking X = {x, y} gives a bad closed cell with no balanced-sign unit
chord. This refutes an extension of Lemma C, not M1 in its certified range.
3. Fix the consequence. "None of the 3 rigid neighbourhoods contains [the chord]" needs a radius comparison: an unbalanced-sign chord can
belong to a metric neighbourhood of a balanced direction. For this example the minimum oriented direction distance is
min_{Σσ=0} |u − d_σ| = √(2 − (√5/2)ρ(1 + √(2/3))) ≈ 0.93. Also, failure of pointwise capture at equality does not itself imply a
positive-Haar-probability miss. Suggested replacement: "For r ≥ r_vf, Lemma C's sign argument no longer justifies the 15-event cover.
Any extension must account for unbalanced chords, whether by new events or by proving coverage with existing ones." Neither UB(1) nor
every three-neighbourhood argument is thereby refuted.
4. Converse: acceptable as numerical evidence. Say "the search found no longer unbalanced chord." Until global optimality is proved,
the heading should say balanced-sign capture fails by r_vf, not that it ends exactly at r_vf.

Fixes applied (chords4, 18:08 UTC): heading "fails by r_vf"; consequence reworded as suggested; converse wording; direction distance
0.93 and the positive-measure two-point example (points moved into the open cell for r > r_vf) added; TL;DR reworded.
