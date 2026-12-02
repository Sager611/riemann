DONE
Wed Dec  2 09:31:25 UTC 2026 (date -u)
Node: three-contact crux (Open3, m = 3, r = 1/3), proof lead; brief goals: (1) prove Lemma X, (2) compact bridge, (3) extend.
Summary: goal 1 ended in a clean negative — Lemma X is false (exact certificate, reviewed), so the finite route via Theorem R /
TRI2 is dead; goal 2: the exact remaining obligation is stated (compact crux ⇔ a uniform-margin finite colouring statement,
for the whole Open3 regime, Lean-friendly form in CRUX_AFTER_X.md §4); goal 3: nothing TRI2-based is left to extend; the
obligation and the tools cover all three-contact configurations.
Claims:
- CERTIFIED (exact ℚ(√3) arithmetic, 84 s; reviewer 1: no counterexample-breaking gap, two wording defects repaired):
  **Lemma X is false.** cex_points.txt = 435-point admissible crux set (diam 1, inside B̄(0, 1/√3), 867 unit pairs) on which
  every ordered contact pair, every j′ − j ∈ {1, 2, 3} and every rotation has a cross edge between the moved sets, so Theorem R
  never applies; X″ (canonical choice), D3′, TRI3 and cex4's X₁ fail too. Cross-checked with crux_geo.tri2_ok. The set is
  3-colourable (exact) and 5-colourable at every threshold down to t = 0.9 (far_col.py): only the rule dies. LEMMA_X_FALSE.md
- PROVED (short proofs, reviewer 1 and 2): rhombus identity |y − z|² = 1 − 2⟨y − q, z − p⟩ (y ∈ N(p), z ∈ N(q)); normalised
  cap coordinates (θ⁺, g) ∈ [0°, 30°) × Π with edge rule cos(60° − θ⁺_y − θ⁻_z) + ⟨g_y, h_z⟩ ≥ 0 (= 0 ⇔ edge); caps are
  internally admissible (Lemma X is a three-cap problem). Mechanism of failure: crossing edges need two depth levels
  ((θ⁺₁ − θ⁺₂)(θ⁻₁ − θ⁻₂) > 0), the three contact pairs decouple (T-points near the partner contact, A-points near the arc).
- PROVED (reviewer 2, after a wording repair): one-level corollary — if one side of some contact pair has constant θ on its
  cross edges, the lag or the lead choice is free at every boundary, so TRI2 applies (contains S120's bulge-free case).
- PROVED (reviewer 2): χ_f ≤ 5 for every finite crux set (weights 2 on random b-quarters, 1 on {v} ∪ (Q ∖ N(v))): counting
  cannot produce a crux counterexample; tight on contact neighbours.
- PROVED (reviewer 2; standard argument): compactness principle — Open3 (and the crux) ⇔ ∃ T < 1 such that every finite set
  in the regime has a 5-colouring with no monochromatic pair at distance > T (Blaschke + upper semicontinuity of the optimal
  part diameter + Tychonoff). Exact finite colourability (Lemma X's target) is necessary, never sufficient.
- PROVED (reviewer 2): fitting form of Proposition N (K splits ⇔ open antipodal-free O_1..O_5 with every normal cone inside one
  O_i); normal cones have circumradius ≤ arccos √(5/8) = 37.76° (spherical Jung on S³, equality ⇔ unit-simplex vertex);
  regular-simplex cells have diameter 131.81°, so bodies whose cones all have circumradius < 24.09° split; crux contact cones
  have circumradius exactly 30°. Whether one fixed normal-space family fits all crux bodies is open.
Files: LEMMA_X_FALSE.md, CRUX_AFTER_X.md, review_1.md, review_2.md, exact_cex.py, exact_cex.log, cex_points.txt, far_col.py,
crosscheck.py, tri2_exact.py, xcex.py, xcex2.py, levels.py, xcex_check.py. Posted: crux/PAIR.md section "open3" (request to
cex4: independent check; next adversary target = finite crux sets that are not 5-colourable at a uniform threshold).
Suggested NOGO line: "Theorem R / TRI2 (Lemma X, X″, D3′, TRI3, X₁) at the type-3 crux: FALSE — exact 435-point ℚ(√3) crux set
(3-colourable) blocks every labelling, rotation and quarter pair; open3/LEMMA_X_FALSE.md, certified, reviewed."
Suggested TREE/LEDGER lines: m = 3 row: "finite route via Theorem R dead (open3, certified); χ_f ≤ 5 at r = 1/3 (counting dead);
Open3 ⇔ uniform-margin finite colouring (compactness principle, open3/CRUX_AFTER_X.md §4); FS-crux needs 5-colourability of
G(V) (no rule known); crux contact cones (circumradius 30°) exceed the fixed regular-simplex fitting radius 24.09°."
Open (for whoever continues): (1) a rule for finite crux sets with a uniform margin (numerics: T ≈ 0.9–0.97, cex4 dcegar);
(2) a fixed or rotation-adapted normal-space family fitting all crux normal cones; (3) singular skeletons of crux ball
polytopes as the compact test bed (crux).
