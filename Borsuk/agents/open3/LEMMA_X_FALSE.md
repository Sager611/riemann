# Lemma X is false: an exact finite crux set on which TRI2 (Theorem R) fails (agent a research track, 2026-12-02)

Status: **CERTIFIED** (exact ℚ(√3) coordinates, exact checks: exact_cex.py, 84 s, log exact_cex.log); cross-checked by crux's
own float test crux_geo.tri2_ok (also: fails) and by tri2_exact.py (interval margins ≥ 1.249°). Fresh reviewer (review_1.md):
no counterexample-breaking gap; L0–L2, the quantifier reduction, arc intersections, coverage criterion, ℚ(√3) sign test and
exhaustive admissibility checks sound; two minor domain defects in L2 (y ≠ q, z ≠ p; G⁺ sin θ⁻ = G⁻ sin θ⁺) — repaired.

## Statement
Lemma X (crux, CRUX_STATE.md / S120_note.md): every finite admissible crux set X (diam X ≤ 1, X ⊂ B̄(0, 1/√3), unit triangle
p, q, r ∈ X centred at 0) admits a labelling (p, q, r), a rotation of the half-open b-quarters Q_1..Q_4 of Π = W^⊥ and j ≠ j′
such that no edge joins N(p) ∩ b⁻¹(Q_j) and N(q) ∩ b⁻¹(Q_j′) (non-contacts) — the hypothesis of Theorem R.
**Counterexample.** cex_points.txt: 435 points (3 contacts + 432) with coordinates in ℚ(√3), diameter 1, inside B̄(0, 1/√3),
867 diameter pairs; for each of the 6 ordered contact pairs, each j′ − j ∈ {1, 2, 3} and every rotation, some edge joins the
two moved sets. So Lemma X, its canonical form X″ and Claim D3′ are false. The set is 3-colourable (exact check), so it is
not an obstruction to splitting — only to the rule.

## Two identities (exact; these make the crux transparent)
Setting: contacts p, q, r (unit triangle, W = their plane), cyclic order p → q → r → p; for a contact v let v⁺, v⁻ be its
successor and predecessor. C_v := {y : |y − v| = 1, |y|² ≤ 1/3} (candidates for N(v)); write y = (P_y, b_y), P_y ∈ W, b_y ∈ Π.
- **(L0) caps.** y ∈ C_v ⇔ u = y − v is a unit vector within 30° of −v/|v|. Hence |y − y′| ≤ 1 for y, y′ ∈ C_v (angle ≤ 60°):
  Lemma X only involves the three cross conditions between C_p, C_q, C_r (other points of X can be deleted).
- **(L1) rhombus identity.** If |p − q| = |y − p| = |z − q| = 1 then |y − z|² = 1 − 2⟨y − q, z − p⟩.
  Proof: with a = y − q, c = z − p, d = p − q: y − z = a − c − d; |a|² − 2⟨a, d⟩ = 0 and |c|² + 2⟨c, d⟩ = 0 (expand
  a = (y − p) + d, c = (z − q) − d, |y − p| = |z − q| = |d| = 1). ∎
- **(L2) normalised coordinates.** P_y lies in the circular segment between the chord [v⁺, v⁻] and the unit circle around v,
  and |b_y|² = 1 − |P_y − v|². Plus-coordinates of y ∈ C_v: θ⁺ ∈ [0°, 30°) = angle at v⁺ between v⁺→v⁻ and v⁺→P_y, and
  g = b_y / |P_y − v⁺| ∈ Π. Inverse map (a bijection [0°, 30°) × Π → C_v ∖ {v⁺}): P_y = v⁺ + d·u(θ⁺), b_y = d·g,
  d = 2cos(θ⁺ + 60°)/(1 + |g|²), u(θ⁺) = the unit vector v⁻ − v⁺ turned by θ⁺ away from v. (Check: |P_y − v|² + |b_y|² =
  1 − 2d cos(θ⁺ + 60°) + d²(1 + |g|²) = 1.) Minus-coordinates (θ⁻, h) likewise at v⁻.
  **Edge rule.** For y ∈ C_p ∖ {q}, z ∈ C_q ∖ {p} (q = p⁺): |y − z| ≤ 1 ⇔ cos(60° − θ⁺_y − θ⁻_z) + ⟨g_y, h_z⟩ ≥ 0, equality ⇔ |y − z| = 1.
  Proof: y − q = d_y(u, g_y), z − p = d_z(u′, h_z) with unit u, u′ ∈ W at angle 60° − θ⁺_y − θ⁻_z; apply (L1). ∎
  Same for the pairs (q, r) and (r, p). Also G⁺G⁻ = 2cos(60° + θ⁺ + θ⁻) and G⁺ sin θ⁻ = G⁻ sin θ⁺ (G = |g|, |h|);
  spherical points: θ± = 0, G⁺G⁻ = 1 (crux's σ-parameters); the Reuleaux arc: θ⁺ + θ⁻ = 30°, b = 0.

## Why TRI2 can fail (mechanism)
1. Choices of one labelling (p, q): Q_j for p's moved set, Q_j′ for q's, j′ − j ∈ {1, 2, 3}; with x̄ = arg b_y, z̄ = arg b_z − 180°
   an edge (y, z) has |x̄ − z̄| < 90° (Lemma Q) and blocks exactly 90° of the 1080° of choices: the 'lag' choices
   (j′ = j + 1) for rotations s ∈ (z̄, x̄] if z̄ < x̄, the 'lead' choices (j′ = j − 1) for s ∈ (x̄, z̄] if x̄ < z̄, and 90° − |x̄ − z̄|
   of opposite choices. All choices of the labelling are blocked iff the negative-twist arcs cover the circle, the
   positive-twist arcs cover it, and the opposite choices are blocked.
2. A negative- and a positive-twist arc overlapping at s are oppositely oriented with ⟨g_1, h_2⟩, ⟨g_2, h_1⟩ < 0, so
   (det) c_12 c_21 > c_11 c_22 with c_ij = cos(60° − θ⁺_{y_i} − θ⁻_{z_j}); log cos is strictly concave, hence
   (θ⁺_{y_1} − θ⁺_{y_2})(θ⁻_{z_1} − θ⁻_{z_2}) > 0 (cex4's determinant lemma in these coordinates): blocking a labelling needs
   edges on two depth levels. One level alone = a polar incidence (monotone, never blocks both adjacent choices).
3. One labelling is blocked by L interleaved levels: level ℓ = a cycle T_0 A_0 T_1 A_1 … T_{n−1} A_{n−1} (T_j ~ A_j ~ T_{j+1}),
   T_j ∈ C_p with θ⁺ = θ_ℓ, g_j = ρ_ℓ(cos a_j, sin a_j), a_j = o + ℓ·2t/L + 2tj, t = 180°/n; A_j ∈ C_q with θ⁻ = θ′_ℓ and h_j
   solving ⟨g_j, h⟩ = ⟨g_{j+1}, h⟩ = −c_ℓℓ (its polar vertex). Each level's positive and negative arcs tile the circle;
   L = 3 interleaved levels cover it with margin t/6. Cross-level admissibility = difference constraints on log ρ_ℓ
   (levels.py), feasible e.g. for n = 24, θ = (12.68°, 21.24°, 29.00°), θ′ = (4.98°, 15.19°, 25.06°).
4. The three labellings decouple (this is what all earlier adversaries missed): T-points have large G⁺ = ρ (close to v⁺),
   so their G⁻ = Λ/ρ is small and they are harmless in the other labelling; A-points sit near the Reuleaux arc (G⁺, G⁻ both
   small). The only cross-structure condition, T–T pairs in labelling (p, q), is 2cos(60° + θ_m) ≤ cos(60° − θ_ℓ)
   (true for all levels ≥ 11°). D3's chain (crux) is not violated: no level is spherical.

## The certificate (exact_cex.py; run: python3 Borsuk/agents/open3/exact_cex.py 24 3 10000)
- Contacts p = (0, √3/3), q = (−½, −√3/6), r = (½, −√3/6) in W = (x1, x2); Π = (x3, x4).
- For each contact pair (k, k+1) (offsets o_k = 0°, 17°, 41°) and level ℓ = 1, 2, 3: θ_ℓ = 2 atan m with m_T = 1/9, 3/16, 15/58
  and m_A = 1/23, 2/15, 2/9 (rational cos, sin); ρ = 10, 10.93305, 11.30638; g_j = (⌊10⁴ρ cos a_j⌉, ⌊10⁴ρ sin a_j⌉)/10⁴ (rational);
  T_j by plus-coordinates of p_k, A_j by minus-coordinates of p_{k+1} with h_j solving the two linear edge equations
  (c_ℓℓ = ½cos(θ_ℓ + θ′_ℓ) + (√3/2) sin(θ_ℓ + θ′_ℓ) ∈ ℚ(√3)); so every coordinate is in ℚ(√3) (exact class Q3).
- Checks, all exact (sign of a + b√3 decided by comparing a² and 3b²): |x|² ≤ 1/3 for all 435 points; |x − y|² ≤ 1 for all
  94,395 pairs; the 867 pairs with |x − y| = 1 are the edges (3 triangle + 432 contact + 432 cross edges, 144 per pair).
- TRI2: for each ordered (P, Q) and j′ − j, every cross edge (y, z) gives the half-open rotation arc (φ_y − 90°, φ_y] ∩
  (φ_z − 90°(j′−j) − 90°, φ_z − 90°(j′−j)] (endpoints = b-vectors turned by multiples of 90°, exact); the union is the circle
  iff every arc start lies in some arc (exact orientation tests). All 18 unions cover the circle ⇒ Theorem R never applies.
- 3-colouring (exact): contact k ↦ k, T-points of pair (k, k+1) ↦ k+1, A-points ↦ k: 0 monochromatic edges.

## Consequences
- The finite three-contact crux is not settled by Theorem R: Lemma X, X″ (canonical choice) and D3′ are false. Corollary
  FS-crux's 'otherwise ⇔ Lemma X' must read 'otherwise ⇔ G(V) 5-colourable' (Theorem FS); Lemma X is no longer a route.
- Any rule built from fixed b-quarters plus one extra colour for moved contact neighbours fails on this set (TRI3 ⊂ TRI2-type).
  A replacement must use more than b-directions: here the 'contact rotation' colouring (N(v) ↦ colour of v⁺ or v⁻ along the
  cross edges) works.
- Suggested NOGO line: "Theorem R / TRI2 at the type-3 crux: FALSE as a general rule — exact 435-point ℚ(√3) crux set
  (3-colourable) on which every labelling, rotation and quarter pair has a cross edge (open3/LEMMA_X_FALSE.md, certified).
  Mechanism: two depth levels per contact pair (crossing edges, det lemma) and decoupled pairs (T-points near the partner
  contact, A-points near the Reuleaux arc)."

## Files
exact_cex.py (certificate), exact_cex.log, cex_points.txt (exact coordinates, a b pairs = a + b√3), xcex.py / xcex2.py
(float constructions), levels.py (level feasibility), tri2_exact.py (interval TRI2 test), crosscheck.py.
