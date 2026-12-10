# The three-contact crux after Lemma X (agent a research track, 2026-12-02)

Supersedes the "Open" part of crux/CRUX_STATE.md for m = 3, r = 1/3. Labels: PROVED (proof here or cited note), CERTIFIED
(exact computation, script), NUMERICAL.

## 1. Dead route
- **Lemma X / Theorem R / TRI2 — FALSE as a general rule (CERTIFIED).** LEMMA_X_FALSE.md: exact 435-point ℚ(√3) crux set,
  every labelling/rotation/quarter pair blocked; reviewer: no gap (review_1.md). Also kills X″ (canonical choice), D3′, TRI3,
  and every rule "4 b-quarters + one extra colour for moved contact neighbours". The set is 3-colourable.
- Corollary FS-crux must read: a constant-width crux body with finitely many singular points splits ⇔ G(V) is 5-colourable
  (Theorem FS); the sufficient conditions S120 (bulge-free), D3E (shallow) stand; "otherwise ⇔ Lemma X" is void.

## 2. Tools (PROVED, short; LEMMA_X_FALSE.md §identities)
- Caps: N(v) ⊂ C_v = {y : |y − v| = 1, |y|² ≤ 1/3} = unit vectors within 30° of −v/|v| from v; |y − y′| ≤ 1 inside a cap,
  edges inside a cap only between antipodal points of the boundary 2-sphere S_v.
- Rhombus identity: |p − q| = |y − p| = |z − q| = 1 ⇒ |y − z|² = 1 − 2⟨y − q, z − p⟩ (for sides s < 1: 2 − s² − 2⟨·,·⟩).
- Normalised coordinates (θ⁺, g) ∈ [0°, 30°) × Π of C_v ∖ {v⁺} (bijective); cross rule cos(60° − θ⁺_y − θ⁻_z) + ⟨g_y, h_z⟩ ≥ 0
  (= 0 ⇔ edge); G⁺G⁻ = 2cos(60° + θ⁺ + θ⁻), G⁺ sin θ⁻ = G⁻ sin θ⁺.
- Determinant lemma in these coordinates: a crossing pair of cross edges needs (θ⁺₁ − θ⁺₂)(θ⁻₁ − θ⁻₂) > 0 (strict
  log-concavity of cos). **Corollary (PROVED):** if for some ordered contact pair (v, v⁺) the v-endpoints of all cross edges
  to N(v⁺) share one value of θ⁺ (e.g. all spherical), or the v⁺-endpoints share one θ⁻, then for every rotation and every
  quarter boundary s at least one of the two choices (v ↦ [s, s+90°), v⁺ ↦ [s+90°, s+180°)) ('lag') and (v ↦ [s−90°, s),
  v⁺ ↦ [s+180°, s+270°)) ('lead') has no cross edge, so TRI2 applies (generalises S120's bulge-free case). Proof: a lag and a
  lead edge at the same s have det[g₁ g₂]·det[h₁ h₂] < 0 and ⟨g₁, h₂⟩, ⟨g₂, h₁⟩ < 0, hence c₁₂c₂₁ > c₁₁c₂₂, impossible when
  θ⁺₁ = θ⁺₂ (then c₁₂ = c₂₂, c₂₁ = c₁₁). (Other pairings, e.g. (v ↦ A, v⁺ ↦ B) vs (v ↦ B, v⁺ ↦ A) for adjacent quarters A, B,
  can both be blocked by spherical edges: reviewer 2's 4-point example.)

## 3. Fractional colouring (PROVED) — counting cannot give a crux counterexample
Every finite crux set has χ_f(G) ≤ 5: weights 2 on random b-quarters Q (rotation uniform), 1 on {v} ∪ (Q ∖ N(v)) for each
contact v (all independent by Lemma Q; non-contacts with b = 0 join every plain set). Coverage: contacts 1, N(v)-points
2·¼ + 1·¼ + 1·¼ = 1, other points 5/4. (cex4's B4 covered r ≤ 0.32978; this is r = 1/3.) The bound is tight on N(v): any
finite crux counterexample needs an integrality gap; diameter graphs in ℝ⁴ also have box complexes of index ≤ 3 (R001), so
it must be non-topological as well. Compact sets: fractional bounds are blind (Borsuk graphs have χ_f → 2).

## 4. Compact bridge — the exact remaining obligation
- **Compactness principle (PROVED; standard argument).** Let 𝒦 = compact admissible crux sets (closed under Hausdorff
  limits, compact by Blaschke). t(X) := min max-diameter of a 5-partition; t(X′) ≤ t(X) + 2d_H(X, X′) (enlarge the closed
  parts), so t is upper semicontinuous and attains its maximum T* on 𝒦. Tychonoff on {1..5}^X: X splits into parts of
  diameter ≤ t iff every finite F ⊂ X has a 5-colouring with no monochromatic pair at distance > t. Hence
  **compact crux ⇔ ∃ T* < 1: every finite admissible crux set has a 5-colouring with no monochromatic pair at distance > T*.**
  The exact finite statement (diameter-graph 5-colourability, the former Lemma X target) is necessary, not sufficient.
  Evidence for T* ≈ 0.92–0.97: cex4 dcegar STALLs (NUMERICAL); the Lemma X counterexample is 5-colourable at t = 0.9
  (far_col.py: t = 1, 0.999, 0.99, 0.97, 0.95, 0.92, 0.9 all 5-colourable).
- **Whole Open3 regime (same proof).** The family of compact K ⊂ ℝ⁴ with diam K ≤ 1 whose smallest ball B̄(c, R) has
  R² ∈ [3/10, 1/3] and a 3-contact representation is closed under Hausdorff limits (centre and radius are continuous; contacts
  cannot degenerate: two contacts with c in their hull would give diam ≥ 2R > 1) and compact after translating c to 0. Finite
  subsets may be enlarged by the three contacts without changing the ball. Hence, Lean-friendly:
  Open3 ⇔ ∃ T < 1, ∀ F : Finset E, (diam F ≤ 1 ∧ IsMinBall F c R ∧ 3/10 ≤ R² ≤ 1/3 ∧ ContactRep F c R 3) →
  ∃ col : E → Fin 5, ∀ x ∈ F, ∀ y ∈ F, col x = col y → dist x y ≤ T.
  (Same for Open4, Open5 and Borsuk4 itself: the standard d₄(5) < 1 form.) So any proof of the crux yields a uniform margin;
  exact finite colourings (Lemma X's target) can never suffice on their own.

- **Fitting form of Proposition N (PROVED).** A constant-width K splits ⇔ there are open O_1..O_5 ⊂ S³ with O_i ∩ (−O_i) = ∅
  such that every normal cone N(y) lies inside one O_i. (⇐: U_i = {y : N(y) ⊂ O_i} is open by upper semicontinuity of
  y ↦ N(y) (closed graph, compact range); shrink {U_i} to a closed cover {F_i}; C_i = x⁻¹(F_i) are closed, saturated,
  antipodal-free; Proposition N. ⇒: η-neighbourhoods of x⁻¹(P̄_i).) Normal cones have angular diameter ≤ 60° and, by
  spherical Jung on S³ (cos²ρ ≥ ½ + 1/(2k), k ≤ 4 contact points; equality iff 4 directions pairwise at 60°), circumradius
  ≤ arccos √(5/8) = 37.76°; a cell attains it iff its point is a vertex of a unit regular 4-simplex in K, so the maximum over
  cells (attained: y ↦ circumradius is upper semicontinuous) is < 37.76° iff K contains no unit regular simplex. The regular-simplex cells T_i have
  diameter arccos(−2/3) = 131.81°, so their 24.09°-neighbourhoods are antipodal-free and the fixed cover fits every cell of
  circumradius < 24.09° wherever it sits ("blunt" bodies split; larger cells fit only if well placed); the crux contact cells have circumradius exactly 30° (they contain a 60° arc and lie in 30°-caps
  around p̂, q̂, r̂), beyond this location-independent guarantee. Whether one fixed open antipodal-free 5-family fits every cell of
  every crux body (a normal-space Lemma B, not subject to the position-space band barrier) is open.

## 5. Open (ranked)
1. Compact crux = the uniform-margin finite statement above (equivalently: K-adapted fitting covers for every crux body).
2. Finite crux 5-colourability (necessary for 1; needed by FS-crux): no rule known. The "5 free quarters" scheme (each class =
   points with b in its own 90° arc, N(v) kept off v's class) fails whenever all three shadows are dense: four 90° arcs
   covering S¹ must tile, which forces three distinct quarters out of two.
3. Non-equilateral triangles, r ∈ [0.3, 1/3): the rhombus identity holds with offset (1 − s²)/2; nothing else transfers.

## Suggested lines
- NOGO: "Theorem R / TRI2 (Lemma X, X″, D3′) at the type-3 crux: FALSE — exact 435-point ℚ(√3) crux set blocks every labelling,
  rotation and quarter pair (3-colourable); open3/LEMMA_X_FALSE.md, certified, reviewed."
- TREE (P6/P2): "Type-3 crux: finite route via Theorem R dead (open3); χ_f ≤ 5 (counting dead at r = 1/3); compact crux ⇔
  uniform-margin finite colouring (compactness principle); fitting form of Proposition N; crux contact cells (circumradius 30°)
  exceed the regular-simplex fitting radius 24.09°."
