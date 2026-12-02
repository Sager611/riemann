# crux3 — lemmas for Mid4 (rigorous write-up)

Setting: E = ℝ⁴. K compact, diam K = 1, K ⊂ B̄(c, R), r = R². A *unit pair* (diametral pair) is (x, y) ∈ K² with |x − y| = 1;
v = x − y, m = (x + y)/2. Simplex fan with apex a and rotation Q: u_1..u_5 unit, ⟨u_i, u_j⟩ = −1/4 (i ≠ j),
C_i = {z : ⟨z − a, Qu_i⟩ ≥ ⟨z − a, Qu_j⟩ ∀ j} (closed cones, union = E). "Splits" = 5 sets of diameter < 1 covering K.

## L0. Compactness principle (standard)
If K ⊂ ⋃ A_i with A_i closed and no A_i ∩ K contains a unit pair, then each A_i ∩ K is compact with diameter attained,
hence < 1: K splits. (Used in every result below.)

## L1. Lemma DP (diametral pairs are Lipschitz in their direction) — proved (reviewer: NO GAPS)
For unit pairs (x, y), (x', y') of a set of diameter ≤ 1 with v = x − y, v' = x' − y', midpoints m, m':
(a) |d − (v' − v)/2| ≤ |v' − v|/2 for d = x' − x; hence |x' − x| ≤ |v' − v|, |y' − y| ≤ |v' − v|, |m' − m| ≤ |v' − v|/2;
(b) |m' − m|² ≤ (1 − |⟨v, v'⟩|)/2.
Proof. |x' − y| ≤ 1 = |v| gives |d + v|² ≤ |v|², i.e. |d|² + 2⟨d, v⟩ ≤ 0; |x − y'| ≤ 1 = |v'| gives |d|² − 2⟨d, v'⟩ ≤ 0.
Adding: |d|² ≤ ⟨d, v' − v⟩, which is (a) for d; m' − m = d − (v' − v)/2 and y' − y = d − (v' − v) give the rest of (a).
(b): apply (a) to (x, y) and to (y', x') (direction −v', same midpoint m'): |m' − m|² ≤ min(|v − v'|², |v + v'|²)/4. ∎
Consequence: each direction carries at most one unit pair; the unit pairs are the graph of a 1/2-Lipschitz midpoint map
over a closed set V(K) ⊂ S³, even under v ↦ −v.

## L2. Cone inequality with equality cases — proved (reviewers ×2: NO GAPS; F = (|α+β|² − (A+B)²/4) + ⟨α,β⟩ + (A−B)²/20)
For x, y ∈ C_i (apex a): |x − y|² ≤ (5/3)(|x − a|² + |y − a|²), equivalently |x − y|² ≤ 5|x + y − 2a|²
(identity: 5|s|² − |d|² = 6[(5/3)(|x'|² + |y'|²) − |d|²] for x' = x − a, y' = y − a, s = x' + y', d = x' − y').
Equality iff x − a = t·Qd_jk and y − a = t·Qd_lm for some t ≥ 0 and some pairing {j,k}|{l,m} of the four indices ≠ i,
where d_jk := −(u_j + u_k)/|u_j + u_k| (|u_j + u_k|² = 3/2).
Proof. a = 0, Q = I, i = 1. Coordinates α_j = ⟨x, u_1 − u_j⟩ ≥ 0, β_j = ⟨y, u_1 − u_j⟩ ≥ 0 (j = 2..5), A = Σα, B = Σβ.
With a_j = ⟨x, u_j⟩, b_j = ⟨y, u_j⟩: Σ_j a_j = 0, a_1 = A/5, a_j = a_1 − α_j, and by the frame identity
Σ_j u_j u_jᵀ = (5/4) I: ⟨x, y⟩ = (4/5)Σ_j a_j b_j = (4/5)(⟨α, β⟩ − AB/5), |x|² = (4/5)(|α|² − A²/5), |y|² = (4/5)(|β|² − B²/5).
Hence (5/3)(|x|² + |y|²) − |x − y|² = 2[⟨x,y⟩ + (|x|²+|y|²)/3] = (8/15)·F(α, β) with
F = |α|² + |β|² + 3⟨α,β⟩ − (A² + B² + 3AB)/5 = |α + β|² − (A + B)²/5 + ⟨α, β⟩ − AB/5.
Cauchy–Schwarz on 4 coordinates: |α + β|² ≥ (A + B)²/4; ⟨α, β⟩ ≥ 0; AB ≤ (A + B)²/4. Hence
F ≥ (A+B)²/4 − (A+B)²/5 − (A+B)²/20 = 0. Equality iff α + β is a constant vector, ⟨α, β⟩ = 0 and A = B, i.e.
α = s(1,1,0,0), β = s(0,0,1,1) up to a permutation of j = 2..5; then (a_j) ∝ (2,−3,−3,2,2) = coordinates of a positive
multiple of d_23, and (b_j) of d_45, with |x| = |y|. ∎  (Check script: lemmas_check.py.)

## L3. Lemma A (apex lemma) — proved (reviewer: NO GAPS)
If (x, y) is a unit pair in one closed cone of a simplex fan with apex a (any rotation), then |m − a|² ≥ 1/20.
Proof: 1 = |x − y|² ≤ 5|x + y − 2a|² = 20|m − a|² (L2). ∎
**Corollary A.** If all unit-pair midpoints of K lie in the open ball B°(a, 1/√20), the five closed cones at apex a
(any rotation) split K (L0).
**Corollary A0 (low regime).** x, y ∈ B̄(c, R) gives |m − c|² ≤ (|x−c|² + |y−c|²)/2 − 1/4 ≤ r − 1/4; so r < 3/10 ⇒ split.
Remark. The midpoint radius μ(K) (circumradius of the midpoint set) satisfies μ(K)² ≤ r − 1/4; at the type-3 crux
(r = 1/3, unit contact triangle) the three edge midpoints have |·| = R/2 = √(r − 1/4) and circumradius R/2 > 1/√20,
so Corollary A never applies there.

## L4. Theorem T (r = 3/10 exactly) — proved (reviewer ≈04:15 UTC: NO GAPS)
Every compact K ⊂ E with diam K = 1 and K ⊂ B̄(c, √(3/10)) splits into 5 parts. (Covers Mid4 at R² = 3/10.)
Proof. c = 0, R = √(3/10). Fix Q. A unit pair (x, y) in a closed cone C_i(Q) (apex 0) satisfies
1 ≤ (5/3)(|x|² + |y|²) ≤ (5/3)(2r) = 1, so equality holds in L2 and in |x|², |y|² ≤ r: x = R·Qd_jk, y = R·Qd_lm
(t = R since |d| = 1) for a Petersen edge e = {jk, lm} (disjoint pairs; 15 edges, oriented 30).
Let P = {(x/R, y/R) : (x, y) unit pair of K, |x| = |y| = R} ⊂ V := {(p, q) ∈ S³ × S³ : ⟨p, q⟩ = −2/3}
(|x − y|² = 2r − 2r⟨p,q⟩ = 1 ⟺ ⟨p,q⟩ = −2/3). V is a smooth compact 5-manifold. By L1, (x, y) ↦ v = x − y is injective
on unit pairs with x = m(v) + v/2, y = m(v) − v/2 and m 1/2-Lipschitz on V(K) ⊂ S³; so P is the image of a subset of
S³ under a Lipschitz map, and H⁵(P) = 0 (Hausdorff dimension ≤ 3 < 5).
For an oriented edge e = (d, d'), Φ_e : SO(4) → V, Q ↦ (Qd, Qd') is a smooth surjective submersion (SO(4) acts
transitively on V since ⟨d, d'⟩ = −2/3; the stabiliser of (d, d') is SO(2), the rotations of span(d, d')^⊥).
Preimages of H⁵-null sets under a submersion between manifolds are Haar-null (local product coordinates + Fubini).
So B = ⋃_e Φ_e⁻¹(P) is Haar-null and some Q ∉ B exists. For this Q no closed cone contains a unit pair; L0. ∎
(The same argument shows: for every compact K with r = 3/10, Haar-almost every rotation works.)

## L5. Theorem E is finite-only — proved
(a) A set K of diameter 1 is *complete* if K = ⋂_{x∈K} B̄(x, 1). Every compact K of diameter 1 lies in a complete K′
of diameter 1 (classical completion). For complete K′ every point within distance 1 of all of K′ lies in K′, so
S(c, R) ∩ ⋂_{x∈K′} B̄(x, 1) = K′ ∩ S(c, R) and there is no virtual point q ∉ K′: Theorem E (cex4, needs q ∉ X) never
applies to complete bodies.
(b) Complete bodies with every r ∈ [1/4, 2/5] exist: K_t = (1 − t)B̄(0, 1/2) + t·Δ′ (Δ′ a completion of the regular unit
simplex, r = 2/5) has constant width 1 for all t and continuous circumradius (IVT).
(c) Unit-graph colourings of finite subsets do not give a split of the compact set: for S²(1/2) ⊂ ℝ³ (diameter 1) the graph of
pairs at distance exactly 1 of every finite subset is a matching (2-colourable), yet S² needs 4 parts of diameter < 1
(Lusternik–Schnirelmann). (Whether finite Borsuk in ℝ⁴ implies bounded Borsuk in ℝ⁴ is a separate, open-looking question.)
Hence: Theorem E as stated (finite X, virtual q ∉ X) cannot discharge Mid4, because Mid4 reduces to complete K (if a
completion splits, K splits) and complete bodies have no virtual points; it constrains finite counterexamples, and can
apply to non-complete infinite K (reviewer: a segment has virtual points), but never to the worst case.
Review (fresh reviewer, 2026-12-02 ≈04:15 UTC): (a), (b) correct; first version of (c) wrongly used the diameter graph of the
finite subset (regular tetrahedron in S² has K₄); fixed to the unit-pair graph as above.

## L6. Normal-cone criterion N24 — proved
For a body K of constant width 1 and P ∈ ∂K let N(P) ⊂ S³ be its set of unit outer normals. Then
(a) N(P) = {P − y : y ∈ K, |P − y| = 1} (support point in direction v is P iff P − v ∈ K, constant width), so
diam N(P) ≤ 60° (partners are pairwise ≤ 1 apart);
(b) if every N(P) has angular diameter < δ₄ := (180° − arccos(−2/3))/2 ≈ 24.0948°, then K splits into 5 parts.
Proof of (b). F_1..F_5: closed Voronoi cells of the simplex directions on S³ (angular diameter arccos(−2/3) ≈ 131.81°).
A_i := {P ∈ ∂K : N(P) ∩ F_i ≠ ∅} is closed (the normal map is upper semicontinuous) and the A_i cover ∂K. If P, P′ ∈ A_i
were a unit pair, v := P − P′ ∈ N(P), −v ∈ N(P′), and f ∈ N(P) ∩ F_i, f′ ∈ N(P′) ∩ F_i would satisfy
∠(f, f′) ≥ 180° − ∠(f, v) − ∠(f′, −v) > 180° − 2δ₄ = arccos(−2/3) ≥ diam F_i: contradiction. Unit pairs of a constant
width body lie on ∂K, so the cones from an interior point o over A_i, P_i := {o + t(P − o) : P ∈ A_i, t ∈ [0,1]}, are
compact, cover K and contain no unit pair; L0. ∎
(Smooth bodies, all diam N(P) = 0, are Hadwiger's case. Numerically 1/(4cos²δ₄) = 3/10: the same threshold as Lemma A at a = c.)
Review (fresh reviewer, ≈04:15 UTC): L6 NO GAPS (parenthetical corrected as above).


## L8. Normal cones lie in a radial cap — proved
If (P, y) is a unit pair of K ⊂ B̄(c, R) and ρ = |P − c| > 0, then v = P − y satisfies ⟨v, (P − c)/ρ⟩ ≥ (ρ² + 1 − r)/(2ρ).
Proof: r ≥ |y − c|² = |P − c − v|² = ρ² − 2⟨P − c, v⟩ + 1. ∎
For complete K (constant width 1, L6(a): N(P) = {P − y : y partner}) this gives N(P) ⊆ cap((P−c)/ρ, α(ρ)) with
cos α(ρ) = (ρ² + 1 − r)/(2ρ); α is increasing on [1 − R, R] (derivative sign ρ² − 1 + r < 0), α(1 − R) = 0 (inner contacts are
smooth), α(R) = α_R := arccos(1/(2R)): 24.09° (r = 3/10), 30° (1/3), 35.26° (3/8). So diam N(P) ≤ min(60°, 2α(ρ)): big
normal cones occur only near the circumsphere, and a unit pair with two big cones is a far pair (|m − c|² near r − 1/4).
Note 2α_R = 48.19° = 180° − arccos(−2/3) exactly at r = 3/10 (same threshold as Lemma A and N24).

## L9. Normal-cone reformulation of Borsuk for complete bodies — proved
For K of constant width 1 in ℝ⁴ (x(v) = unique support point in direction v; x(v) − x(−v) = v):
K splits into 5 parts of diameter < 1 ⟺ S³ is covered by 5 closed sets G_i, each a union of normal cones (saturated:
v ∈ G_i, x(v′) = x(v) ⇒ v′ ∈ G_i), with G_i ∩ (−G_i) = ∅.
(⇐) A_i := {P ∈ ∂K : N(P) ⊆ G_i} = {P : N(P) ∩ G_i ≠ ∅} is closed (upper semicontinuity of N) and the A_i cover ∂K; a unit
pair P, P′ ∈ A_i gives v ∈ N(P) ⊆ G_i and −v ∈ N(P′) ⊆ G_i. Cones from an interior point as in L6.
(⇒) For closed C_i (diam < 1) covering K put G_i := {v : x(v) ∈ C_i}: closed (x continuous, K strictly convex), saturated,
covering; v, −v ∈ G_i would make x(v), x(−v) = x(v) − v a unit pair in C_i. ∎
Reading: smooth parts of ∂K impose nothing (classes are points; v and −v lie in different simplex cells); all difficulty
sits in the normal cones of vertices and ridges, which by L8 live near the circumsphere. Lemma A (radial labels), N24
(normal labels) and the "pushed position" labels P + λN(P) (= ∂(K + λB)) are three ways of choosing the G_i.

## L7. Numerical calibration of fan rules (fanblock.py) — numerical
Greedy adversary (SLSQP, analytic Jacobians), type-3 contacts at 0°/120°/240°, K ⊂ B(0,R) ∩ ⋂B(p_k,1), designated pairs
inside one cone of each fan, all other pairs ≤ 1; "min pair" s ≥ 1 ⇒ by rescaling a diameter-1 set at r/s² blocking all.
| r | fans | apex | blocked | min pair | ⇒ blocking at r ≈ |
|---|---|---|---|---|---|
| 0.31 | 8 random | 0 | 8 | 1.0062 | 0.306 |
| 0.31 | 30 random | 0 | 14 | ≥ 1 | ≤ 0.31 |
| 0.31 | 30 random | ≤ 0.04 | ≥ 23 | 1.0011 | 0.3093 |
| 0.31 | 30 random | ≤ 0.08 | ≥ 24 | 1.0062 | 0.3062 |
| 1/3 | 8 random | 0 | 8 | 1.0304 | 0.314 |
Reading: simplex fans (central or random apex) are blocked in numbers just above 3/10; random apex shifts make fans
easier to block. Together with the √ε tolerance (notes.md §4), rotation/apex freedom gives only a tiny rigorous
extension above 3/10 (R009 confirmed). Fans are not a route through the band.
