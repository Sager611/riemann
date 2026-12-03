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
Elementary proof (no measure theory; Lean target lean/EndpointT.lean). Let T be the set of 5-tuples w ∈ E⁵ with the regular
simplex Gram matrix (closed in E⁵, complete, hence a Baire space). For a Petersen edge e = ({a,b},{c,d}) (disjoint 2-subsets
of {0..4}) put B_e := {w ∈ T : c − (w_a + w_b)/√5 ∈ K and c − (w_c + w_d)/√5 ∈ K} (closed). By L2 (equality, t = R, so
x − c = R·d_ab = −(w_a + w_b)/√5) every fan w with a unit pair in one closed cone lies in some B_e. If every w were bad,
T = ⋃_e B_e (15 closed sets) and by Baire some B_e contains a relatively open U ∋ w⁰. Let p = w⁰_a + w⁰_b, q = w⁰_c + w⁰_d
(|p|² = |q|² = 3/2, ⟨p,q⟩ = −1) and ρ_t := refl_{q + tp} ∘ refl_q (refl_n v = v − 2⟨v,n⟩n/|n|²): a linear isometry,
ρ_0 = id, continuous in t. Then ρ_t∘w⁰ ∈ U for small |t|, and ⟨p, ρ_t q⟩ = (−3/2 + 9t/2 − 3t²/2)/(3/2 − 2t + 3t²/2) < −1
for t < 0, so the two points c − p/√5 (from w⁰ ∈ B_e) and c − ρ_t(q)/√5 (from ρ_t∘w⁰ ∈ B_e) of K are at distance
|p − ρ_t q|/√5 > √(3 + 2)/√5 = 1: contradiction. Hence some fan has no unit pair in a closed cone. ∎
(Also covers r < 3/10, where no cone contains a unit pair at all.)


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
cos α(ρ) = (ρ² + 1 − r)/(2ρ); for 1/2 ≤ R ≤ 1/√2 (our range) α is increasing on [1 − R, R] (derivative sign ρ² − 1 + r < 0;
reviewer: monotonicity needs this radius restriction), α(1 − R) = 0 (inner contacts are smooth), α(R) = α_R := arccos(1/(2R)): 24.09° (r = 3/10), 30° (1/3), 35.26° (3/8). So diam N(P) ≤ min(60°, 2α(ρ)) and circumradius ρ(P) ≤ α(ρ): normal cones of circumradius ≥ β only occur at
|P − c| ≥ α⁻¹(β), and |m − c|² = (|P − c|² + |P′ − c|²)/2 − 1/4 for a unit pair. (Reviewer 04:40: L8 NO GAPS after adding
the radius restriction; "big" must be quantified as above.)
Note 2α_R = 48.19° = 180° − arccos(−2/3) exactly at r = 3/10 (same threshold as Lemma A and N24).

## L9. Normal-cone reformulation of Borsuk for complete bodies — proved (reviewer 04:40: NO GAPS)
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

## L10. Theorem L (circumcentre labels) — proved (this agent; review pending)
Let K ⊂ ℝ⁴ have constant width 1. For P ∈ ∂K let ρ(P) be the angular circumradius of its normal cone N(P) (diam N(P) ≤ 60°, L6(a), so
ρ(P) ≤ arccos√(5/8) ≈ 37.76°, attained at the vertices of a completed regular simplex) and c_P its (unique) circumcentre. If every diametral pair (P, P′) satisfies
  ρ(P) + ρ(P′) < Θ := 180° − arccos(−2/3) ≈ 48.19°,
then K splits into 5 parts of diameter < 1 — using the cells of ANY rotation of the simplex fan.
Labels. For 0 < s < 1 − R put L_s := ⋂_{x∈K} B̄(x, 1 − s) (= inner parallel body {z : B̄(z, s) ⊆ K}, convex, nonempty).
For Q ∈ ∂K let p_s(Q) be the nearest point of L_s, t_s(Q) := |Q − p_s(Q)| ≥ s (B̄(p, s) ⊆ K for p ∈ L_s and Q ∈ ∂K), and
ℓ_s(Q) := (Q − p_s(Q))/t_s(Q) ∈ S³. ℓ_s is continuous (p_s is 1-Lipschitz). Equivalently (t_s, ℓ_s) minimises t over
{(t, u) : |Q − tu − x| ≤ 1 − s for all x ∈ K}.
Step 1 (exact partners). If Q′ ∈ K, |Q − Q′| = 1, v := Q − Q′, then the constraint at x = Q′ reads
⟨ℓ_s(Q), v⟩ ≥ τ(t_s(Q)), τ(t) := (2s − s² + t²)/(2t), which is decreasing on (0, √(2s − s²)).
Step 2 (cap feasibility). Let c ∈ S³, 0 ≤ β < 90°, cos²β > 2s − s², s small enough that t̄ ≤ 1 − s, t̄ := cos β − √(cos²β − 2s + s²) (so τ(t̄) = cos β,
t̄ < √(2s − s²)). If every x ∈ K with |Q − x| > 1 − s − t̄ has (Q − x)/|Q − x| ∈ cap(c, β), then (t̄, c) is feasible:
for such x, d := |Q − x| ≤ 1 and d² − 2t̄ d⟨c, ŵ⟩ + t̄² ≤ d² − 2t̄ d cos β + t̄² ≤ max(1 − 2t̄cos β + t̄², t̄²) = (1 − s)²
(convex in d, τ(t̄) = cos β, t̄ ≤ 1 − s); for the other x, (d + t̄)² ≤ (1 − s)². Hence t_s(Q) ≤ t̄, τ(t_s(Q)) ≥ cos β, and by
Step 1: ∠(ℓ_s(Q), v) ≤ β for every exact partner direction v of Q. Moreover ℓ_s(Q) ∈ cap(c, β) (reviewer's repair): by KKT, Q − p_s(Q) is a positive combination of p_s(Q) − x over
active x, hence (rearranging) ℓ_s(Q) is a positive combination of the vectors Q − x of active x; if t_s(Q) < t̄ the active x
satisfy |Q − x| ≥ 1 − s − t_s > 1 − s − t̄, so their directions lie in the convex cap; if t_s = t̄, uniqueness of the
projection gives ℓ_s(Q) = c.
Step 3 (localisation). Fix P ∈ ∂K and η > 0 with ρ(P) + η < 90°. There are δ, s₀ > 0 such that for Q ∈ ∂K ∩ B(P, δ) and s < s₀ every x ∈ K with
|Q − x| > 1 − s − t̄(s, ρ(P) + η) has (Q − x)/|Q − x| ∈ cap(c_P, ρ(P) + η). Otherwise take Q_n → P, s_n → 0, x_n with
|Q_n − x_n| → 1 and directions outside the open cap; a limit x is a partner of P whose direction P − x ∈ N(P) ⊆ cap(c_P, ρ(P))
lies outside the open cap of radius ρ(P) + η: impossible. With Step 2: ∠(ℓ_s(Q), v) ≤ ρ(P) + η for all exact partner
directions v of Q.
Step 4 (compactness). ρ is upper semicontinuous (N is), so max over the compact set of diametral pairs of ρ(P) + ρ(P′) is
attained and ≤ Θ − 3η for some η > 0. If for every s some diametral pair (Q_s, Q′_s), v_s = Q_s − Q′_s, had
∠(ℓ_s(Q_s), v_s) + ∠(ℓ_s(Q′_s), −v_s) ≥ Θ, a sequence s_n → 0 with (Q_n, Q′_n) → (P, P′) contradicts Step 3 at P and P′
(sum ≤ ρ(P) + ρ(P′) + 2η < Θ). So for small s every diametral pair has ∠(ℓ_s(Q), ℓ_s(Q′)) ≥ 180° − (dev sum) > arccos(−2/3),
the angular diameter of every closed simplex cell F_i: Q and Q′ never share a cell.
Step 5. G_i := {v ∈ S³ : ℓ_s(x(v)) ∈ F_i} are closed, saturated, cover S³, and G_i ∩ −G_i = ∅; L9 (⇐). ∎
Corollaries. (a) Hadwiger (smooth: ρ ≡ 0); N24 (ρ < 24.09° everywhere). (b) For complete K ⊂ B̄(c, R) with r < 3/10:
ρ(P) ≤ α(|P − c|) ≤ α_R < 24.09° by L8, so K splits (low regime, complete case). (c) In the band: a complete K that does not split has a diametral pair with ρ(P) + ρ(P′) ≥ Θ; both endpoints are
non-smooth points (vertices or ridge points — a geodesic arc of normals also has positive circumradius) with
ρ ≥ Θ − α_R (≥ 12.9° at r = 3/8, 18.2° at 1/3, → 24.09° as r ↓ 3/10), lying in the outer shell α(|P − c|) ≥ Θ − α_R.
Near r = 3/10 these are near-contacts with partners at nearly the maximal angle α_R from the radial direction on
"opposite sides" (e.g. two antipodal points of the partner sphere S(c,R) ∩ S(P,1)): the spherical structure of D13.
Refinement with rotation (sketch; reviewer: state for every diametral pair, ridges included): labels near P lie in
cap(c_P, ρ(P) + η) ∩ cap(v, ρ(P) + η) for partner directions v; if some rotation has no closed cell meeting both lenses
cap(c_P, ρ_P) ∩ cap(v, ρ_P) and cap(c_P′, ρ_P′) ∩ cap(−v, ρ_P′) for every diametral pair (P, P′), v = P − P′, then the same
compactness argument splits K.
Review (fresh reviewer 04:40): Steps 1, 3, 4, 5 and Corollaries (a), (b) NO GAPS; Step 2 parameter restrictions and KKT cap
claim repaired as suggested; ρ ≤ 30° claim was false (fixed: ≤ 37.76°); Corollary (c) reworded (ridges).
Novelty (scout): closest known results are Hadwiger 1945/46 (smooth bodies) and Dekster, "Borsuk's covering for blunt
bodies", Arch. Math. 1988 (doi 10.1007/BF01194159; statement not accessible) and "belt of regular points" (Geom. Dedicata
1993). Theorem L is likely a variant of Dekster's blunt-body theorem: do not claim novelty without his text.

## L11. Lemma Q4 — the simplex-over identity (four contacts; type-m version) — proved (this agent; reviewer 2026-12-02 ≈10:40 UTC: CORRECT WITH MINOR FIXES, applied: ball hypothesis kept in (b)–(d))
Setting: contacts q_1..q_m ∈ S(0, R) (r = R²) with 0 in their convex hull, W := span{q_i} (dim m − 1 for affinely independent
contacts with 0 in the relative interior), Π := W^⊥. Write x = y + π with y ∈ W, π ∈ Π; μ(x) := barycentric coordinates of y
w.r.t. q_1..q_m (Σ μ_i = 1, y = Σ μ_i q_i); δ(x) := r − |x|²; s_ij := 1 − |q_i − q_j|² (s_ii := 1).
(a) Identity. For all x, x′: |x − x′|² = 1 − δ(x) − δ(x′) − Σ_{i,j} μ_i(x) μ_j(x′) s_ij − 2⟨π, π′⟩.
Proof: ⟨q_i, q_j⟩ = r − (1 − s_ij)/2 for all i, j; with Σμ = Σμ′ = 1, ⟨y, y′⟩ = r − ½ + ½ Σ_{ij} μ_iμ′_j s_ij; and
|x − x′|² = |x|² + |x′|² − 2⟨y, y′⟩ − 2⟨π, π′⟩. ∎ (m = 3 at the crux, s = 0: crux's Lemma Q identity.)
(b) Over the contact simplex T = conv{q_i}. If μ(x), μ(x′) ≥ 0, x, x′ ∈ B̄(0, R) and ⟨π, π′⟩ ≥ 0 then
|x − x′|² ≤ Σ_{i≠j} μ_iμ′_j |q_i − q_j|² ≤ max_{i<j} |q_i − q_j|²  (expand s_ij = 1 − |q_i − q_j|²; Σ_{i≠j} μ_iμ′_j ≤ 1).
So diametral pairs over T have ⟨π, π′⟩ ≤ 0 (m = 4: z z′ ≤ 0 — they straddle the contact hyperplane), and, for m = 4,
K ∩ (T × [0, ∞)) and K ∩ (T × (−∞, 0]) have diameter ≤ max edge of the contact tetrahedron for every K ⊂ B̄(0, R).
(c) Equality in (b) at distance 1 (m = 4, edges ≤ 1): needs δ = δ′ = 0, z z′ = 0 and μ_iμ′_j s_ij = 0 for all i, j; a point of
S(0, R) ∩ H over T is a vertex, so one of the two points is a contact and the other a sphere point over its unit-edge star.
(d) Regular contacts at r = 1/3 (s_ij = 1/9, i ≠ j): Σ μ_iμ′_j s_ij = 1/9 + (8/9)⟨μ, μ′⟩, so |x − x′|² ≤ 8/9 whenever x, x′ ∈ B̄(0, R),
⟨μ, μ′⟩ ≥ 0 and z z′ ≥ 0 (the ball is needed: x = e₄, x′ = 0 give 1) — in particular on each of the 22 sign classes of (μ, z) (prism halves, 8 face-bulge halves μ_i < 0, 12 edge-bulge
halves μ_i, μ_j < 0; at most two coordinates are negative there). numerical (pieces4.py): every sign class has diameter exactly
√(8/9); their conflict graph is dense (the six upper edge-bulge halves are pairwise > 1 apart somewhere: K6), so the bulges must
be cut finer than sign classes.
Reading: for every contact type the obstruction lives in the bulges beyond the faces of the contact simplex (m = 3: crux's
quarters + Reuleaux bulges; m = 4: two prism halves + 4 face bulges + 6 edge bulges, the lens vertices sitting in the edge bulges;
m = 5: Π = 0, only facet bulges). numerical: fixing the two prism halves as two classes costs ≈ 1 % of β₅ at r = 1/3
(template CEGAR [0.99, 1.0] vs [0.98, 0.99]) and nothing at r = 0.32 ([0.97, 0.98] vs [0.96, 0.98]).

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

## L12 Contact-weight lemma above 1/3 (PROVED; elementary; reviewer ≈22:05 UTC: CORRECT WITH MINOR FIXES, applied; m = 4 case
## Lean-checked: lean/ContactWeight.lean, contact_weight_lb and contact_weight_pos, any real inner product space; rc 0, 31 s;
## axioms propext, Classical.choice, Quot.sound)
Let q_1..q_m ∈ S(0,R) ⊂ ℝ⁴ (R > 0, so λ_k = 1 is impossible: it would force q_k = 0) with |q_i − q_j| ≤ 1 and 0 = Σ λ_k q_k, λ_k ≥ 0, Σ λ_k = 1. Fix k and put μ_j = λ_j/(1 − λ_k) (j ≠ k).
Since ⟨q_i,q_j⟩ = R² − |q_i − q_j|²/2 ≥ R² − 1/2 and μ_iμ_j ≥ 0,
  |Σ_{j≠k} μ_j q_j|² ≥ R²(Σμ_j)² − e₂(μ) = R² − e₂(μ) ≥ R² − (m−2)/(2(m−1)),
because e₂ of m − 1 non-negative numbers with sum 1 is at most C(m−1,2)/(m−1)² = (m−2)/(2(m−1)). As Σ_{j≠k} λ_j q_j = −λ_k q_k,
  λ_k² R² = (1 − λ_k)² |Σ μ_j q_j|² ≥ (1 − λ_k)² (R² − (m−2)/(2(m−1))).
- m = 4 (Open4, r = R² > 1/3): λ_k ≥ s/(1 + s), s = √(1 − 1/(3r)). Values: 0.123 (r = 0.34), 0.214 (0.36), 0.2275 (0.365),
  0.2369 (0.3689), 1/4 (3/8). Equality needs the opposite face to be a unit equilateral triangle with μ uniform; the short-edge vertex
  nearly attains it: with five unit edges, Σ_j λ_j|q_i − q_j|² = 2r gives weight 2r − 1/2 at the short-edge endpoints and 1 − 2r at
  the others (0.23 vs bound 0.2275 at r = 0.365; 0.2378 vs 0.2369 at 0.3689; our scaled 0.3689 body: 0.2379). At r = 3/8 every weight
  is 1/4 and every k attains the bound, so every face is unit equilateral: the only four-contact configuration is the unit regular
  tetrahedron. A positive bound needs r > 1/3 strictly (at r = 1/3 it gives 0).
- m = 5 (r > 3/8): λ_k ≥ s₅/(1 + s₅), s₅ = √(1 − 3/(8r)) (0.098 at r = 0.3795); no positive bound for r ≤ 3/8 (e.g. a centred regular
  tetrahedron of radius √r plus a fifth sphere point of weight 0 on the orthogonal axis, at distance √(2r) < 1 from the others).
- m = 3: r = Σ_{i<j} λ_iλ_j|q_i − q_j|² ≤ e₂(λ) ≤ 1/3 (the degeneration bound used in §I: three contacts force r ≤ 1/3).
Use: above 1/3 the four contacts are uniformly spread (no weight below s/(1+s)), so the parameter space of Open4 on (1/3, 0.369) is
compact without degenerations.

## L13 Hybrid compactness lemma (PROVED; generic; the proof obligation of the hybrid rule; reviewer ≈03:00 UTC 2026-12-03: CORRECT
## WITH MINOR FIXES, applied: empty REST ⇒ take U = ∅, T₀ = 1/2; m = 0 ⇒ the plain union bound on all of 𝒦; ties only shrink parts)
Setting: 𝒦 a Hausdorff-compact family of compact sets X ⊂ ℝ⁴ with diam X ≤ 1 and smallest ball B̄(0, √r(X)); finitely many "fixed" fans
F_1(X), …, F_m(X) (closed simplex cones with apex 0) depending continuously on X ∈ 𝒦 (unit cone directions continuous in X).
For a fan F and T ≤ 1 let d_F(X) = max{|x − y| : x, y ∈ X in one closed cell of F} and let E_T(X) be the Haar union-bound quantity
(expected number of closed cells of a random central simplex fan holding a pair of X at distance ≥ T).
Claim. If E_1(X) < 1 for every X in REST = {X ∈ 𝒦 : d_{F_i}(X) ≥ 1 for all i}, then there is η > 0 such that every X ∈ 𝒦 is split
into five parts of diameter ≤ 1 − η by F_1(X), …, F_m(X) or by some rotation of the central simplex fan (cells closed, ties arbitrary).
Proof. (1) (X, F) ↦ d_F(X) is upper semicontinuous when X varies in the Hausdorff metric and the cone directions vary continuously: if
X_n → X, F_n → F and x_n, y_n ∈ X_n lie in one closed cell of F_n with |x_n − y_n| ≥ d, a subsequence of the cell index is constant and
x_n → x, y_n → y with x, y ∈ X in the limit closed cell, |x − y| ≥ d. Hence g(X) = min_i d_{F_i(X)}(X) is upper semicontinuous on 𝒦.
(2) E_T is upper semicontinuous on 𝒦 and E_T ↓ E_1 as T ↑ 1 (ub38 Corollary O; open3b ROW.md F3). REST = {g ≥ 1} is closed, hence
compact; for each X ∈ REST pick T_X < 1 with E_{T_X}(X) < 1; the open sets {Y : E_{T_X}(Y) < 1} cover REST; finitely many give
T₀ < 1 and an open U ⊃ REST with E_{T₀} < 1 on U (E_T is non-increasing in T). (3) 𝒦 \ U is compact and g < 1 there; an upper
semicontinuous function attains its maximum on a compact set, so g ≤ 1 − η₁ on 𝒦 \ U for some η₁ > 0. (4) η = min(η₁, 1 − T₀): on
𝒦 \ U some F_i(X) has all same-cell distances ≤ 1 − η₁; on U, E_{T₀}(X) < 1 gives a rotation with no cell holding a pair at distance
≥ T₀, so all same-cell distances are < T₀ ≤ 1 − η. ∎
Use. For Open4 at the top (configurations of r ∈ [r₁, 0.369], no degenerations by L12), F_1, F_2 = the pole fans P₊, P₋ (wherever their
alignment is continuous; otherwise add all limit alignments as further fixed fans): Open4 with a uniform margin follows from E_1 < 1 on
the two-sided REST alone (numerically ≤ 0.60, m4_structure §K) instead of on all sets (≤ 0.79).

## L14 Pointwise splitting by central fans ⇒ uniform margin (PROVED; generic; the route for general configurations; reviewer ≈08:30 UTC
## 2026-12-03: CORRECT WITH MINOR FIXES, applied — G is closed in the compact hyperspace of B̄(0,√r₂) (circumradius 1-Lipschitz, the
## minimising centre unique); non-closed inputs: take closures first; "strictly weaker" replaced by "implied by")
Setting: 𝒦 a Hausdorff-compact family of compact sets X ⊂ ℝ⁴, apex c(X) depending continuously on X (for the Open rows: the circumcentre,
normalised to 0 — the family G([r₁, r₂]) = {X compact : diam X ≤ 1, smallest ball B̄(0, √r), r₁ ≤ r ≤ r₂} is Hausdorff-compact since
circumcentre and circumradius are continuous). For Q ∈ O(4) let d(X, Q) = max{|x − y| : x, y ∈ X in one closed cell c(X) + Q·C_k of the
rotated central regular simplex fan}, and t(X) = inf_Q d(X, Q).
Claim. (i) t is upper semicontinuous on 𝒦. (ii) If t(X) < 1 for every X ∈ 𝒦 (every set is split by SOME rotated fan into parts of
diameter < 1), then there is η > 0 such that every X ∈ 𝒦 is split by some rotated fan into five parts of diameter ≤ 1 − η.
Proof. (i) d is jointly upper semicontinuous on 𝒦 × O(4): if (X_n, Q_n) → (X, Q) and x_n, y_n lie in one closed cell k_n of the fan of
(X_n, Q_n) with |x_n − y_n| ≥ s, pass to a subsequence with k_n = k constant and x_n → x, y_n → y (x, y ∈ X by Hausdorff convergence);
the cell inequalities ⟨x_n − c(X_n), Q_n v_k⟩ ≥ ⟨x_n − c(X_n), Q_n v_j⟩ pass to the limit, so x, y lie in one closed cell of (X, Q) and
|x − y| ≥ s. Hence each X ↦ d(X, Q) is u.s.c., and t = inf_Q d(·, Q) is u.s.c.: {t < a} = ∪_Q {d(·, Q) < a} is open.
(ii) An u.s.c. function on a compact set attains its maximum t* = max_𝒦 t < 1. Put η = (1 − t*)/2. For X ∈ 𝒦, t(X) ≤ t* < 1 − η, so
some Q has d(X, Q) < 1 − η; colour each point by one closed cell containing it: every part has diameter ≤ d(X, Q). ∎
Use (route for GENERAL four-contact configurations, contact-free). With 𝒦 = G([0.301, 0.365]) — it contains every Open3/Open4/Open5
set with r in that range after translation, and all their Hausdorff limits (degenerations included) — the pointwise statement
PCF: "every compact X ∈ G([0.301, 0.365]) is split by some rotated central fan at its circumcentre into parts of diameter < 1"
gives one uniform margin η > 0 there, hence Open4Fin on [0.301, 0.365) with that η (lean/FiniteMargin.lean ⇒ Open4 there). Together
with ub's M1-T (r ≤ 0.301) and t4dep's T4Rule (r ≥ 0.365) this would close Open4. PCF is implied by the union bound UB(1)
(E₁(X) < 1 ⇒ P_good(X) ≥ 1 − E₁ > 0 ⇒ t(X) < 1, the closed-cell maximum being attained) and needs no measure estimate: one good
rotation per set suffices.

Remark L14′ (PROVED; any rule): τ(X) = inf over partitions of X into five parts of the largest part diameter is 2-Lipschitz in the
Hausdorff metric (colour each x′ ∈ X′ like a point of X within ε: parts grow by ≤ 2ε). Hence on any Hausdorff-compact family (e.g.
G([0.301, 0.365])), "every set splits into five parts of diameter < 1" (by ANY set-dependent rule) already gives one uniform margin
η = 1 − max τ > 0. L14 adds only that, for fans, the margin is realised by a fan.
