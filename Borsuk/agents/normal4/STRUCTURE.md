# Structure of big normal cones (agent a research track)

Labels: PROVED (proof here), NUMERICAL. Setting: K ⊂ ℝ⁴ of constant width 1, N(y) ⊂ S³ the normal cone (cell) of y ∈ ∂K,
ρ(y) its angular circumradius, partners of y: y − N(y) (FS_note.md K1–K4). Circumball B̄(0, R), r = R².

## Lemma AC (aligned corners) — PROVED
Let K have diameter ≤ 1 (constant width not needed), P, P′ ∈ K with |P − P′| = 1, v := P − P′, and A = P − u, A′ = P′ − u′ ∈ K
with |u| = |u′| = 1 (partners of P and P′). Write u = cos a·v + sin a·e, u′ = −cos b·v + sin b·e′ (e, e′ ⊥ v unit,
a, b ∈ [0°, 180°]). Then
  sin a sin b ⟨e, e′⟩ ≥ (1 − cos a)(1 − cos b),   i.e.  ⟨e, e′⟩ ≥ tan(a/2)·tan(b/2)  when 0 < a, b < 180°.
Proof. |A − A′|² = |v − u + u′|² = 3 − 2⟨v, u⟩ + 2⟨v, u′⟩ − 2⟨u, u′⟩ ≤ 1, i.e. ⟨v, u⟩ − ⟨v, u′⟩ + ⟨u, u′⟩ ≥ 1, i.e.
cos a + cos b − cos a cos b + sin a sin b⟨e, e′⟩ ≥ 1. ∎
For constant-width K this holds for all u ∈ N(P), u′ ∈ N(P′) (A, A′ ∈ K by K3). Consequences:
- (AC1) If N(P) ∋ v and N(P) extends from v in two opposite tangent directions (contains exp_v(t e) and exp_v(−t e), t > 0),
  then N(P′) = {−v}: P′ is smooth. So in a diametral pair of singular points both cells have v (resp. −v) as a "pointed corner".
- (AC2) Tangent cones: for e ∈ T_vN(P), e′ ∈ T_{−v}N(P′) (unit tangent directions at v, −v in v^⊥): ⟨e, e′⟩ ≥ 0, and for
  far points the quantitative bound above. So the two cells of a big–big diametral pair "point the same way": N(P) leaves v
  in direction e, −N(P′) leaves v in direction −e′ with ⟨e, e′⟩ ≥ tan(a/2)tan(b/2).
- Example: the crux contacts p, q (v = p − q): N(p) ⊇ arc [p − q, p − r], N(q) ⊇ arc [q − p, q − r]; both arcs leave the
  diametral direction in the same tangent direction e (⟨e, e′⟩ = 1).

## Proposition C (diametral singular pairs meet at corners) — PROVED
Let (P, P′) be diametral, v = P − P′, and suppose N(P′) ≠ {−v}. Then v is not a relative-interior point of any geodesic arc
contained in N(P); in particular v is an extreme point of N(P). (Symmetrically for −v and N(P′).)
Proof. If N(P) contained u_± = cos a·v ± sin a·e (a > 0), Lemma AC for any u′ = −cos b·v + sin b·e′ ∈ N(P′) with b > 0 would give
⟨e, e′⟩ > 0 and ⟨−e, e′⟩ > 0. So N(P′) has no point other than −v (b = 0), i.e. N(P′) = {−v}. ∎
Dimension count (generic, informal): points with k-dimensional cells form strata of dimension ≤ 3 − k; a diametral pair of singular
points uses an extreme point of each cell, so singular–singular diametral pairs come in families of dimension ≤ 1 for cells of
dimension ≥ 1 with finitely many extreme "corners" per cell — far fewer than the 3-parameter family of all diametral pairs.

## Lemma U (uniform upper semicontinuity near contacts) — PROVED
Admissible bodies (setting of FIXED_FAMILY.md). For every θ > 0 there is δ > 0 such that for every admissible K and every
y ∈ ∂K with |y − p_k| < δ: N_K(y) ⊂ cap(p̂_k, α_R + θ), α_R = arccos(1/(2R)) (= 30° at the crux).
Proof. N_K(y) ⊂ L(y) (FIXED_FAMILY.md Lemma 1); L has closed graph on the compact Ω′, and L(p_k) ⊂ cap(p̂_k, α_R) (crux3 L8 with
|p_k| = R). A closed-graph compact-valued map is upper semicontinuous, so L(y) ⊂ cap(p̂_k, α_R + θ) for y near p_k. ∎
(Position-space "fat contacts" need explicit radii; in normal space the near-contact cells are uniformly inside the contact's
cap, for all admissible bodies at once.)

## Theorem LW (lens-pair separation) — PROVED (strengthens crux3 L10, Theorem L; same labels)
Let K ⊂ ℝⁿ have constant width 1, ρ(P), c_P the circumradius and circumcentre of N(P). For η > 0 and a diametral pair (P, P′),
v = P − P′, put Λ_η(P, v) := cap(c_P, ρ(P) + η) ∩ cap(v, ρ(P) + η). Suppose closed F_1..F_m cover S^{n−1} and for some η > 0 no
F_i meets both Λ_η(P, v) and Λ_η(P′, −v), for every diametral pair (P, P′). Then K is a union of m sets of diameter < 1.
Proof. Labels ℓ_s : ∂K → S^{n−1} of crux3 L10 (continuous). By L10 Step 3 (with Step 2's cap claim, reviewed) for each P there
are δ_P, s_P > 0 with: for Q ∈ ∂K ∩ B(P, δ_P), s < s_P, ℓ_s(Q) ∈ cap(c_P, ρ(P) + η) and ∠(ℓ_s(Q), w) ≤ ρ(P) + η for every exact
partner direction w of Q. Suppose for every s > 0 some diametral pair (Q_s, Q′_s) has ℓ_s(Q_s), ℓ_s(Q′_s) ∈ F_{i(s)}. Take
s_k → 0 with i(s_k) = i, (Q_k, Q′_k) → (P, P′) (diametral: the set of diametral pairs is closed) and ℓ(Q_k) → a, ℓ(Q′_k) → b.
For large k, Q_k ∈ B(P, δ_P), Q′_k ∈ B(P′, δ_P′), s_k < s_P, s_P′; with w_k = Q_k − Q′_k → v: ℓ(Q_k) ∈ cap(c_P, ρ(P) + η) ∩
cap(w_k, ρ(P) + η), so a ∈ Λ_η(P, v); likewise b ∈ Λ_η(P′, −v); a, b ∈ F_i (closed): contradiction. So for some s no diametral
pair has both labels in one F_i; G_i := {u : ℓ_s(x(u)) ∈ F_i} are closed, saturated, cover S^{n−1}, G_i ∩ −G_i = ∅; crux3 L9. ∎
Theorem L is the case F = rotated simplex cells: if ρ(P) + ρ(P′) < Θ = 180° − arccos(−2/3), points of the two lenses are more than
arccos(−2/3) apart (for small η), more than the cell diameter. LW allows any closed cover and uses the lenses, not just the radii.

## Proposition NC (a contact-cap family at the crux) — PROVED
Crux contacts p̂_1, p̂_2, p̂_3 (pairwise 120°). There is a regular-simplex cover T_1..T_5 (closed Voronoi cells of −v_1..−v_5,
diameter arccos(−2/3) = 131.81°) with p̂_k ∈ T_k and max_{t ∈ T_k} ∠(p̂_k, t) = 90° (k = 1, 2, 3): put p̂_k := normalised
projection of −v_k onto the plane span(v_1, v_2, v_3) ∩ (v_4 + v_5)^⊥ (the three projections are pairwise at 120°); then
∠(p̂_k, −v_k) = 24.09°, ⟨p̂_k, v_4⟩ = ⟨p̂_k, v_5⟩ = 0 and ⟨p̂_k, v_m⟩ = 0.456 (m ≤ 3, m ≠ k), so the vertices of T_k (the v_m, m ≠ k)
satisfy ⟨v_m, p̂_k⟩ ≥ 0 and T_k ⊂ {⟨·, p̂_k⟩ ≥ 0} (chk_nc.py confirms max 89.96° on 4·10⁵ samples). Exactly: ⟨p̂_k, −v_k⟩ = √(5/6), ⟨p̂_k, v_m⟩ = √(5/24) (m ≤ 3, m ≠ k), ⟨p̂_k, v_4⟩ = ⟨p̂_k, v_5⟩ = 0. Let ε* := arccos√(5/6) ≈ 24.0948°.
For ε < ε* and β < 90° − ε (e.g. ε = 24.091°, β = 65.901°, which contain all closed sets below) the open sets
O_k := N°_ε(T_k) ∪ cap°(p̂_k, β) (k ≤ 3), O_k := N°_ε(T_k) (k = 4, 5) are antipodal-free:
N°_ε(T_k) is (131.81° + 2ε < 180°), cap°(p̂_k, β) is, and a mixed pair would give t ∈ T_k with 90° ≤ ∠(p̂_k, −t) < β + ε < 90°.
Hence (Proposition N, fitting form) every constant-width crux body each of whose cells either lies within distance < ε* of one T_j
(e.g. any cell of circumradius < ε*, wherever it is), or lies in the closed cap(p̂_k, 65.9°) for some contact k, splits into 5 parts.
Review (review_structure_1.md): AC, C, U, LW NO GAPS; NC correct after this open/closed bookkeeping repair. By Lemma U this
covers all cells of points near the contacts (cells ⊂ cap(p̂_k, 30° + θ)), and on the circumsphere all singular points within 35.9°
of a contact (cells ⊂ cap(ŷ, 30°)). What remains are big cells (ρ ≥ 24.09°) far from the contacts lying across simplex walls.
