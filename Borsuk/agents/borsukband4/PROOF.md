# Three contacts, 0.30922 ≤ r ≤ 0.32: one partition for each contact triangle

**Theorem.** Let X ⊂ ℝ⁴ be compact with diameter 1, and let its smallest enclosing ball have centre o and squared radius r, 0.30922 ≤ r ≤ 0.32. Suppose three points of X on the boundary sphere have o in their convex hull. Then X is a union of five compact sets of diameter at most **T = 0.9997**. These are X ∩ C₀, …, X ∩ C₄ with closed sets C_k that depend only on the three points.

X may have further points on the sphere. The hypothesis is the project's three-contact condition: three points of X on the sphere, o a convex combination of them with positive weights (§1 shows that a zero weight cannot occur). So this is Open3 for 0.30922 ≤ r ≤ 0.32, with one T for the whole range.

| Part | Status |
|---|---|
| §1–5, 7, 8 (setting, cells, cover, reduction to (★), the two bounds, conclusion) | proved on paper here, not reviewed |
| Inequalities (K), cap condition, Lemma 1 for one cell, Lemmas 2, 3, 4 (colour 3), 6 with its error estimate, last step of Proposition 5 | also checked in Lean: [Fan.lean](Fan.lean) |
| (★) for the 47 contact boxes of [fans.txt](fans.txt) | certified twice: [cert.c](cert.c), [verify2.rs](verify2.rs) |
| The 47 boxes cover all contact triangles | exact rational check: [cover_check.py](cover_check.py) |

The profiles in fans.txt were found by numerical optimisation. Their origin plays no role in the proof.

## 1. Setting
Scale by √3 and move o to 0: diam X = √3, squared radius ρ = 3r ∈ [0.92766, 0.96]. The three points are p₀, p₁, p₂, |p_l|² = ρ. If 0 were on a side of their triangle, two of them would be antipodal and 4ρ ≤ 3, which is false. So 0 is interior; the points span a plane W, and Π = W^⊥ is a plane. Write x = (u, b) ∈ W ⊕ Π.

**Outer body.** X ⊂ Ω = {x : |x|² ≤ ρ, |x − p_l|² ≤ 3 for l = 0, 1, 2}. Only this and p₀, p₁, p₂ ∈ X is used about X.

**Central angles.** θ₀₁ + θ₀₂ + θ₁₂ = 360°. From 2ρ(1 − cos θ_lm) = |p_l − p_m|² ≤ 3: θ_lm ≤ θ_max(ρ), where cos θ_max = −m, m = (3 − 2ρ)/(2ρ) = 3/(2ρ) − 1. Here θ_max ≤ 128.2°, so θ_lm ≥ 360° − 2θ_max > 90°.

**Naming.** Let p₀ be opposite a longest side, so θ₁₂ is largest (ties: any choice). In W put p₀ at angle 0, p₁ at t₁ = θ₀₁, p₂ at −t₂, t₂ = θ₀₂. A reflection of W, which exchanges the names p₁ and p₂, gives t₁ ≥ t₂. Put σ = t₁ + t₂, δ = t₁ − t₂. Then θ₁₂ = 360° − σ ≤ θ_max, and θ₁₂ ≥ t₁ = (σ + δ)/2 gives the **contact region**

> (K) 360° − θ_max(ρ) ≤ σ ≤ 240°, 0 ≤ δ ≤ 720° − 3σ.

(σ ≤ 240° follows from δ ≥ 0.) Every contact triangle, equilateral or not, has parameters (ρ, σ, δ) in (K).

## 2. Directions
S₊ = {n = (n₁, n₂, n₃) : |n| = 1, n₃ ≥ 0} is a closed half sphere, (n₁, n₂) ∈ W, with pole z = (0, 0, 1). For x ≠ 0 put n(x) = (u, |b|)/|x| ∈ S₊. Let θ be the bearing of b in Π with respect to an orthonormal basis e₁, e₂. If b = 0, every θ counts as a bearing of x.

For x ∈ Ω with n(x) = n: |x| ≤ √ρ, and |x − p_l|² ≤ 3 means |x| ≤ R_l(n) = √ρ ν + √(ρν² + 3 − ρ), where ν = n·p̂_l, p̂_l = p_l/√ρ.

## 3. Twelve patches for every contact triangle
Let c_l = −p̂_l. The unit vectors p̂₀, c₂, p̂₁, c₀, p̂₂, c₁ of W have the angles 0, 180° − t₂, t₁, 180°, 360° − t₂, 180° + t₁. They occur in this cyclic order, because t₁, t₂ < 180° < σ. Two neighbours are always some c_l and p̂_m with l ≠ m, at the distance α_lm = 180° − θ_lm ∈ (0°, 90°). So S₊ is the union of the six closed spherical triangles Δ(l, m) with vertices c_l, p̂_m, z.

**Coordinates in Δ(l, m).** n = cos η c_l + sin η (cos ζ e + sin ζ z), where e ∈ W is the unit vector orthogonal to c_l on the side of p̂_m. The side opposite c_l lies in the plane of p̂_m and z, that is tan η cos ζ = tan α_lm. Hence

> Δ(l, m) = {0 ≤ ζ ≤ 90°, 0 ≤ η ≤ η_x(ζ)}, η_x(ζ) = 90° − arctan(cos ζ cot α_lm) ≥ α_lm.

**Cap.** Put η_m = arccos m = 180° − θ_max. Here n·p̂_l = −cos η, and |√ρ n − p_l|² = 2ρ(1 + cos η) ≥ 3 iff cos η ≥ m iff η ≤ η_m. By (K) α_lm ≥ η_m, so η_m ≤ η_x(ζ).

**Patches and cells.** For 0 ≤ s ≤ 1, 0 ≤ ζ ≤ 90° let
- cap patch: η = η_m s,
- sphere patch: η = η_m + (η_x(ζ) − η_m) G(s), G(s) = (e^{λs} − 1)/(e^λ − 1), λ = 2.

A patch is cut into closed cells by n₀ (cap) or n₁ (sphere patch) equal steps in s and n_z equal steps in ζ. By the inequalities above the cells of the twelve patches cover S₊, for every contact triangle. They move with the contacts.

**Radial bound.** r̄(n) = R_l(n) on the cap patch of Δ(l, m), r̄(n) = √ρ on the sphere patch. For η ≤ η_m we have R_l(n) ≤ √ρ. So |x| ≤ r̄(n(x)) ≤ √ρ for x ∈ Ω.

## 4. The fan
Each cell c has two numbers f, g ∈ {−1} ∪ [0°, 90°], −1 meaning "absent", with f⁺ + g⁺ ≤ 90°, t⁺ = max(t, 0). Let θ̂ ∈ [0°, 90°] be the distance of θ from {0°, 180°}. The point x ≠ 0 belongs to C_k if for some cell c ∋ n(x) and some bearing θ of x the condition holds:

| k | condition |
|---|---|
| 1, 0 | f ≥ 0 and \|θ\| ≤ f, resp. \|θ − 180°\| ≤ f |
| 2, 4 | g ≥ 0 and \|θ − 90°\| ≤ g, resp. \|θ + 90°\| ≤ g |
| 3 | f⁺ + g⁺ **< 90°** and f⁺ ≤ θ̂ ≤ 90° − g⁺ |

The point 0 is put into every C_k. The sets C_k are closed: away from 0 they are images of compact sets of (|x|, n, θ).

**Lemma 1 (cover).** Ω ⊂ C₀ ∪ … ∪ C₄ for every contact triangle.
*Proof.* Let x ∈ Ω, x ≠ 0. By §3 n(x) lies in a cell. If f⁺ + g⁺ < 90°, the intervals [0, f] (if f ≥ 0), [f⁺, 90° − g⁺], [90° − g, 90°] (if g ≥ 0) cover [0°, 90°] ∋ θ̂. If f⁺ + g⁺ = 90°, then f = 90° or g = 90° or f, g ≥ 0, and [0, f] ∪ [90° − g, 90°] = [0°, 90°]. ∎

**Shape.** This is a bent regular-simplex fan: colour 3 at p₀, colours 1, 0 along ±e₁ at p₁, colours 2, 4 along ±e₂ at p₂. For r < 1/3 unit pairs with transverse angle below 90° join a neighbourhood of p_l to the cap of p_l. In this fan they have no common colour.

## 5. Reduction to f and g
For n in a cell put X = r̄(n) n ∈ ℝ³; X₃ ≥ 0. For two positions and an angle φ let

> D(X, X′; φ) = |X|² + |X′|² − 2(X₁X₁′ + X₂X₂′ + X₃X₃′ cos φ).

**Lemma 2 (radius).** If x, x′ ∈ Ω have positions n, n′ and bearing difference φ ∈ [0°, 180°], then |x − x′|² ≤ max(ρ, D(X, X′; φ)).
*Proof.* |x − x′|² = t² + t′² − 2tt′κ, t = |x|, t′ = |x′|, is convex in t and in t′. On [0, r̄] × [0, r̄′] it is largest at a corner; the corners give 0, r̄², r̄′² ≤ ρ and D. ∎

**Lemma 3.** D does not decrease when φ ∈ [0°, 180°] grows, because X₃X₃′ ≥ 0. It does not depend on φ if b = 0 or b′ = 0. ∎

**Lemma 4 (bearing).** Take cells with (f, g), (f′, g′), and a = f⁺, b = 90° − g⁺, a′ = f′⁺, b′ = 90° − g′⁺. For points of these cells with a common colour k, bearings chosen as in §4, the bearing difference is at most
Φ = f + f′ (k = 0, 1), Φ = g + g′ (k = 2, 4), Φ = 180° − max(0, a′ − b, a − b′) (k = 3).
*Proof.* For k ≠ 3 both bearings lie in arcs with the same centre. For k = 3 let τ ∈ [a, b], τ′ ∈ [a′, b′] be the values θ̂. The difference is one of |τ − τ′|, τ + τ′, 180° − (τ + τ′), 180° − |τ − τ′|. The last is the largest, since max(τ, τ′) ≤ 90°. And |τ − τ′| ≥ max(0, a′ − b, a − b′). ∎

**Proposition 5.** Let 3T² ≥ ρ. Suppose

> (★) D(X, X′; Φ) ≤ 3T² for all cells c, c′ (also c = c′), every colour used in both, Φ from Lemma 4, all n ∈ c, n′ ∈ c′.

Then |x − x′| ≤ T√3 for all x, x′ ∈ Ω ∩ C_k and every k. (Lemmas 2–4; if x = 0, then |x′| ≤ √ρ.) ∎

(★) has four position variables and the three contact variables ρ, σ, δ. It is proved for whole boxes of contact variables. In a box, X = X(s, ζ, ρ, σ, δ) is a smooth function on each cell:

> X = r̄ · (cos η c_l + sin η cos ζ e, sin η sin ζ), with c_l at angle w_l + 180°, w₀ = 0, w₁ = (σ + δ)/2, w₂ = −(σ − δ)/2; α₀₁ = α₁₀ = 180° − w₁, α₀₂ = α₂₀ = 180° + w₂, α₁₂ = α₂₁ = σ − 180°.

A box may contain parameters outside (K). There (★) is only an inequality about these formulas, proved as well and not used.

## 6. Certificate 1 ([cert.c](cert.c))
Fix a contact box and two cells. Write all variables as centre + half length · u with u ∈ [−1, 1]; F(u) = D(X, X′; Φ) is a function of 7 variables (2 + 2 position variables, 3 common contact variables). By Taylor's formula along the segment from the centre,

> F(u) ≤ F(0) + Σ_k |∂_kF(0)| + ½ sup |F″|.

With S = diag(1, 1, cos Φ) and dots for derivatives along the segment,
F″ = 2(|Ẋ|² − 2⟨Ẋ, SẊ′⟩ + |Ẋ′|²) + 2⟨Ẍ, X − SX′⟩ + 2⟨Ẍ′, X′ − SX⟩, so ½|F″| ≤ (P₁ + P₁′)² + (P₂ + P₂′)(N + N′), where
|Ẍ| ≤ P₂ = Σ_{k,l} sup|∂_k∂_lX|, |Ẋ| ≤ P₁ = max over signs |Σ_k ± ∂_kX(0)| + P₂, |X| ≤ N.

The derivatives of X up to order 2 are enclosed by interval arithmetic with outward rounding (forward differentiation of the formula of §5). Library functions are assumed accurate to 4 units in the last place; the pair loop has a slack of 10⁻⁹. Pairs with a bound ≥ 2.994 are tested again on 2 × 3 × 3 contact sub-boxes.

**Result.** All pairs in all 47 boxes have bounds ≤ 2.997875 < 2.998 (1.8 · 10¹⁰ pairs).

## 7. Certificate 2 ([verify2.rs](verify2.rs))
Different language, no shared code, no derivatives of F, no library functions except the square root.

**Lemma 6 (seminorm).** For |c| ≤ 1 the form D = (X₁ − X₁′)² + (X₂ − X₂′)² + (X₃ − cX₃′)² + (1 − c²)X₃′² on ℝ⁶ is positive semidefinite. So √D is a seminorm, and √D(e, e′) ≤ √D(e, 0) + √D(0, e′) = |e| + |e′|. ∎

**Lemma 7 (interpolation).** Let F be C² on [−1, 1]^d with values in ℝ^q, and ΛF the multilinear interpolant of its values at the 2^d corners. Then |F − ΛF| ≤ ½ Σ_k sup|∂_k²F|.
*Proof.* Λ = Λ₁⋯Λ_d with Λ_k the linear interpolation in u_k. Each Λ_k is a convex combination, so it does not increase the supremum norm, and |F − Λ_kF| ≤ ½(1 − u_k²) sup|∂_k²F|. Sum F − ΛF = Σ_k Λ₁⋯Λ_{k−1}(F − Λ_kF). ∎

Apply this to (X, X′) on the 7-dimensional box: ΛF is a convex combination of the 128 corner values (8 contact corners, common to both points, times 4 × 4 position corners). Hence

> √D ≤ max over the 128 corners of √D + ε + ε′, ε = Σ_k (h_k²/2) sup|∂²X/∂k²|, k = s, ζ, ρ, σ, δ, half lengths h_k.

**Lemma 8 (pure second derivatives).** Along one variable, X = r · U with U the image of a fixed unit vector under a product of three rotations by the angles w_l, ζ, η. So with v = |w′| + |ζ′| + |η′| and a = |w″| + |ζ″| + |η″|

> |X″| ≤ |r″| + 2|r′|v + r(v² + a), r ≤ √ρ₁. ∎

Constants on a box with ρ ∈ [ρ₀, ρ₁], m ∈ [m₀, m₁], q = √(1 − m₁²), h₀ = 3 − ρ₁, least value α₀ > 45° of α_lm, κ = cot α₀:
- η_m = arccos(3/(2ρ) − 1): |η_m′| ≤ E₁ = 1.5/(ρ₀²q), |η_m″| ≤ E₂ = 3/(ρ₀³q) + m₁(1.5/ρ₀²)²/q³.
- Cap radius r = −√ρ cos η + √(ρcos²η + 3 − ρ): |r_η| ≤ √ρ₁ + ρ₁h₀^{−1/2}, |r_ηη| ≤ √ρ₁ + 2ρ₁h₀^{−1/2} + ρ₁²h₀^{−3/2}, |r_ρ| ≤ ½ρ₀^{−1/2} + ½h₀^{−1/2}, |r_ρρ| ≤ ¼ρ₀^{−3/2} + ¼h₀^{−3/2}, |r_ηρ| ≤ ½ρ₀^{−1/2} + h₀^{−1/2} + ½ρ₁h₀^{−3/2}.
- η_x: |∂_ζ| ≤ κ, |∂_ζ²| ≤ κ + 2κ³. ∂_α = C/(sin²α + C²cos²α), C = cos ζ, increases in C for C ≤ tan α, so it is ≤ 1 for α > 45°; |∂_α²| = C(1 − C²)|sin 2α|/(sin²α + C²cos²α)² ≤ 0.385/sin⁴α₀.
- Speeds: |w_l′| = 0 (l = 0) or ½ in σ and in δ; |α′| = 1 in σ and 0 in δ for {l, m} = {1, 2}, otherwise ½ in both. On the cell s ≤ s₊ and G₋ ≤ G ≤ G₊. W = max(90° − min η_m, max η_m − α₀) ≥ |η_x − η_m|.

| variable | cap patch | sphere patch (r = √ρ) |
|---|---|---|
| s | v = η_m, a = 0, r′ = r_ηv, r″ = r_ηηv² | v = WG′, a = WG″ |
| ζ | \|X″\| ≤ r | v = 1 + G₊κ, a = G₊(κ + 2κ³) |
| ρ | v = s₊E₁, a = s₊E₂, r′ = r_ρ + r_ηv, r″ = r_ρρ + 2r_ηρv + r_ηηv² + r_ηa | v = (1 − G₋)E₁, a = (1 − G₋)E₂, r′ = ½ρ^{−1/2}, r″ = ¼ρ^{−3/2} |
| σ, δ | \|X″\| ≤ r\|w_l′\|² | v = \|w_l′\| + G₊\|α′\|, a = G₊ · 0.385 sin^{−4}α₀ · α′² |

A ball test (centre and radius of each cell image) settles most pairs, the 128 corners the others. If a pair stays open, the contact box is halved in all three variables.

**Result.** All 47 boxes pass with the same limit 2.998. 58 pairs needed one halving, none more.

## 8. Conclusion
The 47 closed boxes cover (K) for all ρ ∈ [3 · 0.30922, 3 · 0.32]. This is checked in rational arithmetic on the grid of all box ends: each open grid cell lies in one box, or it does not meet (K), because σ < 360° − θ_max(ρ) or δ > 720° − 3σ there. The closed boxes then also contain the boundaries of the grid cells, since (K) is the closure of its interior.

Given X, take the parameters of its contact triangle and any box containing them. By §6 or §7, (★) holds with 3T² = 2.998, T = 0.99967. Lemma 1 and Proposition 5 give the five sets X ∩ C_k, compact, of diameter ≤ 0.9997 in the original units. There are only 47 boxes with one common limit, so T is the same for the whole range. ∎

Together with [the reviewed small-radius theorem](../radius4/REVIEW.md) (r ≤ 0.30922), every compact set of diameter 1 in ℝ⁴ with three contacts and r ≤ 0.32 splits into five parts of smaller diameter.

## 9. Points a reader may ask about
- **More than three points on the sphere.** Only X ⊂ Ω and p₀, p₁, p₂ ∈ X are used. If several triples have 0 in their hull, take one.
- **Seams.** All cells and all arcs are closed, and (★) is checked for closed cells. A point on a seam lies in several C_k and may be given to any of them.
- **b = 0.** Such a point has every bearing, so it lies in every colour used in its cell. D does not depend on φ there (Lemma 3), so (★) covers all choices.
- **Points near the contacts.** The contacts are ordinary points of Ω: b = 0 and position p̂_m, a corner of two triangles Δ(l, m). No neighbourhood is removed and no limit is taken. The points at distance exactly √3 from p_l form the cap of p_l. A colour used at p_l and on that cap would give D = 3, so (★) shows that there is none, with margin.
- **Two contacts at distance exactly √3** are allowed ((K) is closed). They have different colours for the same reason.
- **Interior points of the ball** are covered by Lemma 2. The fan consists of cones, and only r̄ matters.
- **Different boxes** may give different fans for the same triangle. Any one of them works.

## 10. Replay
In this directory (about 6 minutes in total, below 150 MB):

    python3 cover_check.py fans.txt 0.30922 0.32
    clang -O3 -std=c11 -ffp-contract=off -o cert cert.c -lm && ./cert fans.txt 2.998
    rustc -O -o verify2 verify2.rs && ./verify2 fans.txt 2.998
    python3 controls.py fans.txt ./cert ./verify2

The Lean file is checked from the repository root with `lake env lean Borsuk/agents/borsukband4/Fan.lean`.

[controls.py](controls.py): seven kinds of damaged fans, each on two boxes, are rejected by both programs. The unchanged fan and its mirror image (f and g exchanged) are accepted. A direct search from the definitions of §1–4, sharing no code with the certificates, finds no uncovered point and no same-colour pair above the limit. [pack.py](pack.py) documents the format of fans.txt.

## 11. Limits
T = 0.9997 is close to the best for these data: with limit 2.996 five boxes fail. **Numerically** the best fan of this kind has T ≈ 0.989 at r = 0.32 and reaches 1 near r ≈ 0.326, so larger r needs new data and r near 1/3 needs a rule that depends on X. The range 0.32 < r < 1/3 is not treated here.
