# Class 1 — hyperplane sections of the cited source's ℝP³ (agent a research track, 2026-12-01/02)

## Setting
X₄ = {xxᵀ : |x| = 1} ⊂ E = {A ∈ Sym₄ : tr A = 1} ≅ ℝ⁹, |xxᵀ − yyᵀ|² = 2 − 2(x·y)². An affine hyperplane of E is {A : tr(AB) = 0} with B symmetric, B ∉ ℝI (the offset is absorbed by B ↦ B − cI). Its section is
  Y_B = {[x] ∈ ℝP³ : xᵀBx = 0} ⊂ H_B ≅ ℝ⁸.
Every subset of X₄ lying in an affine hyperplane lies in some Y_B, so the Y_B are all "pieces of ℝP³ that fit in ℝ⁸". Up to O(4) and scaling B = diag(b₁, …, b₄). Types (signature, zeros):
| type | Y_B | orthogonal pairs |
|---|---|---|
| (3,1) | 2-sphere | sometimes |
| (2,2) | torus ℝP¹ × ℝP¹ (two rulings) | always (B on x^⊥ is indefinite) |
| (2,1,1₀) | quadric cone over a conic (pinched torus) | always (e₄ ⊥ the conic) |
| (1,1,2₀) | P(n₁^⊥) ∪ P(n₂^⊥), two projective planes | always |
| (2,0,2₀), (1,0,3₀), (3,0,1₀) | ℝP¹ (b = 3), ℝP² (b = 6, ℝP² ⊂ ℝ⁵), a point | — |
With orthogonal pairs, diam Y_B = √2 and the diametral pairs are exactly the orthogonal pairs; each point's partners form the conic Y_B ∩ P(x^⊥): a **codimension-1 diametral relation**.

## Results
**C1.0 (topology, proved modulo a semialgebraic dimension count).** ind M(Y_B) ≤ 7 for every B, so no box-complex/external-type index argument gives more than 8 parts for any section (Lemma T gives ≤ 9 for all of ℝ⁸).
Proof sketch (Lemma D, `lemma_T.md`): it suffices that the directions of V = ⋃ (conv S − conv T) over complete bipartite diametral pairs (S, T) miss an antipodal pair of S⁷; then M′(Y) → S⁷ ∖ {±n} ≃ S⁶ and ind M ≤ ind M′ + 1 ≤ 7. If |S| = 1, S = {x}: conv T ⊆ conv of the Veronese image of the conic Y ∩ P(x^⊥), which lies in a 4-dim affine space (a conic of ℝP² goes into a hyperplane section of the Veronese ℝ⁵); a degenerate conic (two lines through a common point) also spans ≤ 4 dims; the exceptional x with P(x^⊥) ⊆ Y (two perpendicular planes: x = n₁) are finitely many. So these pieces have dimension ≤ 2 + 4 = 6. If |S|, |T| ≥ 2: S ⊆ Y ∩ P(span(T)^⊥) is ≤ 2 points or an isotropic line (ruling) and likewise T; the configurations (≤ 2 points, ≤ 2 points) form a ≤ 4-dim family (+ 2 weights), (ruling, ≤ 2 points) ≤ 1 + 2 + 1, (ruling, ruling) ≤ 1 + 2 + 2. Hence dim V ≤ 6 < 7.

**C1.1 (3,1) spheres (proved; review R3′ no gaps): b ≤ 8.** B = diag(b₁, b₂, b₃, −b₄), D = diag(b₁, b₂, b₃), all bᵢ > 0. On Y, x₄ ≠ 0; write x = (p, x₄), pᵀDp = b₄x₄², and put w = p/x₄ ∈ ℝ³, so wᵀDw = b₄: w runs over a centrally symmetric ellipsoid E (a homeomorphism Y → E), x ∝ (w, 1) and
  x·y ∝ 1 + w·w′.
So x ⊥ y ⟺ w·w′ = −1 (orthogonal pairs exist iff R := max_E |w| ≥ 1).
- Octants: within a closed octant of ℝ³, w·w′ ≥ 0 > −1, so the 8 octant pieces of E have no orthogonal pair. If R < 1 there is no orthogonal pair at all and diam Y < √2; then the diametral pairs maximise the angle, cos∠ = (1 + w·w′)/√((1+|w|²)(1+|w′|²)) ≥ 1/(1+R²) inside an octant, while the diametral value is ≤ cos∠(w₀, −w₀) = (1−R²)/(1+R²) < 1/(1+R²) (|w₀| = R). So b ≤ 8 in all cases.
- (Withdrawn after review R3: tetrahedral cells have angular diameter 125.26° (vertex to midpoint of the opposite side), not 109.47°, and the round case E = √2·S² gives an orthogonal pair inside one cell; numerically 4 parts suffice for every sampled (3,1) section, unproved.)

**C1.2 Two planes (1,1,2₀) (proved; review R3′ no gaps): b ≤ 7 for every angle φ ∈ (0, π/2] between the normals.** n₁ = e₁, n₂ = cos φ e₁ + sin φ e₂, W_i = n_i^⊥, L = W₁ ∩ W₂ = span(e₃, e₄). R = rotation by φ in span(e₁, e₂): R W₁ = W₂, R|_L = id, and for x = αe₂ + p, y = βe₂ + q ∈ W₁ (p, q ∈ L): x·Ry = cos φ·αβ + p·q =: B_c(x, y), c = cos φ ∈ [0, 1).
Cover P(W₁) by the 6 icosahedral (dodecahedral-tiling) cells of ℝP² with one cell centred at the pole e₂: label 0 (polar) and labels 1–5. Cover P(W₂) by the R-images, the polar one relabelled 0′ (7 labels). Each cell is a spherical regular pentagon whose vertex–vertex angles are ≤ 70.53° (dodecahedron face diagonal, cos = 1/3); since all vertex distances are < 90°, the cell lies in the (convex) cap of radius 70.53° around each of its points, so its angular diameter is 70.53° < 90° and lifted pairs have x·y ≥ 1/3: no orthogonal pair inside a plane. Cross pairs with a common label k ∈ {1..5}: x, y ∈ cell k of P(W₁), check x·Ry = B_c(x, y) ≠ 0. B_c is affine in c; with the cell lifted to a hemisphere, B_1 = x·y ≥ 1/3 and B_0 = p·p′ > 0. Exact reason for the latter (review R3): a non-polar cell centred at azimuth 0 has its 5 vertices at (latitude, azimuth) = (52.62°, ±36°), (10.81°, ±36°), (−10.81°, 0°); every cell point is a normalised nonnegative combination of them, so its projection to L lies in the 72° cone of azimuths [−36°, 36°] and is nonzero; hence p·p′ ≥ |p||p′| cos 72° > 0 (minimum over vertices 1/√5 − 1/3 ≈ 0.114; sampled check `twoplanes_check.py`). So B_c > 0 on [0, 1]. The polar cells (latitude ≥ 52.6°) do not meet P(L), so the labels agree on P(L) = P(W₁) ∩ P(W₂).

**C1.3 Isotropic tori B = diag(β, β, −γ, −γ) (proved; review R3′ no gaps), λ = β/γ ≤ 1 (λ > 1 symmetric): b ≤ 3, 4, 5, 6, 7 for λ < 0.5, 0.707, 0.809, 0.866, 1 (b ≤ 8 at the single value λ = cos(π/7)); the Clifford torus (λ = 1) has b = 7 exactly.**
x ∝ (cos a/√β, sin a/√β, cos b/√γ, sin b/√γ), x·y ∝ cos Δa + λ cos Δb; (s, t) = (a + b, a − b) ∈ (ℝ/2π)² is a bijective chart of Y. With compatible lifts Δa = u + v, Δb = u − v (u = Δs/2, v = Δt/2, which exist on each product cell; the identity holds up to an overall sign otherwise, enough for non-vanishing — review R4): cos Δa + λ cos Δb = (1+λ) cos u cos v − (1−λ) sin u sin v; at λ = 1 this is 2 cos u cos v > 0 for |u|, |v| < π/2.
- Strips: partners have |cos Δa| ≤ λ, so m closed arcs of "a mod π" of length < arccos λ work; m = min{m : cos(π/m) > λ}.
- Products (s, t): cells A × B with |Δs|, |Δt| ≤ L contain no partner iff tan²(L/2) < (1+λ)/(1−λ) ⟺ L < arccos(−λ). Seven cells A_k × B_k, A_k = [4πk/7, 4πk/7 + L], B_k = [2πk/7, 2πk/7 + L] (k mod 7), cover the torus when L ≥ 6π/7: every t lies in three consecutive B_k, and three consecutive A_k start at ψ, ψ + 4π/7, ψ + 8π/7 and cover S¹. So 7 cells for λ > cos(π/7) = 0.901.
- Clifford lower bound (parts closed, as for any cover by sets of smaller diameter after taking closures; without closedness four half-open products would do): partners are Δs = π or Δt = π. A part C has no partner pair iff π_s(C), π_t(C) are antipodal-free (closed, measure < π). For each t the π_s of the parts whose π_t contains t cover S¹, which needs ≥ 3 of them (Borsuk–Ulam on S¹); integrating, 3·2π ≤ Σ μ(π_t(C_i)) < mπ, so m ≥ 7.

**C1.4 General tori and cones (numerical).** Robust Voronoi colourings (`sections.py`, `sections_sweep.py`, radii from test pools; out/sweep1.jsonl, sweep2.jsonl): 
- general (2,2) tori: 4–6 parts (N = 400; the Clifford torus is the worst, 8 at N = 400 against the true 7);
- cones (2,1,1₀): 4–7 parts (20 random cones, N = 600);
- (3,1): 4; two planes: 6–7.
Labels: C1.1–C1.3 proved (first reviews R3/R4 found gaps, fixed; fresh review R3′ 2026-12-01: no gaps). C1.0 is a dimension-count sketch (not reviewed).
No section needed more than 8 at any resolution tried.

**C1.5 Cross-lane (n = 7): hyperplane sections of ℂP² ⊂ ℝ⁸ (sets in ℝ⁷; numerical + sketch).** Y_B = {z : z*Bz = 0}, B Hermitian. Robust colourings (`cp2_sections.py`, N = 800, out/cp2sec.jsonl): signature (2,1) ellipsoidal S³'s 3 parts, the round S³ 5 (true value 5: antipodal S³), (1,1,0) sections {|z₁|² = c|z₂|²} 4–7 (7 near c = 1, coarse net). Partner sets are circles in ℂP¹(x^⊥) (codimension 2), conv of their image is 2-dimensional, so by Lemma D the index is ≤ 6 and topology gives at most 7 parts. No n = 7 candidate here.

## Verdict for the brief (class 1)
No hyperplane section of the cited source's ℝP³ is a counterexample in ℝ⁸: proved for the (3,1), two-plane, line, plane and isotropic-torus types (incl. the Clifford torus, b = 7), numerical (≤ 7–8) for general tori and cones; and by C1.0 no section can be proved to need more than 8 parts by any index argument.
