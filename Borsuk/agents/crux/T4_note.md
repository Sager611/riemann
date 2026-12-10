# Theorem T4: four contacts, r ≥ 0.369 — the cap rule splits K into five parts (agent crux)

Status: PROVED — certified (interval-arithmetic certificate t4vert.c) and refereed: reviewer 1 (2026-12-02 ≈03:10 UTC) two gaps
(NaN fail-open; inexact decimal C) → fixed; fresh reviewer 2 (≈03:19 UTC): NO GAPS (review/T4_review_1.md, T4_review_2.md).

## Statement
Let K ⊂ ℝ⁴ be compact, diam K = 1, with smallest enclosing ball B(o, R), r = R² ≥ r₀ = 0.369. Suppose K contains four
contacts p₁, …, p₄ (|p_i − o| = R), affinely independent, with o ∈ conv{p₁, …, p₄}. Let H be their affine hull (a 3-space
through o) and n a unit normal of H, signed so that max_{x∈K} ⟨x − o, n⟩ ≤ ½ (possible: the width of K in direction n is at
most diam K = 1). Put C = −7/32 (= −0.21875, exactly representable) and
- A₀ = {x ∈ K : ⟨x − o, n⟩ ≤ C} (the deep cap),
- A_i = {x ∈ K : ⟨x − o, n⟩ ≥ C, ⟨x − o, p_i − p_j⟩ ≥ 0 for all j} (i = 1..4; cylinder over the Voronoi cell of p_i in H).
Then A₀ ∪ … ∪ A₄ = K and diam A_i < 1 for every i. (Four-contact sets have r ≤ 3/8 by Jung in ℝ³, so T4 covers the
four-contact case for r ∈ [0.369, 3/8].)

Sharpness (numerical): the rule fails below r ≈ 0.3685 (vertex configuration value 1.00008 at r₀ = 0.368, C = −0.23);
adversary (8-point diameter-1 sets incl. frame witnesses): 0.988–0.990 at r = 0.37, 1.012 at r = 0.365.

## Proof
**(a) Outer bodies.** K ⊂ Ω = B(o, R) ∩ ⋂_i B(p_i, 1) ∩ {⟨x − o, n⟩ ≤ ½}. So A₀ ⊂ CAP = Ω ∩ {⟨x−o,n⟩ ≤ C} and A_i ⊂ CYL_i =
Ω ∩ {⟨x−o,n⟩ ≥ C} ∩ V_i. The Voronoi cells V_i of the p_i in H, extended along n, and the two half-spaces cover ℝ⁴. It suffices
to show diam CAP < 1 and diam CYL_i < 1; by relabelling (the configuration space below is S₄-invariant) diam CYL₁ < 1.

**(b) Coordinates.** o = 0, H = ℝ³ × {0}, n = e₄, x = (y, z), q_i := p_i ∈ ℝ³, |q_i|² = r. Defects s_ab = 1 − |q_a − q_b|² ∈ [0, 1]
(six numbers; edges ≤ 1 as diam K = 1). e_j = q_{j+1} − q₁ (j = 1, 2, 3), E = Gram(e_j): E_jk = (q_{1,j+1} + q_{1,k+1} − q_{j+1,k+1})/2
with q_ab = 1 − s_ab, so E is affine in s; ε = diag E. Write y = q₁ + Σ γ_j e_j. Since |q₁|² = |q_{j+1}|² = r,
⟨q₁, e_j⟩ = −ε_j/2, and
- |y − q₁|² = γᵀEγ, |y − q_{j+1}|² = γᵀEγ − 2(Eγ)_j + ε_j, |y|² = r − ⟨γ, ε⟩ + γᵀEγ,
- a_j := ⟨y, q₁ − q_{j+1}⟩ = ε_j/2 − (Eγ)_j.
Hence (r cancels) CYL₁ = {S0: ⟨γ,ε⟩ − γᵀEγ − z² ≥ 0; S1: 1 − γᵀEγ − z² ≥ 0; S_{j+1}: 1 − γᵀEγ + 2(Eγ)_j − ε_j − z² ≥ 0;
a ≥ 0; C ≤ z ≤ ½} and CAP = {S0, …, S4; z ≤ C}: both depend on the configuration only through s. In the coordinates (a, z)
(affine bijection, E ≻ 0): |x − x′|² = (a − a′)ᵀE⁻¹(a − a′) + (z − z′)².

**(c) Diameter criterion.** For a compact B in these coordinates and (d, d_z) ≠ 0 put h_B(d, d_z) = max_B ⟨d, a⟩ + d_z z and
N(d, d_z) = (dᵀEd + d_z²)^{1/2} (the dual norm). Cauchy–Schwarz gives width ≤ diam·N, and the pair realising the diameter gives
equality for (d, d_z) = (E⁻¹(a − a′), z − z′). So diam B = max_{(d,d_z)≠0} [h_B(d,d_z) + h_B(−d,−d_z)]/N(d,d_z), and diam B < 1
iff Φ(d, d_z) := h_B(d,d_z) + h_B(−d,−d_z) − N(d,d_z) < 0 for all (d, d_z) ≠ 0 (Φ is 1-homogeneous; compactness).

**(d) Lemma D4 (dual bound).** For θ₀..θ₄ ≥ 0 with Θ = Σθ > 0, ν ∈ ℝ³₊ (CYL only), μ_t, μ_c ≥ 0 (multipliers of z ≤ ½ and
z ≥ C for CYL, of z ≤ C for CAP):
 h(d, d_z) ≤ G = [wᵀEw − 2θ₀⟨w, ε⟩ + θ₀²F + ζ²]/(4Θ) + ⟨d + ν, ε⟩/2 + θ₁ + Σ_j θ_{j+1}(1 − ε_j) + K_z,
with w = d + ν − 2(θ₂, θ₃, θ₄), F = εᵀE⁻¹ε, ζ = d_z − μ_t + μ_c, K_z = μ_t/2 − μ_c C (CYL), resp. ζ = d_z − μ_c, K_z = μ_c C (CAP).
Proof: on the cell, ⟨d, a⟩ + d_z z ≤ L(γ, z) := ⟨d, a⟩ + d_z z + Σ ν_j a_j + Σ θ·(constraints) + Σ μ·(constraints). Substituting
a = ε/2 − Eγ: L = −⟨Ew − θ₀ε, γ⟩ − Θ γᵀEγ + ζ z − Θ z² + const, whose maximum over (γ, z) ∈ ℝ⁴ is G (complete the squares;
(Ew − θ₀ε)ᵀE⁻¹(Ew − θ₀ε) = wᵀEw − 2θ₀⟨w, ε⟩ + θ₀²F). Degenerate exact cases (Θ = 0 allowed when the γ- and z-coefficients
vanish identically): (P) for CYL with ν = −d ≥ 0, θ = 0, μ_t = d_z ≥ 0 (resp. μ_c = −d_z ≥ 0): G = d_z·½ (resp. d_z·C).

**(e) Lemma S4 (configurations lie in a simplex).** g(s) := max_{μ∈Δ₃} Σ_{a<b} μ_aμ_b(1 − s_ab) equals r for every
configuration (identity Σ_a μ_a|q_a|² = Σ_{a<b} μ_aμ_b|q_a − q_b|² + |Σ_a μ_a q_a|², equality at the barycentric weights of o,
which exist as o ∈ conv{q_a}). g is convex (max of affine). On F_T = {s ≥ 0, Σ s = T} its maximum is at a vertex T e_k, where
for T < 1 (strictly concave in μ, symmetric optimum μ_a = μ_b = 1/(2(2+T))) g = (3 + T)/(4(2 + T)), strictly decreasing, and
by continuity also at T = 1; for T ≥ 1, g(T e_k) ≤ g(e_k) = 1/3. Hence r ≥ r₀ implies Σ s ≤ d₄(r₀) = (3 − 8r₀)/(4r₀ − 1) (= 0.1008403 at r₀ = 0.369), i.e.
s ∈ Δ := conv{0, D e₁, …, D e₆} for any D ≥ d₄(r₀); the certificate uses D = 1653/16384 = 0.10089111328125 (exact
binary64; D ≥ d₄(0.369) = 12/119 checked in exact rationals: 12·16384 = 196608 < 1653·119 = 196707).

**(f) Lemma V4 (vertex reduction).** Fix rules giving the multipliers as affine functions of (d, d_z), independent of s. Then
Ψ_s(d, d_z) = G₊(s; d, d_z) + G₋(s; −d, −d_z) − N_s(d, d_z) is convex in s on Δ: G is affine in s except θ₀²F(s)/(4Θ), and
F(s) = ε(s)ᵀE(s)⁻¹ε(s) is a matrix-fractional function of the affine map s ↦ (ε(s), E(s)), jointly convex where E ≻ 0;
E(s) ≻ 0 on Δ because E is affine and certified ≻ 0 (interval leading minors) at the 7 vertices; N_s = (affine)^{1/2} is
concave in s. So max_Δ Ψ = max over the 7 vertices.

**(g) Direction patches.** (d, d_z) = (T v₀₋₂, v₃) with T = L⁻ᵀ (L = Cholesky factor of the regular-tetrahedron E, exact
double entries, upper-triangular with positive diagonal, hence invertible) and v on the surface of [−1, 1]⁴ (8 faces). A patch
is v₀ + [−σ, σ]³ on the three free coordinates. For fixed s and fixed rules, G₊ + G₋ is a convex quadratic in δ (w, ζ affine,
E ≻ 0), and −N_s(d) ≤ −N_s(d₀) − ⟨∇N_s(d₀), d − d₀⟩ (N_s is a norm, hence convex); so the bound is a convex function of δ,
maximal at one of the 8 corners. Validity of the multipliers (ν, μ ≥ 0, affine in d) is checked at the 8 corners.
**Certificate (t4vert.c):** for every patch, some pair of rules (from barrier support solutions at the 7 vertices and the
patch centre/corners, frozen on the active linear constraints; plus exact ball/partial-ball and polyhedral rules) gives an
upper bound < −10⁻¹² at all 7 vertices × 8 corners, evaluated in interval arithmetic with outward rounding (nextafter after
every operation). Patches are refined by halving σ (minimum 1/256).
All inputs (C = −7/32, ½, D, the vertex defects) are exact binary64 numbers, so the interval computation starts from exact data.
Fail-closed: a candidate, bound or corner value that is not finite (NaN/∞), a nonpositive Θ, or a multiplier interval not
certified ≥ 0 rejects the candidate/pair; a patch is accepted only if its best bound is finite and < −10⁻¹².
Result: r₀ = 0.369, D = 1653/16384, C = −7/32: ALL OK, 23,440 patches (both cells, all 8 faces), 2 min 43 s.
(Earlier, non-fail-closed runs: r₀ = 0.37 with C = −0.22 and r₀ = 0.372 with C = −0.21 also passed.)

**(h) Conclusion.** For every configuration (s ∈ Δ) and every direction, Φ ≤ Ψ < 0, so diam CYL₁, diam CAP < 1. ∎

## Checks (not part of the proof)
- Test mode (T4TEST): final run r₀ = 0.369: 205,260 random (direction in patch, configuration = random convex combination of
  vertices) samples, true Φ ≤ certified patch bound − 0.0024 everywhere, largest true Φ −0.0055; r₀ = 0.372: 239,720 samples, margin 0.0032.
- Independent 4D check (t4_random_check.py, SLSQP, 40 random configurations of Δ at r₀ = 0.369): largest cell 0.9930.
- Vertex values (t4_vertex_check.py): r₀ = 0.369, C = −0.22: regular 0.9792, short-edge vertices 0.99596.

## Reproduce
`clang -O2 -o t4vert Borsuk/agents/crux/t4vert.c -lm; echo '0.369 0.10089111328125 -0.21875 0.5 0.00390625 2000000 0' | ./t4vert`
(input: r₀ D C ZT minσ maxpatch verbose) → last line "ALL OK  total patches 23440" (≈ 3 min, single thread, < [measurement omitted]).
Outputs: Borsuk/agents/crux/cert/t4_0.369.out, t4_0.370.out, t4_0.372.out.
