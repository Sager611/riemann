# a research track certificate engine (design; agent a research track)

Goal: certify contact-frame polyhedral rules (power diagrams, possibly coloured with several pieces per colour) for every four-contact
configuration in a configuration polytope Π (vertices s⁽ᵛ⁾ ∈ ℝ⁶), generalizing crux's T4 certificate (agents/crux/T4_note.md, t4vert.c).

## Coordinates (as T4)
o = 0, H = ℝ³ × {0}, contacts q₁..q₄ (|q_a|² = r), x = (y, z), y = q₁ + Σ_j γ_j e_j, e_j = q_{j+1} − q₁, E = Gram(e) (affine in s),
ε = diag E, F = εᵀE⁻¹ε (= 4r). Ω: S0 = ⟨γ,ε⟩ − γᵀEγ − z² ≥ 0, S1 = 1 − γᵀEγ − z² ≥ 0, S_{j+1} = 1 − γᵀEγ + 2(Eγ)_j − ε_j − z² ≥ 0.
Contact-frame linear functional: for c ∈ ℝ³, L_c(γ) := ⟨c, ε⟩/2 − cᵀEγ = ⟨y, −Σ_j c_j e_j⟩ (every horizontal vector is −Σ c_j e_j).

## Rule (contact-dependent)
Sites k = 0..K−1 with data (c_k ∈ ℝ³, β_k, b_k) (dyadic, fixed on Π) and colours col_k ∈ {0..4}; ℓ_k(x) = L_{c_k}(γ) + β_k z + b_k.
Piece P_k = Ω ∩ {z ≤ ZT} ∩ {ℓ_k − ℓ_j ≥ 0 : col_j ≠ col_k}. Every x lies in the piece of argmax_k ℓ_k(x), so the colour classes
A_c = ∪_{col_k = c} P_k cover Ω ∩ {z ≤ ZT} ⊇ K. diam A_c < 1 ⟸ maxdist(P_a, P_b) < 1 for all same-colour pairs (a, b) (a = b allowed).
ℓ_k − ℓ_j = L_{c_k − c_j}(γ) + (β_k − β_j)z + (b_k − b_j): differences of dyadics are exact in binary64 (input check).
The rule depends only on the labelled contacts (via e_j) and the frame n (z): a contact-dependent rule.

## Dual bound (generalized Lemma D4)
Halfspaces h: L_{c_h}(γ) + m_h z + κ_h ≥ 0 (the frame z ≤ ZT is h with c = 0, m = −1, κ = ZT). For θ ∈ ℝ⁵₊ (Θ = Σθ > 0), μ ≥ 0:
 sup_{piece} [L_d(γ) + d_z z] ≤ G = [wᵀEw − 2θ₀⟨w,ε⟩ + θ₀²F + ζ²]/(4Θ) + ⟨D,ε⟩/2 + θ₁ + Σ_j θ_{j+1}(1 − ε_j) + Σ_h μ_h κ_h,
 D = d + Σ_h μ_h c_h, w = D − 2(θ₂,θ₃,θ₄), ζ = d_z + Σ_h μ_h m_h.
(Lagrangian: L_d + Σμ_h L_{c_h} = L_D; complete the squares in γ (Hessian −2ΘE) and z (−2Θ).)
maxdist(P_a, P_b) < 1 ⟸ for all (d, d_z) ≠ 0: G_a(d, d_z) + G_b(−d, −d_z) < N(d, d_z) := (dᵀEd + d_z²)^{1/2}
(maxdist = max over unit directions of h_a(u) + h_b(−u); 1-homogeneous; compactness).

## Per-vertex z-coefficients and offsets
β_k and b_k may be given per vertex of Π and interpolated affinely (barycentric coordinates); c_k stays constant on Π. Then the
halfspace data m_h(s), κ_h(s) are affine in s, ζ(s) = d_z + Σ μ_h m_h(s) is affine and ζ²/(4Θ) convex, Σ μ_h κ_h(s) affine: the
vertex reduction below still applies (w and D do not depend on s). (If c varied with s, wᵀE(s)w would be cubic: not allowed.)

## Vertex reduction over Π (as Lemma V4)
Multipliers fixed (independent of s), site data fixed: G is affine in s except θ₀²F/(4Θ) (matrix-fractional, jointly convex for E ≻ 0);
−N is convex in s. E affine and ≻ 0 at the vertices ⇒ ≻ 0 on Π. So Ψ(s) = G_a + G_b − N is convex on Π: max at a vertex.
Vertices need not be configurations; every configuration in Π is covered.

## Direction patches (as crux (g))
(d, d_z) = (T v₀₋₂, v₃), T = L⁻ᵀ (regular E), v on the 8 faces of [−1,1]⁴; patch = v₀ + [−σ,σ]³. Multipliers: θ constant,
μ(δ) = μ₀ + M δ affine (frozen active halfspaces, M = −pinv of active normals; any M is sound), checked ≥ 0 at the corners;
G is a convex quadratic in δ, −N ≤ tangent plane at the centre: bound at the 8 corners. Interval arithmetic, outward rounding, fail-closed.

## Configuration cover (BAND.md (c))
Root cone-simplices conv{0, ρ_i f_i} over the 30 Kuhn simplices of the canonical face region (vertices on the rays, exact dyadics,
F/4 < r₁ checked); refinements split a simplex at the exact midpoint of an outer edge (both halves keep the origin), so the leaves
of each refinement tree partition the root simplex.  F = 4·circumradius² is convex in s (matrix-fractional), so midpoints keep F/4 < r₁.

## Implementations
t4pd.c — interval arithmetic (outward rounding after every operation), fail-closed (non-finite values, Θ ≤ 0, multiplier intervals
not ≥ 0 reject a candidate); support points (barrier + exact-KKT polish) and candidate multipliers are untrusted heuristics.
exact_check.py — reads the input and the certificate (winning candidates per leaf), recomputes everything in rationals (gmpy2.mpq),
checks the patch trees tile every face, uses the Cauchy–Schwarz lower bound N(d_c) ≥ ⟨d₀, d_c⟩_E / n_v (n_v ≥ N(d₀) rational).
