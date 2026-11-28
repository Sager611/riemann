# P15 — strengthened normal form (own lemmas, 2026-11-28)

Notation: ρ = squared circumradius, B = B(0, √ρ) the circumball, R = √ρ, T = X ∩ ∂B. Tolmachev's Lemma triangle, Prop. normal3 and the frame lemma are arXiv:2611.16775, §3.

**Lemma W1 (constant width, same circumball).** Let X ⊂ ℝⁿ be compact, diam X = 1, circumball B(0, R). Then X ⊂ K for a body K of constant width 1 with circumball B(0, R) and B(0, 1 − R) ⊂ K.
Proof. X' = X ∪ B(0, 1 − R) has diameter 1 (|x − y| ≤ R + (1 − R) = 1, and 2(1 − R) ≤ 1 since R ≥ ½). Let K ⊇ X' be a completion (complete sets of diameter 1 = bodies of constant width 1; Eggleston, Convexity, Thm 7.8). For k ∈ K put y = −(1 − R)k/|k| ∈ K: |k| + 1 − R = |k − y| ≤ 1, so K ⊂ B(0, R); K ⊇ X gives circumradius R. ∎
So it suffices to split bodies K of constant width 1. Then h_K(w) + h_K(−w) = 1 for all unit w, K is strictly convex, and the support points satisfy x(−w) = x(w) − w.

**Lemma W2 (frame witnesses).** In the normal form X ⊂ H(u) applied to such K: h_K(e₄) ≤ ½ ≤ h_K(−e₄) ≤ R, so K contains q₋ := x(−e₄) with q₋,₄ ∈ [−R, −½] (the solid cap B ∩ {x₄ ≤ −½}) and q₊ := q₋ + e₄ with q₊,₄ ∈ [1 − R, ½].
If d₀ = 2 (h = 0), the frame lemma applies to the 2-dimensional complement of the triangle plane: |x₃| ≤ ½, x₄ ≤ ½ (this is the body Ω₃ at ρ = 1/3), and K contains the diametral pairs p± = x(±e₃) with p±,₃ = ±½ (p₊ − p₋ = e₃) and q± as above.

**Lemma W3 (contact simplex).** Let T₀ ⊂ T be the minimal set of Lemma triangle, Δ₀ = conv T₀ a d₀-simplex, 0 ∈ relint Δ₀, and F ⊃ P₁P₂P₃ the faces of the ABPR descent. After the isometry of Prop. normal3:
- d₀ = 2: h = 0, ρ ≤ 1/3.
- d₀ = 3: T₀ = {P₁, P₂, P₃, P₄}; aff T₀ ∋ 0 contains aff(P₁P₂P₃) = he₃ + span(e₁, e₂), so P₄,₄ = 0; 0 ∈ relint conv T₀; dist(0, aff P₁P₂P₃) ≤ dist(0, aff of the other facets); h² ≤ ρ/9; ρ ≤ 3/8 (Jung in the 3-flat).
- d₀ = 4: T₀ = {P₁, …, P₅}; 0 ∈ int Δ₀; F = conv(P₁..P₄) has minimal distance h_F ≤ R/4 from 0 among the facets; P₁P₂P₃ has minimal distance from c_F (the projection of 0 to aff F) among the facets of F. P₄,₄ and P₅,₄ have opposite signs (the barycentric equation in the e₄ coordinate), and P₅ ∈ −int cone(P₁, …, P₄).
- In all cases every point of T₀ lies in K, so K ⊂ ⋂_{P ∈ T₀} B(P, 1) and Pᵢ,₄ ≤ ½.
- u₁ = 0 (h² = ρ/6): both ABPR steps are tight, which forces θⱼ = 1/5 and vⱼ = −R nⱼ for all j, hence ⟨Pⱼ, Pₖ⟩ = −ρ/4: Δ₀ is regular, P₄,₅ = R(0, 0, −3/(2√6), ±√(5/8)).

**Lemma W4 (projections).** If K contains a unit equilateral triangle, its projection to the triangle plane is the Reuleaux triangle (a planar body of constant width 1 containing the vertices). (No new outer constraint: the three unit balls already imply it.)

**Crux.** ρ ≈ 1/3 with a near-great-circle unit triangle (d₀ = 2, or d₀ = 3, 4 with small h): diametral pairs of near-contact points subtend ≈ 120° at 0, inside the 131.81° angular diameter of the simplex cones; Ω₃ has β₅ ∈ [0.97, 0.995] on samples, and the witnesses of W2 at fixed positions give β₅ ≥ 0.94.
