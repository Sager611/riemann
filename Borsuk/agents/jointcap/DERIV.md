# DERIV.md — jointcap derivations (agent jointcap, 4 Dec 2026)

Labels: PROVED (paper proof here), CERTIFIED (exact/interval script), NUMERICAL, LEADING ORDER (δ → 0 heuristic, not a bound).
Notation as agents/ub/M1.md, agents/chords4/LAYER.md: C₀ = cone(w₁..w₄), A = [w₁ w₂ w₃ w₄], AᵀA = (5I − 𝟙𝟙ᵀ)/4, A𝟙 = v₀,
λ = 1/√5, s₀ = λ/2 = √(1/20), R² = r = 3/10 + δ; chord x = As, y = At (s,t ≥ 0), u = x − y = Aq, m = (x+y)/2 = Ap/2, μ = min(s,t).
Balanced pairing σ = {ab|cd} (σ_a = σ_b = +1, σ_c = σ_d = −1), d_σ = λAσ, m₀ = s₀v₀. K = any constant-width-1 completion of X,
h = h_K, x_K(u) = ∇h(u), m_K(u) = (x_K(u) + x_K(−u))/2, φ = h − ½ = ⟨m_K(u), u⟩ on S³.

## 1. Lemma J (exact capture identity) — PROVED
Let σ ∈ {±1}⁴ and 𝓜_σ := ½·A·D_σ·A⁻¹ (D_σ = diag σ). For u, m ∈ ℝ⁴ put x = m + u/2, y = m − u/2, q = A⁻¹u.
Then x, y ∈ C₀ with σ admissible (σ_k(s_k − t_k) ≥ 0 ∀k) ⟺ σ⊙q ≥ 0 and μ := A⁻¹(m − 𝓜_σu) ≥ 0; then μ = min(s,t).
*Proof.* (⇒) σ admissible ⇒ |q_k| = σ_kq_k and p_k = s_k + t_k = |s_k − t_k| + 2min(s_k,t_k), i.e. p = D_σq + 2μ, so
m = Ap/2 = ½AD_σA⁻¹u + Aμ. (⇐) Put p = D_σq + 2μ, s = (p+q)/2, t = (p−q)/2. σ_k = +1: s_k = q_k + μ_k ≥ 0, t_k = μ_k ≥ 0;
σ_k = −1: s_k = μ_k, t_k = |q_k| + μ_k. As = (Ap + Aq)/2 = m + u/2 = x, At = y. ∎
Structure: 2𝓜_σ is the oblique reflection fixing P₊ = span{w_k: σ_k = +}, negating P₋ = span{w_k: σ_k = −}; 𝓜_σᵀν_k = (σ_k/2)ν_k
for the facet normals ν_k = A⁻ᵀe_k. Equivalently x = u₊ + Aμ, y = −u₋ + Aμ with u = u₊ + u₋ (u± ∈ P±): both endpoints sit on
their 2-faces up to the SAME cone point Aμ. Rigid chord: 𝓜_σd_σ = m₀ (μ = 0).
**Capture form.** Cell QC₀ holds the unit chord (u, m) via σ ⟺ σ⊙A⁻¹Q⁻¹u ≥ 0 and Q⁻¹m − 𝓜_σQ⁻¹u ∈ C₀ (|x|,|y| ≤ R automatic for X ⊂ B̄(0,R)).

## 2. Frame form — PROVED (linear algebra)
Orthonormal cell frame (d_σ, v₀, e₁, e₂), e₁ = (w_a − w_b)/√(5/2), e₂ = (w_c − w_d)/√(5/2) (mutually ⊥: ⟨w_i,w_j⟩ = −¼).
𝓜_σ: d_σ ↦ s₀v₀, v₀ ↦ (√5/2)d_σ, e₁ ↦ e₁/2, e₂ ↦ −e₂/2. World frame d* = Qd_σ, m̂* = Qv₀, m* = s₀m̂*, E* = Q span(e₁,e₂),
R* = reflection of E* fixing Qe₁. For a captured chord write u − d* = αd* + βm̂* + w (w ∈ E*). Then exactly
  P_E* m = ½R*w + P_E*(QAμ),  ⟨m, m̂*⟩ = (1+α)s₀ + ⟨QAμ, m̂*⟩,  ⟨m, d*⟩ = (√5/2)β + ⟨QAμ, d*⟩.
So the E*-slides of u (w) and of 2m (R*w) are mirror images: x slides along Qe₁, y along Qe₂ (u − d* = slide_x − slide_y).

## 3. Second-order structure of K — PROVED (classical inputs)
K constant width 1 ⇒ K + (−K) = B̄(0,1) ⇒ 0 ≤ D²h ≤ D²|·| (Schneider, summands of the ball) ⇒ h ∈ C^{1,1}, and on S³
m_K(u) = ∇h(u) − u/2 (from h(−u) = |u| − h(u)). Hence a.e. A_u := Dm_K(u)|_{T_u} = D²h(u)|_{T_u} − ½I is SYMMETRIC with
spectrum in [−½, ½] (this is LAYER's (ODE) |f″ + f| ≤ ½ in operator form). Every compression of A_u to a 2-plane has the same property.

## 4. θ-average identity — PROVED (algebra)
J_θ = [[cos2θ, sin2θ],[sin2θ, −cos2θ]] (reflections of ℝ²). For symmetric A with eigenvalues a₁ ≥ a₂ in [−½, ½]:
  det(A − J_θ/2) = a₁a₂ − ¼ + ((a₁ − a₂)/2)·cos 2θ′ (θ′ = θ relative to A's eigenframe), and ¼ − a₁a₂ − (a₁ − a₂)/2 = (½ − a₁)(½ + a₂) ≥ 0,
  so |det(A − J_θ/2)| = ¼ − a₁a₂ − ((a₁−a₂)/2)cos 2θ′ and (1/π)∫₀^π |det(A − J_θ/2)| dθ = ¼ − det A ∈ [0, ½].
Values: hub (A = −½I) 0; flat Σ-sheet (A = 0) ¼; saddle "Lenz" (A = diag(½, −½)) ½ (max). max_θ|det| ≤ 1 (decoupled D4 ↔ |det| ≡ 1).

## 5. Leading-order coupled law (LEADING ORDER; not a bound)
For a K-chord u = d* + w (w ∈ E*, |w| = O(√δ)), μ = O(δ), linearising m_K(u) = m_K(d*) + A w:
- cap: P_E*(m_K(d*) − m*) = (R*/2 − A)w   (decoupled D4 uses only |·| ≤ |w| ⇒ disk of radius h = sup|w|);
- layer: φ(d*) = (5/6)[φ(u) − ½⟨R*w,w⟩] + ½⟨Aw,w⟩   (β eliminated via ⟨m,u⟩ = φ(u); s₀√5/3 = 1/6).
Given d* at level s, only slides on the conic band {w: φ(d*) ≈ s} contribute; ∫ds over the layer of the image area gives
  2t·∫_{|w|≤h}|det(R*/2 − A)|dw   versus the decoupled   2ε·πh²,  t ≈ (5/6)δ (thickness of the capturable layer), ε ≈ (5/6)δ + (2/3)h².
With h² ≈ 5δ the coupled/decoupled ratio is ≈ |det|/5; θ-averaged (§4) ≈ (¼ − det A)/5 ≤ 1/10.
Per-area density ∝ ¼ − det A_T ⇒ hub sheets vanish at leading order (matches LAYER §9: hubs δ^{5/2}, Σ-sheets δ²).
Ceiling (pointwise tools only: A spectrum, two-sided balls): ∫_Z(¼ − det A)dA ≤ ½·Area ≤ ½·2π²/F(ρ₀) ≈ π²/0.554 ≈ 17.8 vs great
sphere π (×5.7). With the Σ-sphere coefficient ≈ 250δ² (cap2 TL.md, κ → 1) this suggests sup E_bal ≲ 1425δ² ≈ 0.21 at r = 0.3121
(+ E_vf ≤ 0.264, Theorem V) — i.e. UB(1) holds at leading order through 0.3121 even for the worst pointwise sheet geometry.

