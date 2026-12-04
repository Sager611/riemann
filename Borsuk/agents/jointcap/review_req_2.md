# Review request 2 (agent jointcap) — verdict per claim: PASS / PASS WITH FIXES / FAIL, with the exact flaw

Context (proved and reviewed in review_1.md): notation A = sqrtm(G), G = (5I − 𝟙𝟙ᵀ)/4, C₀ = A·ℝ⁴₊ (closed cell), v₀ = A𝟙, σ = (+,+,−,−),
d_σ = Aσ/√5 (unit), R² = r. 𝓕(r) := ∪ Lens(x,y) over unit chords (x,y) of C₀ ∩ B̄(0,R) with σ or −σ admissible (σ ⊙ A⁻¹(x − y) ≥ 0),
Lens(x,y) := {w : |w ± d_σ/2 − z| ≤ 1 for z = x, y}. ψ_r(s,ℓ) := normalised area of {w : ⟨w,d_σ⟩ = s, |w| = ℓ} ∩ 𝓕(r).
**Theorem L* (review_1 PASS with fixes):** for compact X ⊂ B̄(0,R), diam X ≤ 1, any constant-width-1 completion K:
P_Q(QC₀ holds a σ- or −σ-admissible unit pair of X) ≤ (1/2π²)∫_{S³} ψ_r(φ_K(d), |m_K(d)|) dd, φ_K(d) = ⟨m_K(d), d⟩, m_K(d) = midpoint of K's
d-chord; E_bal ≤ 15·that. Proof: w := Q⁻¹m_K(Qd_σ) lies in Lens(Q⁻¹x′, Q⁻¹y′) (diam K = 1); given Qd_σ = d, w is uniform on the orbit sphere.
**Realisability (review_1 PASS):** for w ∈ 𝓕(r) the 4-point set {x, y, w ± d_σ/2} has diameter 1, lies in a constant-width-1 body K (K1),
whose d_σ-chord is (w ± d_σ/2) (K3: a unit segment in a constant-width-1 body is its diametral chord).
Known lemma (M1 Lemma C.2): a unit chord inside a closed cell has |midpoint| ≥ √(1/20).

## Claim C1 (Theorem L*_joint, DERIV.md §10). For r < 0.3125 every unit chord of C₀ ∩ B̄(0,R) is balanced (one of 3 pairings, ± sign)
or a vertex–facet chord (sign pattern ±(+,−,−,−) up to permutation; capture2 §1–3). Let d_v be the VF reference direction (unit chord
direction of the rigid VF chord x_v = ρw₁, y_v = ρ√(2/3)(w₂+w₃+w₄), ρ² = (4−√6)/5), 𝓕_vf(r) := ∪ lenses about d_v of σ₁-admissible unit
chords, ψ_vf its orbit fraction. Then E₁(X) ≤ (1/2π²)∫_{S³}[15ψ_bal + 20ψ_vf](φ_K(d), |m_K(d)|) dd for EVERY completion K (5 cells × 3
pairings, 5 cells × 4 vertices; same proof as L*, applied with d* = Qd_v for the VF events). Point: both families are charged on the SAME K.

## Claim C2 (class 𝓡 and ball-jet realisability, DERIV.md §12). Region rule = a valid implication "QC₀ holds a σ-admissible unit pair of
X ⇒ Q⁻¹m_K(d*) ∈ N_r(φ_K(d*), J_K(d*))", d* = Qd_σ, J = any finite jet of h_K at d*, integrated over d* and then bounded with any global input.
Claim: for w ∈ int 𝓕(r) the realising body can be chosen to coincide with B̄(w,½) near w ± d_σ/2 [Y := {x,y} ∪ (B̄(w,½) ∩ U±), U± small
neighbourhoods of w ± d_σ/2; diam Y ≤ 1 by the strict lens inequalities; complete Y (K1); for u near d_σ, w ± u/2 ∈ Y at distance 1 ⇒ m_K(u) = w (K3),
so h_K(u) = ⟨w,u⟩ + ½ near ±d_σ: the ball jet]. Hence every valid N contains int 𝓕(r) × {ball jet}, and every 𝓡-bound for a set X whose
completions all have the ball jet with m_K ≡ c on an open set D of directions is ≥ 15·(1/2π²)∫_D ψ_r(⟨c,d⟩, |c|) dd (boundary of 𝓕 within an
orbit sphere is null for the certified cells: finitely many sphere–sphere intersections).

## Claim C3 (Theorem B, DERIV.md §12, CERTIFIED). r = 79/250, |c| = 3/25, X_c := B̄(c,½) ∩ B̄(0,R), b := r − ¼ − |c|² = 129/2500.
(i) E₁(X_c) = 0: a unit pair of X_c ⊂ B̄(c,½) is antipodal on ∂B(c,½), midpoint c, |c|² = 0.0144 < 1/20, contradiction with C.2.
(ii) D := {d : |⟨c,d⟩| < b}: c ± d/2 ∈ X_c (|c ± d/2|² = |c|² ± ⟨c,d⟩ + ¼ ≤ r), distance 1 ⇒ every completion K has m_K(d) = c on D (K3).
(iii) 15·(1/2π²)∫_D ψ_r(⟨c,d⟩,|c|) dd ≥ 1.0840 (certificate C4). Conclusion: every 𝓡-bound (Theorem L, L*, L*_joint, any LP on top) is > 1 on
an admissible set with E₁ = 0, at r = 0.316; ψ_r and b are nondecreasing in r, so also for every r ≥ 0.316. (At r = 0.317: ≥ 1.7517.)

## Claim C4 (certificate soundness, cert_verify.py — trusted part; the float search cert_barrier.py is untrusted).
Input: witness cells [s_lo,s_hi,t_lo,t_hi,p_lo,p_hi, s_w, t_w] (floats exact, s_w, t_w rational 4-vectors; x = A s_w, y = A t_w).
Frame (orthonormal, verified: |Aσ|² = σᵀGσ = 5, |A𝟙|² = 1, |A(e₁−e₂)|² = 5/2, all cross products 0): coordinates of x: (s_wᵀGσ/√5, s_wᵀG𝟙,
s_wᵀG(e₁−e₂)/√(5/2), s_wᵀG(e₃−e₄)/√(5/2)) computed exactly then as mpmath intervals. w = s d + ρ(cos t v₀ + sin t(cos p e₁ + sin p e₂)), ρ = √(ℓ² − s²).
Checks per cell: (E) exact: s_w, t_w ≥ 0; s_wᵀGs_w ≤ r; t_wᵀGt_w ≤ r; σ ⊙ (s_w − t_w) ≥ 0; (s_w − t_w)ᵀG(s_w − t_w) ≥ 1. (I) interval (40 digits):
upper end of (w₀ ± ½ − z₀)² + Σ_{i≥1}(w_i − z_i)² ≤ 1 for z = x, y and both signs, with s, t, p ranging over the cell. (G) 0 ≤ s_lo < s_hi ≤ b,
s_hi < ℓ, 0 ≤ t_lo < t_hi ≤ π, 0 ≤ p_lo < p_hi ≤ π/2. (D) cells of a row pairwise interior-disjoint; rows disjoint.
Soundness argument: y′ := x + (y − x)/|y − x| (|x − y| ≥ 1) is in C₀ ∩ B̄(0,R) (convexity), (x, y′) is a σ-admissible unit chord (x − y′ is a
positive multiple of x − y), and y′ ∈ [x,y] lies in the convex set {z : |w ± d/2 − z| ≤ 1}; so every w in the cell is in Lens(x,y′) ⊂ 𝓕(r).
ψ_r(s,ℓ) ≥ (1/π)·Σ_row area(cell) for every s in the row: quadrant symmetry (coordinate swaps (12) and (34) are isometries of ℝ⁴ commuting with
A, fixing C₀, B̄(0,R), d_σ, v₀ and σ, sending e₁ ↦ −e₁, resp. e₂ ↦ −e₂), area element sin t dt dp, sphere area 4π. ψ_r(−s,ℓ) = ψ_r(s,ℓ) by the swap
(13)(24) (d_σ ↦ −d_σ, σ ↦ −σ, Lens invariant under d ↦ −d). ⟨ĉ,d⟩ for d uniform on S³ has density (2/π)√(1 − x²) on [−1,1] (decreasing in |x|),
so mass(±[x₁,x₂]) ≥ 2·(2/π)(x₂ − x₁)√(1 − x₂²), x = s/ℓ. charge ≥ 15·Σ_rows mass·ψ_low. Output: 4189/4189 cells verified, charge ≥ 1.084058.

## Claim C5 (labels). NUMERICAL only (not proofs): ψ values from SLSQP membership (lower estimates of 𝓕); B_joint and the tube LP (0.66 /
1.21 / 2.19 at r = 0.308 / 0.3101 / 0.3121; volume-coupled LP 0.656 / 1.170 / 1.888); first-order ceiling r₁ ≈ 0.3095; adversary charges
(X_★ 0.62 at 0.3121; X_c crossing ≈ 0.3155). Is anything stated as PROVED/CERTIFIED that is only numerical?

Write the verdicts (one paragraph per claim, flaws exact, fixes concrete) to Borsuk/agents/jointcap/review_2.md.

