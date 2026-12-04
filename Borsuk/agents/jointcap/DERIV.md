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


## 6. Theorem L* (exact first-order coupled event) — PROVED (reduction) + sharpness
Let σ be BALANCED (|d_σ| = 1 needs Σσ = 0) and 𝓕(r) := ∪ {Lens(x,y) : (x,y) a unit chord of C₀ ∩ B̄(0,R) with σ or −σ admissible}, Lens(x,y) := {w ∈ ℝ⁴ : |⟨w − z, d_σ⟩| + |w − z|² ≤ ¾
for z = x and z = y}, and ψ_r(s, ℓ) := σ₂-fraction of the 2-sphere {w : ⟨w,d_σ⟩ = s, |w| = ℓ} lying in 𝓕(r) (degenerate orbit ℓ = |s|: ψ_r(s,|s|) := 1_𝓕(s·d_σ)).
**Theorem L*.** For compact X ⊂ B̄(0,R), diam X ≤ 1, and ANY constant-width-1 completion K of X:
  P(QC₀ holds a unit pair of X with balanced admissible sign σ or −σ) ≤ (1/2π²)∫_{S³} ψ_r(φ_K(d), |m_K(d)|) dd,  hence
  E_bal(X) ≤ 15·(1/2π²)∫_{S³} ψ_r(φ_K, |m_K|).
*Proof.* Suppose QC₀ holds x′, y′ ∈ X, |x′ − y′| = 1, sign σ admissible (after swapping x′,y′ if needed). Put d* = Qd_σ, z = x_K(d*),
z − d* = x_K(−d*) (K3, LAYER §2). x′, y′, z, z − d* ∈ K, diam K = 1, so |z − x′|, |z − y′|, |z − d* − x′|, |z − d* − y′| ≤ 1. In the cell frame
(w := Q⁻¹m_K(d*) = Q⁻¹z − d_σ/2, x = Q⁻¹x′, y = Q⁻¹y′): |w ± d_σ/2 − x|² ≤ 1 ⟺ |w − x|² + ¼ ± ⟨w − x, d_σ⟩ ≤ 1, both signs ⟺
|⟨w−x,d_σ⟩| + |w−x|² ≤ ¾; same for y. (x,y) is a balanced unit chord of C₀ ∩ B̄(0,R). So w ∈ 𝓕(r). Given d* = d, Q⁻¹ restricted to
{Q : Qd_σ = d} is Haar on a coset of O(3) fixing d_σ, so w is uniform on {⟨w,d_σ⟩ = φ_K(d), |w| = |m_K(d)|} (⟨m_K(d),d⟩ = φ_K(d)).
Integrate over d* uniform on S³; 15 events by the S₅-symmetry of (cell, pairing). ∎
**Sharpness (pointwise).** For every w ∈ 𝓕(r) there is an admissible configuration realising it: the 4-point set {x, y, w ± d_σ/2}
has diameter 1 (the lens conditions), so it lies in a constant-width-1 body K (K1), whose d_σ-chord is (w + d_σ/2, w − d_σ/2) by K3;
X = {x, y} ⊂ B̄(0,R) is captured by C₀. Hence no estimate that conditions on d* and uses only K's first-order data at d*
(φ_K(d*), m_K(d*)) — Theorem L, capture2's Theorem V route, M1 — can beat Theorem L*'s integrand pointwise.
Relation to Theorem L: Lens ⊂ {|w − m| ≤ |u − d_σ|/2} (parallelogram, = Lemma M = D4) ∩ {⟨w − x, d⟩ ≥ |w−x|² − ¾ ...} (layer D1); Theorem L
replaces the union over chords by sup ε × sup ρ (the decoupled product).

## 7. Numbers (NUMERICAL; SLSQP membership in 𝓕, fset.py/psi.py; layer-cake LP with tube capacity, bound_star.py)
Exact-chord constants (consts.py, SLSQP sups over balanced chords): ε_D1 = 0.0165/0.0263/0.0331/0.0361/0.0405 and ρ_D4 = 0.158/0.201/0.226/
0.236/0.247 at r = 0.305/0.308/0.3101/0.311/0.3121; ρ_end = max(|x−x₀|,|y−y₀|) (hub-attainable) is within 1.5 % of ρ_D4.
| r | Thm L, exact consts | product event N, Σ-sets (robust, max) | B = L* + tube LP | L* event on Σ (max |c|) | L* event, 5-zero zonal body | true E_Σ (κ=1) |
|---|---|---|---|---|---|---|
| 0.3101 | 17.9 | 0.59 | 1.21 | 0.25 | 0.27 | 0.024 (r = 0.31, ±0.001) |
| 0.3121 | 39.3 | 0.86 | 2.20 | 0.39 | 0.53 | – |
ψ_r: support |s| ≲ 0.03 (r_vf) / 0.035 (0.3121), ℓ ∈ [0.12, 0.34+], max 0.14 / 0.17 (vs product cap ≈ 0.25 at s = 0).
The 5-zero zonal body: h = ½ + φ(θ), φ = −½ + C cos θ on [0, 18°] (vertex), then φ″ + φ = ±½ arcs with zeros at 18°, 54°, 90° (odd
extension), slope g = tan 18°/2 = 0.1625; |φ″+φ| = ½, max|φ′cotθ + φ| = ½ (constant width, exact); |m_K| ≤ 0.17 < s₀ everywhere, so
X = K ∩ B̄(0,R) has NO capturable chord (true E = 0) while its first-order event is 0.27 / 0.53.


## 8. An E₁ = 0 body charged 0.62 at r = 0.3121 by every Theorem-L* bound (PROVED body; NUMERICAL charge)
K_★: h(u) = ½ + φ(u), φ = P/16, P = Re z₁³ + Re z₂³ (z₁ = u₁ + iu₂, z₂ = u₃ + iu₄).
- Constant width 1: P odd ⇒ h(−u) = 1 − h(u). Hess_S P + P·I_T = P_T D²P P_T − 2P·I_T (Euler, degree 3); D²P = blockdiag(D²Re z_j³), blocks
  6[[x_j, −y_j],[−y_j, −x_j]] with eigenvalues ±6|z_j| ≤ 6; |P| ≤ |z₁|³ + |z₂|³ ≤ 1. So ‖Hess_S φ + φ‖ ≤ (6 + 2)/16 = ½ and
  Hess_S h + h ∈ [0, 1]: h is the support function of a convex body of constant width 1.
- No capturable chord: m_K = ∇_Sφ + φu, |∇_S P|² = |∇P|² − 9P², |∇P|² = 9(|z₁|⁴ + |z₂|⁴) ≤ 9, so |m_K|² ≤ (9 − 8P²)/256 ≤ 9/256, |m_K| ≤ 3/16 < √(1/20).
  A unit chord inside a closed cell has |m| ≥ √(1/20) (M1 Lemma C.2). Hence for X_★ = K_★ ∩ B̄(0,R): E₁(X_★) = 0 for every r.
- Theorem L*'s integrand on X_★, counting only directions whose K_★-chord lies in B̄(0,R) (so every completion of X_★ agrees there):
  15·(1/2π²)∫ψ_r(φ, |m_K|) = 0.312 (r = 0.3101), 0.616 ± 0.002 (r = 0.3121) (adv_eval.py; ψ from SLSQP membership, so ψ is a lower
  estimate of the true union). Other E₁ = 0 bodies: 5-zero zonal body 0.27/0.53; Σ-spheres with |c| < s₀: ≤ 0.25/0.39.

## 9. Decision (brief: "can one admissible set saturate the layer and the cap estimate near 0.31?")
- Decoupled (Theorem L's product layer × Lipschitz cap): NO. With exact-chord constants the bound is 17.9 at r_vf; the product event
  itself on the best sets (Σ, robust) is 0.59 (r_vf) / 0.86 (0.3121). The method loses on its own estimates (tube area at the collapsing
  gradient floor g₁ = 0.106, cap g(ρ/s₀) with ρ ≥ s₀), not on any admissible set.
- Coupled first-order (exact joint event 𝓕 = the brief's "coupled balanced estimate"): NOT saturated, but nearly at 0.3121: X_★ (E₁ = 0)
  is charged 0.62 while the VF budget leaves 1 − 0.264 = 0.736 (Theorem V). Provable version (tube capacity): 1.21 at r_vf, 2.20 at
  0.3121 — fails already at r_vf. So no coupled first-order inequality reaching 0.3121 is available from known global tools, and any such
  inequality would have to be sharp to within ×1.2 against an E₁ = 0 set.
- Where the loss is (Σ at r_vf, per unit): truth 0.024 → per-K first-order event ≈ 0.22 (×9: Theorem L* takes the union of lenses over
  ALL captured chords, a single K offers only its 3-dim chord family) → tube capacity ×4.8 → 1.21.
- What a proof beyond 0.3121 needs (either suffices at leading order): (a) a per-K local capture bound Ψ*(s,ℓ) = sup_K P(capture | d*,
  φ_K(d*) = s, |m_K(d*)| = ℓ) ≤ ψ_r/3; or (b) the second-order (area-formula) law of §5 at finite δ: density ∝ ¼ − det A_T ≤ ½, ceiling with
  the tube capacity ≈ 1425δ² ≈ 0.21 at 0.3121. Both are LOCAL kinematic statements about one K's 3-dim chord family.


## 10. One coupled inequality for balanced AND vertex–facet (orchestrator review 2026-12-04_1212)
Theorem L* holds verbatim for the VF family (capture2 §1–3: for r < 0.3125 every unit chord of C₀ is balanced or a σ₁-type chord of one
vertex; d_v = VF rigid direction, 𝓕_vf(r) = ∪ lenses of σ₁-admissible unit chords about d_v; 4 vertices per cell, 20 events). Since both
integrands are functions of the SAME completion data (φ_K(d), |m_K(d)|) at a uniform d ∈ S³:
**Theorem L*_joint (PROVED, same proof).** E₁(X) ≤ (1/2π²)∫_{S³} [15ψ_bal + 20ψ_vf](φ_K(d), |m_K(d)|) dd for every completion K, r < 0.3125.
One layer-cake LP with ONE tube budget per level bounds sup_K of the right side (bound_joint.py; ψ_vf by psi_vf.py, SLSQP):
| r | B_bal | B_vf (separately) | B_joint (one budget) | Theorem V's VF budget (decoupled) |
|---|---|---|---|---|
| 0.308 | 0.66 | 0 (no VF chord, C0) | 0.66 | 0 |
| 0.3101 | 1.21 | 0 | 1.21 | 0 |
| 0.3121 | 2.193 | 0.037 | 2.193 | 0.264 |
Reading: coupling the two families on one K removes the VF cost entirely at first order (ψ_vf lives at ℓ ≈ 0.21–0.29, |s| ≤ 0.006; the
budget is spent where ψ_bal/g peaks, g ≈ 0.15, where ψ_vf = 0). The VF family is not the obstacle; the balanced first-order charge is.
Adversaries, both families at once (forced directions): X_★ 0.62 + 0 (|m_K| ≤ 3/16 < ℓ_min(ψ_vf) ≈ 0.21); Σ-sets ≤ 0.39 + 0.012.
First-order ceiling: B_joint crosses 1 at r₁ ≈ 0.3095 (0.66 at 0.308, 1.21 at 0.3101): with the tube capacity, Theorem L*_joint would
extend UB(1) from 0.3042 to ≈ 0.309 (not certified: needs a certified outer approximation of 𝓕), not to r_vf or 0.3121.

## 11. The missing lemma, stated (per-K local capture)
Ψ*_r(s,ℓ) := sup over admissible (X, K) and d* with φ_K(d*) = s, |m_K(d*)| = ℓ of P_Q(QC₀ holds a balanced unit pair of X | Qd_σ = d*).
Then E₁ ≤ (1/2π²)∫(15Ψ*_bal + 20Ψ*_vf)(φ_K, |m_K|), and with the same tube LP: Ψ* ≤ ψ/2.2 (balanced) gives E₁ < 1 at r = 0.3121
(B_joint = 2.193; VF absorbed). Known: Ψ* ≤ ψ (Theorem L*). ψ is a union over ALL captured chords (7-dim family); one K offers its own
3-dim chord family. NUMERICAL (local_capture*.py): Σ-type field (κ = 0.6, s = 0, r_vf) has per-d* capture 0.015–0.03 vs ψ ≈ 0.135.


**Pointwise optimality of Theorem L* (PROVED + NUMERICAL check).** Every w ∈ 𝓕 is realised by a genuine constant-width body containing
both chords (realisability remark, review_1 PASS), and such a body satisfies every first-order and ODE condition (e.g. the 1-D Hermite
condition |f″+f| ≤ ½ along the great circle through d* and u). Hence no further condition on K's data at d* can shrink 𝓕. Check:
adding the Hermite reachable-set constraint (fset_h.py, 16 support directions) leaves ψ unchanged at r_vf (cmp_h.py:
(s,ℓ) = (0,0.16), (0,0.2236), (0.01,0.2): ratio 1.000). Remaining levers: per-K union (§11) and the global area input.
**Two routes beyond 0.3121 (open, either suffices with VF absorbed):**
(A) per-K local lemma Ψ*_bal ≤ ψ_bal/2.2 (tube capacity kept);
(B) global first-order inequality sup_K (1/2π²)∫(15ψ_bal + 20ψ_vf)(φ_K, |m_K|) < 1 at 0.3121 (tube LP gives 2.19; best known body X_★
gives 0.62, an E₁ = 0 set), i.e. an area bound ≈ 2.2× below the two-sided-ball tube capacity on the ψ-relevant layer.


**Per-K evidence (NUMERICAL, local_capture2.py on AWS, r = r_vf, N = 1000 frames each; exact Lemma-J capture test over the local
K-chord family, grid + Nelder–Mead).** P(capture | d*) for local constant-width fields vs Theorem L*'s ψ at the same data:
| field (κ = (|m|²−s₀²)/δ) | s = φ(d*) | |m(d*)| | P(capture | d*) | ψ_r(s,|m|) | ratio |
|---|---|---|---|---|---|
| Σ (flat, A = 0), κ = 0.6 | 0 | 0.2368 | 0.015 ± 0.004 | ≈ 0.135 | 0.11 |
| Σ, κ = 0.6 | 0.01 | 0.2368 | 0.007 ± 0.003 | ≈ 0.127 | 0.06 |
| Σ, κ = 1 | 0 | 0.2452 | 0.017 ± 0.004 | ≈ 0.130 | 0.13 |
| saddle "Lenz" A = diag(½,−½), κ = 0.6 | 0 | 0.2368 | 0.029 ± 0.005 | ≈ 0.135 | 0.21 |
| saddle A = diag(¼,−¼), κ = 0.6 | 0 | 0.2368 | 0.024 ± 0.005 | ≈ 0.135 | 0.18 |
| saddle A = diag(½,−½), κ = 0.6 | 0.01 | 0.2368 | 0.012 ± 0.004 | ≈ 0.127 | 0.09 |
| saddle A = diag(½,−½), κ = 1 | 0 | 0.2452 | 0.003 ± 0.002 | ≈ 0.130 | 0.02 |
| hub (A = −½I) | 0 / 0.01 | 0.245 / 0.224 | 0.006 / 0 | ≈ 0.13 | 0.05 / 0 |
Saddle/flat = 0.029/0.015 ≈ 1.9, matching the θ-average identity (½)/(¼) = 2 (§4–5) at finite δ (r_vf, √δ ≈ 0.1). Hubs ≈ 0 (density 0).
So the best local field found captures ≤ 0.21 ψ: route (A) needs ≤ 0.45 ψ at 0.3121 (B_joint = 2.19). Not a proof: the sup over all
(rough, global) K of P(capture | d*) is the open per-K lemma; at leading order the area formula with pointwise Jacobian ≤ 1 and
θ-average ≤ ½ (§4) bounds every Lipschitz field by the saddle value.

