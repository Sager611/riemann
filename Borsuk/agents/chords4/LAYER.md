# LAYER.md — joint compatibility gives a δ² law near r = 3/10: the layer theorem (agent a research track, 3 Dec 2026)

**TL;DR.** (1) PROVED + certified: joint compatibility of all near-diameter chords (= the constant-width completion, a second-order
law |f″ + f| ≤ 1/2 for φ = h_K − 1/2) yields a δ² law E₁ ≤ 54,300δ² (δ ≤ 0.0042) and UB(1)/PCF for r ≤ 0.3042 (M1: 0.302), with an
explicit margin T = √0.999 for r ≤ 0.3038 (M1-T: 0.301). (2) PROVED: the balanced-sign capture step (M1's Lemma C) that all these union bounds use
fails by r_vf = (4 − √6)/5 ≈ 0.3101 (vertex–facet unit chords appear in a cell), so no union bound built on it — and no δ²-law
mechanism of this kind — reaches Open4's interior without a second capture family. (3) NUMERICAL: contact-type hubs are δ^{5/2} below r_vf and pick up ≈ 170(r − r_vf)² above it; on the project's strongest Open4
adversaries ≈ 30 % of bad cells at r ≥ 1/3 are bad only through vertex–facet chords.

Labels: PROVED (paper proof below + interval certificate `layer_bound.py`), CERTIFIED, NUMERICAL, HEURISTIC.
Review: fresh reviewer 2026-12-03 ≈17:14 UTC (review_layer_1.md): A, B, C PASS; D, E, F PASS WITH FIXES (L_s is a subset of a C^{1,1}
surface, not a surface; monotone choice of ρ₀; directed rounding in displays) — all applied below. Overall PASS WITH FIXES.
Second fresh review ≈17:57 UTC (review_layer_2.md) of §10 (E_T), Corollary L2 and the DFS certifier: A, B, C PASS WITH FIXES (decimal
floors, T ≈ 0.99950 not equality, asserted decimal ceilings) — applied. Third fresh review ≈18:05 UTC (review_layer_3.md) of §12
(Proposition VF): PASS WITH FIXES (scope of the consequence, wording of the converse) — applied.
Setting and notation as in agents/ub/M1.md: v₀..v₄ ∈ ℝ⁴ unit, ⟨vᵢ,vⱼ⟩ = −1/4; closed cells C_k = {z : ⟨z,v_k⟩ ≥ ⟨z,vⱼ⟩ ∀j};
Q Haar on O(4); E₁(X) = Σ_k P_Q(QC_k contains x, y ∈ X with |x − y| = 1); X ⊂ B̄(0,R) compact, diam X ≤ 1, R² = r = 3/10 + δ,
δ > 0 (0 need not be the circumcentre). s₀ = √(1/20), λ = 1/√5, rigid chords d_σ = λAσ, m₀ = s₀v₀ (M1 Lemma C).

## 1. Statement
**Theorem L (PROVED; constants certified).** For 0 < δ ≤ 0.0042 and every compact X ⊂ B̄(0,R) with diam X ≤ 1:
  E₁(X) ≤ 30 ε g(ρ₁/s₀) / (g₁ F(ρ₀)),
  g(x) = (1 − √(1 − x²))/2,  F(ρ) = ρ + sin(2ρ)/2 − cot²ρ·(ρ − sin(2ρ)/2),  tan ρ₀ ≤ g₁/(1/2 + ε),
with ε (layer half-width), ρ₁ (cap radius), g₁ (gradient floor) the suprema/infima of §3 over M1's Lemma-C feasible set.
| δ | r | ε ≤ (= ·δ) | ρ₁ ≤ | g₁ ≥ | ρ₀ | F(ρ₀) ≥ | area ≤ 2π²/F | cap g ≤ | E₁ ≤ | E₁/δ² ≤ |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.002 | 0.302 | 0.006694 (3.35) | 0.100076 | 0.177846 | 0.33756 | 0.446604 | 44.20 | 0.052871 | **0.133676** | 33,420 |
| 0.003 | 0.303 | 0.010151 (3.38) | 0.122614 | 0.167058 | 0.31646 | 0.419093 | 47.10 | 0.081874 | **0.356091** | 39,566 |
| 0.004 | 0.304 | 0.014296 (3.57) | 0.141636 | 0.154077 | 0.29108 | 0.385888 | 51.16 | 0.113093 | **0.815760** | 50,985 |
| 0.0042 | 0.3042 | 0.015234 (3.63) | 0.145145 | 0.151201 | 0.28544 | 0.378504 | 52.16 | 0.119651 | **0.955463** | 54,165 |
| 0.0043 | 0.3043 | 0.015718 (3.66) | 0.146868 | 0.149726 | 0.28255 | 0.374716 | 52.68 | 0.122973 | 1.033507 (no) | 55,896 |
(cert_rows.out: `uv run --no-project --with mpmath python layer_bound.py 2 1000 3 1000 4 1000 42 10000 43 10000`, 581 s. Upper bounds
displayed rounded up, lower bounds rounded down (reviewer fix F); ρ₀ is the chosen radius, verified tan ρ₀ ≤ g₁/(1/2 + ε) in interval
arithmetic; the claim E₁ < 1 is the boolean test E.b < 1 on the interval upper end (E_lt_1=True). Lemma-C hypotheses certified at every
row: inf margin ≥ 0.0740, inf(p_min − 2b/p_min) ≥ 0.3254 at δ = 0.0043.)
**Corollary L1 (PROVED).** UB(1) for every compact X of diameter ≤ 1 inside a ball of squared radius ≤ 0.3042 (any centre):
E₁ ≤ 0.9555 < 1, so some rotation of the central regular-simplex fan has no closed cell containing two points of X at distance 1.
Before: r ≤ 0.302 (M1, E₁ ≤ 0.9957). Consequences as for M1 (contact-free, all rows): PCF on [0.301, 0.3042], hence by L14 a
uniform margin and Open3, Open4, Open5 below r = 0.3042 (the margin is non-explicit: Theorem L is a T = 1 statement).
**Corollary L2 (δ² law, PROVED; certificate delta2.out; review_layer_2.md PASS WITH FIXES, applied).** For all 0 < δ ≤ 0.0042 and all such X:
  E₁(X) ≤ 54,300 · δ²   (asserted in interval arithmetic; the computed enclosure gives C ≤ 54,246.7).
Proof: g(x) = x²/(2(1 + √(1 − x²))) ≤ x²/(2(1 + √(1 − x_max²))) for x ≤ x_max; with ε ≤ (sup ε/δ)·δ, ρ₁² ≤ (sup ρ₁²/δ)·δ and g₁, F(ρ₀)
at δ_max (monotone, §6): E₁ ≤ 30 (sup ε/δ)(sup ρ₁²/δ) δ² / (2 s₀² (1 + √(1 − x_max²)) g₁(δ_max) F(ρ₀(δ_max))). The two suprema over
δ ∈ (0, 0.0042] are certified with δ as a fourth interval variable and the Lemma-C variables rescaled (a, b, c) = δ(a′, b′, c′),
a′ + b′ + c′ ≤ 4, every quantity written without division by δ (`quantities_scaled`): sup ε/δ ≤ 3.63067, sup ρ₁²/δ ≤ 5.01853,
x_max ≤ 0.64911, g₁ ≥ 0.15120, F ≥ 0.37850; Lemma-C hypotheses on the whole range: margin ≥ 0.0725, p_min − 2b/p_min ≥ 0.3135.
(The unscaled feasible domains are nested in δ, so the cap radius, gradient floor and tube radius certified at δ_max are valid for every
smaller δ — no monotonicity of optimizer outputs is needed; the code asserts C.b ≤ 54,300 in interval arithmetic.)
M1's bound is first order (≈ 470δ, Remark 3 there); here the exponent is 2. Observed sup ≈ 250–365δ² (TL.md §2): C is ×150–200 too large.

## 2. Joint compatibility = constant-width completion (PROVED; two classical inputs)
(K1) [classical; Eggleston, *Convexity* (1958) §7.5; Chakerian–Groemer survey (1983)] Every set of diameter ≤ 1 lies in a convex
body K of constant width 1: h(u) + h(−u) = 1 (h = support function of K, u ∈ S³).
(K2) Support points are unique. If x, x′ ∈ K attain h(u) and y ∈ K attains h(−u), then |x − y| ≥ ⟨x − y, u⟩ = h(u) + h(−u) = 1 ≥ |x − y|,
so x − y = u; likewise x′ − y = u, hence x = x′ =: x(u), and x(u) − x(−u) = u.
(K3) Unit chords of X are chords of K. If x, y ∈ X, |x − y| = 1, u = x − y: 1 = ⟨x − y, u⟩ ≤ h(u) + h(−u) = 1, so x = x(u), y = x(−u).
(K4) m(u) := (x(u) + x(−u))/2 is ½-Lipschitz on S³ (M1's Lemma M applied to K, diam K = 1).
(K5) φ(u) := h(u) − 1/2 = ⟨m(u), u⟩ (since h(u) = ⟨x(u), u⟩) is odd. [classical; Schneider, *Convex Bodies* (2014) Cor. 1.7.3]
h is differentiable at u with ∇h(u) = x(u) because the support set is the point x(u). So for every unit-speed great circle γ,
f = φ∘γ is C¹ with f′ = ⟨x(γ), γ′⟩ = ⟨m(γ), γ′⟩ (γ ⊥ γ′), f′ is Lipschitz, and a.e.
  f″ = ⟨(m∘γ)′, γ′⟩ + ⟨m(γ), γ″⟩ = ⟨(m∘γ)′, γ′⟩ − f,  |(m∘γ)′| ≤ 1/2 by (K4):
  **(ODE)  |f″ + f| ≤ 1/2 a.e. along every great circle.**  Spherical gradient ∇φ(u) = m(u) − φ(u)u, |∇φ|² = |m|² − φ².
(ODE) is the second-order form of joint compatibility (Lemma G of ub/MACHINERY §7 for all pairs of K's chords); TL (cap2) is its
first-order shadow. Only (K4) and (ODE) are used below.

## 3. Capture puts the rigid direction into the δ-layer of φ (Lemma D; PROVED)
Let QC₀ contain x, y ∈ X, |x − y| = 1. M1's Lemma C (applied to Q⁻¹x, Q⁻¹y; its hypotheses are certified) gives, after possibly
swapping x and y, a pairing σ (Σσ = 0) and Lemma-C variables (a, b, c) of the chord (a = |p°|², b = s·t, c = (4/5)q̄², μ_k = min(s_k,t_k))
with |u − d*| ≤ Ω, |m − m*| ≤ τ, where d* = Qd_σ, m* = Qm₀, u = x − y, m = (x + y)/2, a + b + c + 4|φ_u| ≤ K = 4δ, φ_u = ⟨m, u⟩.
(D1) φ(d*) ∈ [⟨m,d*⟩ − |u − d*|²/4, ⟨m,d*⟩ + |u − d*|²/4].  *Proof.* h(d*) ≥ ⟨x,d*⟩, and h(d*) = 1 − h(−d*) ≤ 1 + ⟨y,d*⟩; insert
x = m ± u/2 and ⟨u,d*⟩ = 1 − |u − d*|²/2. ∎
(D2) ⟨m, d*⟩ = (5λ/8)(σ·p°)  (cell frame: m = Ap/2, d_σ = λAσ, pᵀGσ = (5/4)p°·σ).
(D3) Exact identity (Σσ = 0; checked to 4e−16 by check_identity.py):
  φ_u = (3/4)p̄(σ·p°) + (5/8)Σσ_k(p°_k)² − (1/4)p̄(σ·μ) − (5/4)Σσ_k p°_k μ_k,
  hence |σ·p°| ≤ (4/(3p̄))[(K − a − b − c)/4 + (5/8)a + (p̄/4 + (5/4)√(3a/4))Σμ]   (|p°_k| ≤ √(3a/4), Σμ ≤ musum of M1).
  So |φ(d*)| ≤ **ε := sup [Ω²/4 + (5λ/8)·(bound on |σ·p°|)]**.
(D4) |m(d*) − m*| ≤ |m(d*) − m(u)| + |m − m*| ≤ Ω/2 + τ, sup =: **ρ₁** (m(u) = m by (K3); (K4)).
(D5) |∇φ(d*)|² = |m(d*)|² − φ(d*)² ≥ (|m| − Ω/2)² − ε², |m|² = 1/20 + (a + b + c)/4 (M1 slack identity); inf =: **g₁²**.
So: cell 0 of QF bad via σ ⇒ d* ∈ W := {d ∈ S³ : |φ(d)| ≤ ε, |∇φ(d)| ≥ g₁} and |m* − m(d*)| ≤ ρ₁.

## 4. Probability (PROVED)
d* = Qd_σ is uniform on S³ and, given d*, m*/s₀ is uniform on the unit sphere of d*^⊥ (M1 Lemma K). As m* ⊥ d*,
|m* − Pm(d*)| ≤ |m* − m(d*)| ≤ ρ₁ (P = projection to d*^⊥); M1's cap lemma gives P(· | d*) ≤ g(ρ₁/s₀) (ρ₁ < s₀ certified). W and m(d*)
are invariant under d* ↦ −d* (φ odd), so each cell has 3 events (unordered pairings):
  E₁(X) ≤ 15 · g(ρ₁/s₀) · vol(W)/(2π²).

## 5. Volume of the layer: coarea + tubes (PROVED)
Coarea (φ Lipschitz, |∇φ| ≥ g₁ on W): vol(W) = ∫_{−ε}^{ε} ∫_{W∩φ⁻¹(s)} |∇φ|⁻¹ dH² ds ≤ (2ε/g₁) · sup_{|s|≤ε} H²(L_s),
L_s := φ⁻¹(s) ∩ {|∇φ| ≥ g₁}: a closed subset of the regular level surface φ⁻¹(s) ∩ {∇φ ≠ 0}, which is locally C^{1,1} (implicit
function theorem; ∇φ Lipschitz); L_s itself need not be a surface. The area formula below is applied in countably many C^{1,1} charts
restricted to L_s, where the unit normal n = ∇φ/|∇φ| is Lipschitz (|∇φ| ≥ g₁).
**Lemma B (two-sided balls).** u ∈ φ⁻¹(s), ∇φ(u) ≠ 0, n = ∇φ/|∇φ|, 0 < ρ < π/2, tan ρ ≤ |∇φ(u)|/(1/2 + |s|). Then φ > s on the open
geodesic ball B(exp_u(ρn), ρ) and φ < s on B(exp_u(−ρn), ρ).
*Proof.* Let w be in the first ball, ℓ = dist(u,w) ∈ (0, 2ρ), γ the unit-speed geodesic from u to w, θ = ∠(γ′(0), n). By the spherical
law of cosines, w ∈ B(exp_u(ρn), ρ) ⟺ cos θ > cot ρ · tan(ℓ/2). f = φ∘γ has f(0) = s, f′(0) = |∇φ(u)| cos θ, f″ + f ≥ −1/2 (ODE).
Sturm comparison with y″ + y = −1/2, same initial data (z = f − y: z(t) = ∫₀ᵗ sin(t − τ)(z″ + z)(τ)dτ ≥ 0 for t ≤ π) gives
f(ℓ) − s ≥ (s + 1/2)(cos ℓ − 1) + |∇φ| cos θ sin ℓ = sin ℓ [|∇φ| cos θ − (s + 1/2) tan(ℓ/2)] > sin ℓ tan(ℓ/2)[|∇φ| cot ρ − (s + 1/2)] ≥ 0.
The second ball: f″ + f ≤ 1/2, same argument. ∎  (Sharp: the star's 30°-spheres at r = 1/3 have |∇φ| = 1/√12 and cot 30° = (1/2)/|∇φ|.)
**Lemma T (tube).** If 0 < ρ₀ < π/2, tan ρ₀ ≤ g₁/(1/2 + ε) and |s| ≤ ε, then H²(L_s) ≤ 2π²/F(ρ₀).
*Proof.* By Lemma B every u ∈ L_s has open balls of radius ρ₀ tangent at u on both sides, free of φ⁻¹(s).
(i) E(u,t) = cos t·u + sin t·n(u) is injective on L_s × (−ρ₀, ρ₀): if E(u,t) = E(u′,t′) = z with u ≠ u′ and |t| ≤ |t′|, the ball
B(z, |t′|) lies in the ρ₀-ball tangent at u′ on the side of t′ (triangle inequality); if |t| < |t′| it contains u ∈ φ⁻¹(s), impossible;
if |t| = |t′| then dist(u, centre) < ρ₀ unless u = u′ (equality in the triangle inequality forces u onto the geodesic through z and
the centre, i.e. u = u′). u = u′ forces t = t′.
(ii) The tangent balls exclude the whole level set φ⁻¹(s), so at a.e. point of the regular surface (in particular a.e. point of
L_s) the principal curvatures satisfy |κᵢ| ≤ cot ρ₀, and the Jacobian of E is
Πᵢ(cos t − κᵢ sin t) ≥ (sin(ρ₀ − |t|)/sin ρ₀)² > 0.
(iii) Area formula: 2π² ≥ vol E(L_s × (−ρ₀,ρ₀)) = ∫_{L_s} ∫_{−ρ₀}^{ρ₀} [cos²t − (κ₁+κ₂) sin t cos t + κ₁κ₂ sin²t] dt dH²
= ∫_{L_s} [(ρ₀ + sin 2ρ₀/2) + κ₁κ₂(ρ₀ − sin 2ρ₀/2)] dH² ≥ F(ρ₀) H²(L_s), since κ₁κ₂ ≥ −cot²ρ₀. ∎
F is increasing on (0, π/2): F′(ρ) = 2 cot ρ csc²ρ (ρ − sin ρ cos ρ) > 0.

## 6. Assembly and monotonicity
E₁ ≤ 15 g(ρ₁/s₀) (2ε/g₁)(2π²/F(ρ₀))/(2π²) = 30 ε g(ρ₁/s₀)/(g₁ F(ρ₀)).  ∎ (Theorem L)
Monotone in δ with the choice ρ₀ = arctan(g₁/(1/2 + ε))·(1 − 10⁻¹²) made in layer_bound.py: the feasible set and (K − a − b − c)
grow with δ, so ε, ρ₁ increase and g₁, ρ₀, F(ρ₀) decrease (an arbitrary admissible ρ₀ need not be monotone). Corollary L1 needs no
monotonicity: a set in a smaller ball lies in the ball of squared radius 0.3042.

## 7. Falsification and sharpness (NUMERICAL; falsify_layer.py, fals_0004.out)
- Lemma D at δ = 0.004 (SLSQP, 120 starts per pairing, exact unit chords of C₀ ∩ B̄(0,R)): max |⟨m,d⟩| + |u − d|²/4 = 3.31δ vs certified
  ε = 3.57δ; max (|m − m₀| + |u − d|/2) = 0.141635 = ρ₁ (attained); min (|m| − |u − d|/2) = 0.1615 ≥ 0.1547. The cell-geometry
  constants are sharp to 8 %.
- Theorem L on the Σ-sphere X = B̄(c,½) ∩ B̄(0,R) (completion B̄(c,½), φ = ⟨c,·⟩), 3,000 rotations × 3 radii |c|² ∈ {0.05, 0.051, 0.052}:
  every captured cell has |φ(d*)| ≤ 0.0045 ≤ ε and |m* − c| ≤ 0.043 ≤ ρ₁ (0 violations); E₁ ≈ 0, 21δ², 63δ².

## 8. What the constant loses (why ×100–200) and what would remove it
Per factor at δ = 0.004 against the Σ-sphere (exact area 4π, |∇φ| = s₀): area bound 51.2 vs 12.6 (two-sided tube packing permits
three sheets; the star at 0.3 has 16.8); gradient floor g₁ = 0.154 vs s₀ = 0.224 (d* sits up to Ω/2 off the captured chord);
layer ε = 3.57δ vs observed 1.1δ; cap ρ₁ = 0.142 vs observed 0.043 (cap probability ×10). The product structure (layer × cap)
ignores that a deep layer position and a far cap position need different slides (α, β) of the captured chord.

## 9. Leading-order structure: hub sheets are δ^{5/2}, two-moving-endpoint sheets are δ² (NUMERICAL + HEURISTIC; struct_exp.py,
## struct_scan.py, struct_scan.out)
Two test families whose capture depends on ONE point of S³ (both are rotation-invariant about a point), so E₁ = 5·P(point ∈ Good) is a
3-dim integral (sampled in caps around the cell-0 targets; capture decided exactly: LP-vertex enumeration resp. face enumeration):
| δ | 0.0005 | 0.001 | 0.002 | 0.004 | 0.008 | 0.016 | 0.032 |
|---|---|---|---|---|---|---|---|
| star (hub p on S(0,R), partners S(p,1) ∩ B̄(0,R)): E₁/δ^{5/2} | 644 | 594 | 638 | 625 | 598 | 759 | 1631 |
| same: E₁/δ² | 14.4 | 18.8 | 28.5 | 39.5 | 53.5 | 96.0 | 292 |
| Σ-sphere B̄(c,½) ∩ B̄(0,R), |c|² = 1/20 + κδ: E₁/δ² (δ = 0.002 / 0.008) | κ = 0.1: 42 / 35 | 0.25: 93 / 82 | 0.4: 127 / 126 | 0.55: 161 / 158 | 0.7: 203 / 176 | 0.85: 227 / 212 | |
- The hub family scales as δ^{5/2} (E₁/δ^{5/2} ≈ 600–640 on [0.0005, 0.008]); the Σ family as δ² (coefficient 35–230, increasing in κ;
  cap2 measured 230–252 for the internally tangent ball, κ → 1).
- Mechanism (HEURISTIC, matches the data): for a hub sheet (x(u) ≡ p: the second fundamental structure A = dm = −I/2) the cell captures
  iff the hub lands within O(δ) of an edge arc of length O(√δ) of the cell's spherical tetrahedron — codimension 2 in S(0,R):
  P ~ δ²·√δ. For a Σ sheet (A = 0, both endpoints move) the centre must land in a 2-disc of radius O(√δ) thickened by O(δ): P ~ δ².
  In general the leading coefficient carries the factor |det(A_T − J_θ/2)| (A_T = restriction of dm to the sheet, J_θ the reflection
  coupling the two slides of the captured chord, u − d* = αe₁ − βe₂, 2(m − m*) = αe₁ + βe₂), which vanishes for hubs (A_T = ∓I/2).
- Consequences. (a) Q2's δ² coefficient near r = 3/10 is carried by sheets on which BOTH chord endpoints move; contact stars (hubs) are
  lower order — at r = 1/3 they still give half of E₁(X₀) because √δ ≈ 0.18 there. (b) Theorem L's decoupled bound charges every sheet
  with the worst layer (hub-type: ε ≈ 3.6δ) AND the worst cap (attained by hub-type sheets, ρ₁ = τ + Ω/2), although hub sheets are
  δ^{5/2}: on the Σ-sphere the layer is ×3 and the cap probability ×4.5 too large (fals_0004.out: |φ(d*)| ≤ 1.1δ, |m* − c| ≤ 0.043).
- Ceiling of the decoupled method (HEURISTIC use of certified constants; ceiling.py, ceiling.out): give the method the EXACT
  zero-set area A of a star-type body (≈ 16.9 near r = 0.306, against the tube bound 51–66) and the ideal gradient s₀. Its value
  V = 15·g(ρ₁/s₀)·2εA/(s₀·2π²) is 0.546 / 0.920 / 1.703 at δ = 0.006 / 0.007 / 0.008 (one great sphere, A = 4π: 0.406 / 0.684 / 1.266),
  crossing 1 at r ≈ 0.307. The cell constants degrade fast once Lemma C's neighbourhood stops being small (ε = 4.3δ → 5.4δ,
  ρ₁ → s₀: cap 0.18 → 0.34). So no sharpening of the area lemma alone takes the layer × cap product past r ≈ 0.31; a route to
  r ≈ 0.35 needs the joint (kinematic) density of (d*, m*) per sheet type AND a replacement for Lemma C beyond δ ≈ 0.007.

## 10. Explicit margin: the E_T version (PROVED; certificate cert_T999.out; review_layer_2.md PASS WITH FIXES, applied)
For chords of length ℓ ∈ [T, 1] (L = ℓ² ∈ [T², 1]) only three lines of §3 change; §4–§6 are unchanged (they concern K):
- (*) of M1: a + b + c + 4|φ_u| ≤ K(L) = 4δ + (6/5)(1 − L), |m|² = L/20 + (a + b + c)/4, p̄² = L/5 − a/4 + b + c (M1 Lemma C, any T).
- (D1′) ⟨u, d*⟩ = (L + 1 − |u − d*|²)/2, so φ(d*) ∈ [⟨m,d*⟩ − (1 − L)/4 − |u − d*|²/4, ⟨m,d*⟩ + (1 − L)/4 + |u − d*|²/4];
  ε_T := sup[Ω²/4 + (1 − L)/4 + (5λ/8)·(bound on |σ·p°|)] (D2, D3 are algebraic identities, valid for any chord).
- (D4′) Lemma M for one chord of length ℓ and K's unit chord in direction d*: 2|m − m_K(d*)|² + |u + d*|²/2 ≤ 2 and
  |u + d*|² = 2L + 2 − |u − d*|² give |m − m_K(d*)|² ≤ (1 − L)/2 + |u − d*|²/4; ρ₁ := sup[τ + √((1 − L)/2 + Ω²/4)],
  g₁² := inf[(|m| − √((1 − L)/2 + Ω²/4))²] − ε_T².
Then E_T(X) := Σ_k P(QC_k holds x, y ∈ X with |x − y| ≥ T) ≤ 30 ε_T g(ρ₁/s₀)/(g₁ F(ρ₀)); if this is < 1, some rotation has every
closed cell meeting X in a compact set of diameter < T: five parts of diameter < T — an EXPLICIT uniform margin 1 − T (as M1-T).

**Certified (cert_T999.out; T² = 999/1000, T = √0.999 ≈ 0.99950).** Four-variable feasible set (a, b, c, L), certified by depth-first
verification (`certify`/`dfs_verify` in layer_bound.py: every box is split until its interval enclosure decides "quantity ≤ target"
(resp. ≥); targets come from sampling and are raised past any undecided tiny box; only a fully successful run is used):
| δ | r | ε_T ≤ | ρ₁ ≤ | g₁ ≥ | F(ρ₀) ≥ | cap ≤ | E_T ≤ |
|---|---|---|---|---|---|---|---|
| 0.003 | 0.303 | 0.011571 | 0.132492 | 0.159523 | 0.400545 | 0.097223 | **0.528162** |
| 0.0035 | 0.3035 | 0.013665 | 0.141709 | 0.153410 | 0.384769 | 0.113228 | **0.786334** |
| 0.0037 | 0.3037 | 0.014560 | 0.145235 | 0.150674 | 0.377733 | 0.119824 | **0.919551** |
| 0.0038 | 0.3038 | 0.015030 | 0.146969 | 0.149290 | 0.374161 | 0.123171 | **0.994218** |
| 0.0039 | 0.3039 | 0.015504 | 0.148605 | 0.147896 | 0.370562 | 0.126392 | 1.072665 (no) |
Lemma-C hypotheses certified at every row (inf margin ≥ 0.07248, inf(p_min − 2b/p_min) ≥ 0.31327). The row δ = 0.0038 is asserted
in interval arithmetic: E.b ≤ 0.994218 (`layer_bound.py T 999 1000 38 10000 claim 994218 1000000`).
Cross-check of the DFS path at T = 1: δ = 0.004 gives E₁ ≤ 0.81943 (heap B&B: 0.81576), δ = 0.0042 gives 0.95948 (0.95546) — the
DFS targets carry a relative margin of 10⁻³.
**Corollary L3 (explicit uniform margin).** Every compact set of diameter ≤ 1 inside a ball of squared radius ≤ 0.3038 splits into five
parts of diameter < √0.999 ≈ 0.99950: a rotation of the central fan with no closed cell holding a pair at distance ≥ T exists; each
nonempty closed cell ∩ X is compact, attains its diameter, hence has diameter < T; ties are assigned to one cell.
Before: r ≤ 0.301 at the same T (M1-T). This is the form FiniteMargin / the Lean bridge consumes (no compactness argument needed).


## 11. Where the remaining gap sits: sheet type × area on the eikonal zero set (HEURISTIC; leads, not claims)
- On a capturable piece of the zero set Z = {φ = 0} the midpoint is m = ∇φ and |m|² ∈ [1/20, 1/20 + δ]; as δ → 0 the δ²-relevant pieces
  are EIKONAL: |∇φ| ≡ s ≈ s₀ on Z. Then ∇φ = s·n (n the unit normal of Z in S³) and the second-order structure on Z is fixed by the
  curvature of Z: A_T = (dm)|_{TZ} = −s·S_Z (S_Z the shape operator). Examples: great sphere (Σ-sheet) S = 0 ⇒ A_T = 0; sphere of radius
  ρ with cot ρ = 1/(2s) (hub sheet; the star's 30°-spheres at r = 1/3, 24.1° at r = 0.3) ⇒ A_T = −I/2, the extreme allowed by (ODE).
- The leading capture density of a sheet carries |det(A_T − J_θ/2)| (§9): 0 for hubs, 1/4 for Σ-sheets, average 1/2 for the
  "Lenz type" A_T = −J₀/2, i.e. a MINIMAL zero set with principal curvatures ±1/(2s) ≈ ±2.24. Exact Lenz sheets (two orthogonal
  circles with all cross distances 1) cannot be eikonal on a 2-dim patch (their midpoints fill a torus on a sphere of radius 1/2), so
  large-area worst-type sheets seem excluded by a global constraint: Gauss–Bonnet on Z (∫(1 + κ₁κ₂) dA = 2πχ) couples negative
  κ₁κ₂ to genus, and the tube capacity (Lemma T) caps the area. A proof of Q2 at leading order would be: (i) the per-sheet density
  κ(S_Z) (computable), (ii) sup over closed eikonal C^{1,1} surfaces with the two-sided-ball radius arctan(2s) of ∫_Z κ(S_Z) dA.
  Observed: the Σ-sphere's ≈ 230–252δ² is the largest δ² coefficient seen at small δ; hubs are δ^{5/2}.
- Beyond δ ≈ 0.007 the obstacle is different: Lemma C's capture neighbourhood is no longer small (ε, ρ₁ blow up), and by
  r_vf ≈ 0.3101 its balanced-sign step fails outright (§12): the δ-expansion cannot reach the window's interior (r ≈ 0.35).
## 12. Balanced-sign capture fails by r_vf = (4 − √6)/5 ≈ 0.310102 (PROVED, elementary; vf_check.py; review_layer_3.md PASS WITH FIXES)
**Proposition VF.** For every R with R² ≥ r_vf = (4 − √6)/5 the closed cell C₀ ∩ B̄(0,R) contains a unit chord whose cone-coordinate sign
vector σ = sign(s − t) is unbalanced (Σσ = ∓2): M1's Lemma C (every unit chord of a cell lies, after orientation, near one of the
three balanced rigid chords) cannot hold for r ≥ r_vf: its balanced-sign conclusion (Σσ = 0 for every unit chord of the closed
cell inside B̄(0,R)) is false there.
*Proof.* C₀ = cone(w₁..w₄), ⟨w_a,w_b⟩ = −1/4, Σ_b w_b = v₀. Take the vertex ray ŵ_a and the centroid ray of the opposite facet,
c_a = v₀ − w_a = Σ_{b≠a} w_b (a nonnegative combination: in the closed facet). ⟨w_a, c_a⟩ = 1/4 − 1 = −3/4, |c_a|² = 3/2, so the angle
θ_vf has cos θ_vf = −√6/4. With ρ = √r_vf ≤ R put x = ρŵ_a, y = ρĉ_a: both in C₀ ∩ B̄(0,R), |x − y|² = 2ρ²(1 + √6/4) = 1 exactly when
ρ² = 2/(4 + √6) = (4 − √6)/5. Cone coordinates: s = ρe_a, t = (ρ/√(3/2))(𝟙 − e_a), so s_a > t_a and s_b < t_b (b ≠ a): σ = ±(1,−1,−1,−1). ∎
NUMERICAL converse (vf_check.py, SLSQP, 300 starts): the search found no unbalanced chord of C₀ ∩ B̄(0,1) longer than
1.795757 = 2 sin(θ_vf/2) (consistent with the certified Lemma-C margins 0.120 → 0.0725 on δ ∈ [0.002, 0.0042], extrapolating to 0 near
δ ≈ 0.010); global optimality is not proved, so the sign step fails BY r_vf and possibly not earlier only numerically.
The chord is far from every balanced rigid direction: min_σ |u − d_σ| = √(2 − (√5/2)ρ(1 + √(2/3))) ≈ 0.93. For r > r_vf both points can be
moved slightly into the open cell keeping distance 1, so the two-point set X = {x′, y′} has a bad cell for a positive-measure set of
rotations, bad only through an unbalanced chord.
**Consequence (method barrier; wording per review 3).** For r ≥ r_vf, Lemma C's sign argument no longer justifies the 15-event cover
(5 cells × 3 balanced pairings) used by ub's M1 (r ≤ 0.302), cap2's TL/Q2 local route and Theorem L here (r ≤ 0.3042; explicit margin
r ≤ 0.3038). Any extension must account for unbalanced chords, by new events (e.g. 5 × 4 vertex–facet events) or by proving coverage
with the existing ones. Neither UB(1) nor every three-neighbourhood argument is refuted. Reaching Open4's interior (up to 0.365; Q2's
r ≈ 0.352) therefore needs a capture lemma with at least the vertex–facet family; the TL/δ-expansion picture is not the mechanism there.
**What switches on at r_vf (NUMERICAL; vf_types.py, 1.2·10⁶ hub positions per r).** A hub X = {p} ∪ (S(p,1) ∩ B̄(0,R)), |p| = R,
captured by cell 0, labelled by the nearest feature direction of the cell (d = r − 3/10, d′ = r − r_vf):
| r | 0.306 | 0.310 | 0.3105 | 0.312 | 0.315 | 0.318 | 0.322 | 0.326 | 0.330 | 1/3 |
|---|---|---|---|---|---|---|---|---|---|---|
| edge-type E, E/d^{5/2} | 1.65e−3, 593 | 5.95e−3, 595 | 7.07e−3, 626 | 9.74e−3, 618 | 0.0170, 617 | 0.0270, 622 | 0.0461, 642 | 0.0667, 612 | 0.0878, 563 | 0.1035, 510 |
| facet-type E, E/d′² | 0 | 0 | 2.5e−5, 158 | 6.2e−4, 172 | 4.09e−3, 171 | 0.0112, 179 | 0.0242, 171 | 0.0403, 159 | 0.0561, 142 | 0.0704, 130 |
| vertex-type E, E/d′³ | 0 | 0 | 0 | 0 | 1.2e−4, 1028 | 9.5e−4, 1937 | 4.2e−3, 2499 | 9.7e−3, 2420 | 0.0182, 2311 | 0.0285, 2271 |
Hub capture is δ^{5/2} at edges (E/d^{5/2} ≈ 600), then the vertex–facet family adds a facet-side term ≈ 170(r − r_vf)² (hub near
a facet centroid, partner at the opposite vertex) and a vertex-side term ≈ 2400(r − r_vf)³; at r = 1/3 they carry 49 % of a hub's
E₁ (total 0.202 ≈ the star part 0.2025 of X₀). Four-contact sets contain hubs (the contacts): above r_vf a growing share of their contact stars' capture (31 % at 0.32,
49 % at 1/3 for a full hub) goes through the new family, which Lemma C's sign argument does not cover.
**On the project's Open4 E₁-adversaries (NUMERICAL; capture_types.py, capture_types.out, 6,000 rotations each).** Each bad cell is
classified by the sign vectors of its captured unit pairs: bad only through unbalanced (vertex–facet type) pairs = invisible to the
15-event Lemma-C cover.
| set (crux3/ub_exact) | r | E₁ | bad cells bad ONLY via unbalanced pairs |
|---|---|---|---|
| open4_reg03125_E1exact | 0.3125 | 0.0008 | 0 % |
| open4_reg032_E1exact | 0.32 | 0.0165 | 6.1 % |
| open4_crux4_E1exact / open4_neardeg_E1exact | 1/3 | 0.207 / 0.201 | 31.6 % / 33.1 % |
| open4_reg0340_E1exact_lns | 0.34 | 0.302 | 33.1 % |
| open4_reg0350_E1exact_lns | 0.35 | 0.450 | 32.2 % |
| open4_reg036_E1exact | 0.36 | 0.588 | 30.9 % |
| open4_short0365_E1exact | 0.365 | 0.660 | 29.7 % |
| open4_short0368_E1exact_best (E₁ record, just above the row) | 0.368 | 0.764 | 28.0 % |
So from r ≈ 1/3 on, about 30 % of the union-bound mass of the strongest Open4 adversaries comes from the vertex–facet family: a union
bound for Open4's window must carry both families (and their interaction), not a sharper constant for the rigid one.
