# CAPTURE2.md — two-family capture beyond r_vf (agent capture2, 3 Dec 2026)

**Answer (the decision).** The vertex–facet (VF) family does not stop the union bound beyond r_vf = (4 − √6)/5 ≈ 0.310102.
- CERTIFIED (Proposition C0): below r = 0.3101 no unbalanced unit chord exists, so M1's Lemma-C sign step holds up to 0.3101
  (before: certified to 0.3042, SLSQP beyond). Proposition VF is sharp to 2·10⁻⁶.
- PROVED with certified constants (Lemma V, Theorem V): above r_vf the unbalanced chords stay near 4 rigid VF chords per cell, and
  the layer/tube machinery of Theorem L applies to them. The VF share of E₁ is at most
  0.00032 / 0.0061 / 0.037 / 0.264 at r = 0.3102 / 0.3105 / 0.311 / 0.3121, i.e. ≈ 3–7·10⁴ (r − r_vf)².
- PROVED (Corollary R): E₁ ≤ E_bal + E_vf. So UB(1) at r ∈ [r_vf, 0.3121] follows from a bound for the BALANCED family alone,
  sup_X E_bal(X) < 1 − E_vf(r): 0.9939 at 0.3105, 0.9629 at 0.311 (δ² form: C ≤ 9,014 resp. 7,957).
- So the union-bound route beyond r_vf stands or falls with the balanced family. Its present accounting (Theorem L) is > 1 from
  r = 0.3043 on (certified), and its cap and gradient-floor steps are vacuous by r_vf (computed). Even with exact cell constants
  (NUMERICAL) the Lipschitz cap radius reaches 1.009 s₀ at r_vf. The missing step is a K-dependent (coupled (d*, m*)) cap for
  balanced sheets, not a second family.
- Barrier options of the brief: "VF capture admits no layer bound" is false (Theorem V). No admissible family is known whose true
  two-family count reaches 1 below 1/3: the largest observed E₁ at 1/3 is 0.405 (star X₀).

Labels: PROVED (paper proof below), CERTIFIED (outward-rounded interval B&B, `vf_capture.py` + `iv.py`), COMPUTED (exact point
evaluations of a method's own formulas), NUMERICAL (SLSQP on exact chords).
Review: (pending; see STATUS.md).
Setting and notation as in agents/ub/M1.md and agents/chords4/LAYER.md:
- v₀..v₄ ∈ ℝ⁴ unit with ⟨vᵢ,vⱼ⟩ = −1/4; closed cells C_k; Q Haar on O(4).
- E₁(X) = Σ_k P_Q(QC_k holds x, y ∈ X with |x − y| = 1); X ⊂ B̄(0,R) compact, diam X ≤ 1, R² = r = 3/10 + δ.
- C₀ = cone(w₁..w₄), Gram G = AᵀA = (5I − J)/4, and |Aξ|² = ξ̄² + (5/4)|ξ°|², where ξ̄ is the mean and ξ° = ξ − ξ̄𝟙.
- Chord x = As, y = At (s, t ≥ 0), u = x − y, m = (x + y)/2, p = s + t, q = s − t, μ = min(s, t).
- Lemma-C variables: a = |p°|², b = s·t, c = (4/5)q̄².

## 1. Sign classes (Lemma S, PROVED)
Call σ ∈ {±1}⁴ admissible for (x, y) if σ_k(s_k − t_k) ≥ 0 for all k. For every admissible σ, q = σ⊙(p − 2μ) (both sides
vanish at a tie). σ is balanced if Σσ = 0.
(S1) σ = ±𝟙 is never admissible for a unit chord if r < 0.3125. Indeed q then has constant sign, so |q|² ≤ (Σq)² = 16q̄². Then
1 = |Aq|² = q̄² + (5/4)(|q|² − 4q̄²) ≤ 16q̄², so c ≥ 1/20. But c ≤ a + b + c ≤ 4δ < 1/20 (M1 (*)).
(S2) Hence for r < 0.3125 a chord is either balanced (some admissible σ has Σσ = 0) or unbalanced (every admissible σ has
Σσ = ±2). In the second case we may assume Σσ = −2: swapping x and y makes −σ admissible. By the S₄ symmetry of C₀ we may then
assume σ = σ₁ := (+,−,−,−). Then x = (p₁ − μ₁)w₁ + Σ_{k≠1} μ_k w_k lies near the vertex ray w₁, and
y = μ₁w₁ + Σ_{k≠1}(p_k − μ_k)w_k lies near the facet cone {w₂, w₃, w₄}.

## 2. Exact identities for σ₁ (PROVED; float check `check_vf_identities.py`: error ≤ 1.2·10⁻¹³ on 20,000 random chords)
Reduced variables. Write p° = y e + ζ′ with e = (1, −1/3, −1/3, −1/3) and ζ′ = (0, ζ₂, ζ₃, ζ₄), Σζ = 0. Put
- y = p°₁ and z = |ζ|²;
- b = s·t;
- w = σ₁·μ = μ₁ − (μ₂ + μ₃ + μ₄).
Here e ⊥ ζ′, |e|² = 4/3, σ₁·e = 2, σ₁·ζ′ = 0, 𝟙·σ₁ = −2, and σ₁⊙e = e′ := (1, 1/3, 1/3, 1/3).
- (I1) a = (4/3)y² + z.
- (I2) σ₁·p = −2p̄ + 2y and q̄ = (σ₁·p − 2σ₁·μ)/4 = −(p̄ − y + w)/2, so c = (1/5)(p̄ − y + w)².
- (I3) p̄² = 1/5 − a/4 + b + c (M1 steps 1 and 3, ℓ = 1). With v = y − w this reads 4p̄² + 2vp̄ − (v² + 1 − (5/4)a + 5b) = 0.
  The product of the roots is negative (a ≤ 4δ < 4/5), so p̄ is the unique positive root:
  p̄ = −v/4 + (1/8)√(20v² + 16 − 20a + 80b).
- (I4) φ_u := ⟨m, u⟩ = (1/2)pᵀGq = (1/2)[−p̄²/2 + 3p̄y + (5/6)y² − (5/4)z] − pᵀG(σ₁⊙μ).
  - Derivation: pᵀG(σ₁⊙p) = (5/4)Σσ₁,ₖp_k² − 4p̄·mean(σ₁⊙p), with Σσ₁,ₖp_k² = −2p̄² + 4p̄y + (2/3)y² − z and
    mean(σ₁⊙p) = (y − p̄)/2.
  - Bound: |pᵀG(σ₁⊙μ)| = |⟨Ap, A(σ₁⊙μ)⟩| ≤ 2|m|·√(5/4)|μ| ≤ √5|m|Σμ, since ‖A‖² = 5/4.
- (I5) ⟨m, d_v⟩ = L(p̄, y) := (1/2)[(y_v − p̄_v)p̄/2 + ((5/2)p̄_v + (5/6)y_v)y], exactly.
  - q_v = σ₁⊙p_v = p̄_vσ₁ + y_v e′, and ζ′ᵀGq_v = (5/4)ζ′·q_v = 0, so z and μ do not enter.
- (I6) |m − m_v| = (1/2)|A(p − p_v)| = (1/2)√(Δ² + (5/3)η² + (5/4)z), where Δ = p̄ − p̄_v and η = y − y_v.
- (I7) u − d_v = A(σ₁⊙(p − p_v)) − 2A(σ₁⊙μ). Here σ₁⊙(p − p_v) = Δσ₁ + ηe′ − ζ′ has mean (η − Δ)/2 and centred part
  (3Δ/2 + η/2)e − ζ′. Hence
  |u − d_v| ≤ Ω := √((η − Δ)²/4 + (5/3)(3Δ/2 + η/2)² + (5/4)z) + √5Σμ.
- (I8) (M1 step 4.) p_min := min(p̄ + y, p̄ − y/3 − √(2z/3)) ≤ min_k p_k, since a zero-sum 3-vector of norm √z has entries
  ≤ √(2z/3). If p₂ := p_min − 2b/p_min > 0, then Σμ ≤ μ̄ := b/p₂. Also |w| ≤ Σμ ≤ Σp_k/2 = 2p̄ ≤ 1, because
  p̄² ≤ 1/5 + 4δ ≤ 1/4.
- (I9) (M1 (*).) a + b + c + 4|φ_u| ≤ 4δ.

VF rigid chord (Proposition VF):
- s_v = ρe₁ and t_v = ρ√(2/3)(0, 1, 1, 1), with ρ² = r_vf.
- p̄_v = ρ(1 + √6)/4 ≈ 0.480228, y_v = ρ(3 − √6)/4 ≈ 0.076640, z_v = 0.
- d_v = A(s_v − t_v) is a unit vector; m_v = A(s_v + t_v)/2.
- ⟨m_v, d_v⟩ = (|x_v|² − |y_v|²)/2 = 0 and |m_v|² = s_v² := r_vf − 1/4 = (11 − 4√6)/20 ≈ 0.060102 (s_v ≈ 0.245157).

## 3. Certified statements
**Proposition C0 (converse of Proposition VF; CERTIFIED).** For r ≤ 0.3101 no unit chord of C₀ ∩ B̄(0,R) has an unbalanced
admissible sign vector. With (S1), M1's Lemma-C sign conclusion (Σσ = 0) holds for every r ≤ 0.3101 = r_vf − 2.05·10⁻⁶.
*Proof.* Run `vf_capture.py empty 101 10000` (2 s, 10,035 boxes).
- The root box y² ≤ 3δ, 0 ≤ z, b ≤ 4δ, |w| ≤ 1.05 contains the reduced variables of every σ₁-chord, by (I1), (I8) and (I9).
- Every box is refuted in outward-rounded interval arithmetic: with p̄ from (I3), c from (I2) and the lower bound
  |φ_u| ≥ |φ₀| − √5|m|μ̄ from (I4), it violates (I9) or |w| ≤ μ̄.
- The feasible set grows with δ, so emptiness at δ = 0.0101 gives emptiness for all smaller δ.
- Also `empty 100 10000`: 7,801 boxes. ∎

**Lemma V (VF capture neighbourhood; CERTIFIED).** For every σ₁-chord of C₀ ∩ B̄(0,R), R² = 3/10 + δ:
- |u − d_v| ≤ Ω_v and |m − m_v| ≤ τ_v;
- |L| + Ω²/4 ≤ ε_v and τ + Ω/2 ≤ ρ_v (pointwise in the chord);
- |m| − Ω/2 ≥ m_low.
The constants come from `vf_capture.py sup N 10000`: a heap branch and bound on the same feasible boxes, sound at any stopping
point (it returns max(top of heap, best) and discards only boxes scoring ≤ best). Each row holds for every smaller δ.

| r | d′ = r − r_vf | Ω_v ≤ | τ_v ≤ | ε_v ≤ | ρ_v ≤ | m_low ≥ | p₂ ≥ |
|---|---|---|---|---|---|---|---|
| 0.3102 | 9.79e−5 | 0.022712 | 0.011356 | 0.000501 | 0.022711 | 0.233974 | 0.4377 |
| 0.3105 | 3.98e−4 | 0.045777 | 0.022889 | 0.002134 | 0.045777 | 0.223018 | 0.4197 |
| 0.3110 | 8.98e−4 | 0.068935 | 0.034382 | 0.005165 | 0.068739 | 0.212493 | 0.4014 |
| 0.3121 | 1.998e−3 | 0.112600 | 0.051261 | 0.013153 | 0.102483 | 0.192708 | 0.3674 |

(Outputs: sup_102.out, sup_105.out, sup_110.out, sup_121.out. Upper bounds are shown rounded up and lower bounds rounded down.)
NUMERICAL sharpness (`vf_numeric.py`, SLSQP on exact chords): Ω, τ and ρ are attained to 4 digits (0.022709, 0.045758, 0.068700;
τ 0.011355, 0.022887, 0.034375). ε is ×1.5–1.9 the numerical sup (0.000337, 0.001368, 0.003083, 0.006847); the loss comes from
bounding |L| through (I9). Scaling: Ω_v ≈ ρ_v ≈ 2.29√d′, ε_v ≈ 5–6.6 d′.

**Theorem V (VF term of the union bound; PROVED, constants certified).** Let X ⊂ B̄(0,R) be compact with diam X ≤ 1, and let
E_vf(X) := Σ_k P_Q(QC_k holds x, y ∈ X with |x − y| = 1 whose admissible sign vectors are all unbalanced). Then
  E_vf(X) ≤ 40 ε_v g(ρ_v/s_v) / (g_v F(ρ₀)),  where g_v = √(m_low² − ε_v²), tan ρ₀ ≤ g_v/(1/2 + ε_v),
  g(x) = (1 − √(1 − x²))/2 and F as in Theorem L.

| r | g_v ≥ | ρ₀ | F(ρ₀) ≥ | cap g ≤ | E_vf ≤ | E_vf/d′² |
|---|---|---|---|---|---|---|
| 0.3102 | 0.233973 | 0.43729 | 0.575418 | 0.002151 | **0.000320** | 33,300 |
| 0.3105 | 0.223011 | 0.41796 | 0.550625 | 0.008794 | **0.006112** | 38,600 |
| 0.3110 | 0.212467 | 0.39813 | 0.525105 | 0.020056 | **0.037148** | 46,100 |
| 0.3121 | 0.192594 | 0.35906 | 0.474549 | 0.045783 | **0.264428** | 66,200 |

(Interval assembly in `assemble()`: mpmath iv, ρ₀ verified by interval tan, F by `tube_F_lower`.)
*Proof* (Theorem L §3–§6 with the VF frame). Suppose cell 0 of QF is bad only through unbalanced pairs. Take such a pair; by (S2),
after swapping and relabelling, it is a σ₁-chord of vertex a. Let d* = Qd_{v,a} and m* = Qm_{v,a}.
- (V1) Layer. (D1) of LAYER.md holds for any unit d*: |φ_K(d*)| ≤ |⟨m, d*⟩| + |u − d*|²/4 = |L| + Ω²/4 ≤ ε_v (I5, I7).
- (V2) Cap. (K3), (K4): |m_K(d*) − m*| ≤ |d* − u|/2 + |m − m*| ≤ Ω/2 + τ ≤ ρ_v (I6, I7).
- (V3) Gradient. |∇φ(d*)|² = |m_K(d*)|² − φ(d*)² ≥ (|m| − Ω/2)² − ε_v² ≥ g_v², since |m_K(d*)| ≥ |m| − Ω/2.
- (V4) Probability. m_v ⊥ d_v, so (d*, m*/s_v) is a uniform orthonormal 2-frame (M1 Lemma K). Given d*, m* is uniform on the sphere
  of radius s_v in d*^⊥. The cap lemma (ρ_v < s_v) gives P(|m* − m_K(d*)| ≤ ρ_v | d*) ≤ g(ρ_v/s_v). The set W_v = {|φ| ≤ ε_v,
  |∇φ| ≥ g_v} and m_K are invariant under d ↦ −d, so both orientations (σ₁, −σ₁) of vertex a give one event. That makes
  4 events per cell and 20 in all.
- (V5) Volume. Coarea and Lemmas B and T of LAYER.md with (ε_v, g_v): vol(W_v) ≤ (2ε_v/g_v)·2π²/F(ρ₀).
- (V6) Assembly. E_vf ≤ 20 g(ρ_v/s_v) vol(W_v)/(2π²) ≤ 40 ε_v g(ρ_v/s_v)/(g_v F(ρ₀)). ∎

**Corollary R (two-family reduction; PROVED).** Let E_bal(X) := Σ_k P_Q(QC_k holds a unit pair of X with a balanced admissible
σ). For r < 0.3125 every unit pair in a cell is balanced or unbalanced (S2), so E₁(X) ≤ E_bal(X) + E_vf(X). Hence, for
r ∈ [r_vf, 0.3121], UB(1) at r (some rotation of the central fan has no closed cell holding a unit pair; contact-free, all rows,
T = 1) follows from
  sup_X E_bal(X; r) < 1 − E_vf(r):  0.99968 (0.3102), 0.99388 (0.3105), 0.96285 (0.311), 0.73557 (0.3121).
A balanced δ² law E_bal ≤ Cδ² on δ ≤ 0.011 with C ≤ 7,957 would give UB(1) to r = 0.311 (C ≤ 9,014 to 0.3105). The largest
observed balanced-dominated coefficient is ≈ 250–365 (TL.md §2); Theorem L's proved C = 54,300 holds only on δ ≤ 0.0042. Like
Theorem L this is a T = 1 statement: the compact bridge to an explicit margin needs the E_T version (open, routine: replace (I3)
and (I9) by M1's ℓ ∈ [T, 1] forms).

## 4. The balanced family is the obstruction (CERTIFIED for the method; NUMERICAL for the geometry)
- Theorem L's balanced accounting is 1.0335 at δ = 0.0043 (cert_rows.out). It is monotone in δ (LAYER.md §6), so it exceeds 1 for
  all r ≥ 0.3043.
- COMPUTED (`thmL_probe.py`, thmL_probe.out). Exact interval evaluations of LAYER.md's own formulas at grid points of Lemma C's
  feasible set bound the method's constants from the attained side: sup ε, sup ρ₁ from below and inf m_low from above.
  - Theorem L's value is ≥ 1.68 (r = 0.305), 3.65 (0.306), 8.8 (0.307) and 28.8 (0.308).
  - At r = 0.309 its cap radius is ≥ 1.04 s₀, so the cap lemma is vacuous.
  - At r = 0.3101 the cap radius is ≥ 1.18 s₀, and its gradient floor m_low ≤ 0.037 lies below ε ≥ 0.069, so the coarea step is
    vacuous as well.
- NUMERICAL, true balanced chords (`bal_numeric.py`, σ = (+,+,−,−), SLSQP, 80 starts). Columns: max|u − d_σ|,
  max(|m − m₀| + |u − d_σ|/2), max(|⟨m,d_σ⟩| + |u − d_σ|²/4), min(|m| − |u − d_σ|/2), max|x − x₀| for a hub whose completion
  has d_σ as a diameter direction.

  | r | max|u − d_σ| | Lipschitz cap | layer | min(|m| − |u − d_σ|/2) | hub cap |
  |---|---|---|---|---|---|
  | 0.304 | 0.1418 | 0.1416 | 0.0132 | 0.1615 | 0.0633 |
  | 0.307 | 0.1992 | 0.1876 | 0.0230 | 0.1392 | 0.0837 |
  | 0.3086 | 0.2333 | 0.2081 | 0.0282 | 0.1254 | 0.0927 |
  | 0.3101 | 0.2680 | 0.2256 = 1.009 s₀ | 0.0331 | 0.1111 | 0.1005 |

  So at r_vf the Lipschitz cap (D4) is vacuous even with exact cell constants. The hub geometry moves the cap centre only
  0.45 s₀. The gap between the Lipschitz bound and what a sheet actually does is the coupling that a balanced estimate past r_vf
  must capture (LAYER.md §9: |det(A_T − J_θ/2)|).

## 5. Decision and reopen trigger
The two-family capture analysis is done. VF capture is local, has a layer bound, and costs ≤ 0.037 up to r = 0.311
(Theorem V). It is not the obstruction. The union-bound route beyond r_vf is open (no admissible obstruction known) and is now
reduced exactly to the balanced family (Corollary R). Fund it only through a K-dependent cap/density for balanced sheets
(trigger: a balanced bound E_bal ≤ 0.96 at r = 0.311, or a δ² law with C ≤ 7,957 on δ ≤ 0.011). Do not fund sharper constants for
the decoupled layer × Lipschitz-cap product: by §4 it is vacuous at r_vf.

Files (Borsuk/agents/capture2/): vf_capture.py (+ iv.py, copied from agents/chords4), sup_102/105/110/121.out,
empty_0100.out, empty_0101.out; check_vf_identities.py; vf_numeric.py; bal_numeric.py (bal_numeric.out); thmL_probe.py
(thmL_probe.out).
