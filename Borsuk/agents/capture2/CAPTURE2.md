# CAPTURE2.md — two-family capture beyond r_vf (agent a research track, 3 Dec 2026)

**Answer (the distinguishing test).** For r_vf < r ≤ 0.3121, r_vf = (4 − √6)/5 ≈ 0.310102, vertex–facet (VF) chords leave a
positive budget for the union bound. What fails is the balanced family's decoupled step D4, the Lipschitz cap.
- CERTIFIED (Proposition C0, a near-converse of Proposition VF): no unbalanced unit chord exists for r ≤ 0.3101. So M1's Lemma-C
  sign step holds up to 0.3101 ≈ r_vf − 2.0514·10⁻⁶ (before: certified to 0.3042, SLSQP beyond).
- PROVED, constants certified (Lemma V, Theorem V): for r_vf < r ≤ 0.3121 the unbalanced chords stay near 4 rigid VF chords per cell, and
  Theorem L's layer/tube argument applies to them. The VF share of E₁ is at most 0.000320 / 0.006112 / 0.037148 / 0.264428 at
  r = 0.3102 / 0.3105 / 0.311 / 0.3121.
- PROVED (Corollary R; a sufficient condition only): E₁ ≤ E_bal + E_vf. Hence UB(1) at r ≤ 0.3121 follows from a balanced-family
  bound sup_X E_bal < 1 − E_vf(r): 0.99968 / 0.99388 / 0.96285 / 0.73557. In δ² form: C ≤ 9,014 to r = 0.3105, C ≤ 7,957 to 0.311.
- PROVED (Proposition D4, exact witness): for r ≥ 0.31 the sup over actual balanced unit chords of |m − m₀| + |u − d_σ|/2
  exceeds s₀. Theorem L's cap radius ρ₁ bounds this sup from above, so ρ₁ ≥ sup_actual D4 > s₀. Its cap factor is therefore trivial
  from r = 0.31 on, before r_vf. This does not show that its layer estimate fails.
- Supported decision: through r = 0.3121 the VF charge leaves a positive budget. Controlling the balanced event within that budget
  suffices, and the existing D4 (layer × Lipschitz-cap) product does not supply that control.
  - Not shown here: that every decoupled estimate fails, that the actual midpoint cap is large, or that a coupled estimate is
    necessary.
- Barrier options of the brief:
  - "VF capture admits no layer bound" is false (Theorem V).
  - No admissible family is known whose true count reaches 1 below 1/3; the largest observed E₁ at 1/3 is ≈ 0.405 (star X₀; TL.md).

Labels: PROVED (paper proof below); CERTIFIED (outward-rounded interval branch and bound, `vf_capture.py` + `iv.py`); COMPUTED
(evaluations of a method's own formulas, approximate); NUMERICAL (SLSQP candidates in the exact-chord model, subject to feasibility tolerances).
Reviews:
- Fresh review 1 (review_capture2_1.md, 19:20 UTC): A, C, D PASS; B, E, F, G PASS WITH FIXES; overall PASS WITH FIXES. The exact D4
  witness is the reviewer's.
- Fresh review 2 (review_capture2_2.md, 19:24 UTC), fix check: PASS WITH FIXES (D4 range, "exactly reduced", exact display checks,
  near-converse wording, candidate/ceiling comparisons).
- Fresh review 3 (review_capture2_3.md, 19:28 UTC), fix check: PASS WITH FIXES (two headlines, "about 0.34 %", unrounded ratios, SLSQP and ε
  labels).
- All fixes of the three reviews are applied below. No Theorem V ceiling changed in any review. Display checks are in code
  (`DISPLAY` lines).

Setting and notation as in agents/ub/M1.md and agents/chords4/LAYER.md:
- v₀..v₄ ∈ ℝ⁴ unit with ⟨vᵢ, vⱼ⟩ = −1/4; closed cells C_k; Q is Haar on O(4); X ⊂ B̄(0,R) compact, diam X ≤ 1, R² = r = 3/10 + δ.
- E₁(X) = Σ_k P_Q(QC_k holds x, y ∈ X with |x − y| = 1).
- C₀ = cone(w₁..w₄) with Gram G = AᵀA = (5I − J)/4. For any ξ ∈ ℝ⁴, |Aξ|² = ξ̄² + (5/4)|ξ°|² (ξ̄ = mean, ξ° = ξ − ξ̄𝟙).
- A chord is x = As, y = At (s, t ≥ 0), with u = x − y, m = (x + y)/2, p = s + t, q = s − t, μ = min(s, t).
- a = |p°|², b = s·t, c = (4/5)q̄²; λ = 1/√5, s₀ = √(1/20), m₀ = s₀v₀ (M1's notation).

## 1. Sign classes (Lemma S, PROVED)
σ ∈ {±1}⁴ is admissible for (x, y) if σ_k(s_k − t_k) ≥ 0 for all k. Then q = σ⊙(p − 2μ) (at a tie both sides vanish).
σ is balanced if Σσ = 0.
- (S1) For r < 0.3125, σ = ±𝟙 is never admissible for a unit chord.
  - q would have constant sign, so |q|² ≤ (Σq)² = 16q̄² and 1 = |Aq|² = (5/4)|q|² − 4q̄² ≤ 16q̄².
  - Hence c ≥ 1/20, while c ≤ a + b + c ≤ 4δ < 1/20 (M1 (*)).
- (S2) For r < 0.3125 a chord is balanced (some admissible σ is balanced) or unbalanced (every admissible σ has Σσ = ±2).
  - For an unbalanced chord, swapping x, y negates σ; permuting w₁..w₄ (S₄ symmetry of C₀) then gives σ = σ₁ := (+,−,−,−).
  - Then x = (p₁ − μ₁)w₁ + Σ_{k≠1} μ_k w_k (near the vertex ray w₁) and y = μ₁w₁ + Σ_{k≠1}(p_k − μ_k)w_k (near the facet cone
    of w₂, w₃, w₄).
  - An unbalanced chord has no tie: flipping a tied sign would give a balanced or an excluded constant σ.

## 2. Exact identities for σ₁ (PROVED by hand, reviewer-checked; float check `check_vf_identities.py`: error ≤ 1.2·10⁻¹³ on 20,000 chords)
Write p° = y e + ζ′ with e = (1, −1/3, −1/3, −1/3) and ζ′ = (0, ζ₂, ζ₃, ζ₄), Σζ = 0. Put z = |ζ|², b = s·t and
w = σ₁·μ = μ₁ − (μ₂ + μ₃ + μ₄). Facts used: e ⊥ ζ′, |e|² = 4/3, σ₁·e = 2, σ₁·ζ′ = 0, 𝟙·σ₁ = −2, σ₁⊙e = e′ := (1, 1/3, 1/3, 1/3).
- (I1) a = (4/3)y² + z.
- (I2) σ₁·p = −2p̄ + 2y and q̄ = (σ₁·p − 2σ₁·μ)/4 = −(p̄ − y + w)/2. So c = (1/5)(p̄ − y + w)².
- (I3) p̄² = 1/5 − a/4 + b + c (M1 steps 1 and 3, ℓ = 1). With v = y − w this is 4p̄² + 2vp̄ − (v² + 1 − (5/4)a + 5b) = 0. The
  roots have negative product (a ≤ 4δ < 4/5), so p̄ = −v/4 + (1/8)√(20v² + 16 − 20a + 80b), the unique positive root.
- (I4) φ_u := ⟨m, u⟩ = (1/2)[−p̄²/2 + 3p̄y + (5/6)y² − (5/4)z] − pᵀG(σ₁⊙μ).
  - pᵀG(σ₁⊙p) = (5/4)Σσ₁,ₖp_k² − 4p̄·mean(σ₁⊙p), where Σσ₁,ₖp_k² = −2p̄² + 4p̄y + (2/3)y² − z and mean(σ₁⊙p) = (y − p̄)/2.
  - |pᵀG(σ₁⊙μ)| = |⟨Ap, A(σ₁⊙μ)⟩| ≤ √5|m|Σμ, using ‖A‖² = 5/4.
- (I5) ⟨m, d_v⟩ = L(p̄, y) := (1/2)[(y_v − p̄_v)p̄/2 + ((5/2)p̄_v + (5/6)y_v)y] exactly. Here q_v = σ₁⊙p_v = p̄_vσ₁ + y_v e′ and
  ζ′ᵀGq_v = (5/4)ζ′·q_v = 0.
- (I6) |m − m_v| = (1/2)|A(p − p_v)| = (1/2)√(Δ² + (5/3)η² + (5/4)z), with Δ = p̄ − p̄_v and η = y − y_v.
- (I7) u − d_v = A(σ₁⊙(p − p_v)) − 2A(σ₁⊙μ). The vector σ₁⊙(p − p_v) = Δσ₁ + ηe′ − ζ′ has mean (η − Δ)/2 and centred part
  (3Δ/2 + η/2)e − ζ′. Hence |u − d_v| ≤ Ω := √((η − Δ)²/4 + (5/3)(3Δ/2 + η/2)² + (5/4)z) + √5Σμ.
- (I8) (M1 step 4, with both positivity hypotheses.)
  - p_min := min(p̄ + y, p̄ − y/3 − √(2z/3)) ≤ min_k p_k, since a zero-sum 3-vector of norm √z has entries of size ≤ √(2z/3).
  - If p_min > 0, then b = Σμ_k(p_k − μ_k) ≥ (p_min/2)Σμ gives Σμ ≤ 2b/p_min.
  - If moreover p₂ := p_min − 2b/p_min > 0, then Σμ ≤ μ̄ := b/p₂.
  - Always |w| ≤ Σμ ≤ Σp_k/2 = 2p̄ ≤ 1, because p̄² ≤ 1/5 + 4δ ≤ 1/4.
  - The code treats a box with p_min ≤ 0 or p₂ ≤ 0 as undecided and splits it. No such box survives in any run.
- (I9) (M1 (*).) a + b + c + 4|φ_u| ≤ 4δ, from |m|² = 1/20 + (a + b + c)/4 and the larger endpoint norm.

VF rigid chord (Proposition VF):
- Coordinate vectors s^v = ρe₁ and t^v = ρ√(2/3)(0, 1, 1, 1), with ρ² = r_vf. The endpoints As^v, At^v have norm ρ, and their
  squared separation is 2ρ²(1 + √6/4) = 1.
- p̄_v = ρ(1 + √6)/4 ≈ 0.480228, y_v = ρ(3 − √6)/4 ≈ 0.076640, z_v = 0.
- d_v = A(s^v − t^v) (unit), m_v = A(s^v + t^v)/2, ⟨m_v, d_v⟩ = 0.
- κ_v := |m_v| with κ_v² = r_vf − 1/4 = (11 − 4√6)/20 ≈ 0.060102 (κ_v ≈ 0.245157).

## 3. Certified statements
**Proposition C0 (near-converse of Proposition VF; CERTIFIED).** For r ≤ 0.3101 no unit chord of C₀ ∩ B̄(0,R) has an unbalanced
admissible sign vector. With (S1), M1's Lemma-C sign conclusion Σσ = 0 holds for every r ≤ 0.3101 (r_vf − 0.3101 ≈ 2.0514·10⁻⁶).
*Proof.* `vf_capture.py empty 101 10000` exhausts the root box in 10,035 boxes (empty_0101.out; not a budget or small-box stop).
- The root box y² ≤ 3δ, 0 ≤ z, b ≤ 4δ, |w| ≤ 1.05 contains every σ₁-chord, by (I1), (I8) and (I9).
- Only necessary conditions prune a box: a lower-bound violation of a + b + c ≤ 4δ, of |w| ≤ μ̄, or of (I9) with the lower bound
  |φ_u| ≥ max(0, |φ₀| − √5|m|μ̄) from (I4). All of it is in outward-rounded interval arithmetic.
- Undecided denominators and discriminants never prune.
- The feasible set grows with δ, so emptiness at δ = 0.0101 gives emptiness for all smaller δ.
- Also `empty 100 10000`: 7,801 boxes. ∎

**Lemma V (VF capture neighbourhood; CERTIFIED).** For every σ₁-chord of C₀ ∩ B̄(0,R) with r up to the row's value:
- |u − d_v| ≤ Ω_v and |m − m_v| ≤ τ_v;
- pointwise |L| + Ω²/4 ≤ ε_v and τ + Ω/2 ≤ ρ_v;
- |m| − Ω/2 ≥ m_low, and p₂ ≥ the last column.

Method: `vf_capture.py sup N 10000`, a heap branch and bound on the same boxes, sound at any stopping point. It returns
max(top of heap, best), and every discarded box scored ≤ best. Displays: upper bounds rounded up, lower bounds rounded down.

| r | Ω_v ≤ | τ_v ≤ | ε_v ≤ | ρ_v ≤ | m_low ≥ | p₂ ≥ |
|---|---|---|---|---|---|---|
| 0.3102 | 0.022712 | 0.011356 | 0.000501 | 0.022711 | 0.233974 | 0.4377 |
| 0.3105 | 0.045777 | 0.022889 | 0.002134 | 0.045777 | 0.223018 | 0.4197 |
| 0.3110 | 0.068935 | 0.034382 | 0.005165 | 0.068739 | 0.212493 | 0.4014 |
| 0.3121 | 0.112600 | 0.051261 | 0.013153 | 0.102483 | 0.192708 | 0.3674 |

(sup_102.out, sup_105.out, sup_110.out, sup_121.out; each row is valid for every smaller r.)
NUMERICAL (`vf_numeric.py`, SLSQP candidates on exact chords):
- Ω: candidates 0.022709 / 0.045758 / 0.068700 against ceilings 0.022712 / 0.045777 / 0.068935 (about 0.34 % apart at 0.311).
- τ: candidates 0.011355 / 0.022887 / 0.034375 against ceilings 0.011356 / 0.022889 / 0.034382. Attainment is not proved.
- ε: candidate values 0.000337 / 0.001368 / 0.003083 / 0.006847, so the certified ε_v is ×1.5–1.9 larger. The gap is presumably
  from bounding |L| through (I9); this attribution is not verified.

**Theorem V (VF term of the union bound; PROVED, constants certified).** Let X ⊂ B̄(0,R) be compact with diam X ≤ 1, and define
  E_vf(X) := Σ_k P_Q(QC_k holds a unit pair of X all of whose admissible sign vectors are unbalanced).
Then for r up to the row's value
  E_vf(X) ≤ 40 ε_v g(ρ_v/κ_v) / (g_v F(ρ₀)),  where g_v = √(m_low² − ε_v²) and tan ρ₀ ≤ g_v/(1/2 + ε_v).
Here g(x) = (1 − √(1 − x²))/2 and F is as in Theorem L. For r ≤ 0.3101, E_vf = 0 by Proposition C0.

| r | g_v ≥ | chosen ρ₀ (approx.) | F(ρ₀) ≥ | cap g ≤ | E_vf ≤ |
|---|---|---|---|---|---|
| 0.3102 | 0.233973 | 0.437294742 | 0.575418 | 0.002151 | **0.000320** |
| 0.3105 | 0.223008 | 0.417954713 | 0.550617 | 0.008794 | **0.006112** |
| 0.3110 | 0.212430 | 0.398068355 | 0.525021 | 0.020057 | **0.037148** |
| 0.3121 | 0.192259 | 0.358474991 | 0.473795 | 0.045784 | **0.264428** |

(`assemble()` in mpmath interval arithmetic: tan ρ₀ verified by interval tan, F(ρ₀) ≥ by `tube_F_lower`, cap and E as interval upper
ends. The F bounds refer to the verified ρ₀, not to the decimals shown. Displays are checked as exact rationals against the
interval endpoints: `DISPLAY` lines in sup_*.out.) The ratios of the unrounded certificate ceilings to (r − r_vf)² are ≈ 33,314 /
38,593 / 46,071 / 66,243. They are ratios of ceilings, not measured E_vf(X), and not a uniform law.

*Proof* (Theorem L §3–§6 with the VF frame). Fix one constant-width-1 completion K of X before drawing Q. Suppose cell 0 of QF holds a
unit pair of X all of whose admissible sign vectors are unbalanced; the cell may also hold balanced pairs. By (S2), after a swap and
relabelling, the pair is a σ₁-chord of some vertex a. Put d* = Qd_{v,a} and m* = Qm_{v,a}.
- (V1) Layer. (D1) of LAYER.md holds for any unit d*:
  |φ_K(d*)| ≤ |⟨m, d*⟩| + |u − d*|²/4 ≤ |L| + Ω²/4 ≤ ε_v, by (I5) and (I7).
- (V2) Cap. By (K3) m_K(u) = m, and by (K4) m_K is ½-Lipschitz, so |m_K(d*) − m*| ≤ |d* − u|/2 + |m − m*| ≤ Ω/2 + τ ≤ ρ_v.
- (V3) Gradient. |∇φ(d*)|² = |m_K(d*)|² − φ(d*)² ≥ (|m| − Ω/2)² − ε_v² ≥ g_v², since |m_K(d*)| ≥ |m| − Ω/2 ≥ m_low > 0.
- (V4) Probability.
  - m_v ⊥ d_v, so (d*, m*/κ_v) is a uniform orthonormal 2-frame (M1 Lemma K). Given d*, m* is uniform on the sphere of radius κ_v
    in d*^⊥.
  - Let P be the projection onto d*^⊥. Since m* ⊥ d*, |m* − Pm_K(d*)| ≤ |m* − m_K(d*)| ≤ ρ_v. M1's cap lemma (ρ_v < κ_v) then gives
    conditional probability ≤ g(ρ_v/κ_v).
  - W_v = {|φ| ≤ ε_v, |∇φ| ≥ g_v} is invariant under d ↦ −d, and m_K is even. So the two orientations ±σ₁ of vertex a are one
    event: 4 events per cell, 20 in all.
- (V5) Volume. Coarea plus Lemmas B and T of LAYER.md with (ε_v, g_v) give vol(W_v) ≤ (2ε_v/g_v)·2π²/F(ρ₀).
- (V6) E_vf ≤ 20·g(ρ_v/κ_v)·vol(W_v)/(2π²) ≤ 40 ε_v g(ρ_v/κ_v)/(g_v F(ρ₀)). ∎

**Corollary R (two-family reduction; PROVED; sufficient, not necessary).** Let
  E_bal(X) := Σ_k P_Q(QC_k holds a unit pair of X with a balanced admissible σ).
- Measurability. The balanced incidence set is closed in the compact rotation–pair incidence space. Its relative complement is a
  countable union of compact sets, so both projected events are Borel. The events may overlap.
- Bound. For r < 0.3125, (S2) gives E₁(X) ≤ E_bal(X) + E_vf(X).
- Consequence. For r ≤ 0.3121, UB(1) at r follows from sup_X E_bal(X; r) < 1 − E_vf(r). UB(1) means: some rotation of the central
  fan has no closed cell holding a unit pair of X (contact-free, all rows, compact X).
- Safe targets: 0.99968 (0.3102), 0.99388 (0.3105), 0.96285 (0.311), 0.73557 (0.3121).
- δ² form. A balanced law E_bal ≤ Cδ² holding up to these radii gives UB(1) with C = 9,014 to r = 0.3105
  (9014·0.0105² + 0.006112 < 1), and with C = 7,957 to 0.311 (7957·0.011² + 0.037148 < 1).
- Comparison. Observed balanced-dominated coefficients are ≈ 250–365 (TL.md §2). Theorem L's proved C = 54,300 holds only for
  δ ≤ 0.0042.
- Margin. This is a T = 1 statement and supplies no explicit T < 1. An E_T extension (open) must also change D1 and the
  midpoint/gradient estimates as in LAYER.md §10, because a chord shorter than 1 need not be a support chord of K.

## 4. Where the balanced accounting fails
**Proposition D4 (PROVED; exact witness, from review 1).** For every r ≥ 0.31,
  sup over balanced unit chords (x, y) of C₀ ∩ B̄(0,R) of (|m − m₀| + |u − d_σ|/2) > s₀.
Theorem L's cap radius ρ₁ (a sup over the relaxed Lemma-C domain) bounds this actual-chord sup from above, so ρ₁ > s₀. Its cap
lemma, which needs ρ₁ < s₀, then gives only a trivial cap factor for r ≥ 0.31, before r_vf. The layer estimate is not affected
by this witness.
*Proof.* Let h = 1/10, a = √(1/5 − h²) = √0.19, s = (a + h, a − h, 0, 0), t = (0, 0, a + h, a − h); σ = (+,+,−,−) is admissible.
- q has mean 0 and |q|² = 4(a² + h²), so |u|² = (5/4)|q|² = 5(a² + h²) = 1.
- |x|² = s̄² + (5/4)|s°|² = a²/4 + (5/4)(a² + 2h²) = (3/2)a² + (5/2)h² = 0.31, and likewise |y|² = 0.31.
- p = (a + h, a − h, a + h, a − h) has p̄ = a and |p°|² = 4h². With D := a − λ ≠ 0:
  - |m − m₀| = (1/2)√(D² + 5h²);
  - u − d_σ = A(q − λσ) with q − λσ = σ⊙(D + h, D − h, D + h, D − h) of mean 0, so |u − d_σ| = √(5(D² + h²)).
- The sum is > (1/2)√5h + (1/2)√5h = √5/10 = s₀. ∎
- More generally, for 3/10 < r ≤ 2/5 the chord with h² = r − 3/10 lies in C₀ ∩ B̄(0,R) (a − h ≥ 0 ⟺ h² ≤ 1/10) and has
  D4 sum > √(5(r − 3/10)).

Further evidence, weaker labels:
- Theorem L's certificate at δ = 0.0043 returns the upper estimate 1.033507 (cert_rows.out). It fails to certify E₁ < 1 there. It does
  not prove that the method's exact value exceeds 1.
- COMPUTED (`thmL_probe.py`, thmL_probe.out): LAYER.md's formulas evaluated on grid points of the RELAXED Lemma-C domain (not
  realized chords), with the final trigonometry in floats. Approximate method values:
  - ≈ 1.68 (r = 0.305), 3.6 (0.306), 8.8 (0.307), 29 (0.308);
  - cap ratio ρ₁/s₀ ≈ 1.04 (0.309) and 1.18 (0.3101); at 0.3101 also m_low ≈ 0.037 < ε ≈ 0.069.
- NUMERICAL (`bal_numeric.py`, SLSQP candidates on exact chords, σ = (+,+,−,−)):

  | r | max|u − d_σ| | D4 sum | layer: |⟨m,d_σ⟩| + |u − d_σ|²/4 | min(|m| − |u − d_σ|/2) | hub cap (restricted model) |
  |---|---|---|---|---|---|
  | 0.304 | 0.1418 | 0.1416 | 0.0132 | 0.1615 | 0.0633 |
  | 0.307 | 0.1992 | 0.1876 | 0.0230 | 0.1392 | 0.0837 |
  | 0.3086 | 0.2333 | 0.2081 | 0.0282 | 0.1254 | 0.0927 |
  | 0.3101 | 0.2680 | 0.2256 ≈ 1.009 s₀ | 0.0331 | 0.1111 | 0.1005 |

  The hub column gives |x − x₀| for hubs whose completion has d_σ as a diameter direction: a restricted model of the actual
  midpoint cap, ≈ 0.45 s₀ at r_vf. It suggests, but does not prove, that D4 loses the sheet correlation (LAYER.md §9,
  |det(A_T − J_θ/2)|).

## 5. Decision and reopen trigger
The two-family capture analysis is done. VF capture is local, has a layer bound, and costs ≤ 0.037148 up to r = 0.311 (Theorem V).
It is not what blocks the union bound. Beyond r_vf the route is open (no admissible obstruction known). Through r = 0.3121 a
balanced bound within the VF budget suffices (Corollary R). The existing D4 product gives only a trivial cap factor from r = 0.31
(Proposition D4).
- Fund the route only through a new balanced estimate that does not pass through D4 (e.g. a K-dependent cap or a joint (d*, m*)
  density). Trigger: E_bal ≤ 0.96285 at r = 0.311, or a balanced δ² law with C ≤ 7,957 up to δ = 0.011.
- Do not fund sharper constants for the D4 product or more capture families.

Files (Borsuk/agents/capture2/):
- vf_capture.py (+ iv.py, copied from agents/chords4); outputs sup_102/105/110/121.out, empty_0100.out, empty_0101.out.
- check_vf_identities.py; vf_numeric.py; bal_numeric.py (bal_numeric.out); thmL_probe.py (thmL_probe.out).
- review_capture2_1.md.
