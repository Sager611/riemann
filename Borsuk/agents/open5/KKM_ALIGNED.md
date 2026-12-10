# Frame-selection decision for R5 (agent a research track; review review 0413, START 2)

**Decision: EXHIBITED (rule refuted on R5).** The frame-selection rule FS_al — *per configuration select the Procrustes-aligned regular
simplex fan of the contacts; after seeing K choose its apex (offsets)* — has exact simultaneous blockers (Theorem KKM witnesses: one offset,
a unit pair strictly inside each of the five cells) at nine five-contact configurations of R5 (r = 0.3035 … 0.3409). Hence FS_al gives no
uniform margin on R5. The power-frame selection (power diagrams of the contacts, weights per K) is refuted the same way by Theorem PowK
(KKM.md, 13 configurations up to r = 0.371). Labels: certified (exact, kkm_verify_hyp.py) + proved (Lemma AL, Theorem KKM).

## The rule
Regular frame: vectors u_0..u_4 with ⟨u_s, u_t⟩ = −1/4 (s ≠ t), |u_t| = 1. For contacts p_t (|p_t|² = r) the selected frame is v_t = Q*u_t
with Q* ∈ O(4) maximising Σ_t ⟨Q u_t, p̂_t⟩ (p̂_t = p_t/√r; Procrustes). Cells C_s(b) = {x : ⟨x, v_s⟩ + b_s ≥ ⟨x, v_t⟩ + b_t ∀t}; b ∈ ℝ⁵ ↔
apex c (b_t = −⟨c, v_t⟩, a bijection mod constants since Σ v_t = 0 and the v_t span ℝ⁴). Frame scaling is irrelevant (absorbed in b).

## Lemma AL (proved)
Model ℝ⁴ as H = {x ∈ ℝ⁵ : Σx = 0}, U_t = e_t − 𝟙/5 (|U_t|² = 4/5, ⟨U_s, U_t⟩ = −1/5: a regular frame up to the factor √(4/5)). Let
C = I + a(S + S⁻¹) + b(S² + S⁻²) (S the cyclic shift of coordinates; C rational, symmetric, circulant), s > 0, and p_t = s·C U_t.
Then (i) C commutes with Π = I − 𝟙𝟙ᵀ/5, so p_t ∈ H, all |p_t|² are equal (cyclic symmetry) and Σ_t p_t = sCΣ_tU_t = 0 (λ_t = 1/5);
(ii) on H the eigenvalues of C are 1 + 2a cos(2πk/5) + 2b cos(4πk/5) ≥ 1 − 2|a| − 2|b| > 0 when 2|a| + 2|b| < 1;
(iii) if 2|a| + 2|b| < 1, the Procrustes frame of these contacts is U itself (without this hypothesis (iii) can fail: a = b = 2 gives
C|_H = −I). *Proof of (iii):* M = Σ_t p̂_t u_tᵀ = (s/(√r·√(4/5))) C Σ_t U_t U_tᵀ = κ·C Π with
κ > 0; Σ_t U_tU_tᵀ = I − 2𝟙𝟙ᵀ/5 + 5𝟙𝟙ᵀ/25 = Π. On H, M = κC is symmetric positive definite, so by von Neumann's trace inequality
tr(QᵀM) ≤ Σ σ_i(M) = tr(M) with equality only at Q = I (M nonsingular): Q* = I, v_t = u_t ∝ U_t. ∎
(Numerical sanity: SVD-Procrustes of the float copies returns I to 4·10⁻¹⁶ at all five configurations; kkm_hyp_checks.py.)

## Theorem (certified)
For each row below there is an exact set K* ⊂ H ∩ ℚ⁵ — the five contacts p_t = sCU_t and ten points x_s, y_s — such that (kkm_verify_hyp.py):
K* has diameter 1 (all 105 pairwise squared distances ≤ 1, |x_s − y_s| = 1 exactly: y_s − x_s is a rational unit vector of H), the ten
points lie strictly inside the ball B(0, √R) and within 1 of every contact, so B(0, √R) is the smallest ball with exactly the five
affinely independent contacts (λ = 1/5: no 3- or 4-contact representation), 3/10 ≤ R < 3/8; and x_s, y_s lie strictly inside cell s of the
regular frame U for one rational offset vector b* (all 40 strict inequalities). By Lemma AL this frame is the one FS_al selects, and by
Theorem KKM (iii) every offset b (every apex) and every tie-breaking puts some pair x_s, y_s into one part: a part of diameter 1.

| certificate | a | b | s | R (r) | contact distances² |
|---|---|---|---|---|---|
| kkm/d5/cert_al_m2.json | −1/20 | 0 | 3/5 | 0.303480 | 0.7218 … 0.7956 |
| kkm/d5/cert_al_p1.json | 1/40 | 0 | 63/100 | 0.309880 | 0.7551 … 0.7943 |
| kkm/d5/cert_al_p2.json | 1/20 | 0 | 16/25 | 0.312525 | 0.7414 … 0.8212 |
| kkm/d5/cert_al_m3b.json | −1/10 | 0 | 3/5 | 0.321120 | 0.7272 … 0.8784 |
| kkm/d5/cert_al_m3c.json | −1/10 | 0 | 61/100 | 0.331913 | 0.7516 … 0.9079 |
| kkm/d5/cert_al_h7.json | −1/5 | 0 | 57/100 | 0.327499 | 0.6758 … 0.9617 |
| kkm/d5/cert_al_h1.json | −3/20 | 0 | 59/100 | 0.329651 | 0.7119 … 0.9364 |
| kkm/d5/cert_al_h8.json | −1/5 | 0 | 29/50 | 0.339091 | 0.6997 … 0.9957 |
| kkm/d5/cert_al_h3.json | −3/20 | 0 | 3/5 | 0.340920 | 0.7362 … 0.9684 |
All nine lie in R5: five fat contacts (λ = 1/5, d = dist(0, ∂Δ) ≈ √R/4), r > 0.301 (not M1-T), r < 77/208 (no T4h′), no SNAP strip.
Verification: `python3 -O kkm_verify_hyp.py kkm/d5/cert_al_*.json` → 5 VERIFIED; mutations (T2 + 10⁻⁹, one offset + 0.02, a + 10⁻³, frame
perturbed by 10⁻³, a point moved off H) are rejected (kkm_hyp_checks.py). Robustness used: score gap γ = 5·10⁻⁴ in every cell inequality of
the float solution (exact slack after rounding to 2⁻⁴⁰ and exact unit vectors).
Reproduce: `d5conf.py a b s CONF`, `KKM_SLACK=1e-7 kkm_block.py CONF given 40 5 0.0005 SOL`, `kkm_cert_hyp.py CONF SOL CERT 40`,
`kkm_verify_hyp.py CERT`.

## Lemma EQ (proved) and Theorem EQ (certified): every canonical regular-fan selection fails
D5 = ⟨S, ρ⟩ (S: t ↦ t + 1, ρ: t ↦ −t on coordinates) acts on H by isometries and maps the contact set {sCU_t} to itself (S P_t = P_{t+1},
ρ P_t = P_{−t}: C is a symmetric circulant).
**Lemma EQ.** A regular simplex frame in H (five vectors of equal length ℓ, pairwise inner products −ℓ²/4) that is D5-invariant as a set is,
up to positive scale, one of ±U, ±F with U_t = e_t − 𝟙/5 and F_t = e_{t+1} + e_{t−1} − e_{t+2} − e_{t−2}.
*Proof.* S has no fixed vector in H (eigenvalues e^{±2πik/5}, k = 1, 2), so ⟨S⟩ acts on the five vectors without fixed points: the frame is
one S-orbit {S^k f₀}. ρf₀ = S^m f₀ for some m, so f₀ is fixed by the reflection S^{−m}ρ; replacing f₀ by S^k f₀ conjugates that reflection to
ρ (all five reflections S^jρ are conjugate under ⟨S⟩ since 5 is odd), so WLOG ρf₀ = f₀, i.e. f₀ ∈ Fix(ρ) ∩ H = span(c₁, c₂),
c_k = (cos(2πkt/5))_t, ⟨c₁, c₂⟩ = 0, |c_k|² = 5/2, and S preserves the two isotypic planes E_k ∋ c_k. With f₀ = αc₁ + βc₂, A = (5/2)α²,
B = (5/2)β²: ⟨f₀, S^j f₀⟩ = A cos(2πj/5) + B cos(4πj/5). Regularity for j = 1: A(cos72° + 1/4) + B(cos144° + 1/4) = (√5/4)(A − B) = 0, so A = B
(j = 2 then holds). Hence f₀ ∝ c₁ ± c₂, and the sign of α gives four frames; e_0 − 𝟙/5 = (2/5)(c₁ + c₂) and F_0 = (2/√5)(c₁ − c₂). ∎
A frame-selection rule V(·) is *equivariant* if V(gP) = gV(P) for every isometry g (as sets of directions up to scale; e.g. the Procrustes
frame, its negative). At a D5-symmetric configuration an equivariant regular-fan selection therefore picks one of ±U, ±F.
**Theorem EQ (certified).** At each of the three configurations p2 (r = 0.312525), m3c (0.331913) and h3 (0.340920) all four frames ±U, ±F are
blocked: kkm/d5/cert_eq_<conf>_<p1p1|m1m1|p1m1|m1p1>.json (frames +U, −U, +F, −F; offsets for ±F scaled by √5 before rounding), 12 VERIFIED by
kkm_verify_hyp.py (which checks the frame against the exact list ±U, ±F and its regular Gram matrix). Hence **every equivariant (canonical)
regular-fan selection with apex chosen per K fails on R5** (at each of the three configurations).

## What this decides, and what stays open
- Decided: a frame-selection rule cannot always select the aligned frame (nor the power frame, PowK), nor any equivariant regular fan
  (Theorem EQ), at these configurations. NOT decided: whether some symmetry-breaking rotation chosen from the contacts alone works there —
  the certificates refute the aligned, power and the four equivariant choices only; the numerics below suggest that every fixed rotation fails
  near r ≈ 0.31–1/3, i.e. that the rotation must depend on K (where KKM gives no finite witness; agent fanwit), but that is not proved.
- In the D5 family FS_al is blocked (τ = 1, γ = 5·10⁻⁴) up to r = 0.3409 and has numerical room above (τ = 0.9997 at 0.3419, 0.9985 at 0.3475,
  0.979 at 0.354, 0.976 at 0.3587; kkm/d5/sol_h*.json).
- Numerical (not certified): at fr031 (r = 0.31) and nearreg0333 (r = 1/3), every fixed rotation tested (7 frames) or found by a rotation
  search (rotopt.py, 356 evaluations, 32-start recheck) is blocked at T = 1. The symmetric atlas {Q, hQ, h′Q} (h, h′ contact symmetries) at
  regular r = 0.31 is jointly blocked at T = 1; atlases of 2–4 random rotations at fr031 at ≥ 0.9945.
- Not decided (would need an exclusion certificate): FS_al restricted to r ≥ 0.355, where its numerical threshold τ is 0.938–0.997 on every
  tested configuration (NOTE.md); no exact exclusion method exists yet (the Shor+RLT relaxation of the 44-variable blocking problem is
  feasible at T = 1 where τ = 0.936, kkm_sdp.py).

## Review
- 2026-12-03 ≈04:53 UTC, fresh review reviewer (Lemma AL, theorem, verifier, R5 membership, decision): A OK (state the positivity hypothesis in
  (iii) — done), B OK (offset ↔ apex in H: c = −(b − b̄𝟙)), C OK (5 VERIFIED rerun; independent spot check of cert_al_m2: Σx = Σy = 0,
  |x₀ − y₀|² = 1, a cell gap 136659421505/274877906944 > 0), D OK (exact radii 7587/25000 … 829783/2500000 strictly inside (0.301, 77/208)),
  E GAP: the certificates do not prove that the rotation must depend on K (another contact-chosen rotation might work) — wording fixed above.
  The four h-certificates (added after the review) use the same verifier (9 VERIFIED).
- 2026-12-03 ≈05:10 UTC, fresh review reviewer on Lemma EQ / Theorem EQ / verifier update: (1) Lemma EQ OK (unique ρ-fixed orbit representative,
  A = B, identities for U_0, F_0; exactly four unordered frames up to scale), (2) equivariance OK (Procrustes fit unique for affinely independent
  contacts), (3) verifier and √5 offset scaling OK, (4) 12 VERIFIED rerun + independent check of cert_eq_p2_p1m1 (cell gap
  1406154382091/1099511627776 > 0, |x₀ − y₀|² = 1), (5) scope OK (symmetry-breaking and K-dependent rotations not excluded). **OVERALL: NO GAPS.**
