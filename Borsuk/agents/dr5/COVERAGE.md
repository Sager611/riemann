# COVERAGE — M5 + ExPowDR cover every five-contact K with 3/8 ≤ r < 759/2000 (agent a research track)

Status: **proved**, given the certified inputs below (each with its own status).  review review 2026-12-02 16:17, START 3, item (2).

## Statement (upper Open5 interval)
Let K ⊂ ℝ⁴ be compact with diam K ≤ 1, B̄(o, √r) its smallest enclosing ball, and p_0..p_4 ∈ K affinely independent contacts
(|p_a − o|² = r) with o = Σ λ_a p_a, λ_a > 0, Σ λ_a = 1.  If **3/8 ≤ r < 759/2000**, K splits into five parts of diameter < 1.
- Lower endpoint r = 3/8: **included** (the contacts are a hypothesis, as in Lean's `Settle4.Open5`; for r > 3/8 they exist by Lemma C, ABPR
  Lemma 2, Lean `Settle4.five_contacts`).
- Upper endpoint r = 759/2000: **excluded** here (it is P7Pow(759/2000, 1/4)'s range r ≥ 759/2000, Lean `P7Pow_final`); the argument below
  would also work at r = 759/2000 (every input is closed there).
- No bridge from finite sets is needed: the statement is about compact K; every part has diameter < 1 strictly (compact cells).

## Inputs
| name | statement used | status | source |
|---|---|---|---|
| Lemma R (i) | λ_min ≤ 183/2000, 3/8 ≤ r ≤ 0.38305 ⇒ T4h applies to T = {a ≠ argmin λ} ⇒ K splits | proved (uses r ≥ 3/8 only in R3(i), monotone, and in T4h) | p7cert R5_reduction.md |
| Lemma P (d) | η_m ≤ 9/128 and r − η_m² ≥ 25105/67652 for some m ⇒ T4h′(529/8192, [−9/128, 3/32]) applies ⇒ K splits (any r) | proved; T4h′ certified (t4vert.c) | R5_reduction.md, LEAN_CERT.md §6 |
| Lemma Delta | five points, pairwise distance ≤ 1, Σ s ≤ 205/277 ⇒ powd:¼ cells (W_a = D_a/4) have diam < 1 (any r) | proved from P7Pow's DirGoodP certificate (Lean: `coverP_3795`, D = 205/277) | METHOD.md §1 |
| Cover | λ_min ≥ 183/2000, all η_m ≥ 1/16, 3/8 ≤ r ≤ 759/2000, Σ s ≥ D″, sorted λ, s_01 in slice j ⇒ (s, r) ∈ Q_j | certified (exact) | METHOD.md §3, aws/ccD |
| Trees | (s, r) ∈ Q_j ⇒ the five power cells of rule W_j(s, r) have diam < 1 | certified (exact) | METHOD.md §4, aws/tchkD |
| Regime | parts A_i = {x ∈ K : i = first argmin_a (‖x − p_a‖² − W_a)} cover K and A_i ⊆ powerCellW(W, p, i) | proved (Lean: `P7Rule_of_P7Pow` for W = βD) | LEAN_IFACE.md |
D″ = 813717991675/2^40 ≤ 205/277 (205·2^40 − 277·813717991675 = 105 > 0).  η_m = λ_m · dist(p_m, conv{p_b : b ≠ m}), s_ab = 1 − |p_a − p_b|².

## Proof (exhaustive case split; each case closed)
Let H₀(r) = min(9/128, √(r − 25105/67652)).  For r ≥ 3/8: r − 25105/67652 ≥ 2116/541216 > 1/256 (2116·256 = 541696 > 541216) and
9/128 > 1/16, so **H₀(r) > 1/16**; also r − H₀(r)² ≥ 25105/67652.
1. λ_min ≤ 183/2000: Lemma R (i) (r < 759/2000 < 0.38305).
2. λ_min > 183/2000 and η_m ≤ H₀(r) for some m: then η_m ≤ 9/128 and r − η_m² ≥ r − H₀(r)² ≥ 25105/67652; Lemma P (d).
3. Otherwise (K ∈ DR(r)): λ_min > 183/2000 and η_m > H₀(r) > 1/16 for all m.
   - 3a. Σ s ≤ 205/277: Lemma Delta, W_a = D_a/4, then Regime.
   - 3b. Σ s > 205/277 ≥ D″: relabel so that λ_0 ≤ … ≤ λ_4 (all hypotheses are permutation invariant; power cells permute with the labels).
     λ_0 ≤ 1/5 and |p_0 − p_1| ≥ η_0/λ_0 ≥ (1/16)/(1/5) (p_1 ∈ conv{p_b : b ≠ 0}), so 0 ≤ s_01 ≤ 231/256 < 0.92: s_01 lies in a slice
     [t_j, t_{j+1}] (t = 0, 0.26, 0.30, …, 0.78, 0.92).  λ_a ≤ 1 − 2r ≤ 1/4 (identity V1, s ≥ 0), so λ lies in a sorted box of the cover.
     Cover ⇒ (s, r) ∈ Q_j; Trees ⇒ the five cells powerCellW(W_j(s, r), p, i) have diam < 1; Regime ⇒ K splits.  ∎
Remarks.  Cases 1–2 are p7cert's Corollary M5 (stated there for 3/8 < r < 0.3795).  Case 3 uses only λ_min ≥ 183/2000 and η_m ≥ 1/16, not
η_m > H₀(r), and not the DR → DR* direct cover.  The same split with D = 813717991676/2^40 (p7cert's P7Pow constant) is certified too
(aws/cc, aws/tchk); D″ is the variant that composes with the Lean constant 205/277.
