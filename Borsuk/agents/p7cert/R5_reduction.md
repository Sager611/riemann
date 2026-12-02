# R5 reduction: five contacts with a light contact or a split apex fall to T4h (agent p7cert)

Status: **PROVED** (given the certified computations). Lemma R: proof below, certified sub-step R4 (tet_height_cert.py, exact rationals);
reviewer 2026-12-02 05:12 UTC GAPS (one rounding: √0.3081 > 0.555067, not 0.555068; fixed), fresh reviewer 05:14 UTC NO GAPS.
T4h — agent crux (Borsuk/agents/crux/T4h_note.md, certified by t4vert.c, cert/t4h_*): referee (p7cert's reviewer) 05:21 UTC NO GAPS;
the three interval certificates rerun independently (gcc build on AWS, aws/t4h_rerun/): ALL OK, 19,744 / 13,120 / 19,648 patches.

**Setting (R5).** K ⊂ ℝ⁴ compact, diam K ≤ 1, minimal ball B̄(o, √r), 3/8 < r ≤ 0.38305. Contacts p_1..p_5 ∈ K, |p_a − o|² = r,
affinely independent, o = Σ λ_a p_a, λ_a > 0, Σ λ_a = 1 (Lemma C). q_ab = |p_a − p_b|² ≤ 1, s_ab = 1 − q_ab.

**T4h (crux).** Let I be four indices, H = aff{p_a : a ∈ I}, n a unit normal of H with max_K ⟨x − o, n⟩ ≤ ½, h = ⟨p_a − o, n⟩ (a ∈ I),
o′ = o + h n. If r ≥ 3/8, o′ ∈ conv{p_a : a ∈ I} and −13/256 ≤ h ≤ 1/16, then A_0 = {x ∈ K : ⟨x − o, n⟩ ≤ C} and the four
cylinders A_a = {x ∈ K : ⟨x − o, n⟩ ≥ C, π_H(x) in the Voronoi cell of p_a in H} have diameter < 1 (C = −15/64 if h < 0, −13/64 if h ≥ 0).

**Lemma R.** In R5 let m be an index and I = {1..5} \ {m}. Assume
 (i) λ_m = min_a λ_a ≤ 183/2000 (= 0.0915), or
 (ii) min_a λ_a ≥ 183/2000 and λ_m |p_m − p_k| ≤ 13/256 for some k ≠ m.
Then the hypotheses of T4h hold for I. Hence K splits into five parts of diameter < 1.

**Proof.**
- **R0 (identities).** (a) Σ_b λ_b q_ab = 2r for every a [q_ab = 2r − 2⟨p_a − o, p_b − o⟩ and Σ_b λ_b (p_b − o) = 0].
  (b) r = Σ_{a<b} λ_a λ_b q_ab [Jung identity]. (c) Σ_{a<b; a,b ≠ m} λ_a λ_b q_ab = r(1 − 2λ_m) [(b) minus λ_m Σ_b λ_b q_mb = 2rλ_m].
- **R1 (height of o over H).** ⟨p_a − o, n⟩ = h for a ∈ I, so 0 = Σ_a λ_a ⟨p_a − o, n⟩ = (1 − λ_m) h + λ_m z_m with z_m = ⟨p_m − o, n⟩:
  h = −λ_m z_m/(1 − λ_m); z_m ≤ ½ (p_m ∈ K) and z_m ≥ −√r. Also |h| = dist(o, H) = λ_m dist(p_m, H) (o − λ_m p_m ∈ (1 − λ_m) H).
- **R2 (h-range).** (i): λ ↦ λ/(1 − λ) increases, so h ≥ −(183/2000)/(2 · 1817/2000) = −0.050358… > −13/256 and
  h ≤ (183/2000) √0.38305 /(1817/2000) = 0.062334… < 1/16. (ii): |h| ≤ λ_m |p_m − p_k| ≤ 13/256, as p_k ∈ H.
- **R3 (edges of the tetrahedron T = conv{p_a : a ∈ I}).** (i): μ_a = λ_a/(1 − λ_m) (a ∈ I) is a probability vector, so by R0(c)
  g4(s_T) := max_{μ∈Δ₃} Σ μ_a μ_b (1 − s_ab) ≥ r(1 − 2λ_m)/(1 − λ_m)² ≥ ρ₅ := (3/8)(1 − 2·183/2000)/(1 − 183/2000)² = 0.371196…
  (decreasing in λ_m, increasing in r). Lemma S4 (crux, T4_note (e): g4 ≥ ρ > 1/3 ⇒ Σ s ≤ (3 − 8ρ)/(4ρ − 1)) gives Σ_{T} s ≤ 0.062772,
  so every squared edge of T is ≥ 0.937228 ≥ 0.9372.
  (ii): Lemma S (five contacts; LEAN_CERT S2): r > 3/8 ⇒ Σ_{all pairs} s < 1. δ := |p_m − p_k| ≤ (13/256)/λ_m ≤ (13/256)/(183/2000),
  so s_mk = 1 − δ² ≥ 1 − c, c = ((13/256)/(183/2000))² = 0.308009…; (m,k) is not an edge of T, so every edge e of T has
  s_e < 1 − s_mk ≤ c and squared edge > 1 − c ≥ 0.6919.
- **R4 (heights of T; certified, tet_height_cert.py, exact rational branch and bound on h² = det G₃/det G₂).** Squared edges in
  [0.9372, 1] ⇒ all heights ≥ ½. Squared edges in [0.6919, 1] ⇒ all heights² ≥ 0.3081, so heights ≥ √0.3081 > 0.555067 > (13/256)/(183/2000) = 0.554986…
- **R5 (o′ ∈ conv T).** Let π be the orthogonal projection onto H, y = π(p_m) = Σ_{a∈I} ν_a p_a (barycentric in H, Σν = 1).
  Then o′ = π(o) = Σ_{a∈I} (λ_a + λ_m ν_a) p_a. ν_a is affine on H, ν_a(p_b) = [a = b], |∇ν_a| = 1/h_a (h_a = height of T at p_a),
  and |y − p_b| ≤ |p_m − p_b| ≤ 1 for b ∈ I (π is 1-Lipschitz and fixes H).
  (i): ν_a(y) ≥ 1 − |y − p_a|/h_a ≥ 1 − 1/h_a ≥ −1, so λ_a + λ_m ν_a ≥ λ_a − λ_m ≥ 0 (λ_m minimal).
  (ii): |y − p_k| ≤ δ, so ν_a(y) ≥ [a = k] − δ/h_a; for a = k this is ≥ 1 − δ/h_k > 0; for a ≠ k,
  λ_a + λ_m ν_a ≥ λ_a − λ_m δ/h_a > 0, because λ_a h_a ≥ (183/2000)·√0.3081 > 13/256 ≥ λ_m δ (exactly: (183/2000)² · 3081/10000 = 0.00257949… > (13/256)² = 0.00257874…).
- **R6.** The five contacts are affinely independent, so any four are; r ≥ 3/8. With R2 and R5 all hypotheses of T4h hold. ∎

## Lemma R′ — light contact below 3/8 (77/208 < r ≤ 3/8)
**T4h′(D, [h₀, h₁], C(·)) (certified).** Same rule and setting as T4h, but WITHOUT the hypotheses o′ ∈ conv and r ≥ 3/8: if the
defect vector s_T of the four contacts lies in conv{0, D e_k} (k = 1..6) and h ∈ [h₀, h₁], the five parts have diameter < 1.
[T4's proof (T4_note (a)–(d), (f), (g)) never uses o′ ∈ conv; it enters T4h only through Lemma S4 to put s_T in the simplex. The
heavy contacts lie on the 2-sphere S(o, √r) ∩ H, centred at o′, so the coordinates of T4h are valid for any tetrahedron; r = ρ(s_T) + h².]
Certificates (crux's t4vert.c, gcc build on AWS; the r0 input is informative only), all inputs binary64-exact:

| D | h-piece | C | patches | result |
|---|---|---|---|---|
| 1311/16384 | [−41/1024, −5/256] | −15/64 | 54,720 | ALL OK |
| 1311/16384 | [−5/256, 0] | −7/32 | 30,336 | ALL OK |
| 1311/16384 | [0, 5/256], [5/256, 5/128], [5/128, 1/16] | −13/64 | 22,832 / 15,344 / 12,432 | ALL OK |

(aws/t4hprime/. Exploratory decimal grid: D = 2/25 passes the same pieces, D = 1/10 fails on h < 0; aws/t4hgrid/.)
Reviewer 2026-12-02 06:34 UTC: NO GAPS (caveat: exact endpoint coverage of the inputs — met by the dyadic table above).

**Lemma R′.** Let 77/208 < r ≤ 3/8 and m with λ_m = min λ, λ_m ≤ 2/27 and r(1 − 2λ_m)/(1 − λ_m)² ≥ 77/208. Then T4h′(1311/16384,
[−41/1024, 1/16], C) applies to the four contacts ≠ m, with C = −15/64 on [−41/1024, −5/256), −7/32 on [−5/256, 0), −13/64 on [0, 1/16].
*Proof.* (a) By R1, h ∈ [−λ_m/(2(1 − λ_m)), λ_m√r/(1 − λ_m)] ⊂ [−1/25, (2/25)√(3/8)] ⊂ [−41/1024, 1/16] (λ ↦ λ/(1 − λ) increasing, λ_m ≤ 2/27).
(b) By R0(c), μ = λ_T/(1 − λ_m) gives g4(s_T) ≥ r(1 − 2λ_m)/(1 − λ_m)² ≥ 77/208 > 1/3, so Lemma S4 gives Σ s_T ≤ (3 − 8·77/208)/(4·77/208 − 1)
= 2/25 ≤ 1311/16384; with s_T ≥ 0 this is s_T ∈ conv{0, (1311/16384)e_k}. (c) The four contacts are affinely independent. ∎
Threshold: λ*(r) = min(2/27, Λ(r)), Λ(r) solving r(1 − 2Λ)/(1 − Λ)² = 77/208: ≈ 0.0167 (r = 0.3703), 0.0445 (0.371), 0.065 (0.372),
2/27 (r ≥ 0.3727); the lemma's condition is the exact inequality. With Lemma R: every five-contact K with 77/208 < r ≤ 0.38305 and
λ_min ≤ λ*(r) splits.

## Lemma P — the η-reduction (any r; replaces Lemma R (ii))
For an index m let T = {a ≠ m}, H_m = aff{p_a : a ∈ T} and **η_m = λ_m · dist(p_m, conv{p_a : a ∈ T})**.
- **P1.** dist(o, H_m) = λ_m dist(p_m, H_m) ≤ η_m. [o = λ_m p_m + (1 − λ_m)c, c = Σ_{a∈T} λ_a p_a/(1 − λ_m) ∈ conv T ⊂ H_m; a signed
  distance to H_m is affine and vanishes at c; conv T ⊂ H_m.]
- **P2.** g4(s_T) ≥ r − η_m². [Let y = Σ_{a∈T} ν_a p_a (ν ∈ Δ_T) be the point of conv T nearest p_m and μ = λ_T + λ_m ν ∈ Δ_T. For
  probability weights, Σ_{a<b} μ_a μ_b |p_a − p_b|² = Σ_a μ_a |p_a − o|² − |Σ_a μ_a (p_a − o)|² = r − |Σ_{a∈T} μ_a (p_a − o)|², and
  Σ_{a∈T} μ_a (p_a − o) = −λ_m (p_m − o) + λ_m (y − o) since Σ_all λ_a (p_a − o) = 0. Hence the sum is r − λ_m²|y − p_m|² = r − η_m².]
- **Lemma P.** Let ρ₀ > 1/3, D ≥ (3 − 8ρ₀)/(4ρ₀ − 1) and let T4h′(D, [−H, H], C) be certified. If η_m ≤ H and r − η_m² ≥ ρ₀ for
  some m, then K splits into five parts of diameter < 1. *Proof.* With n oriented by the frame bit, |h| = dist(o, H_m) ≤ η_m ≤ H (P1);
  g4(s_T) ≥ r − η_m² ≥ ρ₀ > 1/3 (P2), so Lemma S4 gives Σ s_T ≤ (3 − 8ρ₀)/(4ρ₀ − 1) ≤ D, and s_T ≥ 0 (diam K ≤ 1); the four
  contacts are affinely independent. T4h′ applies. ∎
- Since η_m ≤ λ_m |p_m − p_k| for every k ≠ m (p_k ∈ conv T), λ_m |p_m − p_k| ≤ H together with r − H² ≥ ρ₀ implies both hypotheses
  (r − η_m² ≥ r − H²). So the instance (529/8192, 1/16, 95/256) contains Lemma R (ii) (r > 3/8 ⇒ r − (13/256)² > 95/256), with no
  bound on min λ and no R3–R5.
- Instances: (D, H, ρ₀) = (1311/16384, 41/1024, 77/208) [certified above]; (529/8192, 1/16, 95/256) needs the extra piece
  h ∈ [−1/16, −41/1024] (D = 529/8192 ≥ 2/31 = (3 − 8ρ₀)/(4ρ₀ − 1)); then every K with r > 3/8 and some η_m ≤ 1/16 splits, and
  larger H for larger r (η_m ≤ √(r − 95/256): 0.070 at r = 0.376, 0.083 at 0.378) if wider h-pieces certify (running: aws/t4hP/).
- Falsified first: identity P2 and P1 on 2,000 random configurations (max error 2.7e-15, numpy). Reviewer 2026-12-02 07:28 UTC: GAPS
  (remark only: η-bound alone does not give r − η² ≥ ρ₀; fixed); fresh reviewer 07:30 UTC: NO GAPS (P1, P2, statement, remark, arithmetic).

**Coverage.** Lemma R (i) (λ_min ≤ 0.0915), Lemma R′ and Lemma P settle every R5 configuration with a light contact or a small η.
The rest of R5 (min λ > 0.0915 and η_m > H for all m) is open below 0.3795 (P7Pow covers r ≥ 0.3795).
Numerics on the older, larger rest (adversary t5cap_adv.py, WREG=TD, NOWIT; aws/deep1.jsonl): powd:β fails at r ≤ 0.378 on two
boundary families — split apex just outside (λ = 0.133, pair 0.38–0.42: β = 0.3 gives 1.036 at r = 0.376) and V-shape just outside
(λ_min = 0.0915, two edges ≈ 0.78: β = 0.35 gives 1.014) — and works at r = 0.379 (β = 0.25: 0.989). Merged-pair cap (crux mcap,
C = −0.21) on the rest with the closest pair ≤ 0.45: ≤ 0.976 at r ∈ {0.3752, 0.376} (aws/lcap2.jsonl).
