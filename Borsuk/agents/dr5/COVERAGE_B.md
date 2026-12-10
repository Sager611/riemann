# COVERAGE_B — five contacts just below 3/8: r_B ≤ r ≤ 3/8 (agent a research track)

Status: **proved given certified inputs; the band-B certificates are being exported ([local file])**.  r_B := 50351/135868 + 1/256 =
3256431/8695552 ≈ 0.3744939.  Same setting and notation as COVERAGE.md (five affinely independent contacts with positive weights λ).

## Statement
If r_B ≤ r ≤ 3/8 (both endpoints included), K splits into five parts of diameter < 1.  With COVERAGE.md (3/8 ≤ r < 759/2000) and P7Pow
(r ≥ 759/2000): every five-contact K with r ≥ r_B splits.

## Inputs
| name | statement used | status | source |
|---|---|---|---|
| Lemma R′ | 77/208 < r ≤ 3/8, λ_m = λ_min ≤ 2/27, r(1 − 2λ_m)/(1 − λ_m)² ≥ 77/208 ⇒ T4h′(1311/16384, [−41/1024, 1/16]) applies | proved; T4h′ certified | p7cert R5_reduction.md |
| Lemma P (b) | η_m ≤ 1/16 and r − η_m² ≥ 50351/135868 for some m ⇒ T4h′(1199/16384, [−1/16, 17/256]) applies (any r) | proved; T4h′ certified | R5_reduction.md |
| Lemma Δ | as in COVERAGE.md (Σ s ≤ 205/277) | proved | METHOD.md §1 |
| Cover B | λ_min ≥ 2/27, all η_m ≥ 1/16, r_B ≤ r ≤ 3/8, Σ s ≥ D″, sorted λ (λ_a ≤ 1 − 2r_B), s_01 in slice j ⇒ (s, r) ∈ Q^B_j | certified (exact) | aws/certB, DR5Q_B.txt |
| Trees B | (s, r) ∈ Q^B_j ⇒ the five power cells of rule W^B_j have diam < 1 | certified (exact) | aws/certB |

## Proof
1. λ_min ≤ 2/27: for λ ≤ 2/27, (1 − 2λ)/(1 − λ)² ≥ (23/27)/(25/27)² = 621/625 (decreasing in λ), so r(1 − 2λ_m)/(1 − λ_m)² ≥
   r_B · 621/625 = 0.372097… ≥ 77/208 = 0.370192…; also 77/208 < r_B ≤ r ≤ 3/8.  Lemma R′.
2. λ_min > 2/27 and some η_m ≤ 1/16 (any witness point of conv T, as in COVERAGE.md): r − η_m² ≥ r_B − 1/256 = 50351/135868.  Lemma P (b).
3. Otherwise λ_min > 2/27 and η_m > 1/16 for all m: Σ s ≤ 205/277 ⇒ Lemma Δ; else sorted labelling, s_01 ≤ 1 − (5/16)² < 0.92
   (λ_0 ≤ 1/5), λ_a ≤ 1 − 2r ≤ 1 − 2r_B (V1); Cover B ⇒ (s, r) ∈ Q^B_j; Trees B ⇒ five power cells of diameter < 1; regime lemma.  ∎
Note: the band-B box list reaches λ = 1 − 2r_B ≈ 0.2510 (V2 only gives λ_a ≤ 1 − 2r below 3/8; a first list stopped at 1/4 — fixed,
the enlarged slice polytopes aggB2 contain the old ones).
