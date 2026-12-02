# Deep rest DR(r), 3/8 < r < 0.3795 — prove or falsify (agent p7cert)

Task (orchestrator, review 2026-12-02_0820, "Open5"): every five-contact K with 3/8 < r < 0.3795 in
DR(r) = {λ_min > 183/2000, η_m > H₀(r) ∀m}, H₀(r) = min(9/128, √(r − 25105/67652)) (Corollary M5, R5_reduction.md)
splits — rigorous lemma — or an admissible exact obstruction in DR(r). No threshold polishing.

## Prediction (written 2026-12-02 08:26 UTC, before new computation)
- P1 (75%): DR(r) splits for all r ∈ (3/8, 0.3795); no admissible obstruction. Basis: adversary max 0.9987 (r ↓ 3/8) for powd:¼ on
  pairs ≥ 0.55 plus crux's merged-pair cap on the closest pair ≤ 0.55 (≤ 0.9875); powd:¼ alone ≤ 0.993 for r ≥ 0.37604.
- P2 (90%): powd:¼ ALONE fails on DR(r) for r ≲ 0.3756 (adversary 1.0058 at r = 0.37505, 1.0049 at 0.3752 on DR ∩ {η > 0.0664}); an exact
  admissible falsifier (7 rational points: 5 contacts, two points of one power cell at distance exactly 1) exists.
- P3 (10%): a rigorous proof of the full band by the deadline — the worst margin tends to ≈ 0.001 as r ↓ 3/8, and certification needs
  weight boxes (s-polytopes alone fail). (30%): a rigorous proof on [0.37604, 0.3795) with power cells alone (margin ≥ 0.007).
## Stop triggers
- T1: exact falsifier for powd:¼ alone verified ⇒ record; stop proving "power cells alone" below 0.37604.
- T2: if the best power diagram of the five contacts (all weights free) at the worst DR instance near 3/8 is ≥ 0.995, power
  diagrams cannot carry a uniform-margin proof there ⇒ stop that route near 3/8 and record the barrier.
- T3: a rigorous single-configuration check of a hard case disagrees with the numerics ⇒ stop and re-examine the adversary.
- T4: a cost estimate above 20,000 (weight box, cell) evaluations for one r-slice ⇒ no scaling; report the cost.
- T5: no new computations after 2026-12-03 16:00 UTC; DONE by 21:00 UTC.

## Result 1 — exact falsifier: powd:¼ alone fails on DR(r) (trigger T1, 2026-12-02 ≈09:10 UTC)
powfalsifier.py on the adversary optimum aws/t5f/adv5_0.37505_powd_0.25_p1_s1_l1.0_111.json (region DR ∩ {η > 0.0664}, 1.0058) →
powfals_DR.json: X = {p_1..p_5, x, y} ⊂ ℚ⁴, exact checks (Fractions): |p_a|² = R = 37503499/10⁸ ∈ (3/8, 0.3795); 0 = Σλ_a p_a with
λ = (0.2331, 0.2499, 0.2331, 0.1420, 0.1420) > 183/2000; η = (0.1857, 0.2040, 0.1857, 0.0664, 0.0664) > H₀(R) = 0.0628 (exact
distances to the convex hulls); contact edges 0.4899, 0.9632 and eight just below 1; all distances in X ≤ 1, |x − y| = 1, |x|², |y|² < R;
x, y in the powd:¼ power cell of p_1, strictly against the four rivals j ≠ 1 (power-score margins 6.0·10⁻⁴, 2.1·10⁻³); λ is the exact rational solution of
Σλ_a p_a = 0, Σλ = 1 (values above rounded); affine independence: augmented 5×5 determinant ≈ −0.324 ≠ 0. Minimality of B(0, √R):
Σλ_a|p_a − c|² = R + |c|² for every c. Independent exact verifier verify_powfals.py: VERIFIED. Reviewer 09:06 UTC GAPS (rounded λ
shown as exact; affine independence not argued) → fixed. So X is an admissible K in DR(R) whose power-cell partition has a
part of diameter 1. **PowDR with power cells alone is false near 3/8** (fresh reviewer 09:13 UTC: NO GAPS; 09:06 and 09:11 GAPS were wording only). Its closest pair (0.49) lies in the merged-pair-cap domain
(closest pair ≤ 0.55) of the proposed decomposition, which the adversary does not break (≤ 0.9875).

## Result 2 — direct T4h′ cover (rigorous reduction DR → DR*)
T4h′(D, [h₀, h₁]) needs only Σ s_{T_m} ≤ D and h_m ∈ [h₀, h₁] for some four contacts T_m = {a ≠ m}; Lemma P only *guarantees* this
via η_m (|h_m| ≤ η_m, Σ s_{T_m} ≤ d4(r − η_m²)), which is lossy. Frame bit: h_m = −λ_m z_m/(1 − λ_m) with z_m ≤ ½, so h_m = −dist(o, H_m)
is impossible when dist(o, H_m) > λ_m/(2(1 − λ_m)). Hence K splits whenever, for some m and some certified instance (D, H⁻, H⁺) ∈
{(529/8192, 9/128, 3/32), (1199/16384, 1/16, 17/256), (675/8192, 3/64, 9/128), (1311/16384, 41/1024, 1/16)}:
Σ s_{T_m} ≤ D, dist(o, H_m) ≤ H⁺, and (dist(o, H_m) ≤ H⁻ or dist(o, H_m) > λ_m/(2(1 − λ_m))). DR* = DR minus these; checkable exactly
(dist(o, H_m) = λ_m dist(p_m, H_m), a ratio of Gram determinants). Example (aws/t5v/…_p5_…_112.json, r = 0.37505, powd:¼ 0.9987): dropping the
light contact (λ = 0.1014) leaves Σ s_T = 0.0637 ≤ 529/8192 and dist(o, H) = 0.0625 > λ/(2(1 − λ)) = 0.0564, so h = +0.0625 ≤ 3/32:
covered by (d), although η > H₀. The falsifier of Result 1 is not covered (Σ s_T = 0.0723, dist = 0.0664 < 0.0827 = λ/(2(1 − λ)), and
no instance has D ≥ 0.0723 with H⁻ ≥ 0.0664). Code: t5cap_adv.py (t4cover_g). **Reviewer 09:26 UTC: NO GAPS** (direct-cover lemma, frame-bit sign rule).
## Result 3 — margins (numerical; t5cap_adv.py regions DRS/DRSP/DRSM; aws/drs1, drs2, drs2m .jsonl)
- powd:¼ on DR*: still fails near 3/8 — split apex escapes the cover at its edge (Σ s_T ≈ 0.0645, pair 0.47–0.49): 1.0146 (r = 0.37505),
  1.0103 (0.3752), 1.0030 (0.3755); passes from 0.376: 0.9928 (0.376), 0.9870 (0.377), 0.9815 (0.378).
- decomposition on DR*: powd:¼ on pairs ≥ 0.55 ≤ 0.9934 (0.37505), 0.9928, 0.9916, 0.9905 (0.3758); crux's merged-pair cap (C = −0.22) on
  closest pair ≤ 0.55 ≤ 0.9858, 0.9845, 0.9819, 0.9793.
- T2 (best power diagram, all five weights free; powopt.py, Nelder–Mead over weights, diameters by multi-start SLSQP): at the worst
  V-shape (r = 0.37505, powd:¼ 0.9987) the optimum is 0.9734 (all five cells equal); at the falsifier's split apex (powd:¼ 1.0058) it
  is 0.9750 (light pair's weights ≈ 0.30·D instead of 0.25·D; the V-shape wants ≈ 0.15·D). **T2 not triggered**: power diagrams keep a
  margin ≈ 0.025 at the hard instances, but the weights must depend on the configuration type (no single β, as crux found).
- Scan (aws/popt1.jsonl): the best power diagram on 45 hard instances (worst configurations of powd:β, β ∈ {0.2, 0.25, 0.3, 0.35},
  regions DR/DR*/ETA*, r ∈ (0.375, 0.3795)): max 0.9834 (r = 0.3755), all others ≤ 0.9803, typical 0.973–0.977 near 3/8.
## Result 4 — cost of a rigorous proof (trigger T4)
A proof needs, per r-slice, weight boxes (λ-boxes: the s-polytopes alone contain inadmissible two-edge vertices and light-contact
configurations where every fixed rule fails) with per-box weights, each (box, cell) carrying a direction certificate (P7POW-like tree)
checked at all vertices of its s-polytope (≈ 70–700 vertices; pbox2.py: 684). Estimates: the sorted weight region {0.0915 ≤ λ_1 ≤ … ≤ λ_5 ≤ 1 − 2r} has
volume 1.25·10⁻⁶ near 3/8 (Monte Carlo) ⇒ ≈ 300 boxes of width 0.008 or ≈ 4,900 of width 0.004 per r-slice; × 5 cells × ≈ 9 slices
of width 0.0005 ⇒ 14,000–220,000 (box, cell) certificates; P7POW needed 5,436
leaves for 11 vertices, so each certificate is ≈ 10³–10⁴ leaves × 10²–10³ vertices × 8 corners. That is ≈ 10¹¹–10¹² corner checks plus
≈ 10⁸ multiplier fits — beyond this session's compute (and needs a C generator/checker, a soundness review of the box polytopes, and
finer boxes where the margin is 0.017). **T4 triggered: no scaling.**
## Result 5 — rigorous evaluation of the hard cases (trigger T3: numerics confirmed)
P7ONE certificates (powone.py generator, powone_check.py exact checker = refereed P7Pow checker with one vertex s* and constant
offsets c_j = (W_j − W_0)/2, which is the power cell because |x − p_j|² − |x − p_0|² = 2a_j for equal norms): for the falsifier's
contacts (powfals_DR.json) with W = (0, −721/50000, 0, 5581/25000, 22323/100000) and for the near-3/8 V-shape (conf_vshape.json,
r = 37503499/10⁸, λ_min = 0.1014) with W = (0, −343/25000, −2557/25000, −351/12500, −5623/50000), all five cells ∩ ⋂B(p_a, 1) have
diameter < 1 (one/fals_c0–c4.txt: 403/319/424/347/347 leaves; one/vshape_c0–c4.txt: 256/249/158/228/200 leaves; CERTIFICATE OK, exact).
So both hard configurations split, and the falsifier of Result 1 obstructs only the fixed rule powd:¼. Reviewer 09:26 UTC: NO GAPS
(specialization sound; all ten certificates rerun OK).
## Conclusion (2026-12-02 09:30 UTC; final for this task)
- FALSIFIED (rigorous, reviewed 09:13): PowDR — powd:¼ power cells alone on DR(r) — at r = 37503499/10⁸ (Result 1).
- PROVED (reviewed 09:26): DR → DR* (direct T4h′ cover, Result 2); the two hardest configurations found split by explicit power
  diagrams (Result 5).
- NOT SETTLED: the deep rest DR*(r), 3/8 < r < 0.3795. Numerically it splits (ExPowDR: best power diagram ≤ 0.9834 at 45 hard
  instances; fixed two-rule decomposition ≤ 0.9934); no obstruction in sight (P1 holds). A proof needs ≥ 14,000 box-cell certificates
  (Result 4): stopped by T4. Triggers: T1 hit, T2 not hit, T3 passed, T4 hit.
- Open obligation for the Lean reduction: ExPowDR on DR*(r) (LEAN_CERT.md §6). Do not formalize PowDR.
