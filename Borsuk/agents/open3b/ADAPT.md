# ADAPT.md — contact-adapted central fans: a reopening trigger candidate for the parked UB(1) route at r = 1/3 (open3b, 2026-12-03 00:38 UTC)

Labels: PROVED, NUMERICAL.  Context: UB(1) at r = 1/3 (Haar-random central simplex fan, E[#closed cells holding a diametral pair] < 1)
is parked (review 0012): room ×2.5 (sup E_1 ≈ 0.40 at the contact star, certified >= 0.36571 by cex4), and cap's union techniques lose
more than ×2.5.  Here the frame measure is changed, not the rule.

## Definition and lemma
**Contact-adapted frames** A_M: frames Q (cells T_1..T_5 of the rotated regular simplex) such that the three contact directions p̂_k lie in
three distinct closed cells and, for EVERY closed cell T containing p̂_k, max_{v ∈ T} ∠(p̂_k, v) <= 120° − M, i.e. d(−p̂_k, T) >= 60° + M
(spherical distance: d(−p̂, T) = 180° − max_{v∈T} ∠(p̂, v)).  (The codes test the argmax cell only; ties have Haar measure 0.)  μ_M = Haar measure
conditioned on A_M (P_Haar(A_2) ≈ 0.369, estimate).
**Lemma A (PROVED, elementary).** (i) If E_{μ_M}[#closed cells holding a pair of X at distance >= T] < 1, then some frame in A_M splits X
into five parts with all same-part distances < T (as for UB).  (ii) For Q ∈ A_M, no closed cell holds a contact and a point z with
|p_k − z| >= T whenever 2 arcsin(T/(2R)) > 120° − M STRICTLY (reviewer: at equality the cutoff can be attained).  Proof: z = 0 is excluded
(|p_k| = R < T); for s = |z| ∈ (0, R] and d = |p_k − z| >= T, cos ∠(p̂_k, ẑ) = (R² + s² − d²)/(2Rs) decreases in d and has s-derivative
(s² + d² − R²)/(2Rs²) > 0 when d >= T >= R, so ∠ >= 2 arcsin(T/(2R)) (value at s = R, d = T); the contacts lie in distinct cells.  So
contact-involving pairs are NEVER captured; for M = 2° this holds for every T > 2R sin 59° = 0.98975.  Reviewer (2026-12-03 00:50 UTC):
GAPS on wording only (monotonicity in |z| needs d >= R; strictness; ties; z = 0) — all fixed here.

## Numbers (NUMERICAL, estimates; ub_adapt.py 3,000 frames, star_E1_ad.py 6,000 frames, T = 0.999 unless stated)
| set | Haar E | adapted E (M = 2°) |
|---|---|---|
| continuum contact star X_0 (exact antipodes, 8,000 grid points, T = 1) | 0.377 (0.197 contact pairs + 0.180 Σ_0 pairs) | 0.091 (0 + 0.091) |
| star0 (1,503 points) / star-plus s54 (1,912) | 0.361 / 0.386 | 0.075 / 0.083 |
| spread adversaries adv740 / adv1281 | 0.310 / 0.334 | 0.163 / 0.182 |
| C15* / tstar_r333 (certified T* set) | 0.092 / 0.085 | 0.061 / 0.057 |
The extremal structure changes: the contact star drops ×4; spread adversaries ×1.9.  The decisive question is an adversary
re-optimised against adapted frames (P-ADAPT in STATUS.md, AWS ad201–ad204).
