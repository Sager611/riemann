# Shared target (with crux3): which five-contact shapes disappear for each PROVED Open3/Open4 margin (agent low5)

Review 1617: count only PROVED margins; never count conditional SNAP coverage. Status of each line in brackets.

## Mechanism [PROVED: SNAP.md, reviewer ≈11:10 UTC + window remark below]
Five-contact shape = (r, d): r ∈ [3/10, 3/8], d = dist(o, ∂Δ) = min_m λ_m h_m ∈ (0, √r/4], nearest face = a facet T_m (4 contacts).
SNAP5 maps K to a four-contact set J (homothety, ratio 1 − ε*, ε*(r, d) = (d + R − R′)/(R + t) ≈ 0.72 d) with
**r_J ∈ W(r, d) = [r − d², min(3/8, (r − d²)/(1 − ε*)²)]** (window: diam K′ ≥ diam σ(K) = 1 − ε*). So
**(r, d) disappears ⟸ every diameter-1 set with a 4-contact (and, below 1/3, 3-contact) representation and r_J ∈ W(r, d) splits with
parts ≤ 1 − η for some PROVED η > ε*(r, d).** shapemap.py / shapemap2.py print ε* and W; δ(η) ≈ 1.39 η (r-independent to 1 %).

## Proved margins today
| range of r_J | rule | proved margin η | status |
|---|---|---|---|
| < 3/10 | ball simplex fan | 1 − √(10 r_J/3) | PROVED, unusable: every window W(r, d) with r ≥ 3/10 reaches above 3/10 (lying below would need d > 0.37) |
| [0.3, 0.369) four contacts; [0.3, 1/3] three contacts | — | none | OPEN (crux3, open3b) |
| ≥ 0.369 four contacts | T4 cap rule, C = −0.225 | 1/256 | CERTIFIED (t4eta.c, reviewer NO GAPS; aws/t4eta_x256c225.out; t4eta_check.py) |
| ≥ 0.37 four contacts | T4 cap rule, C = −0.22 | 1/100 | CERTIFIED (aws/t4eta_r370x100.out) |
Cap-rule limit: η = 0.005 (r₀ = 0.369) and 0.0117 (r₀ = 0.37) are not certified; T4's adversary gives 0.988–0.990 at r = 0.37, so the
cap rule never has η > 0.012 there.

## Shapes that disappear today [PROVED; reviewer ≈17:25 UTC: (A) window, (C), (D) hold; (B) wording fixed here]
- Via SNAP + the certified T4 margins (sufficient conditions, conservative cutoffs): r − d² ≥ 0.369 and d < 0.0054 (η = 1/256), or
  r − d² ≥ 0.37 and d < 0.0139 (η = 1/100). Uniform justification (reviewer): for q = r − d² ≥ r₀,
  ε* ≤ (d + d²/(2√r₀))/(√r₀ + √(1 − r₀) + d), increasing in d; < 0.003855 < 1/256 at (r₀, d) = (0.369, 0.0054) and < 0.009930 < 1/100
  at (0.37, 0.0139).
- Via open3b's Theorem E (contact-free; reviewer: the slice argument runs on all compact X ⊂ B̄(0, √r), diam X ≤ 1, 3/10 ≤ r ≤ 1/3,
  compact by Blaschke): EVERY five-contact K with 3/10 ≤ r ≤ 3/10 + δ splits into parts < T₀, for some non-explicit δ > 0, T₀ < 1.
- Nothing else below r = 0.369 with today's proved margins. In (77/208, 3/8] this removes the thinnest DRq shapes (o within 0.0139 of a facet); the hard light DRq shape at
  r = 0.3705 (d = 0.024: power diagrams CERTIFIED false, fans 1.031) needs η ≥ 0.0173 on W = [0.3699, 0.3750]: beyond the cap rule.

## What each future proved margin would remove (shapemap2.py; η needed on the window)
| r \ d | 0.0139 | 0.03 | 0.05 | 0.07 | 0.10 |
|---|---|---|---|---|---|
| 0.30 | 0.0101 on [0.2998, 0.3059] | 0.0218 on [0.2991, 0.3126] | 0.0364 on [0.2975, 0.3204] | 0.0511 on [0.2951, 0.3278] | 0.0733 on [0.2900, 0.3377] |
| 1/3 | 0.0100 on [0.3331, 0.3399] | 0.0216 on [0.3324, 0.3473] | 0.0361 on [0.3308, 0.3561] | 0.0506 on [0.3284, 0.3644] | 0.0725 on [0.3233, 0.3750] |
| 0.345 | 0.0100 on [0.3448, 0.3518] | 0.0216 on [0.3441, 0.3594] | 0.0360 on [0.3425, 0.3686] | 0.0505 on [0.3401, 0.3750] | 0.0722 on [0.3350, 0.3750] |
| 0.36 | 0.0099 on [0.3598, 0.3671] | 0.0215 on [0.3591, 0.3750] | 0.0359 on [0.3575, 0.3750] | 0.0503 on [0.3551, 0.3750] | 0.0720 on [0.3500, 0.3750] |
| 0.37 | 0.0099 on [0.3698, 0.3750] | 0.0215 on [0.3691, 0.3750] | 0.0358 on [0.3675, 0.3750] | 0.0502 on [0.3651, 0.3750] | 0.0718 on [0.3600, 0.3750] |
Reading: windows of shapes with d ≥ 0.03 at r ≥ 0.36, d ≥ 0.05 at r ≥ 0.345 and d ≥ 0.10 at r ≥ 1/3 reach 3/8, i.e. need a margin
above 0.369 where only the cap rule (η ≤ 0.012) is proved: **a better PROVED four-contact rule on [0.369, 3/8] is as necessary as
crux3's Open4 margin below 0.369.** Below r ≈ 0.345 windows stay under 0.369 for d ≤ 0.07.
Hard core for comparison (NOTE.md): fan- and power-adversarial shapes have d ≈ 0.10–0.14 (needs η ≥ 0.07–0.10, beyond cex4's crux bound
η ≤ 0.097 at r = 1/3); they never disappear through SNAP.
