# Shared target (with a research track): which five-contact shapes disappear for each PROVED Open3/Open4 margin (agent a research track)

Review 1617: count only PROVED margins; conditional coverage is marked CONDITIONAL and never counted. low5's scope: [3/10, 3/8).

## Mechanism [PROVED: SNAP.md, reviewer ≈11:10 UTC; window remark reviewer ≈17:25 UTC]
Five-contact shape = (r, d): 3/10 ≤ r < 3/8, d = dist(o, ∂Δ) = min_m λ_m h_m ∈ (0, √r/4], nearest face = a facet T_m (4 contacts).
SNAP5 maps K to a set J with a 3-/4-contact representation (homothety, ratio 1 − ε*, ε*(r, d) = (d + R − R′)/(R + t) ≈ 0.72 d) and
r_J ∈ W(r, d) = [r − d², min(3/8, (r − d²)/(1 − ε*)²)] (3/8 bounds four-contact J by Jung; three-contact J have r_J ≤ 1/3).
(r, d) disappears ⟸ every such J with r_J ∈ W(r, d) splits with parts ≤ 1 − η for a PROVED η > ε*(r, d). shapemap.py / shapemap2.py
print ε* and W; numerically δ(η) ≈ 1.39 η.

## Proved margins today
| range of r_J | rule | margin η | status |
|---|---|---|---|
| r_J ≤ 0.301, any contact type | central fan (ub's M1-T) | 1 − √0.999 | PROVED (agents/ub/M1.md, reviewer ≈19:50 UTC) |
| r_J < 3/10 | ball simplex fan | 1 − √(10 r_J/3) | PROVED; no window W(r, d) with r ≥ 3/10 lies below 3/10 |
| 0.301 < r_J < 0.369 (four contacts); 0.301 < r_J ≤ 1/3 (three contacts) | — | none | OPEN (crux3, open3b, ub) |
| r_J ≥ 0.369, four contacts | T4 cap rule, C = −0.225 | 1/256 | CERTIFIED (t4eta.c, reviewer NO GAPS; aws/t4eta_x256c225.out; t4eta_check.py) |
| r_J ≥ 0.37, four contacts | T4 cap rule, C = −0.22 | 1/100 | CERTIFIED (aws/t4eta_r370x100.out) |
Not certified (method limit): η = 0.005 at r₀ = 0.369, 0.0117 at 0.37. NUMERICAL: T4's adversary reaches 0.988–0.990 at r = 0.37, so
the cap rule's true margin there is at most ≈ 0.012.

## Shapes that disappear today [PROVED; sufficient conditions, conservative cutoffs]
- r ≤ 0.301: every five-contact shape (ub's M1-T directly; no SNAP needed).
- SNAP + T4: r − d² ≥ 0.369 and d < 0.0054 (η = 1/256), or r − d² ≥ 0.37 and d < 0.0139 (η = 1/100). Justification (reviewer): for
  q = r − d² ≥ r₀, ε* ≤ (d + d²/(2√r₀))/(√r₀ + √(1 − r₀) + d), increasing in d; < 0.003855 < 1/256 at (0.369, 0.0054) and < 0.009930 <
  1/100 at (0.37, 0.0139). (These are not exact thresholds: e.g. (r, d) = (0.374, 0.014) also satisfies ε* < 1/100.)
- Nothing else with current proved margins. Not removed, e.g.: the light DRq shape at r = 0.3705, d = 0.024 (power diagrams CERTIFIED
  false there; contact-determined fans 1.031, NUMERICAL) would need η > ε* = 0.0173 throughout W = [0.3699, 0.3750].
- Never removable by SNAP (PROVED via cex4's certified crux set, parts ≥ 0.902793 at r_J = 1/3): shapes with ε* ≥ 0.0972 whose window
  contains 1/3, e.g. r = 0.3, d ∈ [0.1323, 0.1369].

## Margin needed per shape (NUMERICAL table, CONDITIONAL use; shapemap2.py: ε* and the window W)
| r \ d | 0.0139 | 0.03 | 0.05 | 0.07 | 0.10 |
|---|---|---|---|---|---|
| 0.30 | 0.0101 on [0.2998, 0.3059] | 0.0218 on [0.2991, 0.3126] | 0.0364 on [0.2975, 0.3204] | 0.0511 on [0.2951, 0.3278] | 0.0733 on [0.2900, 0.3377] |
| 1/3 | 0.0100 on [0.3331, 0.3399] | 0.0216 on [0.3324, 0.3473] | 0.0361 on [0.3308, 0.3561] | 0.0506 on [0.3284, 0.3644] | 0.0725 on [0.3233, 0.3750] |
| 0.345 | 0.0100 on [0.3448, 0.3518] | 0.0216 on [0.3441, 0.3594] | 0.0360 on [0.3425, 0.3686] | 0.0505 on [0.3401, 0.3750] | 0.0722 on [0.3350, 0.3750] |
| 0.36 | 0.0099 on [0.3598, 0.3671] | 0.0215 on [0.3591, 0.3750] | 0.0359 on [0.3575, 0.3750] | 0.0503 on [0.3551, 0.3750] | 0.0720 on [0.3500, 0.3750] |
| 0.37 | 0.0099 on [0.3698, 0.3750] | 0.0215 on [0.3691, 0.3750] | 0.0358 on [0.3675, 0.3750] | 0.0502 on [0.3651, 0.3750] | 0.0718 on [0.3600, 0.3750] |
Reading: windows reaching 3/8 (d ≥ 0.03 at r ≥ 0.36; d ≥ 0.07 at r = 0.345; d ≥ 0.10 at r = 1/3) need a proved four-contact margin
on [0.369, 3/8] beyond the cap rule's ≈ 0.012 — as necessary as crux3's Open4 margin below 0.369. Fan- and power-adversarial shapes in
the hard core have d ≈ 0.10–0.14 and need η ≥ 0.07–0.10; they are not removed by current proved margins.
