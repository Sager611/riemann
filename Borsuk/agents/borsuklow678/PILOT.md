# Pre-certificate numerical decision · 2026-12-30 13:03 UTC

| n | Previous | Two-phase endpoint forecast | Third-phase test already obstructed, 61 sampled splits | Common parameters for all splits, forecast |
|---|---:|---:|---:|---:|
| 5 | .295 | .2950447660 | .295855064 | .296356451 |
| 6 | .286 | .2870828541 | .287438786 | .287696967 |
| 7 | .28182 | .2821204126 | .282223788 | .282353948 |
| 8 | .27783 | .2780830742 | .278154518 | .278247905 |

[Reproduce](pilot.py) with Python 3.11+. These are **forecasts, not certificates or upper bounds on Borsuk**. The first column after Previous uses the equal-radius angular endpoint relaxation, at h→2π/(3·60) for five dimensions and h→2π/(4L) otherwise. Larger dimension means the upper end of the exclusion is below π/2 and the packing must allow four clusters. The forecast solves for the radius where the minimum over the four combinations of 0 and maximal leakage z vanishes.

The last two columns test the **four endpoints** used by the three-phase reduction of [Xiang](https://zenodo.org/records/25246007): the first endpoint x at phase zero, the last y at h, and a unit pair at an intermediate phase β. All lengths are √r. Use the same extreme endpoint directions as in the two-phase test, concentrating secondary deviations on one coordinate, but take 99% of each maximum z so both primary deviations remain available. Orient the primary deviations in the directions of the opposite secondary ones. For the middle pair take no leakage and plane magnitudes A and M/(cA), with aligned primary deviations. This gives distance one. For each split β, h−β, bisect A to minimize the larger cross cost and check the outside cross cost too. The last column pessimistically uses h for **both** cross angles, so the same relaxed witness works numerically throughout. Only the requisite three cross distances are considered, not simultaneous realizability of three entire chords or sharpness of the obstruction. The fields use the notation of the proof.

In five dimensions a third phase might help by a few ten-thousandths; in the others still less. Even the more conservative forecasts are below the requested +.002 gain relative to **previous** values. Therefore do not attempt a third-phase certificate. Certify the requested two-phase extension in dimensions 6–8; include dimension five under the same proof at negligible additional cost.