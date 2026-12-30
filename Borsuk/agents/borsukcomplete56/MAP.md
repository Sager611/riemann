# Free partitions of samples from width-one completions · dimensions 5 and 6

> **Precision (after review).** The stored samples are finite sets of diameter slightly **below** one: coordinates were contracted before rounding, and the exact contact sites are not among the points. Scaled to diameter one, every upper value rises by a factor of at most 1.000002. The values below refer to the stored sets.

**Neither dimension produced a near-1 sample.** All tested samples split below .911. The six-dimensional result is less reassuring than the raw difference suggests: even at 32,768 points the known regular-fan diameter is underestimated by .0192 there, versus .0140 in five dimensions. No continuum conclusion follows.

| Dimension · parts | Middle-range cases, 8192 → 32768 | Largest attained free T, 8192 → 32768 | Exact lower on a subset | Fixed fan shortfall at 32768 | Good rotations at .9999, minimum / median of 512, 8192 → 32768 | Verdict |
|---|---:|---:|---:|---:|---:|---|
| 5 · 6 | 51 → 7 | .902911 → .904003 | .899997 | .0140 | 153 / 502 → 114 / 503 | Comfortable on sampled sets |
| 6 · 7 | 75 → 7 | .903772 → .910745 | .899997 | .0192 | 42 / 468 → 30 / 261 | Similar, larger resolution error |

The maxima exclude analytic controls. Including controls raises only the fine n=5 maximum to **.905936** (smooth bump). The finite worst optimum over the tested middle-range samples at 32768 is thus bracketed by [.899997,.904003] and [.899997,.910745]. The lower and upper may come from different bodies. Free T means the maximum diameter in an explicit colouring, **not** an estimate of the exact optimum from below. No witness requires T>.97.

### Where to look

- **Five:** the reviewed [858-point R104 obstruction](../rows58/N5END.md) at r=1/3, completed along biased radial directions. Fine finite bound [.899997,.904003], 364/512 good. The 249-site two-sided mesh gives .900070 but 503/512 good.
- **Six:** the worst attained .910745 starts from two unit-edge regular tetrahedra in perpendicular three-spaces, both centred at zero (r=3/8), then alternates antipodal proposals (seed 825). This core only forces .8660236 after snapping. The stronger lower witness is instead R104 in a hyperplane plus one pole at r=3/8: [.899997,.907154], 46/512 good. See [transfer and exact data](METHOD.md).
- **Worst rotations are not worst partitions.** Regular full supports at .4065 and .4278 attain the two fine minima; their free upper bounds are only .854491 and .854818. Mean good fractions over the main 8192 cases are .855 and .747. At .995 the minima at 32768 drop to 97/512 and 22/512. Frames are sampled, not certified. Fine cases are selected, not a random cohort.

### Calibration

The radius-1/2 ball and two smooth width-one perturbations have the **same known fixed-fan diameter** B: .92387953 and .93541435 respectively by dimension. The true free optimum is not known to be B. First two error columns show B minus measured fixed-fan diameter (identical for both control types on these panels). The next columns show B minus attained free T across controls, including any advantage from a better partition. This second difference is an *upper bound* on how far U could undershoot the true free optimum on the controls. It is not a transferable correction.

| Points | Fan shortfall 5 | Fan shortfall 6 | B−U 5 | B−U 6 | Worst middle U 5 / 6 |
|---:|---:|---:|---:|---:|---:|
| 512 | .0295–.0428 | .0511–.0612 | .0802–.0853 | .1012–.1077 | .896324 / .897751 |
| 2048 | .0143–.0373 | .0295–.0368 | .0486–.0541 | .0656–.0712 | .903031 / .902415 |
| 8192 | .0143–.0209 | .0233–.0309 | .0318–.0350 | .0450–.0482 | .902911 / .903772 |
| 32768 | .0140 | .0192 | .0179–.0211 | .0330–.0331 | .904003 / .910745 |

Three seeds per analytic body through 8192, one seed each for ball and stronger perturbation at 32768. At 512 the 858/859-point lower cores are only partly present. As a sensitivity comparison, even the larger control B−U added to the fine middle maximum gives ~.925 / .944, but there is no theorem that these offsets apply to new bodies. Different case mixes and heuristic colouring matter.

**Certified band controls.** Here the benchmark is only an upper bound C. For the worst attained U among cases at each endpoint, the table gives C−U, **not a known sampling error**. C=.999999 at both low endpoints, √(19999/20000) at .4065, 1.05√(1.81/2) at .4278. Thus F∞−U lies between L−U and C−U for that row; see [method](METHOD.md). Most of the gap may be slack in C.

| Points | 5 low .295 | 5 high .4065 | 6 low .286 | 6 high .4278 |
|---:|---:|---:|---:|---:|
| 512 | .1467 | .2143 | .1478 | .2300 |
| 2048 | .1238 | .1807 | .1217 | .1888 |
| 8192 | .1129 | .1573 | .1075 | .1603 |
| 32768 | .1018 | .1455 | .1001 | .1441 |

[Full map](TABLE.tsv): 23+34 feasible radius/support-count bins, regular/random versus thin/antipodally biased, plus 12 hard seeds. n=5: .295, .32, 1/3, .355, .375, .39, .4, .4065; n=6: .286, .31, 1/3, .355, .375, .39, .4, .41, 5/12, .4278. One or two constructions per bin cannot represent all support shapes or completions. [Reproduce and verify](REPLAY.md) · [Sources](LITERATURE.md).