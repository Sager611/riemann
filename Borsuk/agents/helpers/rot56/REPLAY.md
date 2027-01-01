# Weight C · numerical replay

From repository root with C++20 and `uv`. Set `UV_OFFLINE=0` to populate `build/uv` if needed; `BORSUK_MEMCAP` optionally names a limiter accepting MiB, seconds, and a command:

```sh
d=Borsuk/agents/helpers/rot56
bash "$d/run.sh" build
bash "$d/run.sh" PANEL.tsv --qa
bash "$d/run.sh" FRESH.tsv --frames 12288 --seed 57262019 --levels 2048 8192 32768 --keys \
  5-6-regular-813_2000-0-5904 5-6-thin-813_2000-3-5905 5-3-far-1_3-3-824 \
  6-7-regular-2139_5000-0-7144 6-7-thin-2139_5000-3-7145 6-4-far-3_8-3-825 6-4-mixed146-3_8-3-736
bash "$d/run.sh" PAIRS.tsv --frames 12288 --seed 7172523 --levels 2048 8192 --pairs 1024 4096 --keys \
  5-6-regular-813_2000-0-5904 5-6-thin-813_2000-3-5905 5-3-far-1_3-3-824 \
  5-6-regular-5_12-0-94871 5-6-regular-5_12-3-94874 6-7-regular-2139_5000-0-7144 6-4-far-3_8-3-825
bash "$d/run.sh" STRESS.tsv --frames 4096 --seed 57262019 --levels 2048 8192 --keys \
  5-4-regular-3_8-0-5587 5-5-regular-3_8-0-5594 5-5-thin-3_8-3-5595 5-6-thin-3_8-3-5602 \
  5-5-regular-39_100-0-5695 5-5-thin-39_100-3-5696 5-6-regular-39_100-0-5702 5-6-thin-39_100-3-5703 \
  5-5-regular-2_5-0-5796 5-6-regular-2_5-0-5803 5-6-thin-2_5-3-5804
bash "$d/run.sh" DEEP.tsv --qa --frames 16384 --seed 573758215 --levels 8192 32768 --pairs 2048 4096 --keys \
  5-6-regular-813_2000-0-5904 5-6-regular-5_12-0-94871 5-6-regular-5_12-3-94874
```

Source: [borsukcomplete56](../../borsukcomplete56/REPLAY.md). Regenerate nested radial/smooth samples; cross-check lattice hashes where available before restoring exact circumcentre-defining contacts or using unrounded smooth controls. No `hard.tsv` in the input; use `seeds.hard()` plus `seeds.far()`. The `jung` cases are supplemental exact-Jung tip geometries, not source fixtures. The `pair` extension preserves the finite prefix, attempts fresh Gaussian unit directions by power-ball exchange, and appends numerically feasible unit pairs. Rejected directions are skipped; the output records attempts, successes and the largest best squared-feasibility residual over attempts.

Each panel reuses Haar orthogonal frames within a dimension, using sign-corrected Gaussian QR and the normalized Helmert simplex. A cone is hit at threshold `t` if both finite chord endpoints have its index among their maximizers and their distance is at least `t`. Closed ties are included at floating-point equality. Counts are for sampled endpoints only. QA independently enumerates finite chords and supports in small prefixes and enumerates weight box vertices in a toy ratio.

For unit `p`, use supports `h_X(±p)`, radius `R=√r` and numerical box
`[max(1−R,h_X(p)), min(R,1−h_X(−p))]`. Weight the midpoint by `C = clip(exp(20(Σh−(n+1)/2)+40(min h−.45)−1), .05, 20)`; `literal` reuses 2.5. Monotonicity of C gives framewise endpoint weights. To extremize the empirical ratio, split at each integer count and swap low/high weights across the cut, taking the minimum and maximum. Cross-frame and cross-direction compatibility is not imposed; the box is a conservative sensitivity analysis at fixed finite counts, not a population confidence interval.

`eps_*` repeats with width `1±10⁻⁴`, i.e. uses `1−ε−R` below and `1+ε−h_X(−p)` above, conditional on containment and the width tolerance. `width_defect_max` is the maximum sampled `1−h_X(p)−h_X(−p)`, not a uniform width bound. `eps_score` is the mean of `(B−1)w₋` for `B≥1` and `(B−1)w₊` otherwise; a positive mean supports a lower ratio above one. The SE columns are frame-only plug-in errors (ratio influence and signed score, respectively), ESS is `(Σw)²/Σw²`, and `counts` runs from `B=0` to `n+1`. The checks `diam2_minus_1`, `maxnorm2_minus_r` and `inversion` are numerical. No continuum B conclusion follows.
