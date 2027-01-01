# True W: structured axial meridians

**Numerical: the revolved Reuleaux triangle and very small perturbations came closest to W.** The triangle led the fresh panel at **0.01186 ± 0.00003** (one SE), versus the [upper bound **0.8459**](../../borsukten4/REVOLUTION.md#quantitative-ratio-on-the-original-band). The screen leader `bang_201` was a near-triangle; on replay its ratio minus the triangle's was −7.2×10⁻⁷ (paired SE 3.9×10⁻⁷). The closest perturbations are not cleanly distinguishable.

| Profile | R² | E[Bw]/E[w] | E[w] | E[Bw] | E[(B−1)w] | SE ratio / signed |
|---|---:|---:|---:|---:|---:|---:|
| Reuleaux triangle | .333333 | .011860 | 3.18334 | .037756 | −3.14558 | .000026 / .00391 |
| `bang_201`, screen leader | .333330 | .011860 | 3.18339 | .037754 | −3.14563 | .000026 / .00391 |
| `bang_189`, asymmetric | .332310 | .011499 | 3.19679 | .036759 | −3.16003 | .000026 / .00391 |
| 96% triangle + cubic | .332648 | .010888 | 3.18162 | .034641 | −3.14698 | .000025 / .00390 |
| 96% triangle + ball | .329770 | .008825 | 3.15701 | .027860 | −3.12915 | .000022 / .00387 |
| Pure cubic | .316406 | 0 hits | 3.12570 | 0 | −3.12570 | 0 observed / .00367 |
| `swap_0.065000_5_3_full`, least negative signed | .314702 | .000961 | 2.70895 | .002605 | −2.70635 | .0000024 / .00353 |

**Numerical method.** `profiles.txt` (676 profiles) and `finalists.txt` (18) give coordinates: `name k end:rho ...` means base curvature `rho` until each endpoint in sin θ, plus −2k cos(3θ). RT: `0 .5:0 1:1`; cubic: `.25 1:.5`. `search.cpp` integrates and recenters continuous width-one meridians. It tests the two actual winner cones using the strip section's minimum and maximum squared norms. Each angular interval is bounded outside by its two monotone strip endpoints and inside by witnessed chords; no finite-cloud completion.

**Replay.** In this directory: `clang++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror search.cpp -o search`; `./search make` emits `profiles.txt`. `./search profiles.txt 16384 73481711 .002 paired` gives `screen.tsv`.
`./search finalists.txt 1048576 815774123 .000015625 paired` gives `holdout-fine.tsv`; use `.002` for `holdout-coarse.tsv`. Each draw includes q and −q; SEs use independent pairs. Across finalists the largest lower-estimate change was 1.6×10⁻⁵; the largest ratio bracket narrowed from 7.3×10⁻⁵ to 7.2×10⁻⁷. The RT bracket was zero at both resolutions.
`./search rt.txt 32768 20270101 .002` reproduces the earlier independent RT endpoint replay: E[w] = 3.14131495, signed = −3.10401743 (`rtcheck.tsv`).

**Limits.** Floating-point strip tests and sampled means are numerical, not certified Haar bounds. Zero hits is not a proof of zero probability. The search does not establish a global maximizer or exclude other meridians.
