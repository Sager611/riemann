# How many five-contact boxes?

**Planning estimate, not a proof of hardness.** The independent [separated grid](PACKING.md) proves a lower bound of 107,221,275 boxes for μ ≥ .1 at w ≤ .020. The [collective support proof](SPREAD.md) bypasses this scale on a special cube. The ten full-dimensional examples in [PROOF.md](PROOF.md) do not scale to the whole residual domain or even all shapes with min λ ≥ 0.1 by uniform subdivision. The worst volume is in 0.314–0.322. The hardest numerical fits in a fresh sample were nearer 1/3, **not** at the smallest weights. The sample graph trials in the earlier work do not decide existence of a continuous margin.

## Counting convention

Ten independent squared distances range in (0,1]. The radius is derived, not an extra coordinate. A nine-dimensional count at fixed radius cannot be used for a radius interval without paying for radius coverage. Order the contacts by decreasing balancing weights (ties may be broken lexicographically by distances). Divide labelled volume by 5! = 120; points with nontrivial symmetries have measure zero. This removes permutations but not the cost of boxes intersecting ties.

Filter as requested: 0.30922 < r < 0.3659, all weights positive, A positive definite, and no four contact sites anchor at S ≥ 0.36384. Implement the latter by taking each principal four-by-four matrix B of A. If b = B⁻¹1 is positive, S = (1−1/(1ᵀb))/2; otherwise these four contacts have minimum radius squared ≤ 1/3 since some proper subset supports it. [volume.py](volume.py) computes b by the Schur complement of A⁻¹. This does **not** remove shapes merely because some extension X could have other anchors. Neither the additional low interval now claimed in the [triple project](../borsukfour4/STATUS.md) nor unproved sample extrapolations were used to reduce counts.

[volume.json](volume.json) holds eight independent runs of 2²⁰ points. Half the deficit vectors are uniform in the unit cube. Half have independent truncated exponential entries of scale .16. For either proposal use weight 2/(1+f), with f the ten-dimensional exponential density on the cube. This integrates Lebesgue volume since the average sampling density is (1+f)/2. Floating-point positivity tests are for estimation only. Labelled residual volume ≈ 0.00166469 (between-run standard error 0.00000384); the four-anchor screen removes only about 4·10⁻⁹ of labelled volume in this radius range. A tiny volume is not the same as a cheap boundary.

Approximate cells by labelled volume divided by 120(2w)¹⁰. This idealizes perfect packing, no boundary overhead and no failed fits. Three scenarios:

- **Best**: every shape gets w = .020, even though only one test (outside the residual interval) attained it.
- **Typical**: w = .004, near the median among the ten successes.
- **By r**: piecewise widths in the radius table below, rounded up from favourable examples. This is a sensitivity test, not a fit to representative samples.

## By least weight μ

| μ range | Labelled volume | H eigenvalue < .04¹ | Best | Typical | By r |
|---|---:|---:|---:|---:|---:|
| 0–.002 | 2.03e−5 | 6.56% | 1.61e7 | 1.57e14 | 1.19e17 |
| .002–.01 | 7.76e−5 | 5.31% | 6.17e7 | 6.02e14 | 4.54e17 |
| .01–.025 | 1.48e−4 | 4.73% | 1.18e8 | 1.15e15 | 8.66e17 |
| .025–.05 | 2.61e−4 | 4.04% | 2.07e8 | 2.02e15 | 1.51e18 |
| .05–.075 | 2.77e−4 | 3.52% | 2.20e8 | 2.15e15 | 1.58e18 |
| .075–.10 | 2.87e−4 | 2.68% | 2.28e8 | 2.23e15 | 1.59e18 |
| .10–.125 | 2.76e−4 | 1.71% | 2.19e8 | 2.14e15 | 1.47e18 |
| .125–.15 | 2.16e−4 | 1.00% | 1.72e8 | 1.68e15 | 1.10e18 |
| .15–.175 | 9.27e−5 | 0.18% | 7.37e7 | 7.20e14 | 4.30e17 |
| .175–.19 | 8.39e−6 | 0 observed | 6.67e6 | 6.51e13 | 3.44e16 |
| .19–.20 | 2.28e−7 | 0 observed | 1.81e5 | 1.77e12 | 8.92e14 |

¹ Share of volume with minimum eigenvalue on the sum-zero space below .04. This is an indicator of the singular tail, not a numerical rank test.

| Cumulative cut | Best | Typical | By r |
|---|---:|---:|---:|
| None | 1.32e9 | 1.29e16 | 9.15e18 |
| μ ≥ .01 | 1.25e9 | 1.22e16 | 8.58e18 |
| μ ≥ .05 | 9.20e8 | 8.98e15 | 6.20e18 |
| μ ≥ .10 | 4.72e8 | 4.60e15 | 3.03e18 |
| μ ≥ .15 | 8.05e7 | 7.86e14 | 4.65e17 |
| μ ≥ .175 | 6.85e6 | 6.69e13 | 3.53e16 |
| μ ≥ .19 | 1.81e5 | 1.77e12 | 8.92e14 |

## By squared radius

| r range | Labelled volume | w for By r | Best | Typical | By r |
|---|---:|---:|---:|---:|---:|
| .30922–.314 | 5.39e−4 | .002 | 4.29e8 | 4.18e15 | 4.29e18 |
| .314–.322 | 6.10e−4 | .002 | 4.85e8 | 4.74e15 | 4.85e18 |
| .322–1/3 | 3.90e−4 | .0035 | 3.10e8 | 3.02e15 | 1.15e16 |
| 1/3–.345 | 1.07e−4 | .005 | 8.48e7 | 8.28e14 | 8.89e13 |
| .345–.355 | 1.68e−5 | .013 | 1.33e7 | 1.30e14 | 9.90e8 |
| .355–.36 | 1.67e−6 | .013 | 1.33e6 | 1.30e13 | 9.85e7 |
| .36–.36384 | 4.26e−7 | .020 | 3.39e5 | 3.31e12 | 3.39e5 |
| .36384–.3659 | 9.41e−8 | .020 | 7.48e4 | 7.30e11 | 7.48e4 |

## Decision and uncertainty

CPU per certified template: 6.8–11.7 seconds of width continuation, then 0.02–0.05 seconds for clipping and 0.29–1.10 seconds for the independent check. At ten CPU seconds each, sixty days on five cores accommodate ~2.59 million designs (only ~518,000 if the time means sixty aggregate CPU days). Even counting only 0.3 seconds of independent verification gives ~86 million in the more generous interpretation. The halfwidth needed just to fit μ ≥ .10 into 2.59 million boxes by volume is ≈ .0335. A tenfold speedup reduces required widths by only a factor $10^{0.1}$.

**Holdout test.** [holdout.py](holdout.py) drew one additional shape from each of four radius bins crossed with three weight bins, weighted by volume. In twelve separation passes from the polar seed, **0/12** reached the By r target and **5/12** even reached .00025. These are deliberately short numerical attempts, not evidence of impossibility. Raw results in [holdout.json](holdout.json). Even counts for cutoffs near .2 cannot be trusted at the Best width.

A further problem is that the local estimate requires 2w < m. For μ near zero the share of small m rises, but there is no deterministic 1/μ factor. The model omits the potentially unlimited refinement near m → 0. Such counts describe a bulk volume scale only, not the number of leaves to terminate a rigorous subdivision. Use a separate lower-contact limit argument and a proof designed for the whole region, not independent tiny boxes there.
