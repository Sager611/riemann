# Reproduce the W attack

Run from this directory. C++20, CPython 3.11+ with NumPy and SciPy. Do not disable assertions. Run one command at a time; each run caches its own arrays. Begin with an empty output directory when changing parameters. All scores are floating point.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    py() { uv run --no-project --with numpy --with scipy python -B "$@"; }
    bash build.sh
    py cases.py
    py analytic.py pilot 128 4112 11

## Main evidence, no training required

The fixed case lists are [confirm.txt](confirm.txt), [holdout.txt](holdout.txt) and [stress.txt](stress.txt). Only the sibling [attack](../borsukrot4/attack.py) and [grow](../borsukrot4/grow.py) modules are necessary from outside this directory for these panels. The signed test uses true support brackets; unlike the development ranks it does not rely on replaying every prior archive.

    py test.py final file 2048 4096 60781 96 confirm.txt
    py analytic.py held 4096 60781 15
    py stats.py CONFIRM.tsv 60781 final
    py net.py 512
    py test.py stress file 1536 4096 37131 96 stress.txt
    py stats.py STRESS.tsv 37131 stress
    for i in 1 2 3 4 5; do
      py test.py held$i keys 4096 4096 299051 96 $(awk -v k=$i 'NR>4*(k-1)&&NR<=4*k' holdout.txt)
    done
    py analytic.py held 4096 299051 15
    py stats.py RESULTS.tsv 299051 held1 held2 held3 held4 held5
    py audit.py

The primary result is [CONFIRM.tsv](CONFIRM.tsv). [RESULTS.tsv](RESULTS.tsv) was used to choose weight C from nine names; [STRESS.tsv](STRESS.tsv) revisits six high-risk rows selected by [PILOT.tsv](PILOT.tsv). [NET.tsv](NET.tsv) keeps only the contacts and the two ends of each common prefix of recorded support diameters; all 2048 directions matched. Directions are ordered for spread by successively minimizing the largest absolute inner product with an earlier direction. The test probes the landmarks of a specific completion, not a search over all possible supports for those directions.

Columns: `B` unweighted finite mean at .9999, `U` outer count mean, `ambig` unresolved cell mean (already in U); `est,se,ESS` weighted mean, one SE and effective sample count; `upper,upperSE` adversarial support endpoint score and one SE; `bet85,bet100` natural log evidence for thresholds .85,1. `low` is the minimum over support intervals of the finite .999993 proxy, **not** a rigorous lower bound for continuum W. The continuous m0/m1/m2 rows instead use the pole/rim test or the direction-box counts with exact support formulas. For weight codes see [challenge.py](challenge.py). h weights use the feature order sum coefficient, minimum coefficient, zero unused slot, intercept, clip. A symmetric clip c denotes [1/c,c].

## Development and broader corpus

These reproduce screening, where the parent archives are present. Several earlier numerical banks (notably previous completion and arc data and the three polar exports) may not be in a checkout. Only this broader replay needs them. Never treat a missing bank as a successful test. The consolidated [pilot](PILOT.tsv) records keys, counts and ratios for the actual run.

    py screen.py 512 9051 grid fixtures dense archives
    py screen.py rank grid fixtures dense archives
    for j in 0 300 600 900; do py adverse.py "$j" "$((j+300))" 640 1120 2907; done
    py tune.py 1200
    py excite.py 0 128
    py challenge.py adv 1024 239097
    py challenge.py data 1024 239097
    py analytic.py sweep 1024 239097 14
    py test.py cov1 data 1536 64 80357 80 0 270
    py test.py cov2 data 1536 64 80357 80 270 500
    py test.py cov3 adv 1536 64 80357 80 0 450
    py test.py cov4 exc 1536 64 80357 80 0 128
    py test.py half half 1536 64 80357 80 0 74
    py sensitivity.py
    py assault.py 0 256
    py assault.py 256 384
    py assault.py 384 512
    py extra.py
    py stats.py EXTRA.tsv 73281 extra

Coverage at 512 frames: 47 generated controls, 140 fixtures, 186 matched refinements, 227 archived profiles, including out-of-band and deliberately invalid negative controls. Initial worst scores over 512 in-band rows: .85352 plain, .54841 raw sum, .55900 corrected sum at λ=20, .47029 minimum support alone, .53794 contact proxy, 1.01400 shifted-apex feature, 1.09571 reverse sum. These are exploratory sample scores, not body counterexamples. There were 1,200 additional parameter draws, 429 targeted draws including repeats, 128 greedily trained exciters and 512 further attacks around the short-edge regime. [PILOT.tsv](PILOT.tsv) includes 429 targeted, 128 greedily trained, 74 halfspace, 29 lift, 21 cap, 49 open-five, two power, 218 archived profiles and 47 other cases. One .3136 case is retained as a nearby control; the membership screen uses a tolerance for snapped coordinates.

### Numerical QA

- Direct distance/label and support recomputations with SciPy on selected frames, optimum interval weights by independent enumeration for all 32 landmark rows, and rejection of an inflated invalid chord. The forced frame of the five-tip blocker has two bad cells. Support features pass permutation tests even on planted frames; argmax-based apex heuristics can change at exact ties.
- [Cut sensitivity](sensitivity.py): on 512 fresh-panel frames the outer C scores at 52/96/121 cuts were .40957/.35917/.35917, .48704/.41309/.41309 and .38997/.28257/.28257 on three preselected clouds. The independent analytic controls also use a deeper search. A numerical optimizer miss in one adaptive completion was handled by replacing that proposed normal, not accepting an incompatible cloud.
- [Statistics](METHOD.md) distinguish Monte Carlo error, the support interval and the unresolved cell count. Vertex arithmetic, geometric classification and dossier selection have no rigorous probability error attached.