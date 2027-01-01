# Replay map

All paths below start in `Borsuk/agents/`. The integral, site and rotation tests are independent; reproducing theorems does **not** require the sampling banks. Work in a fresh source copy. Run one command at a time.

    (cd borsukten4 && shasum -a 256 -c SHA256SUMS && shasum -a 256 -c REPLAY_INPUTS.sha256)

The first manifest pins local sources, notes and result tables. The second pins sibling inputs for the exact and interval replays, including both mathematical variants of the rotation-hull bound. It excludes numerical search caches and optional review logs.

## Direct W

    bash helpers/rotbundle/smoke.sh helpers main
    bash helpers/rotbundle/smoke.sh helpers ratio
    bash helpers/rotbundle/smoke.sh helpers halo free

Use [the clean export](../helpers/rotbundle/smoke.sh), which stages [the portable replay script](../helpers/rotbundle/replay.sh) beside its inputs. Include its [ratio wrapper](../helpers/rotbundle/ratio.sh) and the files in [its manifest](../helpers/rotbundle/SHA256SUMS), in sibling folders as indicated. Requires Clang C++20 with ordinary strict IEEE binary64, Python 3.10+, standard shell utilities, `patch` for halo, and Node for ratio. The script checks sources, regenerates enclosures and builds in disposable storage. The checks concern the numerical bounds, not the mathematical transfer to all bodies.

- `main`: eight high tiles and 32 low tiles, each 65,536 equal-volume leaves. [Derivation](REVOLUTION.md).
- `ratio`: quantitative upper band only; depth 19 on tiles 2–8, depth 26 tile 1. This is the long optional check. The export timed out during depth 26. The [independent full replay](../helpers/rotratiocheck/RESULT.md) of that tile passed; the wrapper's integer checker passed on those table inputs separately.
- `halo`: perturbed winner test at resolution 18. [Derivation](STABILITY.md).
- `free`: no prescribed rings, diameter-line or rotation-hull criterion, depth 19. [Derivation](DEFECT.md) and [example](ASYMMETRIC.md).
- `defect` (optional): earlier intermediate test with exact ring data; not needed by `free`.
- The stronger local tie masks in [§5](DEFECT.md#5-stronger-rotation-hull-bound-by-charging-near-ties-locally) use a separate [clean-directory replay](../helpers/rotgapqa/RESULT.md) of `helpers/rotgap/{generate.py,integral.cpp,check.py}`. Treat the depth-24 tile 1 separately; the depth-18 tile 1 did not suffice.

The preliminary integral in `helpers/rotintegral/` omitted diagonal terms in a Gram bound. It must not be used. The portable wrapper selects the corrected sources.

## Ten sites and 25 directions

    bash borsukten4/certify.sh
    python3 -B helpers/rotpack/check.py
    clang++ -std=c++20 -O3 -Wall -Wextra -Wpedantic -Werror helpers/rotcubic/cover.cpp -o cubic
    ./cubic 39 -4690000000

1. [Two ten-site barriers](PROOF.md). Requires `borsukten4/{search.cpp,verify.cpp,mutate.py,certify.sh}` and `borsukweight4/outer.cpp`. Search proposals are checked with integer intervals. Expected outputs: all 3,784 blend leaves double; pure 4,537 double and 4,615 unknown; ten malformed inputs rejected.
2. [Form I obstruction](CERTIFICATE.md). Requires the seven files in `helpers/rotpack/` linked there. Rational geometry and dual checks share one set of 49 rows. Do not use Python optimization disabling assertions.
3. [Cubic](CERTIFICATE.md#positive-case-the-zonal-cubic). The only input is `cover.cpp`. The two top-level arguments are required. Expect all 27,686 leaves passed. A normal run takes several minutes.

## Numerical orbit curve

Also requires NumPy and SciPy, the sibling modules in `borsukweight4/` and `borsukrot4/` imported by the scripts. The 25-direction orbit search is a diagnostic, not used to certify W. Use an empty local output folder and the checked-in [case names](selected.txt).

    cd borsukten4
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    bash build.sh
    uv run --no-project --with numpy --with scipy python -B weighted.py ORBITS 768 81387 0 8 40

The per-case setup may take several minutes. Full pilot [table](ORBITS.tsv) and [column interpretation](NOTES.md). Separate `curve.py CURVE 192 2194 0 8 40` is the preliminary non-importance panel. The files CONTROL.tsv, MIXED.tsv and HARD.tsv document earlier variants, not independent replications of the weighted curve. For the supplementary **numerical** Form II dual replay, after generating the weighted cache use `uv run --no-project --with numpy --with scipy python -B ../helpers/rotlift/lift.py --replay`. The LP input files in `helpers/rotlp/` and `helpers/rotlift/` are not needed by the integer obstruction checker.
## Stronger rotation-hull extension

    bash helpers/rotlinrun/replay.sh weak

Use the [self-contained replay folder](../helpers/rotlinrun/RESULT.md); keep `generate.py`, `integral.cpp`, `check.py`, `verify_manifest.py`, `MANIFEST.sha256` and `replay.sh` together. The default `weak` refers only to the simpler rival-gap lemma h=.068 in [ROTATION_HULL.md](ROTATION_HULL.md); it gives the reported stronger signed bound thanks to a deeper refinement. The optional `sharp` run uses [RIVAL.md](RIVAL.md) with h=.1248. Both require the three-parameter split of the first tile. Neither depends on the exploratory two-ring search.
