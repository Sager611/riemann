# Replay

In this directory with C++20, Python 3.12+ and NumPy, assertions enabled:

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
    bash build.sh
    uv run --no-project --with numpy python -B verify.py --full
    uv run --no-project --with numpy python -B tables.py

[Bounds archive](bounds.json.gz): per sample, parameters (n,r,m,name,mode,seed,h), core size, number of frames, iteration budget, prefix records, SHA256 of signed little-endian 32-bit lattice coordinates in row order, and all clique coordinates. Prefix fields: count, diameter², clique minimum², attained diameter², fixed fan diameter², three success counts, clique indices, colour string. Squared distances in lattice units. [TABLE.tsv](TABLE.tsv) reports **unsquared** distance bounds in units 10⁻⁷; the lower column includes the R104 transfer. Prefixes up to 8192 are from the main run; 32768 is from a second run with the same initial directions. Exact integer checks do not certify the Monte Carlo probabilities.

Without `--full`, the checker only replays clique lower bounds and structural checks. Full mode regenerates point sets without relabelling them, matches each digest, checks the exact sites and R104 displacement bounds, and recomputes all distances and same-label maxima with [independent code](check.cpp). If host math-library rounding changes a coordinate, do not mix the stored labels with that input. Regenerate all outputs instead. The R104 threshold relies on the [existing non-colourability certificate](../rows58/N5END.md).

To regenerate (start with empty output directories; a completed case is cached):

    py() { uv run --no-project --with numpy python -B "$@"; }
    for kind in controls grid hard far; do py map.py main "$kind" 8192 512 9000; done
    for kind in finalists far; do py map.py large "$kind" 32768 512 9000; done
    py verify.py --pack --full
    py tables.py

One writer at a time: the generator and verifier share intermediate paths.