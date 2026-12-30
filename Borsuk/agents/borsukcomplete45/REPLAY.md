# Replay

From this directory, assertions enabled, Python 3.11+:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
shasum -c SHA256SUMS
python3 -B walk.py
for f in clip stability mutate; do
  uv run --no-project --with numpy --with scipy python -B "$f.py" || exit 1
done
```

[walk.py](walk.py) needs the Python standard library and the sibling integer routine in [borsukfive4](../borsukfive4/cross.py). [clip.py](clip.py) also checks certificate membership in the archived cloud. These checks verify the universal conditional statement for each listed witness body; to check nonvacuity, the graph brackets, the fitted rules and continuations, also run the following with Kissat available to the direct SAT verifier:

```sh
for f in audit diam; do
  clang++ -O3 -std=c++20 -Wall -Wextra -Wpedantic -Werror "$f.cpp" -o "$f" || exit 1
done
for f in receipts audit_rules summary; do
  uv run --no-project --with numpy --with scipy --with python-sat python -B "$f.py" || exit 1
done
```

Keep these sibling dependencies: [four-site families](../borsukball4/family.py), [Gram and graph checks](../borsukcell5/), [integer mesh kernels](../borsukfive4/), [aligned five-site data](../open5b/certs/). Independent experiments use the archived integer data, not regenerated floating frames. [mutate.py](mutate.py) tests seven corruptions, including rank, sphere cuts and witness changes, on both continuum checkers.

### Numerical search, not required for replay

In a **separate copy** with empty output directories, build grow, level, pressure, audit, diam, balls as above. Create data/ before starting; use the Python command above with NumPy, SciPy and python-sat. See [MAP.md](MAP.md) and [RULES.md](RULES.md).

1. preflight.py; map.py, adverse.py, subset.py, report.py, receipts.py.
2. benchmark.py, refine.py, retune.py, sites.py, holdout.py, audit_rules.py, summary.py.
3. outer.py, repair.py, pack.py, clip.py, walk.py, stability.py, mutate.py.

The numerical steps write intermediates (refined/, outer/, replacement/), omitted from the archived proof. The result can differ across platforms. Each program runs sequentially and uses work/ for temporary files.
