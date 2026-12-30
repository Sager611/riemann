# Checks

From this directory, assertions enabled:

```sh
shasum -c SHA256SUMS
for f in all cycles small exact per_exact; do
  uv run --no-project --with numpy python -B "$f.py" || exit 1
done
for f in bank choices stencil mutate; do
  uv run --no-project --with numpy python -B "$f.py" || exit 1
done
uv run --no-project --with numpy python -B ../open5/kkm_verify.py ../open5/kkm/certx_pow_adv0355.json
```

[all.py](all.py) and [cycles.py](cycles.py) need only standard Python. The seven-point and twelve-point stars, three fixed-slope controls, multi-frame tests, ring attacks and stencil receipts are described in [BARRIER.md](BARRIER.md) and [MAP.md](MAP.md). [mutate.py](mutate.py) verifies both main checkers reject six damaged geometric or pair assignments. It separately rejects a bad intercept, repeated star leaf and damaged tilt.

For the sample statistics and random panel use the existing [complete-set archives](../borsukcomplete45/data/):

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for f in within rot; do
  clang++ -O3 -std=c++20 -Wall -Wextra -Werror "$f.cpp" -o "$f" || exit 1
done
for f in report rotate; do
  uv run --no-project --with numpy python -B "$f.py" || exit 1
done
```

The exact sample replay uses stored offsets and all pairs. The Gaussian rotation panel depends on the NumPy generator and QR convention; its integer-panel SHA-256 on this run was `f3c1fe6fc4744af157f0644c43ad259349a460a52c7b83fcae35d1229d933639`. For numerical refitting in a fresh copy compile cap.cpp analogously and run assess.py and tilt.py before report.py with empty scores/ and tilt/ directories. Floating numerical searches are not needed for any impossibility result. The sample scripts require the sibling input data, not the original solver executables.
