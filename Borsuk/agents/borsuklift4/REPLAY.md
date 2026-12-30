# Replay and scope

From this directory, assertions enabled, Python 3.11+:

```sh
shasum -c SHA256SUMS
for f in exact cycles dsatur mutate; do python3 -B "$f.py" || exit 1; done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
clang++ -O3 -std=c++20 -Wall -Wextra -Wpedantic -Werror width.cpp -o width
for f in table five scan3; do
  uv run --no-project --with numpy --with scipy python -B "$f.py" || exit 1
done
```

[exact.py](exact.py) and [cycles.py](cycles.py) are independent rational checks of all 29 [test records](tests.json). The latter ignores stored offsets, enumerates simple cycles and checks the four shortest-cycle examples. [dsatur.py](dsatur.py) needs no SAT package to verify every free optimum. [mutate.py](mutate.py) tests six shared corruptions and two dedicated controls. [table.py](table.py) rederives the [table](TABLE.md), including exact free and repair bounds. [five.py](five.py) calls the prior [KKM verifier](../open5/kkm_verify.py), and [scan3.py](scan3.py) uses the [arc4](../borsukarc4/) data and trigonometric checks. The C++ checks run on the listed inputs only. The standalone four-contact impossibility proof does not depend on other directories.

### Search provenance

The [old four-contact witnesses](../borsukcap4/) initialized optimization. First attack the two single frame types, then all frames with distinct, partially shared or heavily shared designated pairs. Use squared hinge penalties for the complete compatibility graph, centre and contact balance, sphere conditions, strict simultaneous frame margins and chosen lengths. Start at .95, raise the required length, vary the geometry, and rationalize the candidate. At the unit threshold parametrize the difference within each pair by an exact stereographic unit vector. [compress.py](compress.py) merges pairs across frames and refits. The 58-point output is an achieved size, not a lower bound. Optimizer failures never certify exclusion. The label “reg” denotes an initialization, not an assertion that the final rational contacts are exactly regular.

[search.py](search.py), [rise.py](rise.py), [multiple.py](multiple.py), [near.py](near.py), [unitpush.py](unitpush.py), [hybrid.py](hybrid.py) and [compress.py](compress.py) form the untrusted numerical search. [make.py](make.py) and [append.py](append.py) pack candidates, [cyclefit.py](cyclefit.py) searches shortest-cycle examples. [free.py](free.py) uses python-sat for colour search and [repair.py](repair.py) proposes replacement offsets. Search scripts write results; run in a separate copy. Generated scratch arrays are unnecessary for verification.
