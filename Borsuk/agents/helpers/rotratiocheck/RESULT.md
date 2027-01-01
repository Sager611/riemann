**Certified, conditional on the supplied geometric reduction and outward tiles:** `E[Bw]/E[w] < 0.8459`. All eight strict-fp replays matched the corresponding raw `Z,L,M` exactly.

- **Certified evidence:** `replay.log` matches `../rotratio/fixed26-tile1.log` (prefilter 16, 67,108,864 leaves, no early stops); `replay19.log` matches tiles 2–8 of `../rotratio/fixed19.log` (524,288 leaves each, no early stops).
- **Certified arithmetic:** `check.py --all` independently reconstructs the rational bounds and strict signs in `check.log`. Tile 1 gives `474941293244995267050/561466373166786984257`; the signed numerator at .8459 is `-8353219589699438872392368128`. Strict bounds for tiles 1–8: .8459, .5826, .5667, .3250, .2451, .1617, .1632, .1204.
- **Numerical timings:** Tile 1 took 327.95 s wall; tiles 2–8 took 24.27 s together. Both replay runs peaked at 2 MB sampled RSS. Pre-run CPU/memory: 38.02%/66.44% and 47.25%/67.57%, respectively.
- **Replay** (after load checks, from this directory; Apple clang 21.0.0, arm64):

```sh
mkdir -p tmp
export TMPDIR="$PWD/tmp" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
cap=../../../../a local memory limiter
bash "$cap" 290 30 clang++ -fno-fast-math -ffp-contract=off -std=c++20 -O3 ../rotratio/ratio.cpp -o ratio || exit
{ /usr/bin/time -p bash "$cap" 290 1800 ./ratio 26 1 1 16; echo "exit $?"; } > replay.log 2>&1
python3 -B check.py || exit
{ /usr/bin/time -p bash "$cap" 290 65 ./ratio 19 2 8; echo "exit $?"; } > replay19.log 2>&1
python3 -B check.py --all
```

- **Scope:** `AUDIT.md` records the mask, sign, depth and tiling checks. The geometric reduction and parameter-tile coverage were not re-proved.
