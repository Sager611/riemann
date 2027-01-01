# Portable rotation replay

**Certified, conditional on the geometric transfer:** At ξ=1/100000 and h=17/250, the signed Haar upper bound is at most **−707386769847682119/2882303761517117440** (≈−0.245424087250) for R²/D²∈[.3138,1/3]. No sharp face input is needed.

- **Certified, weak:** `weak.log` and `comparison.log` match all 17 exact integer numerators, leaf counts and fingerprints from `../rotlinear/target-weak.log`. Tile 1 fails unsplit; tiles 2–8 and 9–16 cover, with only tile 9 at depth 21 rather than 19. The selected 9,437,184 leaves give worst tile 2.
- **Certified, sharp:** At h=78/625 the depth-19 split cover gives −538128441510936921/5764607523034234880 (≈−0.093350404058). All 16 records match; 7,864,320 selected leaves, worst tile 9. The depths differ.
- **Certified coverage:** The eight subtiles are the three-axis midpoint partition of tile 1's parameter box. Each kernel bisection replaces opposite endpoints of one edge by its midpoint; the children partition the parent into equal volumes. All midpoints through depth 21 fit the 2²³ coordinate lattice. `compare.py` checks the selected tile IDs, exact 2ᵈ counts and fingerprints.
- **Certified hash checks:** Both freshly generated tables match their distinct SHA-256 digests in `MANIFEST.sha256`. Substituting the sharp digest for the weak entry, or changing ξ to 1/99999 with the unchanged manifest, exits 2 before compilation (`negative.log`).

**Clean export:** Copy `replay.sh`, `MANIFEST.sha256`, `generate.py`, `verify_manifest.py`, `check.py` and `integral.cpp`. Run `sh replay.sh weak` (or `sharp`). Needs a POSIX-style shell, core utilities including `mktemp`, Python 3.10+ stdlib, and a C++20 compiler with signed 128-bit integer support (Clang/GCC extension). No packages, caches, prebuilt tables or repository paths. Tested on arm64 macOS, Apple Clang 21 and Python 3.14; strict IEEE flags and kernel rounding/subnormal checks enabled. Peak RSS per process: 165 MB.

**Open scope:** `REVIEW_REQUEST.md` gives the exact weak face-gap derivation for fresh review; no reviewer was run. Ring/axis transfer and the lower-radius branch were not independently proved here.
