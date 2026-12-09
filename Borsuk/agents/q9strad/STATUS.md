WORKING
2026-12-09 11:22 UTC — Wave 2, residual Q9. Wave 1 review: all seven items NO GAPS (`review/R1_2026-12-09.md`).

- [x] @q9strad define adaptive 1/16-near-max lists: vertex labels with μⱼ≥max μ−1/16; arbitrary choices within each list. Test both horizontal-tail and unrestricted ninth classes.
- [x] @q9strad exact pilot: original rigid SAT with lists; strengthened rational example blocks all oriented horizontal tails even gap 1/14 (tested Δ=1/16). Arbitrary ninth still SAT (`check2.py`).
- [x] @q9strad P3 singleton promotion pilot (no expansion): 1,136 screened vertices, 120 unit edges, 8 forced pairs; no contradictory implication paths. Not an exact proof for the full lists; pivot away from P3.
- [ ] @q9strad targeted C₅ motif pilot: seek five unit-cycle edges with one common singleton prism label (1/16 gap) and all ten distances ≤1. Such an exact cycle would block an arbitrary ninth class. One six-start run ≤45 s; stop without a strict-feasible proposal. No extrapolation from a numerical negative.
- [ ] @q9strad submit `REVIEW_REQUEST2.md`; distinguish family obstruction from general non-colourability.

## Wave 1

- **Proved (R1):** diameter-one sets within unit distance of every vertex of a unit K₈ split into nine parts of squared diameter ≤1783/1792 if projected barycentrics are ≥−1/32. More generally orient s≥−1/2 and allow minima ≥−s/3 on the s≥1/4 tail. Eight closed prism traces plus the tail; uniform for bounded/compact sets, no finite-to-compact gap. Also transfers for nonnegative projections, d=4–7.
- **Certified:** 11-point K₆ ∨ C₅ requires nine colours (8-UNSAT + DRAT, 9-SAT + direct check), deep beyond both opposite apexes at its K₈. The extension covers it and all diameter-compatible augmentations in the stated region. Rational 16-point set defeats fold and every oriented horizontal tail cut with frozen nearest-vertex cells; that set itself has eight colours.
- `REVIEW_REQUEST.md`: statements, full argument, and open residual. `check.py`: exact distances, rational endpoint checks, SAT/DRAT, rejection tests. Strict mypy and Ruff pass.

- TREE: Q9 — expanded-prism two-sided class discharged (reviewed); squared part diameters ≤1783/1792; residual has an outward point in every eligible orientation.
- NOGO: fold and horizontal-height-cut + eight frozen prisms fail on an admissible 16-point rational K₈ set; not a counterexample to nine-colouring. Reopen with set-dependent non-nearest labels, not a different global cut height.

Replay from repo root:
```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 \
  bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O Borsuk/agents/q9strad/check.py
```
