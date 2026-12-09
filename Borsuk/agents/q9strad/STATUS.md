DONE
2026-12-09 10:45 UTC — Q9 two-sided extension delivered; unrestricted straddling remains open.

- **Proof submitted:** diameter-one sets within unit distance of every vertex of a unit K₈ split into nine parts of squared diameter ≤1783/1792 if projected barycentrics are ≥−1/32. More generally orient s≥−1/2 and allow minima ≥−s/3 on the s≥1/4 tail. Eight closed prism traces plus the tail; uniform for bounded/compact sets, no finite-to-compact gap. Also transfers for nonnegative projections, d=4–7.
- **Certified:** 11-point K₆ ∨ C₅ requires nine colours (8-UNSAT + DRAT, 9-SAT + direct check), deep beyond both opposite apexes at its K₈. The extension covers it and all diameter-compatible augmentations in the stated region. Rational 16-point set defeats fold and every oriented horizontal tail cut with frozen nearest-vertex cells; that set itself has eight colours.
- `REVIEW_REQUEST.md`: statements, full argument, and open residual. `check.py`: exact distances, rational endpoint checks, SAT/DRAT, rejection tests. Strict mypy and Ruff pass.

REQUEST: fresh mathematical review of `Borsuk/agents/q9strad/REVIEW_REQUEST.md`; qualify as proved only after verdict. No Lean settlement claim.

- TREE: Q9 — expanded-prism two-sided class discharged subject to review; squared part diameters ≤1783/1792; residual has an outward point in every eligible orientation.
- NOGO: fold and horizontal-height-cut + eight frozen prisms fail on an admissible 16-point rational K₈ set; not a counterexample to nine-colouring. Reopen with set-dependent non-nearest labels, not a different global cut height.

Replay from repo root:
```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 \
  bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O Borsuk/agents/q9strad/check.py
```
