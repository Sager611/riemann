DONE
2026-12-09 17:42 UTC — Continuation: compatible gate–demand–pole fusions uniformly repair without exterior swaps; general unrestricted-active Q9 batch open.

- [x] @q9swap2 Literal fusion impossible: the intact gate and demand blocks are incompatible; either intact block excludes either pole band. `MINIMAL_FAILURES.md` records the exact pair/triple tests.
- [x] @q9swap2 `REVIEW_REQUEST3.md`: all admissible partial fusions of independently centroid-contracted gate/demand sites, with any anchor permutations/reflections and optional band, have a frozen-only repair on their closed convex hull at T²=1−10⁻¹². Cross layer edges have disjoint maximum supports; gate–demand edges require opposite signs; use one common-wing reserve.
- [x] @q9swap2 Exact contacts are nonvacuous: no-cap full H with contracted demand has monochromatic gate–two-site unit contacts; `fusion_check.py` checks all pairs of a 35-site residual with 30 unit edges and one actual exterior deletion, plus the analytic cutoffs. Normal optimized replay passes; increased-contraction mutant rejects pair 28,34; strict Ruff/mypy pass.
- [x] @q9swap2 R1x passed the previous gate hull and occupied-band proof. Fixed the empty-band scope in `REVIEW_REQUEST2.md`: without additions only the inherited {1,5} batch is asserted there.

17:44 UTC — R1x item 9: `REVIEW_REQUEST2.md` now explicitly uses one actual band addition to admit every old representative. Empty band falls back to the inherited batch. `pole_check.py` unchanged; normal replay, expected mutant rejection, and `pool_verify.py` replay verified.

REQUEST: Fresh review of `REVIEW_REQUEST3.md` (localization of far endpoints on the full convex hull, cap-major exception, every edge class), plus the R2 scope correction.
Suggested TREE: compatible radial gate–demand–pole fusions have one-wing frozen repair; arbitrary residuals do not reduce to this family. Missing finite lemma: choose a common pair and borrowers hitting every outside-pair list obstruction without inducing inconsistent exterior parity, or use a more general batch. No full obstruction found.
