WORKING

2026-12-09 14:03 UTC · Wave 3: flexible guard at cutoff 5/32. Adaptive satisfiability and an all-frame blocker both open. Wave-1 review: all ten claims no gaps (`review/R1_2026-12-09.md`).

- [x] @n6row4 First falsification test, `REVIEW_REQUEST2.md` §§1–3: exact six-point blocker to each prescribed recycled cone, but this witness has an adaptive escape. At the working target, any direct conflict needs an endpoint of height >7/16. Any ≤4 directions hitting all candidate conflicts can be avoided. Sharp angle bound for same-nearest unit pairs.
- [x] @n6row4 Closed unit-edge dichotomy with finite bridge: a closed-edge-free frame on every compact input yields uniform direct-edge slack; one compact all-frame closed blocker yields a finite strict obstruction per T. Ties on the raw compact model are allowed.
- [x] @n6row4 After the direct test, §4: exact three-edge conflict in a prescribed frame even though every frame passes the direct test on that input. An adaptive frame still escapes.
- [x] @n6row4 Bounded pilot stopped: denominator 4, 128 cliques and corrected QR frames; worst 50/128 failures. 128 targeted restarts, best 15/128 direct-edge coverage. Floating frame screens only; no pool expansion.
- [x] @n6row4 `check2.py -O` exact arithmetic + 4096 brute-force comparisons, 36 MB peak. Ray mutation fails. Ruff ALL and mypy strict pass. No Lean claim.
- [ ] @n6row4 Resolve adaptive satisfiability with a uniform margin at r=3/8, or produce a compatible all-frame obstruction. Next discriminator: a compact all-frame **closed** unit-edge configuration, not more grid cliques.

REQUEST: Fresh review of `REVIEW_REQUEST2.md` §§1–4, especially the 100-coefficient angular bound, contraction/thickening at ties, and the short-path scope. Do not call either fixed-frame obstruction an adaptive failure.

Wave-1 TREE: uniform seven-part bound at r=3/8 on admissible full transverse orbit hulls; small saturation excess and near-top band only in that subclass. Wave-1 NOGO: centred contact-aligned regular seven-fan and guarded tetrahedral transverse fan at cutoffs ≤(2−√2)/4 fail all frames. Wave-3 NOGO candidate: no direct forced edge is not sufficient for satisfiability in the same frame.
