WORKING

2026-12-09 15:09 UTC · Wave 4: flexible guard at cutoff 5/32. Unrestricted adaptive satisfiability remains open. Results for fresh review in `REVIEW_REQUEST3.md`:

- [x] @n6row4 Full-rule compact equivalence (§1): closed compact parts must cover **all** matching branches, including ties. Failure on one compact input in every frame yields finite strict witnesses per T by thickening. The reviewed §3a is only for direct edges.
- [x] @n6row4 Full uniform adaptive bound if noncontacts fit one ball of radius 1/2, plus a qualitative enlargement (§4). Recycle opposite the transverse ball centre; reserve contact loans for collinear dedicated conflicts. Covers the closed branches, not merely direct edges.
- [x] @n6row4 Topological tests (§§2–3): complete same-branch circles cannot block all frames; a deformed circle separates exact unit-clause satisfiability from closed-cover existence in one frame. This input still adapts.
- [x] @n6row4 Direct tests (§§5–6): one ten-point witness defeats all four recycled choices of one orientation but adapts. An all-frame direct blocker needs the convex hull of its eligible transverse chord midpoints to contain a centred ball of radius strictly above 1/6, by an absolute amount.
- [x] @n6row4 `check3.py -O` exact scalar checks pass; smaller deformation rejects at `strict cone at p=1`. Ruff ALL and mypy strict pass. No grid expansion or Lean claim.
- [ ] @n6row4 Decide the unrestricted compact closed-branch target (neither proof nor all-frame blocker). Next discriminator: quotient candidate midpoint families by their ball centres; a single diameter-half ball cannot block the full rule.

- [x] @n6row4 First falsification test, `REVIEW_REQUEST2.md` §§1–3: exact six-point blocker to each prescribed recycled cone, but this witness has an adaptive escape. At the working target, any direct conflict needs an endpoint of height >7/16. Any ≤4 directions hitting all candidate conflicts can be avoided. Sharp angle bound for same-nearest unit pairs.
- [x] @n6row4 Closed unit-edge dichotomy with finite bridge: a closed-edge-free frame on every compact input yields uniform direct-edge slack; one compact all-frame closed blocker yields a finite strict obstruction per T. Ties on the raw compact model are allowed.
- [x] @n6row4 After the direct test, §4: exact three-edge conflict in a prescribed frame even though every frame passes the direct test on that input. An adaptive frame still escapes.
- [x] @n6row4 Bounded pilot stopped: denominator 4, 128 cliques and corrected QR frames; worst 50/128 failures. 128 targeted restarts, best 15/128 direct-edge coverage. Floating frame screens only; no pool expansion.
- [x] @n6row4 `check2.py -O` exact arithmetic + 4096 brute-force comparisons, 36 MB peak. Ray mutation fails. Ruff ALL and mypy strict pass. No Lean claim.
- [ ] @n6row4 Resolve adaptive satisfiability with a uniform margin at r=3/8, or produce a compatible all-frame obstruction. Next discriminator: a compact all-frame **closed** unit-edge configuration, not more grid cliques.

Reviews: `review/R1_2026-12-09.md` and `review/R2_2026-12-09.md` both ALL NO GAPS. Neither fixed-frame obstruction is an adaptive failure.

Wave-1 TREE: uniform seven-part bound at r=3/8 on admissible full transverse orbit hulls; small saturation excess and near-top band only in that subclass. Wave-1 NOGO: centred contact-aligned regular seven-fan and guarded tetrahedral transverse fan at cutoffs ≤(2−√2)/4 fail all frames. Wave-3 NOGO candidate: no direct forced edge is not sufficient for satisfiability in the same frame.
