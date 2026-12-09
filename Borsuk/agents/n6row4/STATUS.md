WORKING

2026-12-09 11:06 UTC · Wave 2: flexible two-label guard at cutoff 5/32. R1 says all 10 wave-1 claims no gaps.

- [ ] @n6row4 Derive exact tests for the smallest contradictions: one forced-cone edge, then alternating paths.
- [ ] @n6row4 Find one admissible all-frame obstruction, or prove a good frame exists with a uniform margin.
- [ ] @n6row4 Verify finite/compact bridge and put result in `REVIEW_REQUEST2.md`.

First decision: can a single axially symmetric unit-chord family block the distinguished forced-contact cone for every frame? No pool expansion planned.

### Wave 1 · closed

- [x] @n6row4 Exact paper barriers (review pending): centred aligned regular seven-fan; guarded tetrahedral transverse fan at every cutoff ≤(2−√2)/4. Both have worst part diameter exactly 1 on one admissible hull, over all transverse frames and ties. Finite all-frame obstructions at each T<1.
- [x] @n6row4 Uniform paper bound (review pending): seven parts of diameter <√(79/80) for transverse-rotation-invariant sets, including admissible full-orbit hulls. Small saturation excess and a near-top band in that subclass also covered. Same-nearest and equal-fibre lemmas transfer to n=8.
- [x] @n6row4 Cutoff 5/32: three-circle pilot survived at frame 225 (numerical); explicit orientation then certified exact on that witness. `verify.py -O` passed; shorter-chord mutation rejected; Ruff ALL and mypy strict passed. No Lean claim.
- [x] @n6row4 Next family: keep the guard, give each high exterior point its nearest-contact or transverse label. Seek a frame satisfying the two-literal constraints, or an exact all-frame blocker. Both principal witnesses are repaired by this mechanism.

Review receipt: `review/R1_2026-12-09.md`. `pilot.py` only proposes a frame.

Suggested TREE: n=6 row 4 endpoint — seven-colour uniform margin for admissible full transverse orbit hulls; arbitrary X open; flexible guard next.
Suggested NOGO: At r=3/8 in ℝ⁶, centred contact-aligned regular seven-fan and guarded tetrahedral transverse fan with cutoff ≤(2−√2)/4 fail for every transverse rotation; exact admissible hulls, arbitrary ties. Other alignments, higher guards and general seven-colourings are not excluded.
