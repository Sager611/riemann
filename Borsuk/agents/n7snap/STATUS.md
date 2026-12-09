WORKING
UTC: 2026-12-09 11:06
Wave 2: uniform row-3 margin <23/25 on [317/1125,1/3], or exact 8-colour obstruction at 23/25. Start at endpoint from the six-sector rule.

- [ ] @n7snap Add two set-dependent colours to six sectors for large transverse diameter; test the smallest patch lemma first.
- [ ] @n7snap Extend any surviving bound to skew triangles, including the lower endpoint; otherwise pursue one structured exact obstruction.
- [ ] @n7snap Bank proof or scoped failure in `REVIEW_REQUEST2.md`.

11:18 UTC decision: retain the two-cap/central-slab rule where the middle slab is thin; the exact contact star refutes extending it as six fixed sector labels plus two shared repairs (≤4 sector labels on the star; it needs ≥7). A planar ring also blocks arbitrary disjoint sector palettes. Only palette reuse beyond local repairs can cover this witness.

Complementary 60 s falsification pilot, ≤1,500 candidates: project rank-one ℝP³ projectors along the rank-3 barycentre deviation and the (3,4) off-diagonal axis. The three basis contacts survive; an extra radial lobe is admissible and can forbid colour reuse with the surviving ℝP² slice. Test one primitive box [-2,2]^4, then [-3,3]^4 only if the first 8-SAT finishes in ≤5 s and the larger pool is ≤1,500 after deduplication. Decision: exact UNSAT+DRAT kills (B); SAT only excludes these finite pools, no shell census.

- [x] @n7snap Falsify (B) first: tested contact-star signed/face orbits (predicted tight antipodal conflicts; ≤1,500 rays and 120 s per pilot, no expansion). Both threshold graphs SAT, models checked (728/1,386 rays; 11,748/38,633 edges). No witness at 23/25; the search proves neither (B) nor (A). `star.py`, `pilot_*.log`.
- [x] @n7snap **(A) proved (R1 ALL NO GAPS; not Lean):** every nearest facet admits SNAP⁺ retention 23/25 on `[317/1000,3/8]`, including endpoints and approach to degenerate weights. `A_tree.txt`: 625 splits, 2 fixed pivots, 322 excluded leaves, 302 dual leaves. `A_check.c` regenerates byte-for-byte; `A_replay.py` verifies exact rational intervals. Truncation and negative multiplier rejected. C strict/UBSan and Ruff pass. No Lean claim.
- [x] @n7snap Constructive row-3 attempt (`ROW3.md`, R1 ALL NO GAPS): six planar sectors give cap ≤919/1000 if transverse diameter ≤5/7. Exact compact contact star forces ≥√(7/8) for any distinct central linear-score 7-fan or regular affine 7-fan on the star. Unrestricted (B) remains open.

Method decisions: the normal-only pivot at λ=23/25 missed on the disphenoid pilot (563 tetrahedra, full and three-ball lenses, maximum ≈1.005986; numerical, `normal.py`). A lateral shift cancels the dual's tested-vertex dependence; coupling ray support to nearest-edge constraints cuts the relaxation to 3 scalars. `dual_screen.py` (10,147 points, numerical max 0.998448) motivated an exact cover, capped at 2M boxes/120 s. Exact result above supersedes sampling.

Wave 1 reviewer: `review/R1_2026-12-09.md` (all five items, replay passed).

TREE: row 4 ∩ `[317/1000,3/8]`: nearest-facet retention 23/25 certified; sufficient remaining input is uniform row-3 cap <23/25 on `[317/1125,1/3]`.
NOGO (after review): at ℝ⁷ row-3 endpoint, the contact star refutes central linear-score 7-fans and regular affine 7-fans on the star at 23/25; not arbitrary 8-colourings or SNAP⁺.
