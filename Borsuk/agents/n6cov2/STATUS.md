WORKING
2026-12-09 17:20 UTC — Continuation: ℝ⁶ row-4 endpoint, first test rank-2/3 F4 mixing, then eight-frame actual borrowers. Unrestricted claim open; no Lean claim.

- [x] @n6cov2 Exact rank-two screen: 2+2 on both sides excluded, including equal singular values; also excluded both orders of 2+2 versus 3+1 (24 necessary polygon cases). This leaves 3+1 on both sides and rank three.
- [ ] @n6cov2 Higher-rank structural tests: use the 3/4 cross-block cap on pair-of-face mixing; test equal cosines with identity polar factors algebraically, no new numerical optimization. Stop at a sharp residual if the generic case does not reduce.
- [x] @n6cov2 Eight-frame lemma on the zero-deficit 5/9–9/20 pool: exact unit/branch classification makes the 576-placement CSP exhaustive on arbitrary subsets of this finite pool. No eight-hit union; at least one of eight frames gives a closed cover in this pool.
- [ ] @n6cov2 One targeted nonpin test: merge the preceding pin forks and prior F5 nonpin forks in the same finite CSP. Prediction: exact incompatibilities prevent hitting all eight with individually blocking copies, even allowing unresolved signs in the relaxation. Stop after both base types are decided; if a solution is proposed, certify all cross pairs before drawing conclusions. No pool enlargement beyond these two known geometries.
- [ ] @n6cov2 Update `MINIMAL_FAILURES.md`, `REVIEW_REQUEST2.md` and status, replay checks/mutants, settle dispatch.

- [x] @n6cov2 F4 union: exact 1,152 placements permuting the anchors; 4 preserve blocks and 4 swap blocks compatibly with the base. All four distinct compatible placements coexist (24 points). One common roll `(20,1,1,1)` gives squared margin <24/25 for all such unions by a compact two-profile-class argument (paper, pending review).
- [x] @n6cov2 Ambient extension: doubly stochastic equality reduces rank-one mixing to an edge plane; exact omission screen excludes all 144 oriented axes (also checks mixed Householders). Higher ranks open. A 16-start numerical pilot found no strict placement (best scaled slack −0.1751); not an exclusion.
- [x] @n6cov2 Nonpin extension: exact 11-point input defeats that prescribed roll via a minimal four-copy loan path with no direct same-cone unit conflict. Exact alignment repairs. For both anchors and deficits ≤1/40, reduce a sufficient adaptive test to one wave of actual borrowers in eight frames; only conflicts involving a borrower remain. Strong axial borrowers ≥3/4 with recycled coordinate >1/121 cannot lose contact to the forced recycled branch.
- [x] @n6cov2 QA: `unions.py` and `nonpin.py` exact optimized replays pass; both mutants reject. Ruff E/F/I/UP/ANN, format, and mypy strict on the two exact checkers pass. Peak normal replay 25 MB each.

Files: `REVIEW_REQUEST.md`, `MINIMAL_FAILURES.md`, `unions.py`, `nonpin.py`, `mix_pilot.py`.
TREE suggestion: isolate ranks 2/3 for the rigid-copy test; small-deficit two-anchor case reduces to actual-borrower conflicts in eight frames. NOGO suggestion: the common roll for all anchor-permuting positive-deficit copies does not extend to all two-anchor inputs (11 points; fixed frame only).
REQUEST: fresh review of `REVIEW_REQUEST.md` §§1–4 and both exact replays/mutants. Higher-rank mixing, eight-frame borrower selection, and removing the two-anchor/small-deficit restrictions remain open.
