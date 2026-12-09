DONE
2026-12-09 21:28 UTC — Rank-three continuation, ℝ⁶ row-4 endpoint. Partial exact gates and cover bridge; generic all-invertible placements and unrestricted endpoint remain open.

- [x] @n6cov3 Image anchors alone: nonzero Frobenius norm of either block pair exceeds 1/225, after either input block order. With the prior rank-one/two gates this confines remaining placements to a compact locus separated from rank loss. The anchor-only 24-start pilot found no placement; numerical only.
- [x] @n6cov3 Full copies: excluded arbitrary uncentred symmetric positive invertible diagonal blocks, using 56 exact signed-row dual certificates. Solo-tetrahedron reduction fails: 18 compatible double-owner corners give an explicit mixed unit tetrahedron, but no orthogonal completion against the base anchors alone.
- [x] @n6cov3 Guard: every roll covers M plus the safe-contact/dedicated classes, including all additional saturated anchors strict to the base transverse anchors. An all-eight obstruction in a generic compatible F4 union needs a grey moved lift. Outward pool cover extends to compact inputs with high points one-sided near the pool, without a second actual tetrahedron. Exact transverse completion plus any fixed small-ball bound below R fails as a reduction premise.
- [x] @n6cov3 QA: `polar.py` and `rank3_probe.py --corners` optimized exact replays pass; mutants fail at `invalid polar witness 0` and `lost unit tetrahedron`. Ruff E/F/I/UP/ANN, format and strict mypy pass.

Deliverables: `REVIEW_REQUEST2.md`, `MINIMAL_FAILURES.md`, `polar.py`, `polar_cert.txt`, `rank3_probe.py`.
TREE/NOGO: add the neighbourhood/positive-polar exclusions, the grey-lift gate and compact one-sided bridge; the exact-anchor completion obstruction is not a failure of the flexible guard.
Remaining: joint all-invertible, non-polar orthogonal placement feasibility outside the certified neighbourhood; then test actual grey-lift/cross-copy lists. Outside the prototype neighbourhood, neither pool results nor completion discharge the closed borrower/path criterion.
REQUEST: fresh review of `REVIEW_REQUEST2.md` and both exact normal/mutated replays.
