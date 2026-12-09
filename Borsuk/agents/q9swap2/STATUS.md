DONE
2026-12-09 17:25 UTC — Q9 residual. Exact all-pairs obstruction to the own-or-reserve subclass; unrestricted-active batch implication open.

- [x] @q9swap2 Audited q9swap R2 (ALL NO GAPS) and peer minimal failures. The 14-point seed cannot fuse with either aligned two-wing gate core: its three lower sites force height ≤√(5/6)−1/2.
- [x] @q9swap2 `REVIEW_REQUEST.md`: one residual 28-site convex hull defeats every common pair with only own or reserve on unpaired active vertices, at every eligible T. Strict rays give 56 finite points at each prescribed T and force arbitrarily many active departures if exceptions are allowed. Same hull has uniform frozen arbitrary-active repair at T²=.9999999, so general batches survive.
- [x] @q9swap2 `gate_hull.py`, `MINIMAL_FAILURES.md`: exact 56-point replay, 252 far edges, 28 deletion-minimal fixed-pair subcores, no actual base deletions; unrestricted active repair passes. Gate-height mutant rejected.
- [x] @q9swap2 `REVIEW_REQUEST2.md`, `pole_check.py`: the P3 neighbourhood plus either full |s|∈[.748,.749] band admits a frozen patch at T²=.9999999; axial 10⁻⁸ tubes add no far edges and leave the original {1,5} table unchanged. Per sign: 2788 admitted, 683 independent markers. Danger-marker mutant rejected; inherited `pool_verify.py` replay passed.
- [x] @q9swap2 Exact checkers pass under `-BO`; strict Ruff and mypy pass. Proofs pending fresh review; no solver result used in either certificate.

REQUEST: Fresh reviews of `REVIEW_REQUEST.md` (fixed-pair quantifiers, variance lift) and `REVIEW_REQUEST2.md` (band bounds, exact graph check, activation).
Suggested NOGO: Any pair + own-or-reserve on unpaired active vertices fails on a compact residual, even with an arbitrary finite active exception budget; unrestricted-active batches survive.
Suggested TREE: P3 extends across [.748,.749] by a frozen reserve mask. Missing: common pair with arbitrary active labels outside it and actual frozen deletions, or a different batch, uniformly over the general residual.
