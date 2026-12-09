DONE
2026-12-09 22:21 UTC — F4 placement gate closed by an exact certificate; fresh review pending. Unrestricted ℝ⁶ row-4 endpoint remains open.

- [x] @n6cov4 Eight saturated image anchors force distinct owners ≥21/25; neither 3+1 nor 2+2 splitting of ownership is possible. The single matched chart covers all placements, including block swaps and boundary cases.
- [x] @n6cov4 Integer dual replay gives \(\|C\|_F^2\le8-\operatorname{tr}W<1/225^2\) (bound ≈4.10×10⁻⁷). The reviewed anchor-only gap forces zero mixing; every compatible placement fixes the anchor set. No generic moved grey lifts exist. Every admissible union of full copies has the inherited M/V cover on all eight rolls, squared part diameters <24/25.
- [x] @n6cov4 QA: optimized replay exit 0 (30 MB); deleting lift rows rejects with `dual fails loss gate`, exit 1 (36 MB); generator 9 s/142 MB; Ruff E/F/I/UP/ANN + format and strict mypy pass. No solver runs in verification.

Files: `REVIEW_REQUEST.md`, `placement.py`, `placement.txt`, `MINIMAL_FAILURES.md`. TREE/NOGO: exclude *all* mixed F4 placements already at their anchors; do not exclude unrelated grey lifts or claim an endpoint result.
Next: clear enlarged actual borrower paths on arbitrary compact inputs outside the prototype neighbourhood; neither a second tetrahedron nor the cap on deficits is guaranteed.
REQUEST: fresh review of ownership, sorted-chart certificate soundness, and exact normal/mutated replays in `REVIEW_REQUEST.md`.
