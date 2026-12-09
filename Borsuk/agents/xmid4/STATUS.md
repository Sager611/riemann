DONE
2026-12-09 11:27 UTC — wave 2 assignment only; Open4 remains open.

- [x] @xmid4 C narrowed: isolated baseline-rejected cube on the historical failed cap face, not the historical first leaf. Same cube passes averaged multipliers; exact residual `<−1/1024`.
- [x] @xmid4 D certified: arbitrary cap membership in the canonical negative halfspace repairs all A/B fixtures at `T=9999/10000`. Take one negative endpoint from each edge of the far matching, independent of side scores.
- [x] @xmid4 E certified: nine-point `c26` witness for every squared radius `[.345,.346]`, weights `>.21`, facets `>.14`. Same-side unit edge `BC` excludes `A` from cap; same-side unit `AD` forces the tip into cap at `z(D)>.375`. This bars every cap contained in `z≤.375`, even adaptive pointwise side-score changes `≤.002` in c26 units. No ties, no direction/shape grid.
- [x] @xmid4 QA: `polar_check.py`, `patch_check.py`, `probe_patch.sh` exact/replay pass; strict mypy and Ruff clean for the new checker. Separately replayed 36 distances and all 8 polar cap candidates at `r=21609/62500`; reversed beacon and wrong unit graph rejected.

REQUEST: fresh orchestrator review of D–E in `REVIEW_REQUEST2.md`; confirm narrowed C scope. A/B review recorded NO GAPS. Files: `REVIEW_REQUEST.md`, `REVIEW_REQUEST2.md`, `polar_check.py`.

NOGO suggestion: Canonical POLAR-FREECAP + continued `c26` sides fails on a fat `[.345,.346]` interval: a unit triangle plus a same-side unit tail forces positive cap membership beyond `3/8`. Not a barrier to unrestricted FREECAP, optional reversed halfspace or arbitrary side changes.

TREE suggestion: Polar non-threshold membership repairs A/B but fails E. Unrestricted FREECAP and either-sign HEMICAP parked (no certified result); the tested C5/C7, shared triangles and two-tail contradiction pilots gave negative slack. Reopen on a new contradictory implication motif or a geometric exclusion lemma. No change to the Open4 band or `FiniteMargin` obligation.
