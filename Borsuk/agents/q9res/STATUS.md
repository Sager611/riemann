DONE
2026-12-09 14:43 UTC — Wave 4: actual frozen-neighbour extension refuted at every eligible T. Residual nine-colour implication open.
- R1 accepted items 1–4, 6–7; item 5 repaired in `REVIEW_REQUEST.md` §2 with both predicates and a gate for each orientation.
- NOGO (exact, rule only): `REVIEW_REQUEST2.md`, `patch_block.py`; 72 points, 94 unit pairs. All 56 added blockers stay frozen, deleting the seven alternate base labels of each active vertex. Two same-sign layer edges force opposite gates into reserve; those gates are adjacent.
- Verified unrestricted eight-colouring. Next route must allow changing initially frozen labels or change the initial colouring; do not tune T on this rule.
- Exact replay under `-O`, exhaustive restricted colour check and strict Ruff passed; missing-orbit mutant rejected. Prior witness replays passed unchanged.
REQUEST: fresh review of item 5 repair and `REVIEW_REQUEST2.md` (root/orbit soundness, threshold scope, obstruction vs unrestricted colouring).
