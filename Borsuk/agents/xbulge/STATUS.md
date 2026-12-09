WORKING

2026-12-09 11:06 UTC — @xbulge, wave 2: endpoint nearby-contact borrowing. Wave 1 review: ALL NO GAPS (`review/R1_2026-12-09.md`).

- [ ] @xbulge Define optional nearest-contact borrowing, radius and ties; enlarge lists to test the strongest version.
- [ ] @xbulge Resolve B for all excess bounds/thresholds and the 435-point test before expanding.
- [ ] @xbulge Prove uniform endpoint margin or an exact all-threshold blocker; state scope in `REVIEW_REQUEST2.md`.

Decision before testing: if borrowing fixes the direct B/435 controls, seek a palette blocker stable as T→1, not more successful examples.

- A, certified (`repair.py`): 435-point witness is its own TRI2 inclusion-minimal core. SAT at T=19/20, but all 432 noncontacts are deep, so only three contacts freeze. Exact model pattern and tight pair in `REVIEW_REQUEST.md`.
- B, certified at T=19/20 (`barrier.py`; DRAT): nine points, three deep. Three shallow points in one direction need three colours, even allowing any moves to one reserve and freeing all deep/contact colours. Borrowing the nearby contact colour restores SAT on this witness only.
- B for every 0<T<1 and Q (uniform quarter bound off contacts): full analytic proofs in `REVIEW_REQUEST.md`, reviewed NO GAPS. Uniform finite-to-compact bridge stated there; no uniform colouring established.
- QA: four boundary/model tests; equality mutation rejected; strict mypy, Ruff, exact SAT models and DRAT replay pass.

Suggested NOGO: Deep-only repair of a single quarter map plus one reserve fails at even subunit thresholds arbitrarily close to 1: three shallow points on the same Π-ray form a far triangle; adding three arbitrarily deep bulges does not help (`agents/xbulge/REVIEW_REQUEST.md` B).

Suggested TREE: At the endpoint, trim contact neighbourhoods to obtain rigorous within-quarter margin (Q); any uniform repair must permit a third colour for some same-direction shallow points. Reopen on a list-extension lemma that allows this, not further deep-only tests.
