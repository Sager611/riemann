WORKING
UTC: 2026-12-09 16:38
Batch dispatch: one simultaneous exterior swap, then actual-list extension, anchors pinned. Q9 and n=8 not settled.
- [ ] @q9swap First falsification: test opposing gates with one pair {0,4} on the 16+56m family and arcs; predict their two demand families are disjoint singleton sets at high eligible T.
- [ ] @q9swap Seek a uniform batch lemma or a finite, all-eligible-threshold impossibility. Target exterior pins and demand collisions, not a cap on the number of components.
- [ ] @q9swap Exact checks and scope/compact bridge; update review request and report via Orca.

Inherited singleton result:
- [x] @q9swap Certified first test: 44:3→0 and 53:5→4 release opposing gates 12/13 on the inherited 72 points at all eligible T²≥.998446394 (`replay.py`).
- [x] @q9swap Certified geometry: relocated/arc blockers have mutual d²≤.938789559, below the eligible threshold. On 16+56m points, at least m individual moves for every eligible T; exactly m at high T. Compact arcs bar even countably many single-component moves. Pin anchors throughout; reserve-enabled moves do not evade the count. All sets have unrestricted uniform eight-colourings; arbitrary unions repair the examples (`relocated.tsv`, `amplify.py`, `REVIEW_REQUEST.md`).
- [x] @q9swap `MINIMAL_FAILURES.md`: actual deletions, deletion-minimal budget cores, permitted moves. Read x3sel/n6cov logs; q10deep absent at handoff. No cross-row lemma proposed. Exact runs under -BO pass; dropped orbit fails coverage; strict Ruff passes (script/style exclusions).
REQUEST: Fresh reviewer for `REVIEW_REQUEST.md`, especially arc slack, all-threshold singleton bound, deletion-minimal budget lift and finite/compact quantifiers. Deductions pending verdict.
Suggested TREE: Q9 inherited 72-point blocker repaired by two anchor-fixed swaps; unrestricted finite/batch clause remains open (simultaneous component demands).
Suggested NOGO (after review): all size-independent single-component budgets on finite sets; even countably many individual swaps on the specified compact residual arcs. Not a barrier to batching or nine-colourability.
