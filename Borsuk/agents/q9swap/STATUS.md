WORKING
UTC: 2026-12-09 16:38
Batch dispatch: one simultaneous exterior swap, then actual-list extension, anchors pinned. Q9 and n=8 not settled.
- [x] @q9swap First test certified (`batch_replay.py`): groups 56 (4→0) and 49 (0→4) release both opposing gates within pair {0,4} for every eligible T²≥.960805083, including compact arcs. At high T each demand comes from its own singleton, and reciprocal borrowers cannot demand opposite states.
- [x] @q9swap P2L pilot SAT (770 points, 4,714 stored unit edges; 1 s, 52 MB): one universal table for least nearest labels. Certify all distances independently and test a stronger open-neighbourhood theorem.
- [x] @q9swap Tie-robust global P2L table UNSAT: one core has 51 prototypes, one incompatible pair and 13 wrongly frozen slots. Not a failed batch on any admissible set.
- [ ] @q9swap One rotated-simplex expansion (P3, least nearest, poles omitted): rotation adds strict-label and anchored contact patterns absent from P2L. Predict either a universal table, closing this finite search route, or a core with few incompatible pairs to repair before testing actual batches. Stop the expansion at one universal solve plus one actual-core test if applicable.
- [ ] @q9swap Exact checks and scope/compact bridge; update review request and report via Orca.

Inherited singleton result:
- [x] @q9swap Certified first test: 44:3→0 and 53:5→4 release opposing gates 12/13 on the inherited 72 points at all eligible T²≥.998446394 (`replay.py`).
- [x] @q9swap Certified geometry: relocated/arc blockers have mutual d²≤.938789559, below the eligible threshold. On 16+56m points, at least m individual moves for every eligible T; exactly m at high T. Compact arcs bar even countably many single-component moves. Pin anchors throughout; reserve-enabled moves do not evade the count. All sets have unrestricted uniform eight-colourings; arbitrary unions repair the examples (`relocated.tsv`, `amplify.py`, `REVIEW_REQUEST.md`).
- [x] @q9swap `MINIMAL_FAILURES.md`: actual deletions, deletion-minimal budget cores, permitted moves. Read x3sel/n6cov logs; q10deep absent at handoff. No cross-row lemma proposed. Exact runs under -BO pass; dropped orbit fails coverage; strict Ruff passes (script/style exclusions).
REQUEST: Fresh reviewer for `REVIEW_REQUEST.md`, especially arc slack, all-threshold singleton bound, deletion-minimal budget lift and finite/compact quantifiers. Deductions pending verdict.
Suggested TREE: Q9 inherited 72-point blocker repaired by two anchor-fixed swaps; unrestricted finite/batch clause remains open (simultaneous component demands).
Suggested NOGO (after review): all size-independent single-component budgets on finite sets; even countably many individual swaps on the specified compact residual arcs. Not a barrier to batching or nine-colourability.
