WORKING
UTC: 2026-12-09 16:38
Batch dispatch: one simultaneous exterior swap, then actual-list extension, anchors pinned. Q9 and n=8 not settled.
- [x] @q9swap First test certified (`batch_replay.py`): groups 56 (4→0) and 49 (0→4) release both opposing gates within pair {0,4} for every eligible T²≥.960805083, including compact arcs. At high T each demand comes from its own singleton, and reciprocal borrowers cannot demand opposite states.
- [x] @q9swap P2L pilot SAT (770 points, 4,714 stored unit edges; 1 s, 52 MB): one universal table for least nearest labels. Certify all distances independently and test a stronger open-neighbourhood theorem.
- [x] @q9swap Tie-robust global P2L table UNSAT: one core has 51 prototypes, one incompatible pair and 13 wrongly frozen slots. Not a failed batch on any admissible set.
- [x] @q9swap P3 pole-free expansion SAT (4,050 slots, 20,034 stored unit edges, 3 s/95 MB). Universal transfer identities allow reverting all exterior reserve moves, so no reserve swap is needed.
- [x] @q9swap P3 exact verification: one common pair {1,5}, reserve only on patch after reverting exterior reserves. 8,199,225 pairs, 20,034 exact field checks, 8 s/65 MB. Uniform positive margin on P3 and its nearest-label-preserving neighbourhood.
- [ ] @q9swap Exact coupled-demand fixture: two complementary height-1/4 layers and three height−1/2 two-site points. Predict one exterior singleton gives both flip/no-flip for two individually feasible borrower choices; not a full blocker. Final precise lemma: independent reserve set hitting unpaired monochromatic edges and odd cycles in one paired subgraph.
- [ ] @q9swap Exact checks and scope/compact bridge; update review request and report via Orca.

Inherited singleton result:
- [x] @q9swap Certified first test: 44:3→0 and 53:5→4 release opposing gates 12/13 on the inherited 72 points at all eligible T²≥.998446394 (`replay.py`).
- [x] @q9swap Certified geometry: relocated/arc blockers have mutual d²≤.938789559, below the eligible threshold. On 16+56m points, at least m individual moves for every eligible T; exactly m at high T. Compact arcs bar even countably many single-component moves. Pin anchors throughout; reserve-enabled moves do not evade the count. All sets have unrestricted uniform eight-colourings; arbitrary unions repair the examples (`relocated.tsv`, `amplify.py`, `REVIEW_REQUEST.md`).
- [x] @q9swap `MINIMAL_FAILURES.md`: actual deletions, deletion-minimal budget cores, permitted moves. Read x3sel/n6cov logs; q10deep absent at handoff. No cross-row lemma proposed. Exact runs under -BO pass; dropped orbit fails coverage; strict Ruff passes (script/style exclusions).
REQUEST: Fresh reviewer for `REVIEW_REQUEST.md`, especially arc slack, all-threshold singleton bound, deletion-minimal budget lift and finite/compact quantifiers. Deductions pending verdict.
Suggested TREE: Q9 inherited 72-point blocker repaired by two anchor-fixed swaps; unrestricted finite/batch clause remains open (simultaneous component demands).
Suggested NOGO (after review): all size-independent single-component budgets on finite sets; even countably many individual swaps on the specified compact residual arcs. Not a barrier to batching or nine-colourability.
