DONE
2026-12-09 13:19 UTC — wave 3, actual frozen-exterior lists. No full PLE proof or actual-list falsifier.

- [x] @xcross Uniform single owner: all far pairs below 120° fall into three geometric types; each has at most three start clusters. Their rotation windows total ≤118.8° per period 120°, giving a 3-colouring of any owner cell at T=.999 on the whole row. Exact constant checks, analytic proof submitted.
- [x] @xcross One-edge repair from actual lists then covers every ordinary 4-critical patch graph. A genuine actual-list obstruction is not a bare 4-critical graph; successful local repairs may fail to amalgamate. |u|≤1/25 guarantees full lists.
- [x] @xcross Exact 18-point set at r=1/3: five same-owner patch points have actual list {0,3,4} and induce C₅. Three colours necessary, sufficient; rigidity alone does not give bipartiteness.
- [x] @xcross `owner.py` passed exact replay under `-O`, peak 37 MB; Ruff ALL green; lost exterior deletion / false cross-angle mutations rejected. No children, commit or push.

REQUEST: Fresh review of `Borsuk/agents/xcross/REVIEW_REQUEST3.md`. Earlier scope in R1/R2 (both ALL NO GAPS); compact margin ≤T.

TREE: P17* — uniform owner-cell fan + one-edge repair covers ordinary 4-critical graphs at fixed T; multicore compatibility remains open.
NOGO: Actual same-owner three-list graph need not be bipartite (18 exact points, induced pentagon); not a PLE failure.
