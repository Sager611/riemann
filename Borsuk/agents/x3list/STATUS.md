WORKING
2026-12-09 14:03 UTC
Wave 3b: decide existence of three labelled 120° fans and contact halves giving independent reserves and satisfiable loan clauses at T=.999 on [1521/5000,1/3].
- [x] @x3list Loan signs modulo 3 give pure implications: contradictions are empty domains or a forced-plus→forced-minus path; plus steps run through decreasing owners. With halves chosen near a common ≤120° arc, active edges miss an owner pair, so paths have length ≤2 before units (proof being checked).
- [x] @x3list Two-leg complex triangle tube: 132 exact points block every common angular fan with uniform reserve labels; independent fans succeed. Full pilot 1 s; no denser grid.
- [ ] @x3list Structural expansion: add the third relative-phase quarter-arc (same triangle Gram bound). It projects onto six central rays and also generates actual exterior deletions. Prediction: new reserve collisions remove the two-leg solution. One ≤30 s run, no larger pool. Decide true independent rotations, not common-only.
- [ ] @x3list Record theorem, obstruction or precise residual in `REVIEW_REQUEST2.md`.
Wave 3: `review/R1_2026-12-09.md` ALL NO GAPS §§1–5.
- [x] @x3list First falsifier excluded by inherited L1/L2′: every actual list contains 3,4 and an owner. No two-list patch vertex.
- [x] @x3list Whole-row reviewed bounds: |u|≤.073 gives ≥2 contact colours; rigid same-owner far edges have cos(b-angle)<−.5003. On ≤120° same-owner edges with both |u|≥.12, outward loans survive rigid blockers at b-angle ≤120°.
- [x] @x3list Certified: 17 points rule out colouring an arbitrary 120° sector from actual contact colours alone. Both full-list endpoints are forced to 0 by four rigid neighbours when reserves are disallowed. Reserves rescue PLE. `pins.py`; removing one exterior witness restores contact-only colourability.
- [x] @x3list Exact fan test: compatible owner/3/4 rotations on all three inherited fixtures; no universal inference. `fans.py`.
- [x] @x3list Missing lemma: select independent reserve sectors and contact halves so the pruned binary loan clauses are satisfiable (`REVIEW_REQUEST.md` §5). Uniform finite success at T would give compact diameters ≤T; not established.
QA: Ruff ALL green; both exact replays under -O, ≤26 MB; independent edge/list replay and one-witness mutation. No child, commit or push.
TREE: P17* — rigid vertices cannot touch same-owner 120° sector clashes; remaining loan interactions admit a conditional 2-SAT split.
NOGO: Arbitrary fixed 120° contact-only sectors can fail with actual lists (17 exact points at r=1/3); five-colour PLE and adaptive rotations not refuted.
