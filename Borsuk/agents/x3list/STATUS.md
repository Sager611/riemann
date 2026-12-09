WORKING
2026-12-09 14:03 UTC
Wave 3b: decide existence of three labelled 120° fans and contact halves giving independent reserves and satisfiable loan clauses at T=.999 on [1521/5000,1/3].
- [ ] @x3list Derive contradiction structures for the loan implication graph and geometry needed to rule them out.
- [ ] @x3list Falsify the adaptive rule: pilot a symmetric exact angular template where shared reserves force cyclic compatibility; decide by exhaustive angle events and SAT, not sampled rotations. Stop if verified obstruction; no pool expansion absent a structural trigger.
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
