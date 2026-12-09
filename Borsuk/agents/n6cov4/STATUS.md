WORKING
2026-12-09 22:06 UTC — ℝ⁶ row-4 endpoint, generic F4 placement.

- [ ] @n6cov4 Decide joint placement exactly; first use all eight saturated image anchors, not single-tetrahedron relaxations.
- [ ] @n6cov4 Feasible placement only: evaluate actual grey lists and common/eight-roll failure; certify any obstruction, including threshold/tie scope.
- [ ] @n6cov4 Record scope, minimal failures, QA and review request; hand off remaining closed-path obligation.

Placement milestone (paper, review pending): all eight saturated anchors have unique owners ≥21/25; 1+3 and 2+2 splits are impossible even without the six lifts. So one matched chart suffices for the anchor-only test.

Decision: pilot a degree-2 LP with one-sided lift inequalities, both Gram identities and products of nonnegative rows. Prediction: row/column moment coupling may exclude the remaining energy beyond the reviewed 1/225 gap. Dual-simplex pilot reached 15 s solver limit (120 MB peak), no bound. One same-model IPM retry ≤45 s: if the degree-2 objective bound exceeds 1/(2·225²), stop that relaxation rather than enlarge it; a numerical bound alone changes no verdict.
