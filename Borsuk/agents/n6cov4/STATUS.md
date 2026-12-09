WORKING
2026-12-09 22:06 UTC — ℝ⁶ row-4 endpoint, generic F4 placement.

- [ ] @n6cov4 Decide joint placement exactly; first use all eight saturated image anchors, not single-tetrahedron relaxations.
- [ ] @n6cov4 Feasible placement only: evaluate actual grey lists and common/eight-roll failure; certify any obstruction, including threshold/tie scope.
- [ ] @n6cov4 Record scope, minimal failures, QA and review request; hand off remaining closed-path obligation.

Placement milestone (paper, review pending): all eight saturated anchors have unique owners ≥21/25; 1+3 and 2+2 splits are impossible even without the six lifts. So one matched chart suffices for the anchor-only test.

Placement pilot (numerical only): degree-2 LP with one-sided lifts, both Gram identities and products of nonnegative rows. IPM at coefficient grid 10⁻⁶ gives total loss ≤0.000153995 (18 s, 123 MB), only 7.8× above the reviewed threshold 1/225² because cross energy is ≤ total loss. No bigger LP. Prediction: tightening only outward rounding to 10⁻⁹ drops below 1/225²; one ≤45 s proposal, then verify its dual by exact integers. If it misses, retain the measured bound and sharpen the local geometric gate instead.
