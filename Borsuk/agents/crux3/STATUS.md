WORKING
2026-12-02 03:55 UTC
Node: Mid4 (r ∈ [3/10, 3/8]). Current claim: the band's difficulty sits entirely in normal cones of vertices near the circumsphere (L8, L9); fans cannot cross it (L7).
Results (files lemmas.md = proofs, notes.md = derivations):
- proved, reviewer NO GAPS: L1 Lemma DP (unit pairs 1-Lipschitz in direction; midpoints 1/2-Lipschitz); L2 cone inequality with equality cases (Petersen pairs); L3 Lemma A (unit pair in one closed cone of a simplex fan at apex a ⇒ |m−a|² ≥ 1/20; K splits if all unit-pair midpoints lie in B°(a,1/√20), any r); L4 Theorem T: every K with r = 3/10 exactly splits (Haar-generic rotation; closes the left endpoint of Mid4 on paper).
- proved, reviewer NO GAPS: L6 N24 — a constant-width body whose normal cones all have angular diameter < 24.09° splits.
- proved (corrected after review): L5 Theorem E (cex4) cannot discharge Mid4: Mid4 reduces to complete bodies, which have no virtual points; unit-graph colourings of finite subsets do not give compact splits (S² example). Tightness constrains finite counterexamples only.
- proved (new, not yet reviewed): L8 normal cones lie in the radial cap of radius α(|P|), α_R = arccos(1/(2R)) (24.09° at 3/10, 30° at 1/3); L9 Borsuk for complete K ⟺ antipodal-free saturated 5-cover of the normal sphere.
- numerical (fanblock.py, L7): one diameter-1 set blocks ≥ 24 random simplex fans (free apex ≤ 0.08) at r = 0.31 (min pair 1.006 ⇒ blocking at r ≈ 0.306); central fans 14 of 30. STOP TRIGGER of the fan experiment REACHED: fans (P9/P12-type) die just above 3/10; rotation-only rigorous extension is O(ε) in measure (tiny).
Suggested NOGO: "P9/P12 simplex fans (central or random apex): one set blocks ≥ 24 random fans at r ≈ 0.306 (numerical, crux3 L7)". Suggested TREE: Lemma A, Theorem T (r = 3/10), L9 reformulation.
Next: falsify-first test of the 'pushed position' rule P ↦ P + λN(P) (radial labels for smooth/near-inner points, normal labels at vertices) against a finite adversary at r = 0.31–1/3; if it dies like fans, record and turn to the contact-set (spherical) subproblem, which Mid4 contains (spherical K = contact sets, θ ∈ [109.47°, 131.81°]).
PREDICTION (pushed rule): blocking needs vertices with ≥ 2 spread partners; a finite adversary blocks ≤ 8 random rotations at r = 0.31 (vs ≥ 24 for fans). STOP TRIGGER: ≥ 16 blocked at r = 0.31 ⇒ pushed rule no better than fans; stop it.
