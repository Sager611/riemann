WORKING
2026-12-02 04:27 UTC
SCOPE (orchestrator, review 2026-12-02_0420): FOUR contacts (m = 4) for r ∈ [0.3, 0.369) — extend crux's Theorem T4 (cap rule, certified for r ≥ 0.369) downward, or reduce m = 4 to the other types. (crux + cex4: m = 3 near 1/3; p7cert: m = 5 below 0.3795.)
Current step: falsify-first on the m = 4 worst family (five unit edges + one short edge; the vertices of crux's defect simplex): sampled β₅ of the outer body Ω₄ = B(0,R) ∩ ⋂B(q_i,1) ∩ {x₄ ≤ ½} at r = 0.36 (CEGAR + CaDiCaL, beta5.py = copy of crux_beta3.py), then read the structure of the best colouring to design a rule that beats the cap rule (crux: cap rule family ≥ 1.014 at 0.365, ≥ 1.03 at 0.36).
PREDICTION: β₅(Ω₄, short-edge vertex, r = 0.36) ∈ [0.95, 0.98] (room exists: crux R021 had type 4 at 0.36 in [0.95, 0.97]); the colouring separates {q₁}, {q₂}, {q₃,q₄} and uses the (x₃, x₄)-plane (wing direction, frame direction) like the crux's sector colourings. STOP TRIGGER: if β₅(sample) ≥ 0.99 at r = 0.36, no configuration-only rule has room → m = 4 below 0.369 needs K-dependent data (frame witnesses), switch to that.
Results so far (all proved unless marked; files lemmas.md, anatomy.md, notes.md):
- L1 Lemma DP, L2 cone equality, L3 Lemma A (apex/midpoint criterion), L4 Theorem T (r = 3/10 splits; measure-free Baire proof), L5 Theorem E finite-only, L6 N24, L8 normal cones in the radial cap α_R, L9 normal-cone reformulation, L10 Theorem L (circumcentre labels: complete K splits if every diametral pair has ρ(P)+ρ(P′) < 48.19°) — reviewers: NO GAPS / repaired.
- anatomy.md: Mid4 ⊇ D13 window (finite spherical, r ∈ (0.3, 0.3427)); fans blocked at r ≈ 0.306 (numerical, spherical sets suffice).
- In progress (paused by the scope change): lean/EndpointT.lean (Lean proof that r ≤ 3/10 splits; coordinate part compiles, 67 s, 2.4 GB).
Next: β₅ structure at r = 0.36 → candidate rule → crux_adv-style adversary → certificate with a t4vert-style vertex reduction.
