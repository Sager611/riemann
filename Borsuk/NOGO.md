# Borsuk ℝ⁴: dead nodes

One line per dead node: id — smallest reason it cannot work — evidence (round).

- D4a — finite sets on S³_r with r > D/√2 have χ(G) ≤ 4 (Kupavskii arXiv:1306.3910 Thm 1) — R001.
- D6 — OpenAI's obstruction is topological on the full continuum X₄ = {uuᵀ : u ∈ S³} ⊂ ℝ⁹; real projector spaces have dimension k(k+1)/2 − 1 ∈ {2, 5, 9}, ℂP¹ and ℍP¹ embed as round spheres S², S⁴, and 4-flat sections of X₃ are conics, line pairs or lines of ℝP² (curves, no ℝP³ topology) — R001.
- D8 — every complete join A ∨ B in an ℝ⁴ diameter graph has χ ≤ 5 (lemma L1: A, B on orthogonal concentric spheres, R_A² + R_B² = D²) — R001.
- D3 — two-distance sets in ℝ⁴ have ≤ 10 points (g(4) = 10, Szöllősi–Östergård arXiv:1804.06040) and every 6-critical ℝ⁴ diameter graph has ≥ 11 vertices (L4: Gallai + L1–L3) — R001, R002.
- P5 — Tolmachev's 4-parameter outer bodies H(u) are near-critical for 5 parts: β₅(H(1,0,0,0)) ≥ 0.9849 (1192 exact points, kissat + DRAT; ≤ 0.995 on samples), no convex 5-cell partition below 1.007–1.07 found at hard u; regaining margin needs 4–5-contact normal forms with 6–10 parameters, far beyond the 1.2·10⁴-box 6-part computation — R003, R006.
- P3 — the same method as P5 (contact reduction, parameter boxes, exact enclosures); same barrier — R006.
- P1 — every known 4D universal cover fails: the cube needs 16 parts (16 vertices pairwise ≥ 1 apart), Jung's ball ≥ 6 (spherical isodiametric bound, R003), Langi's ≤ 14-facet polytopes have no partition; a new cover is an unparametrised search, and its adaptive refinement is P5 — R006.
- P2 — proved classes need a single-valued or symmetric diametral map; general constant-width bodies have set-valued ones (normal cones up to 37.8° at Reuleaux-simplex vertices) and no reduction to those classes exists; what remains is P5 — R004, R006.
- P4 — Z₂-index, genus and LS bounds on diametral pairs are capped at 5 by the direction map (lemma L5); topological partitions need a single-valued diametral map (smooth case) — R001, R004, R006.
- D4b — r < 0.5477D: the 5 simplex cones suffice; r ∈ [0.5477, 0.7071]D: all points are contacts, a special case of P5, and the full sphere needs 6 parts (volume) so no fixed partition works — R006.
- D5 — known algebraic constructions are two-distance sets (D3), tensor/projector squares (D6) or cube/lattice subsets (D2) — R006.
- D7 — counterexamples need ≥ 11 points (L4) and the 11-vertex Mycielskian M(K₅) is unrealizable; larger 6-critical graphs are not enumerated and each needs a real-algebraic realizability test — R006.
- D9 — multistart optimisation of β₅/diam in ℝ⁴ peaks at 0.913149 (ball 0.912871); a counterexample needs 1 — R004.
- D1 — no counterexample among subsets of the six regular 4-polytopes, all A4/B4/F4 uniform polytopes and the root systems (every threshold resolved) or of 8 of 15 H4 orbits (56 thresholds unresolved); what remains are 2-level searches (∃ compatible S, ∀ 5-colourings fail) on 300–14,400-point local sets, where our solver stalls — R005.
- D2 — ℤ⁴ (s ≤ 24), D4 (s ≤ 32), A4 (s ≤ 12), A4* (scaled ×5, s ≤ 300): no counterexample; at A4, s = 14 the 2-level search stalls (511 points, ≈ 600 conflicts per near-colouring); for large s lattice subsets are as general as arbitrary finite sets (D7) — R005.
- Outer bodies alone (soft) — certified sample bounds β₅ ≥ 0.98 for H(0.7,0,1,0), ≥ 0.97 for the extreme type-3 all-contact body, ≥ 0.9849 for H(1,0,0,0): any outer-body proof works with ≤ 1–3% margin and non-convex partitions; proofs need X-dependent information — R021–R023.
- 6-to-5 merging (soft) — with 6 convex pieces of an outer body, a 23–27-point diameter-1 set has unit pairs across all 15 piece pairs — R028.

- Sampled fan evaluation (libwt on ≤ 10⁴ ray samples) is 3–4 % optimistic (pieces' diameters sit at cone-wall corners); root best fan on H(0.3,1,1,1) is the central simplex fan (1.029 = √(10ρ/3)); rigorous support/pin trees do not converge from it (R040).
- Outer body H(0.8,0,0,0): β₅ ≥ 0.9899, DRAT-verified (Borsuk/certs/h08_0989.txt, R040).
- D1 orbit subsets with diametral angle ≤ 90° are not counterexamples: < 90° by Kupavskii (arXiv:1306.3910 Thm 2), = 90° by Lemma N (Borsuk/notes/p19_orthogonality.md) (R041).
