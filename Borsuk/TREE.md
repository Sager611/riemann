# Borsuk in ℝ⁴–ℝ⁸: approach tree

[Current tests since R113](PROGRESS.md): [four-contact regions](dims/n4.md) · [reserve colours](dims/n5.md) · [two tetrahedra](dims/n6.md) · [hull overlaps](dims/n7.md) · [H3a collapses](dims/n8.md). The node tables give the R113 baseline. [Post-R113 dependencies](LEDGER.md): Open3 [joint reserves on marked limits](agents/borsukorbit/REVIEW_REQUEST.md), Open5 [branch extension](agents/borsukassemble4/Assembly.lean) and [G5 equivalence](agents/borsukassemble4/Transport.lean) proved in Lean → [joint colouring of thick and thin sites](agents/borsukg5/REVIEW_REQUEST_MACRO.md) still open, [unrestricted exterior transfer refuted](agents/borsukborrow/REVIEW_REQUEST.md) (Q10; [direct six-part covers](agents/borsukdirect/REVIEW_REQUEST.md) for two classes), Q8 [one passing table resolution](agents/borsukjoint6/REVIEW_REQUEST.md), Q12 [joint high-frontier colouring](agents/borsukrainbow/REVIEW_REQUEST.md), D7 [all disjoint clique ports excluded](agents/borsukports/REVIEW_REQUEST.md) for the complete odd join; test relaxed ports and incomplete joins.

Roots B_n (n = 4–8, equal objectives): every bounded X ⊂ ℝⁿ with diam X > 0 splits into n + 1 parts of diameter < diam X. n = 4 nodes below; n = 5–8 nodes in their section and LEDGER. Known: 5 ≤ b(4) ≤ 6 (arXiv:2611.17375, 2611.16775; R001).
Status: open | active | dead (only with a proof: NOGO.md "Proven"; unproven verdicts stay open, Adrian 29 Nov). Rank = chance × payoff (1–5 each).

## Disproof: finite X whose diameter graph G(X) is not 5-colourable (≥ 11 points: R001 L4)
| id | node | status | rank | rounds |
|---|---|---|---|---|
| D1 | subsets of uniform 4-polytope vertex sets and root systems (A4, B4, F4, H4 families; F4/B4/C4 roots) | no counterexample among single orbits (diametral angle ≤ 90° proved; other thresholds float tolerance 10⁻⁷, the 120° cases certified, R048) or two-orbit unions (8,726 thresholds, float tolerance, R058); see NOGO classes | 1×5 | R005, R041, R043, R047, R048, R050, R053, R055 |
| D13 | all finite spherical sets in ℝ⁴: proven outside the window (90°, 131.81°) (Proposition S); inside, closed 5-colourings of S³ avoiding one angle window or new arguments | open window (117.25°, 131.81°) (literature input F_v = 16; without it (115.61°, 131.81°)): strongly self-dual sets, minimum degree ≥ 6, ≥ 16 points; parked (agent sph DONE, R073) | 2×4 | R048, R051, R062, R066, R070, R071, R072, R073 |
| D14 | strongly self-dual (ssd) point sets on S^{n−1} (Lovász: χ ≥ n + 1; χ ≥ n + 2 = counterexample): generator ssd_flow.py (r_in = c ⟺ antipodal deep-hole covering) | open: 172 (n = 4) and 87 (n = 5) numerical ssd sets, χ ≤ n + 1 | 2×3 | R054 |
| D15 | icosian quasicrystal pools {x ∈ I : |x| ≤ R, |x*| ≤ R*} (H4-invariant, exact over ℤ[φ]), all distance thresholds, H4-reduced lenses by branch and bound | no counterexample in 7 windows (241–2,161 points; exact by Lemma F, R068; branch-and-bound logs, NOGO computational exclusion); 2,881-point window partial; stopped (review 1218) | 1×5 | R059–R066, R068 |
| D16 | octagonal quasicrystal pools {a + b√2 : |x| ≤ R, |x*| ≤ R*} in ℝ⁴ (B4-invariant, exact over ℤ[√2]), B4-reduced lenses | no counterexample in 7 windows (417–2,601 points; exact by Lemma F, R068; NOGO computational exclusion); stopped | 1×5 | R065, R066, R068 |
| D2 | lattice subsets (ℤ⁴, D4, A4, A4*) in bounded regions, every squared-distance threshold | active: ℤ⁴, D4 s ≤ 70, A4 s ≤ 60 dead (R049, R058, R063, R064, R066); ℤ⁵ s ≤ 17, D5 s ≤ 16 (R059, R060, R064), ℤ⁶ s ≤ 11 (R053, R062, R063, R066), D6 s ≤ 10 (R060, R061), ℤ⁷ s ≤ 7 (R066) | 1×5 | R005, R049, R066 |
| D3 | two-distance sets (≤ 10 points) | dead | – | R001, R002 |
| D4a | spherical sets, circumradius > D/√2 | dead | – | R001 |
| D4b | spherical sets, circumradius ≤ D/√2 | = D/√2 dead (proven, Lemma N′); < D/√2 open | 2×5 | R006, R041, R046 |
| D5 | algebraic embeddings (strongly regular graphs, Frankl–Wilson counting) at d = 4 | parked (trigger in NOGO) | 2×5 | R006 |
| D6 | external-type continua at d = 4 (orbits, Grassmannian/flag sections, unions) | parked (trigger in NOGO) | 2×5 | R001 |
| D7 | small counterexamples (11–16 points; includes three-distance sets) | open (M(K₅) proven); graph-first screening: Schrijver graphs SG(m, k) realise exactly in dimension χ − 1 (tight), not below (numerical, R069); Paley/circulant counting excluded at the tightest dimensions for n = 5–8 (Theorem Q, R080) | 2×5 | R001, R006, R069, R080 |
| D8 | complete joins A ∨ B (Lenz-type) | dead | – | R001 |
| D9 | optimisation of β₅/diam over finite sets (Gale-type multistart search) | parked (reopen on a new search principle; multistart searches gave no candidate) | 2×5 | R004, R006 |
| D10 | D1/D2 remainders with a stronger 2-level solver | done: branch and bound bnb_colour.py (min-degree reduction + colouring bound) closes what CEGAR could not | – | R058 |
| D11 | colour-forcing rigidity gadgets (K5/K4 sharing patterns; non-topological, non-counting obstructions) | dead for K_{n+1} gadgets in ℝⁿ, n ≤ 8 (Theorem B, agent a research track, R070); K_{n+1}-free gadgets open; R083 (agent gadget): certified K_{d+1}-free gadgets Γ_d (d = 5–8) force non-monochromatic triples; pair gadgets blocked (Theorem G, TSC); compositions dead or reduce to small-cap spherical Borsuk failures — parked | 1×5 | R070, R083 |
| D12 | 2-level search inside the tightest outer bodies: diameter-≤1 subsets with large β₅ (fuzzy graphs, CEGAR over compatible sets) | open | 1×5 | R022 |

## Proof
| id | node | status | rank | rounds |
|---|---|---|---|---|
| P5 | push the b(4) ≤ 6 proofs to 5 parts (5 simplex cones for r < 3/10; Tolmachev's outer bodies H(u) above) | parked (trigger in NOGO) | 3×5 | R002, R003, R006 |
| P1 | universal cover of diameter-1 sets in ℝ⁴ cut into 5 parts of diameter < 1 | parked (trigger in NOGO) | 2×5 | R006 |
| P2 | constant-width bodies: extend the smooth / centrally symmetric / revolution / belt cases | reduction proved (Theorem SR, any n; FS for finite singular sets; agent crux, R078); infinite singular closures are no separate obligation: each row reduces to its uniform margin (Theorems NM/NFR, a research track, R082; Lean bridge R081) | 2×5 | R004, R006, R078 |
| P3 | reduction to finitely many configurations + exact computation (= P5's method) | parked (trigger in NOGO) | 3×5 | R006 |
| P4 | topological (Lyusternik–Schnirelmann, genus, equivariant maps) | parked (trigger in NOGO) | 2×5 | R001, R004, R006 |
| P6 | case analysis by contact type (3, 4, 5 contacts) with explicit 5-partitions of the all-contact outer bodies Ω = B(0,√ρ) ∩ ⋂ B(pᵢ,1) | active: Lean gives Borsuk(4) ⟺ Open3 ∧ Open4(0.365) ∧ Open5(3/8) unconditionally (R092; R087, R079). Each row ⟺ a uniform finite margin. [Open5](rounds/R113.md#dimension-4): reversal handles one nonregular family; test a compatible interior unit chord in a reversed cell. | 1×5 | R007, R020–R022, R075–R079 |
| P7 | analytic large-r argument: contact-aligned cones/power cells + moment bound M ⪯ (1/2 − r)I (Chalmers/ABPR Lemma 6) | proved for r ≥ 0.38305 (computer-assisted, certified, reviewed; vertex-property method); sharp threshold r* = 0.3830014 (exact falsifier, Lean barrier below 0.3807); independently audited, two implementations (R074); **Lean: P7Cell proved down to 0.38305 (native_decide certificate run), borsuk4_iff_mid (R076)** | 3×5 | R068, R069, R071, R072, R074 |
| P8 | fast C certifier + adaptive branch-and-bound that adds contacts only where the 3-contact form is near-critical | active | 2×5 | R015–R022 |
| P9 | rotation-avoidance near ρ = 3/10: rotate the 5 simplex cones away from the near-contact diametral pairs (thin-shell lemma) | open | 1×4 | R008, R009 |
| P10 | Hadwiger partition with canonical normals + repair of bad (singular–singular) diametral pairs | open | 2×5 | R010 |
| P11 | X-dependent partitions: case splits on whether X meets critical cells of the outer body (adds balls B(c, 1+δ) or removes cells), leaf partitions certified (cert2) | active | 2×5 | R023 |
| P12 | fan conjecture: an X-dependent simplex fan (rotation Q, apex c) splits every diameter-1 set; prove via the diametral-chord family of the completion (blocking measure, adversarial game) | active | 2×5 | R023–R025 |
| P13 | illumination of constant-width bodies by 5 directions (⇒ 5 smaller homothets) | open | 1×5 | R029 |
| P14 | multi-fan certificates: m fans per outer-body box whose critical zones cannot be blocked jointly by a diameter-1 set (CSP over region pairs) | active | 3×5 | R030–R032 |
| P14' | support-value slab trees: convex case splits h_X(v) < t / ≥ t, one cert2-verified fan per leaf | open | 2×5 | R033–R034 |
| P15 | contact-simplex normal form: H(u) ∩ B(P₄,1) [∩ B(P₅,1)] from the full ABPR descent; adaptive boxes over (u, P₄, P₅) | active | 4×5 | R034–R035 |
| P16 | constant-width support-interval trees (h_X(v) intervals, diametral witnesses) | active | 3×5 | R035 |
| P17* | PLE on the a research track row: patch neighbourhoods independent for r < T²/3 (Lemma TF, proved); PLE ⟸ V2 on conflicted points (exterior-free, proved); L3 transfer dead (exact barrier B1); angle/cell-only proofs dead (DRAT). Open core: short conflicted cross pairs | parked (agents/ple3) | 2×5 | R101 |

## n = 5–8 (equal objectives; status pages Borsuk/dims/, LEDGER sections)
| id | node | status | rank | rounds |
|---|---|---|---|---|
| Q1 | n = 8 disproof: ℂP² projector continuum in trace-one Herm₃ ≅ ℝ⁸ has no admissible map ℂP² → Δ⁸ (complex the cited source argument) | dead (proven: certified 9-partition) | – | R044, R045 |
| Q2 | n = 8 finite disproof: finite subset of ℂP² with orthogonality graph χ ≥ 10 (Lean-checkable by SAT) | dead (proven by Q3: χ(O(ℂ³)) ≤ 9) | – | R045 |
| Q3 | n = 8 existence test for Q1: explicit 9-part partition of ℂP² with positive margin (kills Q1 for this set only) | done: certified (certs/cp2_9part) | – | R045 |
| Q5 | n = 8: continua beyond projector sets (projector sets of Jordan algebras closed for n ≤ 8, R050); supersets/deformations of ℂP², ℝP³ ⊂ ℝ⁹ projected to ℝ⁸ (numerically easy, R046) | dead by proof for supersets/unions of ℂP² (Lemma R), spectral sets incl. U(3)-invariant convex bodies (Lemma S), continuous images of ℝP³ (T2), tiny perturbations of ℂP², hyperplane sections of ℝP³ (several types); parked (agent a research track, R070) | 1×5 | R045, R046, R050, R067, R070 |
| Q6 | n = 5–8: 90° class — finite non-obtuse sets with orthogonality χ ≥ n + 2 (exact, SAT/Lean-checkable); c(4) = 4 proven (Lemma N′) | parked (NOGO: reopen on a structural lemma or a dense-orthogonality generator) | 2×5 | R046 |
| Q7 | all n: index ceiling — index-type topological (box-complex/Lovász/the cited source-index) lower bounds (not all topological arguments) of a compact set in ℝ^d are ≤ d + 1 (Lemma T); vector-chromatic and spectral bounds ≤ d + 1 (Lemma V); α ≤ 2 sub-configurations are (d+1)-colourable | proved: index bounds ≤ d + 1 (Lemma T); ϑ(Ḡ) and all signed Hoffman bounds ≤ 1/(1 − 2r) ≤ d + 1 (Lemma V+); α ≤ 2 ⇒ χ ≤ d + 1 (A_α). The equality-case (GSS) route has no analogue in ℝ⁵–ℝ⁸ (Barrier Q7-E, agent eqtop, R082). Beyond them a disproof needs non-index input (an equality obstruction at index d as in ℝ⁹, counting, gadgets, or a direct finite certificate); a list of what is excluded, not a classification (audit) | 1×5 | R070 |
| Q4 | n = 5–8: Weyl-orbit subsets (A_n, B_n, D_n, E6, E7, E8) and unions of two B_n/D_n orbits (un_bnb.py, 712 combinations) by lenses and branch and bound | parked (computational exclusion for n = 5–7; E8 second shell budget-exhausted): single orbits NONE except the E8 second shell at 120°, 104.48°, 90° (R055, R061); unions dead for n = 5, 6, 7 (all 178 combinations each, R067, R068), n = 8 stopped (review) | 1×5 | R055, R061, R066, R067 |

| Q8 | n = 5–8 proof frame: rows by contact number on r ∈ [r₀(n), n/(2(n+1))]. Low regime proved (Theorem LR, R100); near Jung splits (R8). In Lean: borsukN_iff_rowsB for n = 5–8 with Theorem B (reviews R1–R5, R5 FAITHFUL; one native_decide run per n). Rows open | reduction complete; rows open. [n = 6, row 4](rounds/R113.md#dimension-6): at r = 3/8, guard 5/32, the return criterion characterizes compact selectors in a fixed frame. Can one input defeat every frame? | 4×4 | R098, R100, R102 |
| Q9 | n = 8 near Jung and K₈: the regular 8-simplex is exactly critical (Theorem A(8)). Near-Jung sets split qualitatively in every n ≤ 8 (compactness + Theorem B; jung8 R8, review pending), so the neighbourhood is not a disproof region. Open: the K₈-straddling case (Corollary D, k8hard.py): rigidity on both sides of the clique hyperplane, then exact colouring | active: cross-layer chains with locked additions (R110). [Two paths](rounds/R113.md#dimension-8): all three test unions admit joint repairs. Test competing demands at the same layer, allowing neutral loans. | 3×5 | R070, R098, R099 |

| Q10 | n = 5 three-contact endpoint r = 1/3 (unit equilateral contacts): a 6-colouring rule with a uniform margin T < 1 via the equilateral contact plane, then stability for r < 1/3; falsify with adversarial exact sets | open: invariant inputs solved (R106); frame selection for the fixed shifted fan fails. Joint lists (R108–R110), [two exterior edges](rounds/R113.md#dimension-5): under the short-component hypotheses one endpoint on either edge with contact-plane projection norm ≤.17 suffices. Remove that condition, keeping one generic chamber per finite input for every permitted tie. | 3×4 | R099, [R104](rounds/R104.md), [R105](rounds/R105.md) |
| Q11 | n = 6 disproof: an 8-critical graph (K₇-free, α ≥ 3, beyond the index, spectral and ϑ ceilings) with a rank-≤ 6 Euclidean realisation (unit edges, all distances ≤ 1); exact coordinates + DRAT | active (edm6) | 2×5 | R099 |
| Q12 | n = 7 degenerations: SNAP(7) proved (degenerate parts of rows 4–8 reduce to row m − 1, δ₀(𝒯) explicit; row 3 has none); certified floors at the row tops; SNAP⁺ (best homothety) certified at the row tops (0.925–0.951); the conditional row-4 reduction needs (A) + a row-3 margin < 0.92 | open: the row-3 cap requires (M) at c = 433/625. No converse is proved. [Three-class relaxation](rounds/R113.md#dimension-7): two signed triples reject that table at the target, not all assignments. Full (M), geometric extension and compact transfer remain open. | 3×4 | R099, R103 |

## Rounds
| round | node | verdict |
|---|---|---|
| R001 | root: literature | b(4) ∈ {5, 6}; P5 opened; D4a, D6, D8 dead; D3 dead pending g(4) = 10 |
| R002 | P5: audit of the three proofs | no stated obstruction to 5; same contact-triangle reduction; g(4) = 10 ⇒ D3 dead |
| R003 | P5: obstructions in H(u) | no clique, topological or volume obstruction; 40k-point far graph of the hardest-looking H(u) 5-colourable |
| R004 | root: new routes + regular-simplex case | no new route; sets containing a regular unit simplex split into 5 (0.874) |
| R005 | D1, D2: exhaustive colouring checks | no counterexample where complete (regular polytopes, root systems, A4/B4/F4 families, 8 H4 orbits, lattices to s ≤ 12–32); rest stalls |
| R006 | P5 barrier; P1–P4, D4b, D5, D7, D9 | β₅(H(1,0,0,0)) ≥ 0.9849 certified; all dead |
| R007 | P6: all-contact margins; no-unit-pair relaxation; Petersen critical pairs | room 3–6% near ρ = 0.3 for all contact types |
| R008 | P6: density bounds on S³; thin-shell lemma | no density obstruction; cone failures need near-contact diametral pairs |
| R009 | P9: normal cones, rotation avoidance | at most a small analytic extension 3/10 + ε₀; middle range needs adapted partitions |
| R010 | P10: Hadwiger colouring with canonical normals | monochromatic edges only among bad edges (θ_x + θ_y ≥ 48.2°); necessary condition for counterexamples |
| R011 | P6/P8: relaxed partitions on samples | Jung corner passes the band test; u = (0.6,1,0,0) fails it (tabu) |
| R012 | P8: exact SAT for the band graph | SAT but cluster-inconsistent (components 1.02–1.06); needs a consistent encoding |
| R013 | P8: cluster-consistent relaxed SAT | Jung-corner certificate stays UNSAT with 37 far region pairs |
| R014 | P8: a fourth contact | room stays 3–6% (8k samples); certified computation needs adaptive boxes + ms-cost C certifier |
| R015 | P8: certifier prototype | exact pivoting enclosure works; too loose (1.0199 vs 0.9667) and slow (279 s) |
| R016 | P8: certifier v2 (support functions + duality) | rigorous in principle; Python 28 ms/box too slow; port to C |
| R017 | P8: certifier v2 in C | ball 0.29 ∩ simplex cone certified < 0.985 in 48k boxes (0.4 ms/box) |
| R018 | P8: Jung-corner piece | Ω₅ aligned cone certified < 0.88 |
| R019 | P8: end-to-end cones + certifier | 2 of 5 cells certified; sampled diameters underestimate by ≈ 1% |
| R020 | P8: extreme contact configurations | type 3 at ρ = 1/3 is the crux (β₅ sample (0.97, 0.99]); regular tetrahedron ≤ 0.95; cones fail for type 3 |
| R021 | P8: SAT-certified brackets | tabu NOT ≠ UNSAT (corrected); extreme type 3 ≥ 0.97, type 4 at 0.36 ∈ [0.95, 0.97] |
| R022 | P8: relaxation, explicit partitions, Jung stability | relaxation useless at type-3 extreme; LP-fitted cell partitions 1.03–1.10; type-5 near-regular only for ρ ≥ 0.395 |
| R023 | P12: fans on diameter-1 sets | optimised simplex fans give 0.88 (4D) on sets whose outer bodies need ≥ 0.97; fan conjecture; blocking measure ≤ 0.31% per chord at ρ ≤ 1/3 |
| R024 | P12: random rotations | 90–100% of random fan rotations work on all test sets (incl. the 4D rotated Reuleaux triangle); spherical analogue has huge room |
| R025 | P12: adversaries | set-cover adversaries block ≤ 36/300 rotations before running out of unit pairs; pairwise compatibility relaxation useless |
| R026 | P5/P8: H(u) brackets | β₅(H(0.8,0,0,0)) ≥ 0.99 (sample); middle of Tolmachev's family tighter than u* |
| R027 | P8: large-ρ end | contact-aligned cones ≤ 0.89 for near-regular contacts at ρ ≥ 0.385; split vertices need optimised fans (0.97–0.98 near type 4) |
| R028 | merging lemma (6 → 5 pieces) | K₆ of pieces is realised by 23–27-point diameter-1 sets; dead as a shortcut |
| R029 | P13: illumination | test bodies illuminated by a rotated simplex; but constant-width illumination is open even in ℝ³ (bound 6) |
| R030 | P14: multi-fan lemma | 12 fans jointly unblockable on the extreme type-3 body (sampled CSP UNSAT) |
| R031 | P14: robustness | UNSAT with fuzz ±0.01 (Ω₃, H(0.8,0,0,0)); SAT at ±0.02 with 24 fans; dense greedy adversary blocks ≤ 12/16 |
| R032 | P14: fan CEGAR; rigorous cost | 9 CEGAR fans suffice at ±0.01 for H(0.8,0,0,0); brute zone discretisation needs ≥ 10⁸ cell pairs — needs structural zones |
| R033 | P14': slab trees | convex support-value case splits; sampled tree at H(0.8,0,0,0): 121 leaves after 250 nodes; single fans fail above ρ ≈ 0.31 |
| R034 | P15: contact-simplex witnesses | extra contact points P₄, P₅ ∈ X bring every tested body below 1 (regular Δ₀: β₅ ≈ 0.89; random: 0.94–0.96; d₀ = 3 thinnest) |
| R035 | crux; constant-width trees | crux ρ ≈ 1/3: no fixed partition (Ω₃ ≈ 1.0), single crux sets easy (< 0.9); support-interval trees ≥ 900 leaves per body, unfinished |
| R036 | spherical partitions; random rotations; H4 subsets | no S³ 5-partition below 131.81° found; random apex-0 fans fail on 9–25% of rotations for crux sets; lean CEGAR on 247 open H4 thresholds started |
| R037 | tree sizes; boundary colouring | ≥ 2,000 sampled leaves per exact body; Lemma B (boundary colouring), singular-point reformulation; crux structure lemmas |
| R038 | census with contact witnesses | rigorous cert3; with exact P₄, P₅ the sampled trees close with 1–15 leaves; the cost sits in the crux family (d₀ = 2, small h) |
| R039 | configuration-set trees | ≈ 280 sampled leaves per u for the whole contact-configuration space; cost model 10⁵–10⁷ leaves; rigorous Ω₃ tree started |
| R040 | accurate fan evaluation (cert4) | sampled fan values 3–4 % optimistic; root best fan = central simplex √(10ρ/3); sampled trees meaningless; rigorous trees do not converge |
| R041 | sets on spheres, 90° | Lemma N: non-obtuse orthogonality graphs in ℝ⁴ are 5-colourable; H4:01 hemisphere orthogonality graph χ ≥ 6 (DRAT); 90° and Kupavskii D1 thresholds dead |
| R042 | witness count at the crux | fans need ≈ 10 exact pins (|Y| = 17: 0.98 certified); pins at r = 0.04 cost 0.02; pin trees ≳ 600^10 leaves |
| R043 | 6-chromatic orthogonality core | 63 vectors of H4:01, χ ≥ 6 (DRAT, exact Z[φ]); rigid (rank 4n−10), no deformation to a Borsuk set; D1: 65/247 dead |
| R044 | goal n ∈ {4..8}; ℂP² projectors for n = 8 | equality support complexes exist (Kühnel ℂP²₉); Hesse SIC partition critical; net margins ℂP² 0.154 → 0.119 (ℝP³ 0.079 → 0.041) |
| R045 | ℂP² 9-partition; rule: no dead end without proof | H-equivariant SAT + interval cell radii + exact pair check: ℂP² ⊂ ℝ⁸ splits into 9 parts of diameter < √2 (Q1, Q2 dead by proof; χ(O(ℂ³)) ≤ 9); unproven dead ends reopened |
| R046 | non-obtuse sets, 90° class | Lemma N′: c(4) = 4 (ℝ⁴ ⊕ ℝ⁴ joins dead); Lemma K; CEGAR over root systems: D5, E6 negative; projected ℝP³ numerically easy |
| R047 | lift lemma; orbit sweeps ℝ⁵–ℝ⁸; 120° lenses | spherical sets = non-obtuse lifts (c(5) = 5 would settle spherical ℝ⁴); H4:012 at 120° dead (54 lenses); B5/D5/B6/D6/E6/E7 pools negative; four 120° thresholds in long SAT |
| R048 | D1 single orbits finished | last four 120° H4 thresholds 5-coloured on the whole orbit (tabu; nearest-600-cell-vertex quotient for H4:0123); certs/d1_120 |
| R049 | lattice thresholds | whole-pool 5-colourings (ℤ⁴, D4 to s = 40) and lens CEGAR (A4 s = 6, 14, 16, 24); the old A4 s = 14 stall closes in seconds |
| R050 | projector route; unions; lattices | Jordan-algebra projector sets tight in dimension ≤ 8 (proof); 8,726 orbit unions: 45 need 2-level search, 13 done NONE; A4 lattice dead for s ≤ 32 |
| R051 | spherical window | Proposition S: spherical sets in ℝ⁴ fine for diametral angle ∉ (90°, 131.81°); 120° triangle configurations colourable; CEGAR capped at 4,000 iterations (MAXIT = open) |
| R052 | CEGAR min-degree; lattices | sound min-degree constraint (seqcounter or lazy cuts); A4 s ≤ 32 and ℤ⁵ s ≤ 11 dead; A4 s = 34 open at the memory cap |
| R053 | lattices ℝ⁵, ℝ⁶; unions | ℤ⁵ s ≤ 13, D5 s ≤ 12, ℤ⁶ s ≤ 7 dead; 32 of 45 hard unions NONE, 5 open at the cap |
| R054 | ssd sets; c(5) on ℤ⁵; lift + Lemma K | D14 opened: 259 numerical ssd sets in ℝ⁴, ℝ⁵, none with χ ≥ n + 2; c(5) = 5 on {0, ±1}⁵; spherical sets with a diametral K_n split into n + 1 parts |
| R055 | unions by lenses; Weyl orbits n = 5–8 | H4 stabiliser-reduced lenses: 11 of 13 remaining unions NONE; Weyl-orbit thresholds n = 5, 6, 7 all NONE (94, 40, 16), n = 8: 22 of 27, rest beyond the memory cap |
| R056 | c(5) with a triangle | Lemmas T1, T2: a minimal non-5-colourable non-obtuse set in ℝ⁵ with a triangle has every neighbourhood direction set spread (gaps ≤ 90°) and ≥ 12 cross edges; triangle pools in ℤ⁵ and B5/D5/A5 orbits NONE |
| R057 | hexagonal triangle pools; K = 9 limits | c(5) triangle pools with A2 residual (up to 1,505 vectors) NONE; n = 8 orbit lenses and E8 s = 16 MAXIT (CEGAR with 9 colours does not converge); recursive lattice lenses started |
| R058 | branch and bound solver | bnb_colour.py: H4 unions all NONE (D1 unions closed), A4 lattice s ≤ 40 NONE |
| R059 | ℤ⁵ by B&B; icosian pools | ℤ⁵ s ≤ 16 NONE; D15 opened: icosian quasicrystal window with 241 points closed (all 13 thresholds), 961-point window running |
| R060 | B&B on D5, D6, n = 8 lens, icosian windows | D5 s ≤ 16, D6 s = 8 NONE; first b8(1³0⁵) lens NONE with K = 9; icosian 961-point window closed |
| R061 | n = 8 hard orbits by B&B | b8(1³0⁵), a8(1²(−1)²0⁵) at −1, E8 roots at 90° and 120°, E8 second shell at 138.6°, E8 lattice s = 8: NONE; D6 s ≤ 10 NONE |
| R062 | icosian windows closed; angle graphs | D15: 4 distinct windows (241–1,561 points) NONE; H4:3 angle graph at 120° 5-colourable (no barrier for D13); ℤ⁶ s ≤ 9 |
| R063 | lattices to s = 50; icosian window 5 | ℤ⁴, D4 s ≤ 50 and A4 s ≤ 44 NONE; ℤ⁶ s ≤ 10 NONE; icosian window (2.8, 1.0) NONE |
| R064 | A4 to 50; icosian window 6; K = 9 limits | A4 s ≤ 50 NONE; icosian (2.5, 1.3) NONE; E8 lattice s = 16 lens TIME after 10 h |
| R065 | octagonal pools; K = 9 status | D16 opened: three octagonal windows NONE; E8 lattice s = 16 lens 2 NONE (10 h), lens 1 and the E8 second shell 120° lens TIME |
| R066 | remote compute; unions in ℝ⁵–ℝ⁸; windows; lattices | octagonal (3.5, 2.0), (3.0, 2.5), (4.0, 2.0), (3.5, 2.5) and icosian (2.3, 1.5) NONE; ℤ⁴, D4 s ≤ 70, A4 s ≤ 60, ℤ⁷ s ≤ 7 NONE; unions of two orbits in ℝ⁵–ℝ⁸: none so far; D_n-orbit bug in un_bnb fixed |
| R067 | Lemma R; unions ℝ⁵, ℝ⁶; orbital branching | supersets of ℂP² dead (proof); two-orbit unions in ℝ⁵, ℝ⁶ dead (5,672 thresholds); branch and bound with orbital branching (8–80× fewer nodes) |
| R068 | review adopted; P7 contact cones; Lemma F | contact cones give 5 parts for r ≥ 0.383 numerically (sharp); float families D15/D16 exact; n = 7 unions complete; E8 s = 16 NONE; {0, ±1}⁶ non-obtuse χ ≤ 7 |
| R069 | P7 power cells; Lean pipeline; graph-first | power cells reach r = 0.38, contact rules fail at r ≤ 3/8; Lean pipeline end to end with Mathlib Euclidean statement; Schrijver graphs are Borsuk-tight diameter subgraphs |
| R070 | parallel agents, first wave | sets containing a regular simplex split for n ≤ 8 (ℝ⁸ exactly critical); spherical window narrowed to [110.15°, 131.81°); index ceiling d + 1 for every compact set; n = 8 continua closed; graph barriers (α ≤ 2, vector χ) |
| R071 | n = 4 large circumradius; Lean REG; spherical window | P7 certified for r ≥ 0.3914 (also 0.386); Lemma REG Lean-checked; spherical window [114.09°, 131.81°), strongly self-dual only; audit: Lemma V+ |
| R072 | n = 4 Lean route; P7 sharp | Lean: Borsuk(4) ⟺ Mid4 ∧ Mid5 given P7Cell; low regime and regular simplex Lean-checked; P7 certified to r ≥ 0.38305 (threshold 0.3830014); open n = 4 band [0.3, 0.38305); spherical window (115.61°, 131.81°) |
| R073 | spherical window; Theorem E; P7 audit | spherical sets split up to 117.25°; virtual-edge colouring (non-spherical edge-plane lemma) makes counterexamples tight; P7 audit: no mathematical gap, minor code fix; Lean-ready P7 certificates |
| R074 | P7 audit; Mid4 lemmas; Lean split | P7: no gap, two independent certifiers; crux3: diametral-pair Lipschitz lemma and apex criterion; Lean P7Cell split between lean4 (checker) and lean5 (reduction) |
| R075 | T4; power cells; Lean P7 half | four contacts: r ≥ 0.369 certified (T4); five contacts: r ≥ 0.3795 (power cells); Lean reduction of P7 done (lean5); open: m = 3 on [0.3, 1/3], m = 4 on [0.3, 0.369), m = 5 on [0.3, 0.3795) |
| R076 | Lean P7Cell to 0.38305; graph screens | Lean: P7Cell(0.38305) and Borsuk4 ⟺ Mid4 ∧ Mid5 (one native_decide axiom); G13 and H₀ excluded exactly, Γ19 candidate; Paley(17) in ℝ⁴ is a counterexample candidate under test |
| R077 | T4 in Lean; Paley(17) | T4 Lean-checked; route by contact type in Lean; Paley(17) not a diameter graph in ℝ⁴ (Positivstellensatz); crux: Theorem R (TRI2 suffices at r = 1/3; TRI2 itself fails on some sets, R079); light-contact reductions for five contacts |
| R078 | SR/FS; power cells in Lean; counting route ℝ⁴; deep rest | constant-width bodies split iff their singular closures do (any n); Lean: Borsuk(4) ⟺ Mid4 ∧ Mid5(0.3795); K4F: counting counterexamples in ℝ⁴ contain a unit tetrahedron; Γ19 not in ℝ⁵; five contacts reduced to the deep rest |
| R079 | Lean final route; Lemma X false; compactness; deep rest | Lean: Borsuk(4) ⟺ Open3 ∧ Open4(0.369) ∧ Open5(0.3795) with no hypotheses; TRI2 rule refuted exactly (435 points); open rows need uniform margins; fixed power weights refuted on the deep rest |
| R080 | Paley mechanism; crux margin; C15*; SNAP | Paley/circulant counting excluded for n = 5–8 (SOS); any Open3 rule needs margin ≥ 0.9028; fat-contact and quarter barriers; fixed normal families dominated; light-contact Open5 reduces to Open3/Open4 margins (SNAP) |
| R081 | Lean finite-margin bridge; four-contact crux; singular structure | Lean (standard axioms): each open row follows from its finite statement with a uniform margin; fixed rules at the four-contact crux have margin < 5.001 % (DRAT); SQ/SQ′ false; singular-set structure lemmas (normal4) |
| R082 | equality-case barrier; singular closures; SNAP; deep rest | equality-case route barred in ℝ⁵–ℝ⁸ (Q7-E); infinite singular closures no separate obligation (NM/NFR); SNAP's complete reduction dead (certified T*); deep rest: Lemma Δ, cover and 70/75 trees certified |
| R083 | gadgets; union bound | n = 5–8 gadgets reduce to small-cap spherical problems (parked); n = 4: union bound for central simplex fans is the unifying route (numerical room on all rows; Theorem E at r = 0.3); Lean M5 assembly with named band inputs |
| R084 | upper five-contact band closed | every five-contact set with 3/8 ≤ r < 0.3795 splits (certified power diagrams + M5; two exact checkers); ub: explicit δ ≈ 0.002 above 0.3 (claimed) |
| R085 | union bound floor | every compact set with r ≤ 0.301 splits by one central simplex fan (explicit margin; all contact types); local union bounds barred at 1/3; capacity inequality open (agent cap) |
| R086 | five-contact bulk; UB split | five contacts: margin ceiling 9.723 % near 1/3 (DRAT), residual R₅ in (0.301, 3/8); UB route split: cap (≤ 1/3), ub38 (1/3–3/8); n = 8 candidate C7[K4] numerically not in ℝ⁸ |
| R087 | Lean upper five-contact band | Lean: Band5 (3/8 ≤ r < 0.3795) and Borsuk(4) ⟺ a research track ∧ Open4(0.369) ∧ a research track(3/8), no hypotheses (103 native_decide certificate runs); kernel-checking agent kern |
| R088 | n = 8 blow-ups; spherical crux capacity; Open4 ceilings | C7[K4] not a diameter graph in ℝ⁸ (Theorem C, Lemma K); tube capacity at the spherical crux proved but insufficient alone; Open4 margins ≤ 12 % at both ends |
| R089 | NC(β) dead at the crux; kernel pilot | contact-anchored normal-cone covers fail on C15* for every β (Lemma CAP60); kernel-only Lean checking feasible for 12 of 103 evaluations (measured), paused |
| R090 | n = 8 nominee; Open4 ≥ 0.365; KKM | screened 10-critical nominee H not realisable on spheres (Theorem P13), off-sphere numerically impossible; Open4 config-dependent power diagrams certified for r ≥ 0.365 (pending exact re-check, review); Theorem KKM (≤ 10-point witnesses) |
| R091 | no witness bound for set-dependent fans; FS_al refuted | Theorem NW: blocking by set-dependent fans has no finite witness; aligned-frame selection refuted on the five-contact residual (exact blockers) |
| R092 | Lean Open4(0.365); aligned fan refuted | Lean: T4Rule(0.365) by contact-frame power diagrams, Borsuk(4) ⟺ Open3 ∧ Open4(0.365) ∧ Open5(3/8); aligned fan + per-K apex refuted on [0.345, 0.3705] |
| R093 | list-extension rules; PCF open; H3a parked | three contacts: patch list extension PLE(1/4, 0.999) with certified pieces; five contacts: separator + list extension SEP-1c colours all exact blockers (numerical); four contacts: PCF reduction proved, PCF open; n = 8 nominee H3a parked |
| R094 | union-bound barrier sharpened; thin layer; δ² law | M1's method cannot pass r ≈ 0.317 (certified Hopf-cap family, E₁ ≥ 1.059 at 1/3); Lemma TL proved; conjecture Q2: E₁ ≲ 365 δ² (would cover r < 0.352) |
| R095 | separator rule for four contacts; review 1613 | SEP4c numerically valid but not simplifying (parked); PLE4 refuted (certified); Open4 → chords4 (joint chord compatibility) |
| R096 | joint chord compatibility | Theorem L: every compact diameter-1 set with r ≤ 0.3042 splits (contact-free, δ² law); balanced capture fails beyond ≈ 0.3101 (Proposition VF) |
| R097 | end of agent window | PLE candidate (three contacts, proof missing on the row); union bound: VF chords harmless, coupled balanced estimate missing; reducible configurations cannot give a research track (Theorem NR); remote archived, instance terminated |
| R106 | wave 1: 16 parallel workers, all reviewed | n = 4 floor 0.3043 for all rows (contact-free); a research track ⇐ endpoint + residual boxes; PLE core → uniform shallow split; n = 5/6/8 endpoints solved on invariant inputs; n = 7 row 4 ⇐ row-3 cap < 23/25; ~20 exact rule-family barriers |
| R107 | wave 2 + method change | a research track PLE core → amalgamation across owner cells (single-owner 3-colouring proved); Q10 → one frame with three good bottom cells (top cells proved); ~15 rule-family barriers; one worker = one implication |
| R108 | waves 3–5 + supervised dispatch | Lean a research track transfer; a research track → one selector step (third-fan criterion); Q10 fixed-fan frame selection false → top cells + bottom actual lists ⇐ trimmed-kernel lemma; n = 6 margin ⇔ closed branch cover, small-ball case proved; (M) relaxations feasible, full undecided (parked); Q9 singleton swaps repair, batch open; ~20 named-family barriers |
| R109 | waves 6–7 + budget hold | a research track selector proved for sparse (≤ 2), upper-band ≤ 3 and dense-fibre owners; Q10 → actual lists (45° window; frame + high colouring controlling A/B deletions); n = 6 good-frame set, mixing exclusions, eight-frame pin cover; Q9 batch criterion, one-pair repairs of all known families |
| R110 | waves 8–9, [redacted] rule | a research track selector for all three-hard inputs (whole row) and ≤ 3 per owner on [.329, 1/3]; n = 6 mixed F4 placements fix the anchors, anchor-free modules escape in one frame; Q10 → good-frame cover (generic chambers + branch kernel); Q9 locked additions keep one frozen colouring |
| R111 | wave 10 | three-contact selector (ℝ⁴, m = 3): ≤ 3 per owner on the whole row; any multiplicity for ≤ 2 bearings, quarter/equilateral templates and near-equilateral first owners; minimal obstruction ≥ 8 patch vertices for r ≥ 161/500; external floor 773/2500 audited (Zenodo 24829824); Q10 outer-point repairs; Q9 guarded witness repairs ≤ 4 extras; Q12 cut inventory |
| [R112](rounds/R112.md) | wave 11 | Loan-free padded-grid criterion and profile bounds (4); two-hub common chamber (5); compact unit-edge cover (6); two more private-mask classes below target (7); same-parent transfer and common-state extension (8). All five rows remain open. |
| [R113](rounds/R113.md) | contact rows | Sharp vertex–facet threshold and one joint fan on a nonregular family (4); one small endpoint on either edge (5); exact fixed-frame return criterion (6); three private classes on one table (7); two-path side test and shared full repairs (8). |
