# Borsuk: barriers

Rule (Adrian, 29 Nov 2026): no approach is dead without a proof. Status classes (methodology review reviews/2026-12-01_2009.md):
- **proved**: a proof or an exact certificate;
- **computational exclusion**: exact arithmetic, but only a solver log, not independently certified;
- **float tolerance**: needs an exactness argument;
- **budget-exhausted**: TIME or MAXIT, evidence neither way;
- **parked**: reopen only on the stated trigger.

One line per item: id — claim — evidence (round).

## Proved (proof or exact certificate)
- Q10 (ℝ⁵, r = 1/3): T < √(809999/1000000) barred for all six-colouring rules; T < √(84639/100000) barred for fixed partitions of the F2 slab. Neither bars set-dependent margins near 1 — [R104](rounds/R104.md).
- Q10: on an invariant two-orbit hull, every transverse rotation of the φ=0 fan for the specified contact triangle has a part of diameter 1, regardless of ties. Other phases, contact selections and six-colourings survive — [R105](rounds/R105.md).
- D4a — finite sets on S³_r with r > D/√2 have χ(G) ≤ 4 (Kupavskii arXiv:1306.3910 Thm 1) — R001.
- D8 — every complete join A ∨ B in an ℝ⁴ diameter graph has χ ≤ 5 (lemma L1: A, B on orthogonal concentric spheres, R_A² + R_B² = D²) — R001.
- D3 — two-distance sets in ℝ⁴ have ≤ 10 points (g(4) = 10, Szöllősi–Östergård arXiv:1804.06040), and every 6-critical ℝ⁴ diameter graph has ≥ 11 vertices (L4: Gallai + L1–L3) — R001, R002.
- D7 (part) — the 11-vertex Mycielskian M(K₅) is not an ℝ⁴ diameter graph — R006.
- D1 (part, theory) — orbit subsets with diametral angle < 90° (Kupavskii Thm 2) or = 90° (Lemma N, notes/p19_orthogonality.md) are not counterexamples — R041, R043.
- D4b (radius = D/√2) — finite sets on a sphere of radius D/√2 in ℝ⁴ split into 4 parts (Lemma N′, notes/p20_nonobtuse.md); radius > D/√2: Kupavskii Thm 2 — R041, R046.
- Spherical sets in ℝ⁴ with diametral angle ∉ (90°, 131.81°) — 5 parts (Proposition S, notes/p20_nonobtuse.md) — R051.
- Outer bodies — β₅(H(1,0,0,0)) ≥ 0.9849 and β₅(H(0.8,0,0,0)) ≥ 0.9899 (exact points, DRAT): a 5-part proof cannot use the outer body H(u) alone with more than 1–2 % margin — R006, R040.
- Merging lemma as stated (6 convex pieces → 5) — 23–27-point diameter-1 sets have unit pairs across all 15 piece pairs — R028.
- ℝ⁴ ⊕ ℝ⁴ joins (n = 8) — two non-obtuse 90°-sets in orthogonal ℝ⁴'s have χ ≤ 4 + 4 = 8 < 10 (Lemma N′); joins of ℝ^a pieces with a ≤ 4 never beat a + b — R046.
- Projector sets of Euclidean Jordan algebras (n ≤ 8) — primitive idempotents with the Frobenius metric are the OpenAI-type sets.
  - In trace-one dimension ≤ 8 the simple algebras give only: round spheres (spin factors; n + 1 parts, LS-tight), ℝP² ⊂ ℝ⁵ (6 icosahedral cells of angular diameter 70.5° < 90°), and ℂP² ⊂ ℝ⁸ (R045).
  - Direct sums give complete joins, which stay tight.
  - The first non-tight one is ℝP³ ⊂ ℝ⁹ (OpenAI) — R045, R050.
- Generic SU(3) flag orbits (n = 8) — antipodal diametral pairs only; free ℤ₂-space of dimension 6 ⇒ 8-part cover — R046.
- Q1, Q2 (n = 8) — the ℂP² projector set {uu*} ⊂ trace-one Herm₃ ≅ ℝ⁸ splits into 9 parts of diameter < √2 (certificate certs/cp2_9part: interval cell radii + exact pair check). So neither ℂP² nor any subset of it is a counterexample; χ(O(ℂ³)) ≤ 9 — R045.
- Q5 (part) — every X ⊂ ℝ⁸ containing a copy of ℂP² with diam X = diam ℂP² lies in the ball hull (spectra in a Reuleaux triangle, constant width) and splits into 9 parts — Lemma R, notes/p21_cp2_ballhull.md, R045, R067.
- Regular simplex (n = 3–8) — every bounded set of diameter 1 in ℝⁿ containing a unit regular simplex splits into n + 1 parts; ℝ⁸ exactly critical — agents/simplex8/proof.md, R070.
- Finite spherical sets in ℝ⁴, diametral angle θ ∈ (90°, 117.2516°] (literature input F_v(2,2,2,2,2;4) = 16; without it θ ≤ 115.6136°), or not of strongly self-dual type (any θ) — 5 parts (edge-plane colouring; Theorems B5, B‴, V) — agents/sph/notes/edgeplane.md, R070–R073.
- Virtual edge (n = 4) — a finite X ⊂ ℝ⁴ of diameter ≤ 1 with a virtual edge (p, q on a sphere S(c, √r), r ∈ (1/4, 1/2], |p − q| = 1, X ⊂ B(p,1) ∩ B(q,1), X outside B°(m, ½) inside B(c, √r)) is 5-colourable (Theorem E) — agents/cex4/thmE.md, R073.
- Index ceiling (all d) — for compact X ⊂ ℝ^d the ℤ₂-index of the box space of the diameter relation (also ε-thickened, ε < D(1 − √(d/(d+1)))) is ≤ d, so index lower bounds (Lovász N(G), B₀(G), Hom(K₂,·), the Borsuk–Ulam step of OpenAI #156) give at most d + 1 parts; Kneser/Schrijver/generalised-Mycielski/Borsuk graphs with χ ≥ d + 2 admit no homomorphism into a diameter graph in ℝ^d. NOT excluded: equality-case obstructions at index d (OpenAI ℝP³ ⊂ ℝ⁹: index 9, b ≥ 11), counting, gadgets, direct SAT/DRAT certificates — agents/n8/lemma_T.md, agents/simplex8/audit.md, R070.
- Spectral and α ≤ 2 bounds (all d) — for every finite X ⊂ ℝ^d of diameter 1 with squared circumradius r: ϑ(Ḡ) and every signed Hoffman ratio are ≤ 1/(1 − 2r) ≤ d + 1 (Lemma V+, audit); vector chromatic number ≤ d + 1 (Lemma V); α(G) ≤ 2 ⇒ χ ≤ d + 1 (Theorem A_α) — agents/graph/notes/, agents/simplex8/audit.md, R070.
- n = 8 continua — ℝP³ cannot be folded into ℝ⁸ keeping orthogonal pairs diametral (T2); spectral sets and U(3)-invariant convex bodies split into 9 (Lemma S); sections of ℝP³ (several types), orbits with unique or antipodal partners, tiny perturbations of ℂP² — agents/n8/, R070.

- Paley(17) in ℝ⁴ — not a diameter subgraph (unit edges, non-edges ≤ 1, coincidences allowed): degree-4 Positivstellensatz certificate, two exact verifiers — agents/graph/notes/I_paley17.md, R077.
- Symmetric covers at the regular four-contact configuration (r = 1/3) — every T_d-equivariant closed 5-cover of Ω₄ has a part of diameter ≥ 1.009 (DRAT) — agents/crux3/m4_structure.md, R077.

- Counting route (ℝ⁴, ℝ⁵) — diameter-1 sets in ℝ⁴ with α ≤ 3 and ω ≤ 3 have ≤ 15 points (Corollary K4F; input McKay's (4,4)-graph list); Γ19 is not a diameter subgraph in ℝ⁵ (Theorem Γ); computer-assisted SOS certificates — agents/graph/notes/J_sos_certificates.md, R078.
- Fixed contacts+frame rules at the three-contact crux — margin < 2.01 % (2,203 exact points, DRAT) — agents/crux/, R078.
- Theorem R / TRI2 at the three-contact crux (Lemma X, X″, D3′, TRI3, X₁) — false: an exact 435-point ℚ(√3) crux set (3-colourable) blocks every labelling, rotation and quarter pair (certified, reviewed) — agents/open3/LEMMA_X_FALSE.md, R079.
- Fixed power weights on the five-contact deep rest (PowDR, β = ¼) — false: exact admissible 7-point falsifier at r = 0.37503499 (reviewed); split apex and V-shape want β ≈ 0.3 vs 0.15 — agents/p7cert/DR_note.md, R079.
- Counting at the three-contact crux — χ_f ≤ 5 for every finite crux set (proved) — agents/open3/, R079.
- Paley/circulant counting for n = 5–8 — Paley(29) ∉ ℝ⁵, Paley(37), Paley(41) ∉ ℝ⁶, Paley(53) ∉ ℝ⁷ (proved, SOS certificates, reviewed); Paley(61) ∉ ℝ⁷, Paley(73) ∉ ℝ⁸, six α ≤ 3 circulants ∉ ℝ⁶ (certified) — agents/graph/notes/K_paley_mechanism.md, R080.
- Margins at the three-contact crux — every Open3 rule has margin ≥ 0.902793 at r = 1/3 (certified, 46 exact points, DRAT) — agents/cex4/, R080.
- Fat-contact and quarter rules at the crux — C15* (15 exact points over ℚ(√3)): some contact is cut from a crown point at distance 0.2989 in every split; quarter-to-colour rules have slack < 2.26 % (proved + certified, reviewed) — agents/open3b/BARRIERS.md, R080.
- Fixed normal-space families at the crux — exist only if β₅(Ω₃′) < 1, so they are dominated by fixed position rules (proved, reviewed) — agents/normal4/FIXED_FAMILY.md, R080.
- Contact cells and fixed power weights β ∈ {0.15, 0.25, 0.35} in the five-contact bulk at R ≈ 1/3 — fail on the outer body (exact, two verifiers; a relaxation, not an admissible obstruction) — agents/low5/, R080.
- Fixed rules at the four-contact crux (r = 1/3) — margin < 5.001 % (B95: 1,200 exact points, band graph [0.94999, 1] not 5-colourable, DRAT, independent re-check); X-dependent colourings of fixed sign classes (Lemmas SQ, SQ′) — false (K6, exact admissible set) — agents/crux3/, R081.
- Equality-case (graded spectral structure) route in ℝ⁵–ℝ⁸ — index-tight shapes are sphere, simplex, ℝP² (d = 5) or ℂP² (d = 8); support predicates satisfiable and degree condition holds, so OpenAI #156's contradiction has no analogue (proved, reviewed; other topological arguments not excluded) — agents/eqtop/schema.md, thmP.md, R082.
- SNAP's complete reduction (Open5 → Open3/Open4 margins, Open4 → Open3) — dead in this exact scope: it needs margins ≤ 0.887 and ≤ 0.854–0.865, but T* ≥ 0.902793 at r = 1/3 is certified (SNAP's fixed centre only; the best homothety SNAP⁺ is not barred, R103) — agents/low5/SNAP.md, agents/cex4/, R082.
- Colour-forcing pair gadgets in ℝ⁵–ℝ⁸ — equality gadgets need loose completions (Theorem G, robust index ceiling), two-sphere virtual edges over simplices and C-saturating covers have length ≥ 1 (TSC-Δ/Σ), compositions dead or reduce to small-cap spherical Borsuk failures (proved, reviewed); certified gadgets force only non-monochromatic triples — agents/gadget/, R083.
- Local union bounds for central simplex fans at r = 1/3 — Lemma-K conditioning ≥ 2.1 for one Σ-family (truth 0.20), coverings ∝ h⁻³, Hopf chord field obeys all single-chord constraints with E₁ ≥ 4.98 (numerical); method barrier, proved — agents/ub/MACHINERY.md, R085. Trigger: a global capacity inequality (agent cap).
- Margins for five contacts near r = 1/3 — Open5Fin(5592405/2²⁴, η) false for η > 9.723 % (exact set, DRAT); closed-cell power diagrams with K-dependent weights fail on a Petersen 15-point set (proved) — agents/low5/, R086.
- Catlin-type blow-ups for n = 8 — C7[K4] (10-critical, non-topological, K₉-free, α = 3) admits no homomorphism into a diameter graph of ℝ⁸ (Theorem C, Lemma K); C_{2k+1}[K_m] not in ℝ^{2m} for k ≤ 8; Paley(61) ∉ ℝ⁸ (certified) — agents/crit8/, R088.
- Margins at both ends of Open4 — Open4Fin false for η > 0.1201 at r = 3/10 and r = 73/200 (Θ6, Θ7; DRAT) — agents/crux3/, R088.
- Capacity-only routes to UB(1) on the spherical crux — no bound E ≤ λ·tube (B-SMALL, proved); star counting is not a capacity (B-FOCAL, numerical) — agents/cap/SPHERICAL.md, R088. Trigger: a first-order union bound for 120°-arc families over C^{1,1} surfaces, or an off-sphere capacity.
- Normal-cone covers anchored at the contacts (NC(β), normal4 Prop. NC) at the three-contact crux — dead: on C15* compatible normal cones forbid every β and every anchored frame, and every cover whose contact colours contain open caps > 60° (Lemma CAP60, proved, reviewed; cex4 verified) — agents/open3b/NORMAL.md, R089.
- Finite-witness certification of fully set-dependent fans — no witness bound N exists (Theorem NW: a 3-sphere blocks every fan at R√(10/3), no finite subset does; admissible versions in every row, NWC); fans themselves not refuted (margin ≥ 8.7 % on these examples) — agents/fanwit/NW.md, R091.
- Contact-aligned frame selection for five contacts (FS_al: Procrustes-aligned regular fan, apex per K) — refuted on R₅ at nine D5-symmetric configurations r = 0.3035–0.3409 (exact 15-point blockers, KKM) — agents/open5/KKM_ALIGNED.md, R091.
- Aligned fan with per-K apex for five contacts on [0.345, 0.3705] — refuted (exact KKM witnesses inside R₅ at eight radii; two verifiers) — agents/open5b/, R092.
- Canonical (equivariant) regular-fan selections and per-K choice between aligned fan and contact power diagram, five contacts — fail at R ≈ 0.3485–0.3700 (Theorem EQ+, 20 exact witnesses) and R ≈ 0.3577–0.3673 (Theorem ATLAS2, 25-point witnesses); certified, two verifiers, reviewed — agents/open5b/, R092.
- First-moment union bounds from single-chord constraints + Lemma M in both orientations (ub's M1 method) — cannot pass r ≈ 0.317 and provably not 1/3: a cap of the Hopf chord field is in the method's class with E₁ ≥ 1.0592 at r = 1/3 (certified, reviewed; corrects the earlier Hopf line, which did not cover M1's method) — agents/cap2/BARRIER2.md, R094.
- PLE4 (frozen contact-cell slab + list-extended polar caps) for four contacts — refuted by certified counterexamples at r = 1/3 and 8/25 (polar pair) — agents/sep4/PLE4.md, R095.
- Balanced-capture union bounds (ub's M1, cap2's TL/Q2, chords4's Theorem L) beyond r ≈ 0.3101 — Proposition VF (proved, reviewed): unbalanced vertex–facet unit chords appear in closed cells for r ≥ (4 − √6)/5 — agents/chords4/LAYER.md, R096. Trigger: a two-family capture analysis.
- Reducible configurations (R1–R5: degree ≤ 4, nested pairs, non-Gallai components, extendable vertices, Kempe swaps) for five contacts — not unavoidable at any T (Theorem NR, proved; Theorem K, certified for T ≤ 0.992008) — agents/crit5/, R097.
- SEP-1c at T = 19/20 (n = 4, Open5): fails on an exact 11-point set in ℝ⁴ (5 contacts + 6 points, r ≈ 0.34998), so the T = 0.95 strengthening of Lemma SEP is false. Lemma SEP at T = 0.99 stays open (certified, reviewed) — agents/geo5/certs/real_k6_T095_l02.json, real_verify.py, R100.
- Dimension-free proofs of Lemma SEP (n = 4): an exact 10-point set in ℝ⁵ (r ≈ 0.368) has no SEP-1c colouring at T = 99/100. So Gram/SDP arguments that ignore rank ≤ 4 cannot prove Lemma SEP (certified, reviewed) — agents/geo5/certs/sdpbar_P5_r368.json, sdpbar_verify.py, R100.
- Transfer of L3/U2 to the Open3 row (n = 4), even restricted to conflicted patch points: dead in this scope. An exact 7-point set at r = 8/25 has a T-far conflicted cross pair at b-angle 85.1° — agents/ple3/b1_check.py, R101.
- Proofs of V2/PLE on the Open3 row from b-angles and cell separations only: dead. A DRAT-certified abstract obstruction (24 points; same cell > 120°, cross > 100°) has no V2 colouring, so 4D positions must enter — agents/ple3/abs_barrier_cnf.py, R101.
- K_d-covered diameter graphs (4 ≤ d ≤ 8): the union of all d-cliques of a finite diameter graph in ℝ^d is (d+1)-colourable (Theorem U, proved, reviewed). So no K_d-covered graph with χ ≥ d + 2 is a diameter subgraph (coincidences allowed). Excluded: G[K2] in ℝ⁴; K3-blow-ups G[K3], cycle powers C_n^r (r ≥ 5) and vertex-transitive graphs with ω ≥ 6 in ℝ⁶; K4-blow-ups G[K4] in ℝ⁸ (generalises Theorem C) — agents/edm6/theorem_U.md, R101.
- Single-direction region rules for the n = 4 union bound (summed universal region fractions: Theorems L, L*, L*_joint, the V route, M1, with any tube/volume/LP input): dead for r ≥ 0.3145 on circumcentred sets and r ≥ 0.316 on any X ⊂ B̄(0, R). X★ and X_c have E₁ = 0, yet are charged ≥ 1.016899 and ≥ 1.084057 (Theorems B★ and B, certified, reviewed) — agents/jointcap/DERIV.md, cert_kstar.py, cert_barrier.py, R102.
- low5's SNAP reduction with its fixed centre, in ℝ⁷ (8 parts): the complete reduction is dead for row 4 on [0.2826, 3/8] and at the top of row 5. Certified floors at the tops of rows 3–7: 0.870001, 0.887512, 0.897502, 0.877500, 0.875000 (exact sets, DRAT). Scope: SNAP's centre only; the best homothety (SNAP⁺) is not barred — agents/snap7/SNAP7.md, cert8.py, R103.

## Computational exclusion (exact integer arithmetic; branch-and-bound logs, not independently certified)
- Q4 (part) — single Weyl orbits: every threshold in ℝ⁵ (94), ℝ⁶ (40) and ℝ⁷ (16), and 26 of 29 in ℝ⁸, has no subset needing n + 2 parts. Open in ℝ⁸: the E8 second shell at 120°, 104.48°, 90° — R055, R061.
- Q4 unions (n = 5, 6, 7) — no subset of any of the 178 two-orbit unions q·O(v1) ∪ p·O(v2) of code/un_jobs.txt needs n + 2 parts: ℝ⁵ (2,625 thresholds), ℝ⁶ (3,047), ℝ⁷ (3,247). Exact integers; rows in certs/q4_unions/un_n56.jsonl.gz and un_n7.jsonl.gz, completeness via code/un_complete.py — R066–R068.
- Q6 (part) — non-obtuse subsets of {0, ±1}⁶ and {0, ±1}⁷ have orthogonality χ ≤ n + 1 (37 and 55 Bn-reduced lenses) — R068, R070.
- D2 (part) — no subset of squared diameter s is a counterexample:
  - ℝ⁴ (target χ ≥ 6): ℤ⁴, D4 (s ≤ 70), A4 (s ≤ 60), A4* (scaled ×5, s ≤ 300);
  - ℝ⁵–ℝ⁸ (target χ ≥ n + 2): ℤ⁵ (s ≤ 17), D5 (s ≤ 16), ℤ⁶ (s ≤ 11), D6 (s ≤ 10), ℤ⁷ (s ≤ 7), E8 (s ≤ 16 in 2× coordinates);
  - R005, R049, R052, R053, R058–R067.
- D15 (part) — subsets of the icosian windows (R, R*) = (1.7, 1.3), (2.0, 1.2), (2.4, 1.1) (= (2.6, 1.0)), (2.0, 1.6), (2.8, 1.0), (2.5, 1.3), (2.3, 1.5) — exact by Lemma F (notes/p22_exactness.md) — R062–R066, R068.
- D16 (part) — subsets of the octagonal windows (R, R*) = (4.0, 1.5), (3.0, 2.0), (2.5, 2.5), (3.5, 2.0), (3.0, 2.5), (4.0, 2.0), (3.5, 2.5) — exact by Lemma F — R065, R066, R068.

## Float tolerance 10⁻⁷ (Lemma F, notes/p22_exactness.md, applies; per-orbit denominators and conjugate radii still to be listed)
- D1 (part, computation) — every threshold of every single orbit (regular and uniform 4-polytopes of the A4, B4, F4, H4 families, root systems) has a 5-colourable diameter graph; the last four, at 120°, by whole-orbit colourings (certs/d1_120) — R005, R047, R048.
- D1 unions — no subset of any of the 8,726 two-orbit unions of d1_union.py is a counterexample — R050, R053, R055, R058.

## Budget-exhausted (evidence neither way)
- D13 — 5-colourability of H4:3 angle graphs at 111.88°, 109.47°, 99.59°, 93.65°, 92.25°: kissat TIME at 4 h (120° and 108° are 5-colourable) — R062, R066.
- Fans and trees — sampled fan values are 3–4 % optimistic. The root best fan on H(0.3,1,1,1) is the central simplex fan (1.029 = √(10ρ/3)). Rigorous support and pin trees did not converge from it (empirical) — R040–R042.
- D9 — multistart optimisation of β₅/diam peaks at 0.913 (local search only) — R004.

## Parked (reopen only on the stated trigger)
- P5, P3 — Tolmachev's outer bodies H(u) to 5 parts ("beyond reach": 4–5-contact normal forms, 6–10 parameters; never shown impossible) — R003, R006. Trigger: a contact-type reduction lemma or a certifier ≥ 10× faster.
- P1 — universal covers: the known ones fail — R006. Trigger: a cover family with a computable diameter test.
- P4 — topology: the tried invariants (ℤ₂-index, genus, LS) are capped at 5 (L5) — R001, R004, R006. Trigger: a non-index invariant, or an equality obstruction at 5 labels on an index-tight X ⊂ ℝ⁴ (audit, R070).
- D4b (r < D/√2, angle > 90°) — fixed partitions fail; the D1 lens search covers orbit subsets — R006, R043. Trigger: a structural lemma for the window (90°, 131.81°) (D13).
- D5 — algebraic constructions at d = 4: only known families checked — R006. Trigger: a family with a predicted obstruction.
- D6 — OpenAI-type continua in ℝ⁴: projector sets do not fit d = 4 — R001. Trigger: a continuum in ℝ⁴ with a codimension-1 diametral relation.
- D7 — 6-critical graphs on ≥ 12 vertices: not enumerated — R006. Graph-first screening (R069): Kneser and Schrijver graphs are diameter subgraphs only in dimension ≥ χ − 1 (now a theorem, Lemma T/T1, R070; realisability at χ − 1 is trivial). Trigger: a new graph family with χ ≥ n + 2 not built from Kneser/Borsuk topology.
- P7 below 3/8 — contact cells fail when a contact weight tends to 0 (worst value 2√r), numerical — R069. P7 rule below r* = 0.3830014 — exact rational falsifier at r = 3807/10000 (agents/p7cert) — R071. Trigger: a rule for the four-contact regime.
- D1, D2 — larger unions and lattice ranges — R005, R043, R048, R049. Trigger: a structural prediction of an obstruction (review: no escalation by pool size).
- Q6 (n = 5–8) — non-obtuse finite sets with χ ≥ n + 2 (90° class): pools exhaustively negative so far — R046, R054, R067. Trigger: a structural lemma, or a generator with dense orthogonality (sdc_gen.py running).
- n = 8 continua — supersets and unions of ℂP² are dead (Lemma R). Trigger for deformations, other orbits, and projections of ℝP³: a construction that keeps a codimension-1 diametral relation in ℝ⁸ — R045, R046, R067.
- U-rule (rotated-simplex family in normal space, normal4) — parked: neither implies nor is implied by CF; adversary stalls prove nothing; reopen on a uniform-margin U-version — agents/normal4/U_RULE.md, R081.
- Union bound for central simplex fans beyond r = 0.301 (all rows) — parked: local bounds barred at 1/3 (ub), capacity-only bounds insufficient (cap, B-SMALL), contact confinement gives no set-free bound above 1/3 and the least room (×1.25) sits near r ≈ 0.37 (ub38) — agents/ub/, agents/cap/, agents/ub38/, R085–R088. Trigger: a first-order union bound for 120°-arc families over C^{1,1} surfaces, or an off-sphere capacity.
- Graph-first n = 8 candidates (crit8, crit8b) — Catlin blow-ups barred (Theorem C); nominee H = G13[K3] − 2 has no realisation on spheres of radius ≤ 1/√2 (Theorem P13) and fails numerically off the sphere (penalty 0.82) — agents/crit8/, agents/crit8b/, R088, R090. Trigger: a screened candidate whose realisation numerics reach penalty ≈ 0.
- Contact-dependent power-diagram rules for four contacts below ≈ 0.36 (K ≤ 12 sites, per-cone constant) — numerical map: short-edge 0.35 → ≥ 1, regular 0.355 → 1.0014, 1/3 → 1.0071; certification at 0.3625 failed — agents/t4dep/, R092. Trigger: configuration-dependent sites or a certification scheme without multiplier sharing.
- n = 8 nominee H3a (28 vertices, α = 3, 10-critical, |Aut| = 1; all screens pass) — realisation numerics negative (six methods), exact exclusion reduced to one rigidity statement (Props P, Q) — agents/crit8c/, R093. Trigger: the rigidity statement, or a nominee with realisation penalty → 0.
- SEP4c separator + list extension for four contacts — numerically valid on 84 exact sets and 123 pool CEGARs, but Lemma SEP4 is no easier than Open4Fin itself — parked — agents/sep4/SEP4.md, R095. Trigger: a separator-forced restriction on residual components.
- SEP-1c separator + list extension for five contacts — the contacts force only vertex-level restrictions on the residual (Lemma R proved; parts in Lean), no component-level restriction on the 95 exact blockers + Petersen — parked, not refuted — agents/t4dep/o5/SEP.md, R095. Trigger: a separator-forced restriction on residual components.
- Small SEP-1c obstructions (n = 4, Open5; geo5): minimal inconsistent systems with k ≤ 6 points have negative slack in ℝ⁴ at T = 0.99 (numerical; census 1, 2, 8, 72, 1642). Exact rank-4 exclusion needs side/pinning lemmas or degree-4 Lasserre, and known failures have large cores (38–46 points). Trigger: a rank-4 lemma — R100.
- PLE(¼, 0.999) on the Open3 row (n = 4): reduced to V2_Q on conflicted patch points (exterior-free; Lemmas TF, U and R0 proved, reviewed). Open core: short conflicted cross pairs (b-angle down to ≈ 79°). Trigger: a capacity lemma for short conflicted cross pairs, or a geometric realisation of an abstract V2 obstruction — agents/ple3/NOTES.md, R101.
- Union bound beyond 0.3121 (n = 4; jointcap): (A) per-body capture lemma Ψ* ≤ ψ/2.2; (B) a global inequality 2.2× below tube capacity, capped at 0.3145. Trigger: a proof idea for one body's O(3)-capture fraction (the area law ¼ − det A) — R102.
- SNAP⁺ uniform reduction (ℝ⁴, ℝ⁷; snap7): best homothety min λ⁺ ≈ 0.9246 over row 4 (numerical, 5,228 configurations), certified 0.925–0.951 at the row tops. Conditional: (A) the nearest facet gives λ ≥ 0.92 on the band, plus (C) an Open3 margin < 0.92 on [ρ, 1/3], ⇒ Open4 ∩ [0.3375, 0.365) in ℝ⁴ and row 4 ∩ [0.3170, 3/8] in ℝ⁷. First unproved link (A); bottleneck (C). Trigger: an Open3 rule whose diameter bound on the certified adversaries is ≤ 0.92 — R103.
