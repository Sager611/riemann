# Borsuk n = 4–8 — dependency ledger

No dimension is Lean-settled. The numbered tables retain the [R113](rounds/R113.md) baseline. [Current tests](PROGRESS.md) · 2026-12-20:

- **4 · Open3.** The zero seam allows (4,0,3,1). Joint rotation removes the tie and the prescribed order fails. The [joint reserve proof](agents/borsukorbit/REVIEW_REQUEST.md) requires both actual witnesses and one admissible split and guarded switch at every marked limit. Do not infer compatibility by taking limits of inactive inputs. The [wall](agents/borsukdouble/REVIEW_REQUEST.md) protects only the same owner; the box computation uses `native_decide`. Geometry and uniformity are paper results.
- **4 · [Open5](agents/borsukbranch/REVIEW_REQUEST.md).** [Combined Lean proof](agents/borsukassemble4/combine.sh), independently replayed and reviewed. For compact K ⊂ ℝ⁴ of diameter ≤ 1, a strict five-colouring of the closure of sites with two distinct unit neighbours in K yields [five compact parts of diameter < 1](agents/borsukassemble4/Assembly.lean). Labels and cutoff may change. [Transport](agents/borsukassemble4/Transport.lean) proves `p6_extension` and `p6_guarded_iff_uniform` for the [original family](agents/borsukextend4/Extension.lean). A uniform strict cutoff on its Hausdorff closure is equivalent to G5: choose one distance bound T < 1, then for each separation δ > 0 a threshold t < 1. In each finite input, jointly colour all sites with two neighbours at distances ≥ t separated by ≥ δ. Each colour must have diameter ≤ T. [A six-clique](agents/borsukg5/REVIEW_REQUEST.md) forces T ≥ √(2/3). At T ≥ 49/50 any bad core has [thick-site diameter](agents/borsukg5/REVIEW_REQUEST_MACRO.md) > 29/50. Neither gives a joint assignment. Unbounded critical order and the external range remain open.
- **4 · Open3 endpoint.** r = 1/3 is closed on paper for all compact sets, with one T < 1 and a band below of unknown width ([proof](agents/borsukhalf4/REVIEW_REQUEST.md), [review](agents/borsukhalf4/review/R1_2026-12-24.md); certified inequality, not in Lean). The averaged inequality of [the earlier reduction](agents/borsukphases4/REDUCTION.md) is no longer needed. Open: 0.30922 < r < 1/3 − η with explicit η.
- **4 · External radius range.** [Xiang](https://zenodo.org/records/25246007): five parts for r ≤ 0.30922 or r ≥ 0.36635, or when four points have their own squared circumradius ≥ 0.3641. [Both arguments reviewed, certificates replayed](agents/radius4/REVIEW.md). On paper all rows start at 0.30922, Open4 ends at 0.3641 and Open5 at 0.36635. Not in Lean.
- **5 · Q10.** [Unrestricted exterior joint transfer](agents/borsukborrow/REVIEW_REQUEST.md) fails. In the unit ball with three equilateral contacts at squared distance 3, fix an exterior three-cover bound B (squared). For each B<3/4 there is a uniform joint cutoff below 3. At B=3/4, 15 sites defeat even unrestricted four-colouring. Strict old bounds approaching 3/4 give no common gap. Independently reviewed; Lean covers three lemmas, not the geometry. This does not exclude six parts.
- **5 · [Direct Q10](agents/borsukdirect/REVIEW_REQUEST.md).** Moving one grid row gives six parts of squared diameter ≤35/12 in the stated region (≤35/36 after unit normalization). Separately, the 15-site core plus ≤7 jointly compatible points admits a common strict cutoff, extending to a neighbourhood of each such convex hull. For nonclosed seeds take the closure before nearest-point selection. Independent review passed. [Lean](agents/borsukdirect/Direct.lean) checks eight supporting lemmas, not the geometric assembly or list colouring.
- **6 · Q8.** The [exterior reduction](agents/borsukcoupled/REVIEW_REQUEST.md) retains ties and loops. At the guarded four-contact endpoint, [universal success](agents/borsukjoint6/REVIEW_REQUEST.md) ⇔ some Tₖ ⇔ all sufficiently fine Tₖ. For each compatible real table choose one frame and signs jointly. Fixed-frame constraints are 2-SAT. The completion and compact converse are reviewed paper proofs; Lean covers supporting bounds and conditional lifts. No Tₖ has been proved.
- **7 · Q12.** [Radial completion](agents/borsukglobal/REVIEW_REQUEST.md) reduces the strict target to a [buffered test](agents/borsukrainbow/REVIEW_REQUEST.md) on actual high sites. For each input one passing net suffices; strict success gives all sufficiently fine nets. Preserve equality, neighbourhood products and a shared low witness. Separate local choices do not give a simultaneous selector. Test six colours on the joined sphere.
- **8 · D7.** Rank ≥11 versus ≤10 excludes 16 exact supports on 19 vertices. With only the edges prescribed, at least one of nine extra pairs must be unit. A separate [odd-join proof](agents/borsukrealize/REVIEW_REQUEST.md) excludes both asymmetric witnesses even with coincidences and additional unit pairs, not all 16 supports under this relaxation. Both pass the [link checks](agents/borsukrealize/REVIEW_REQUEST_LINK.md).
- **8 · D7 [all port sizes](agents/borsukports/REVIEW_REQUEST.md).** For the complete 5-cycle join with 11 labels of independence ≤2 and three exterior labels, disjoint clique exceptions in each block are impossible. The reviewed proof uses [Kupavskii’s bound](agents/borsukrealize/REVIEW_REQUEST.md) on distinct positions. [Lean](agents/borsukports/LargePort.lean) checks three Gram lemmas only. The ten-label variant requires affine dimensions 3 and 5, squared Y-radius below ½ and nonempty active X ports.

Do not repeat pool enlargement, fixed-frame chains or table relabelling without naming the decision that could change. Retain unrefuted approaches with a changed test. Revisit D7/Q11 on a non-clique-covered critical graph with a rank-sensitive stress test; rejection excludes that candidate, not disproof.

**Trust levels:** Lean (standard axioms) > Lean with native_decide (one compiler-trusted certificate run; certificates also checked exactly in Python) > certified (exact or interval computation, script, reviewer) > proved on paper (fresh reviewer) > numerical.

## Shared machinery (every n ≤ 8)
- **Compact bridge:** Theorem SR (any n): a constant-width body splits iff the closure of its singular set does. Theorem FS: finite singular sets reduce to colouring their diameter graph (agents/crux/SR_note.md, FS_note.md). Compactness principle: each row ⟺ a uniform finite margin. FiniteMargin is in Lean for n = 4 only.
- **Regular simplex:** Theorem B (n = 3..8): K ⊇ a unit regular n-simplex ⇒ K splits. Cells < 1 for n ≤ 7; ℝ⁸ is exactly critical (cyclic run-end tie-break). Corollary C: diameter-1 subsets of ⋂ B(v_j, 1) split. Corollary D: counterexamples straddle the hyperplane of every K_n they contain (agents/simplex8/proof.md).
- **Ceilings on disproof certificates:**
  - index-type topological bounds ≤ d + 1 (Lemma T);
  - vector-chromatic and spectral bounds ≤ d + 1 (Lemma V);
  - α ≤ 2 ⇒ χ ≤ d + 1 (Theorem A_α);
  - the equality-case route has no analogue for n = 5–8 (Q7-E);
  - K_d-covered graphs (4 ≤ d ≤ 8): the union of all d-cliques is (d+1)-colourable (Theorem U, agents/edm6/theorem_U.md).

  So a counterexample in ℝⁿ (n ≤ 8) has ω ≤ n and χ > n + 1 with none of these certificates (NOGO).
- **Near Jung (every n ≤ 8):** splitting is open in the Hausdorff metric, and Hausdorff limits of near-Jung sets contain a unit regular simplex (Theorem B). So some neighbourhood of Jung equality splits (qualitative δ₀(n); jung8 R8.md, proved, reviewer: no gap). Certified explicit bands for n = 4..7: δ₀ > 0.0095, 0.0076, 0.0063, 0.0054 (jung8, cert_phi_m.py). Explicit thresholds count only when they decide an adjoining row. For n = 4, P7Cell gives r ≥ 0.38305.
- **Proof template per n** (paper; Lean only for n = 4). Notation: diam 1, r = squared circumradius.
  - Jung: r ≤ n/(2(n+1)).
  - Contact normal form: m affinely independent contacts with 2r ≤ 1 − 1/m, so row m lives at r ≤ (m − 1)/(2m), m = 3..n+1.
  - Low regime (proved, two reviewers; agents/rows58/LOW.md, Theorem LR): central simplex cones split every set with r < r₀(n) = 1/(2(1 + c_n)), where c_n² = max_k k(n−k)/((k+1)(n−k+1)). Values: 3/10, (2−√2)/2 ≈ 0.2929, 2/7, (5−√15)/4 ≈ 0.2818, 5/18 for n = 4..8. Sharp, with uniform margin: parts have diam² ≤ r/r₀.
  - **Lean frame n = 5–8** (agents/lean58/src/, 16 modules; reviews R1–R5, R5 FAITHFUL): BorsukN n ⟺ RowsB n. The rows m = 3..n are closed on [r₀, (m−1)/(2m)]; row n+1 is [r₀, n/(2(n+1))), with the Jung point removed by Theorem B in Lean (Reg.reg5/6/7, B8.reg8). Sharp r₀ for n = 5, 7 (borsuk5/7_iff_rowsB_sharp); 7/24 and 9/32 in the unsharp variants. Trust: standard axioms + one native_decide certificate run per n (bb5, bb6, bb7, bbo8).

## n = 4 (5 parts)

**2. Five contacts in dimension four, squared radius [.310,.311].** On an explicit nonregular five-contact family, one reversed fan handles both chord types throughout the band: squared diameter ≤347/350 on each closed piece. At and above (4−√6)/5 the separate tests can pass without each other. [Family and threshold](agents/open5joint/REVIEW_REQUEST.md) ([review](agents/open5joint/review/R1_2026-12-12.md)): the threshold is sharp for a regular cell, not every body; transport the successful orientation with congruences. A joint-only obstruction requires both separate feasible sets nonempty and their intersection empty. The general five-contact case remains open. Retry with a compatible added unit pair in a closed reversed cell, new endpoints strictly inside the ball; then test other orientations.

[Four-contact control](agents/open4joint/REVIEW_REQUEST.md) ([review](agents/open4joint/review/R1_2026-12-10.md)): on [.345,.346], scaffold E with ≤2 compatible c26 side-3 additions in its closed circumball, z≤1/2, has no return D⇒¬D at T=9999/10000. A shared guard needs D·w>−7/50, but D·w<−3/20. Retry with changed contacts or return geometry, not the [fixed-tip test](agents/xmid4/REVIEW_REQUEST3.md); retry [the three-contact case](rounds/R112.md#dimension-4) with joint upper loans or exclusion of a realizable zero-good limit.

**Discharged** (obligations removed, not rounds): all contact types r ≤ 0.3042 (Theorem L, R096); four contacts 0.365 ≤ r < 0.369 (Lean, R092); P7Cell r ≥ 0.38302 (Lean, R076); T4 r ≥ 0.369 (Lean, R077); P7Pow r ≥ 0.3795 (Lean, R078); Lean route Borsuk4 ⟺ Open3 ∧ Open4 ∧ Open5 with no other hypotheses (R079); finite uniform-margin bridge (Lean, R081); five contacts 3/8 ≤ r < 0.3795 (certificates R084, Lean R087); all contact types r ≤ 0.301 (paper + interval certificate, R085).

**Statement** (Lean, Settle4.Borsuk4): every bounded K ⊂ ℝ⁴ with diam K > 0 splits into 5 parts of smaller diameter.

**Reductions** (Lean, agents/lean4/Borsuk4Obligations.lean):
- scaling and closure give compact K with diam K = 1;
- K has a smallest enclosing ball B(o, √r), and r ≤ 2/5 (Jung);
- contact normal form: o is a convex combination with positive weights of m affinely independent contacts, with 2r ≤ 1 − 1/m. So m ≥ 3 for r > 1/4, m ≥ 4 for r > 1/3, and m = 5 for r > 3/8.

| regime | rule | status | evidence | Lean | owner |
|---|---|---|---|---|---|
| r < 3/10, any m | central simplex cones | proved | — | **Lean** (BorsukCone.low_regime) | — |
| r ≤ 0.301, any m | Haar-random central simplex fan, union bound (M1-T; margin T = √0.999) | proved, reviewed, interval certificate | agents/ub/M1.md, m1_bound.py | — | — |
| r ≤ 0.3042 (margin √0.999 to 0.3038), any m | union bound via joint chord compatibility (Theorem L: constant-width completion, layer + off-sphere tube capacity) | proved (3 reviews), interval certificate — not Lean-checked | agents/chords4/LAYER.md, layer_bound.py | — | — |
| K contains a unit regular simplex (r = 2/5) | nearest-vertex cells | proved | — | **Lean** (BorsukREG.reg_corollary) | — |
| m = 5, r ≥ 0.38305 | contact cells (P7Cell) | certified: two implementations, audited, no gap | agents/p7cert/LEAN_CERT.md; audit agents/simplex8/audit_p7.md | **Lean** (native_decide for the certificate run): agents/lean4/p7lean/P7Cell_38305.lean; end to end with borsuk4_iff_mid: agents/lean5/Borsuk4_P7.lean | — |
| m = 5, r ≥ 0.3795 | power cells, weights ¼ (P7Pow) | certified; method reviewed | agents/p7cert/pow_cert_0.3795.txt | **Lean** (native_decide certificate run): agents/lean4/p7lean/P7Pow_3795.lean; Borsuk4 ↔ Mid4 ∧ Mid5(0.3795): Borsuk4_Pow.lean | — |
| m = 4, r ≥ 0.365 | contact-frame power diagrams per cone-simplex of configuration space (Theorem B(0.365)) | certified three ways (interval, exact rational, exact in Lean semantics); reviewers R1–R3 no gaps | agents/t4dep/BAND.md | **Lean** (30 native_decide): T4P.T4Rule_365 (agents/t4dep/lean/T4PFinal.lean) | — |
| m = 4, r ≥ 0.369 | deep cap + 4 contact cylinders (T4) | certified and refereed | agents/crux/T4_note.md, t4vert.c | **Lean** (native_decide certificate run): agents/lean6/T4Cell_0369.lean; Settle4.T4Rule_final | — |
| m = 5, r ∈ (3/8, 0.38305], λ_min ≤ 0.0915 or split apex | T4h (cap + 4 cylinders on the other contacts) | proved, exact dyadic certificate, reviewed | agents/p7cert/R5_reduction.md | — | — |
| m = 5, r ∈ (77/208, 3/8], λ_min ≤ λ*(r) | T4h′ | proved, reviewed | agents/p7cert/ | — | — |
| m = 5, r ∈ (3/8, 0.3795), outside the deep rest DR(r) | T4h / T4h′ via Lemma P (Corollary M5) | proved, reviewed, exact certificates | agents/p7cert/R5_reduction.md | — | — |
| m = 5, r ∈ (3/8, 0.3795), DR(r) outside DR* | direct T4h′ cover (four certified height instances) | proved, reviewed | agents/p7cert/DR_note.md | — | — |
| m = 5, r ∈ [3/8, 0.3795), deep rest DR(r) | configuration-dependent power diagrams (ExPowDR): Lemma Δ (Σs ≤ 205/277) + a research track certificates (Σs ≥ D″) | **certified + proved** (two exact checkers; reviewer) | agents/dr5/COVERAGE.md, CERT_SUMMARY.md | **Lean** (native_decide certificate runs): Settle4.band5 (agents/lean7/src/L7DRFinal.lean) | — |
| m = 5, r ∈ [0.3, 0.3795), dist(o, ∂Δ) < δ₀(𝒯) | homothety onto 3-/4-contact sets (Lemma SNAP) | proved, reviewed; conditional on a uniform margin 𝒯 for Open3/Open4 (δ₀ = 0.1359 / 0.0684 / 0.0412 for 𝒯 ≤ 0.90 / 0.95 / 0.97); complete reduction dead for SNAP's fixed centre only. The best homothety (SNAP⁺, a research track) retains ≈ 0.9246 > T* 0.9028, so Open4 ∩ [0.3375, 0.365) ⇐ (A) nearest-facet λ ≥ 0.92 + an a research track margin < 0.92 (conditional, parked, R103) | agents/low5/SNAP.md | — | — |
| m = 5, r_B ≈ 0.374494 ≤ r ≤ 3/8 | a research track band-B power diagrams + Lemmas R′, P | certified + proved (a research track re-run, ref_check; reviewer NO GAPS) | agents/open5/BANDB.md | — | — |
| m = 5, r ∈ (0.301, r_B), all other cases | set-dependent rotations only (numerical) | **OPEN** (power diagrams dead to 0.3705, PowK; canonical fan selections dead, Theorem EQ; aligned fan + per-K apex refuted on [0.345, 0.3705], R092; margin ceiling 9.723 % near 1/3) | agents/open5/NOTE.md, agents/open5b/ | — (a research track DONE: no forced reducible configuration, Theorem NR; R097) |
| m = 4, r ∈ [0.3, 0.365) | — | **OPEN** (contact-dependent power diagrams fail numerically below ≈ 0.355–0.36) | — | — | — (capture2 DONE: VF chords harmless to 0.3121; missing coupled balanced estimate; R097) |
| m = 3, r = 1/3, finite K satisfying TRI2 (or bulge-free, or shallow bulges) | Theorem R / S120 / D3E | proved, reviewed; TRI2 does not always hold (Lemma X false, exact 435-point set) | agents/crux/S120_note.md, agents/open3/LEMMA_X_FALSE.md | — | — |
| m = 3, r ∈ [0.3, 1/3] | — | **OPEN: the crux.** Needs a uniform margin T < 1 for finite sets (compactness principle); χ_f ≤ 5 at r = 1/3 | agents/open3/CRUX_AFTER_X.md | — | — (a research track DONE: PLE(1/4, 0.999) candidate, C1 certified on the row. a research track DONE: PLE ⟸ V2_Q on conflicted points, exterior-free; L3 transfer and angle-only proofs dead (exact, DRAT); open core: short conflicted cross pairs; R101) |
| r ≤ 0.3043, any m | Borsuk–Ulam vacancy of four star directions + apex-shifted regular fan (contact-free) | proved, reviewed; 195-box certificate | agents/fantopo/, [R106](rounds/R106.md) | — | fantopo |
| r ≤ 773/2500, any m | adaptive regular-simplex cone partition, Haar exclusion along rotation fibres (external: Zenodo 24829824, Theorem 1) | proved (paper) + exact certificate replayed; audited, reviewed ([R111](rounds/R111.md)) | agents/pull4/ | — | — |
| m = 3, r ∈ (0.3043, 1/3] | reductions: endpoint margin T₀ ⇒ T₀(1+K(1/3−r)), K ≤ 11/2, + 15/7/2 residual patch boxes (T₀ = .999/.95/.903); PLE core ⇐ a uniform shallow split (binary clauses) | proved reductions, reviewed; actual-list loans ⇔ no empty domain or opposing pin path, exact third-fan criterion, shared axes barred (R108); selector proved for ≤ 2 patch vertices per owner (whole row), ≤ 3 on the upper band and dense thick fibres (R109); all three-hard inputs (whole row), ≤ 3 per owner on [329/1000, 1/3], lower one-hard and safe two-hard (R110); **OPEN** (two lower two-hard branches, general multiplicity, upper loans); R111: ≤ 3 per owner on the whole row; any multiplicity for ≤ 2 bearings, quarter/equilateral templates and near-equilateral first owners; minimal obstruction ≥ 8 patch vertices for r ≥ 161/500; floor 773/2500 (external, audited) | agents/xband3/, agents/xcross/, [R106](rounds/R106.md) | **Lean**: transfer only (Open3Transfer.open3_of_endpoint_and_residual, agents/leantr/; standard axioms; fidelity review no gaps) | a research track, a research track, a research track, a research track, a research track |

**Bridges.** Each open row needs either a Lean proof or a certificate with a Lean checker. Done (t4dep, R092): `Settle4.borsuk4_iff_open_365 : Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8)`, no hypotheses; trust = standard axioms + 133 native_decide certificate evaluations (lean7's 103 + t4dep's 30). Earlier: lean7's Open4 (369/1000) (R087), lean6's Open5 (759/2000) (R079).

**Kernel-only checking** (agents/kern/KERNEL_PILOT.md, measured): feasible for 12 of the 103 native_decide evaluations (≈ , 0.33 s/leaf on remote); DR trees need a finished bridge; DR covers need a structured checker. Paused until required.

**Compactness principle** (proved, agents/open3/CRUX_AFTER_X.md §4): each Open row ⟺ there is T < 1 such that every finite set in the row has a 5-colouring with all monochromatic pairs ≤ T apart. Exact finite colourability never suffices alone. The sufficient direction is in Lean with standard axioms: `open3_of_fin`, `open4_of_fin`, `open5_of_fin` (agents/crux3/lean/FiniteMargin.lean).

**Tools (proved unless marked):**
- **Lemma UB (central simplex fans, union bound; agents/open3b/UB.md, ROW.md)**: E_1(X) < 1 ⇒ X splits; UB(1) on a row ⇒ uniform margin ⇒ the row (FiniteMargin). Theorem E: E_1 = 0 at r = 0.3, so every row holds on [0.3, 0.3 + δ] (δ not explicit). Numerically E(0.999) ≤ 0.38 / 0.72 / 0.894 on a research track / Open4 / a research track bottom. Rigorous contact-free UB(1) proved only to r ≤ 0.301 (ub); local and capacity-only routes barred at 1/3 (R085, R088); parked (agents ub, cap, a research track DONE).
- Theorem NM / NFR (agents/normal4/SINGULAR.md): splitting ⟺ positive normal margin ε(K), lower semicontinuous; infinite singular closures are no separate obligation.
- Theorem SR (any n): a constant-width body splits iff the closure of its singular set does; Theorem FS: finite singular sets ⇒ colouring of their diameter graph (agents/crux/SR_note.md, FS_note.md). These are the compact bridge for finite-only results.
- Theorem E, virtual-edge colouring: a counterexample is tight on its circumsphere (agents/cex4/thmE.md).
- cex4 barriers B1–B6: K₃-free diameter graph for r < 1/3, K₄-free for r < 3/8; fractional χ ≤ 5 for r ≤ 0.32978.
- crux3 L1–L9: the difficulty sits in the normal cones of vertices near the circumsphere.
- graph Λ, Λ′: link lemmas.
- Spherical subcase (agent sph): open only for diametral angles in (117.25°, 131.81°), strongly self-dual sets.

**Barriers:**
- Reducibility lemmas (far-degree ≤ 4, nested pairs, non-Gallai, Kempe) cannot give a research track: Theorem NR / Theorem K (agents/crit5/).
- Balanced (near-rigid) capture, used by every union bound so far, fails for r ≥ (4 − √6)/5 ≈ 0.3101 (Proposition VF: unbalanced vertex–facet chords; ≈ 30 % of bad cells on Open4 adversaries) — a two-family capture analysis is needed (agents/chords4/LAYER.md).
- Open4 margins ≤ 12 % at both ends of the row (Θ6, Θ7, DRAT; agents/crux3/). Spherical crux: tube capacity ∫_H (a₀ + a₂κ₁κ₂) ≤ 2π² (equality at the star) proved, but no capacity-only bound gives UB(1) (B-SMALL; agents/cap/SPHERICAL.md).
- Local union bounds for central fans (Lemma-M conditioning, Lemma-K coverings, Fubini/Markov) cannot prove UB(1) at r = 1/3; a global capacity inequality is needed (agents/ub/MACHINERY.md §3, §7; agent cap).
- **Union-bound region rules are capped at 0.3145** (jointcap, R102). Theorem L*_joint (the coupled balanced + vertex–facet first-order event) is proved. Theorem B★ is certified: X★ (circumcentred, E₁ = 0) is charged ≥ 1.0169 by every single-direction region rule at r = 0.3145. Beyond about 0.3121 a union bound needs per-body capture (Ψ*) or multi-direction estimates (agents/jointcap/DERIV.md).
- Four-contact crux (r = 1/3, regular contacts): no fixed rule has margin ≥ 5.001 % (B95, 1,200 exact points, DRAT); colourings of fixed sign classes fail (K6, SQ/SQ′ false) (agents/crux3/).
- Any a research track rule has margin ≥ 0.902793 at r = 1/3 (certified, 46 exact points, DRAT; agents/cex4). C15* (15 exact points): fat-contact barrier 0.2989 and quarter rules with slack < 2.26 % (agents/open3b/BARRIERS.md). Fixed normal-space families are dominated by fixed position rules (agents/normal4/FIXED_FAMILY.md).
- Counting route in ℝ⁴: sets with α ≤ 3 and ω ≤ 3 have ≤ 15 points (Corollary K4F, computer-assisted), so counting-type counterexamples contain a unit regular tetrahedron; Γ19 is not a diameter graph in ℝ⁵ (Theorem Γ).
- Paley(17) is not a diameter subgraph in ℝ⁴ (Theorem P, degree-4 Positivstellensatz certificate, agents/graph/notes/I_paley17.md).
- At the regular four-contact configuration (r = 1/3), every T_d-equivariant 5-cover fails (≥ 1.009, DRAT; agents/crux3).
- Contact cells fail below 0.3807 (Lean: not_P7Cell_3807).
- β₅(Ω₅(P″)) ≥ 0.96999 at a rational R5 configuration (DRAT).
- Outer bodies: β₅(H(u)) ≥ 0.985 and ≥ 0.990 (DRAT, R006, R040).
- No contact-cell rule works when a contact weight can vanish (r ≤ 3/8).
- SEP-1c fails at T = 19/20 (exact 11 points in ℝ⁴); dimension-free (Gram/SDP) proofs of Lemma SEP are impossible (exact 10 points in ℝ⁵, T = 99/100); any proof must use rank ≤ 4 and large obstructions (agents/geo5/, R100).

## n = 5 (6 parts)

**5. Q10, remove the last small endpoint.** At D²=3−1/65536 keep the pre-freeze low component with an edge and graph diameter ≤7. Outside it and its noncontact high neighbours, keep two disjoint far edges plus isolates; allow neither edge a |w|≤.17 endpoint. For each finite input seek one generic chamber working for every permitted tie, with a joint completion from the actual lists. [One small endpoint suffices](agents/q10frame3/REVIEW_REQUEST3.md) ([review](agents/q10frame3/review/R3_2026-12-11.md)), down from [one on each edge](agents/q10frame3/REVIEW_REQUEST2.md). Nine sites defeat the .6-height rule, not colouring. The reviewed compact bound D/√3 in diameter-one units is pointwise, not genericity. Retry separately with three exterior edges having a small endpoint each.
Window r ∈ [r₀ ≈ 0.2929, 5/12]; rows m = 3..6 at r ≤ 1/3, 3/8, 2/5, 5/12.

| side | item | status | evidence | Lean | owner |
|---|---|---|---|---|---|
| proof | reduction to contact rows | proved | § Shared | **Lean** (borsuk5_iff_rowsB_sharp; R5 FAITHFUL) | lean58 |
| proof | low regime r < r₀(5) (central simplex cones) | proved (Theorem LR) | agents/rows58/LOW.md | **Lean** (LNLowSharp, sharp) | — |
| proof | K contains a unit regular simplex | proved (Theorem B) | agents/simplex8/proof.md | **Lean** (Reg.reg5; native_decide bb5) | — |
| proof | top row (all 6 contacts near Jung) | qualitatively discharged near Jung (§ Shared, R8, proved); explicit r₁(5) only if it decides an adjoining row | agents/simplex8/ | — | — |
| proof | three-contact endpoint r = 1/3 | **OPEN**. Any six-colouring: T ≥ √(809999/1000000). Fixed F2 partition only: T ≥ √(84639/100000). The φ=0 fan with specified contacts has diameter 1 on a two-orbit hull for every transverse rotation (not all six-colourings) | [R104](rounds/R104.md), [R105](rounds/R105.md) (exact arithmetic + proof) | — | rows58, q10sol (Q10) |
| proof | Q10 on transverse-rotation-invariant inputs | proved, reviewed: phase-0 aligned fan with apex (2/(5√3))c, one M < 1 for every frame; general inputs: fixed-fan frame selection false; top cells + actual bottom lists ⇐ trimmed-kernel list lemma (R108); ⇐ frame + high actual-list colouring controlling joint A/B deletions (45° window; Hall-rule blockers only) (R109); ⇐ one generic chamber with a satisfiable branch-path kernel; every tested fixture (incl. an 817-point pressured theta) extends in every frame (R110); exact chamber test, a 49,040-point input escaping every named screen extends, band-capped reserve, angular support, exterior-A veto repaired by full lists (R111); **OPEN** | agents/q10phase/, agents/q10deep/, agents/q10deep2/, agents/q10deep3/, [R106](rounds/R106.md), [R108](rounds/R108.md) | — | a research track, a research track, a research track, a research track, a research track, a research track, symm |
| proof | remaining middle rows | **OPEN** | — | — | — |
| disproof | barred | Q7/Lemma V/A_α ceilings; K₆ (Theorem B); K₅-covered graphs (Theorem U); Q7-E; Paley(29); Γ19 (Theorem Γ); SG(9,2), SG(11,3) (Lemma T); ℝP² ⊂ ℝ⁵ splits into 6 | NOGO.md | — | — |
| disproof | searched, none found | Weyl orbits (94 thresholds); two-orbit unions B5/D5 (2,625); ℤ⁵ s ≤ 17; D5 s ≤ 16; non-obtuse {0, ±1}⁵ and D5 (c(5) = 5) | NOGO.md, certs/ | — | — |
| disproof | open or parked leads | gadget compositions (parked, Theorem G); 90° class Q6 (parked); non-Paley counting obstructions with α ≥ 3 (complementary lead, no owner) | NOGO.md Parked | — | — |

## n = 6 (7 parts)

**3. Row 4, choose the frame.** Can changing the axis and roll orient the connected return components consistently with all forced signs? [Fixed-frame criterion](agents/n6cov7/REVIEW_REQUEST2.md#3-exact-return-locus-orientation-criterion) ([review](agents/n6cov7/review/R2_2026-12-11.md)): in the smallest closed implication preorder, endpoints of original arrows that can return must split into two compact parts exchanged by negation, with no implication from a chosen or forced literal to the negation of any chosen or forced literal. This condition is also sufficient; finitely many connected return components give a finite test. Two loans pin opposite ends of one connected arc family to different sheets: every finite exact-unit restriction passes, one frame fails compact selection despite disjoint forced halos, another frame repairs the same input. Test geometric removal of opposite pins, not longer chains or more [diamond](rounds/R112.md#dimension-6) rolls. Only one input defeating every permitted frame refutes adaptive frame selection.
Window r ∈ [r₀ = 2/7, 3/7]; rows m = 3..7 at r ≤ 1/3, 3/8, 2/5, 5/12, 3/7.

| side | item | status | evidence | Lean | owner |
|---|---|---|---|---|---|
| proof | reduction to contact rows | proved | § Shared | **Lean** (borsuk6_iff_rowsB; R5 FAITHFUL) | lean58 |
| proof | low regime r < r₀(6) (central simplex cones) | proved (Theorem LR) | agents/rows58/LOW.md | **Lean** (LNCone.low_regime) | — |
| proof | K contains a unit regular simplex | proved (Theorem B) | agents/simplex8/proof.md | **Lean** (Reg.reg6; native_decide bb6) | — |
| proof | top row (all 7 contacts near Jung) | qualitatively discharged near Jung (§ Shared, R8, proved); explicit r₁(6) only if it decides an adjoining row | agents/simplex8/ | — | — |
| proof | middle rows | **OPEN** (no rule yet) | — | — | — (complementary lead: middle-row proof bounds) |
| proof | row 3 and row 4 endpoints | row 4 at r = 3/8: 7 parts < √(79/80) on invariant inputs (proved); fan barriers at both endpoints (uni3, n6row4); general inputs: uniform margin ⇔ closed branch cover, proved when noncontacts fit radius 1/2 + ξ (R108); exact good-frame set of the 14-point witness, rank-1/2/centred-3 mixing excluded, F6 pin pool covered by eight frames (R109); all mixed F4 placements fix the anchors; anchor-free circle modules escape in one opposite-axis frame (R110); opposite-axis frame excludes circle + rigid anchors, same-contact triangles and tied hubs; five-edge loan conflict repaired at roll zero (R111); **OPEN** | [R106](rounds/R106.md), [R108](rounds/R108.md) | — | uni3, n6row4, n6cov, n6cov2, n6cov3, n6cov4, n6cov5, symm |
| disproof | barred | Q7/Lemma V/A_α ceilings; K₇ (Theorem B); K₆-covered graphs incl. G[K3], C_n^r (r ≥ 5), vertex-transitive with ω ≥ 6 (Theorem U); Q7-E; Paley(37), Paley(41), six α ≤ 3 circulants; SG(10,2), SG(12,3) (Lemma T) | NOGO.md | — | — |
| disproof | searched, none found | Weyl orbits (40); two-orbit unions B6/D6 (3,047); ℤ⁶ s ≤ 11; D6 s ≤ 10; non-obtuse {0, ±1}⁶ (χ ≤ 7); 300 self-dual cone sets | NOGO.md, certs/ | — | — |
| disproof | open or parked leads | Q11: 8-critical graphs with a rank-≤ 6 realisation (active); gadget compositions (parked); Q6 (parked) | NOGO.md Parked | — | edm6 |

## n = 7 (8 parts)

**4. Q12, direct row-3 cap.** Seek a uniform cap strictly below 23/25 on [317/1125,1/3] for the SNAP⁺ row-4 transfer. [Three-class table](agents/n7M3/REVIEW_REQUEST2.md) ([R2: GAPS — fit provenance only](agents/n7M3/review/R2_2026-12-11.md)): one assignment passes E+D₇+D₁₁+D₆₇ at 346399/500000 (6,105 new cuts). T(112) passes a separate hull check (6,106 with it); both former hits are also cleared. The fit command requests T(112); enforcement in the fitter is unverified. At 433/625, strict hits z124,z110,z109 and w7,w14,z118 reject full (M) for that table; 3,108 unverified cuts are not 3,108 proved failures. Retry D₁₉ plus the mixed triple only with a restriction coupling them across free assignments, not further relabellings of the [prior table](rounds/R112.md#dimension-7). Even full (M) would leave the geometric and compact-transfer obligations.
Window r ∈ [r₀ ≈ 0.2818, 7/16]; rows m = 3..8 at r ≤ 1/3, 3/8, 2/5, 5/12, 3/7, 7/16.

| side | item | status | evidence | Lean | owner |
|---|---|---|---|---|---|
| proof | reduction to contact rows | proved | § Shared | **Lean** (borsuk7_iff_rowsB_sharp; R5 FAITHFUL) | lean58 |
| proof | low regime r < r₀(7) (central simplex cones) | proved (Theorem LR) | agents/rows58/LOW.md | **Lean** (LNLowSharp, sharp) | — |
| proof | K contains a unit regular simplex | proved (Theorem B) | agents/simplex8/proof.md | **Lean** (Reg.reg7; native_decide bb7) | — |
| proof | top row (all 8 contacts near Jung) | qualitatively discharged near Jung (§ Shared, R8, proved); explicit r₁(7) only if it decides an adjoining row | agents/simplex8/ | — | — |
| proof | degenerate parts of rows 4–8 (a contact weight → 0) | proved: SNAP(7), reduce to row m − 1 given a uniform margin 𝒯, δ₀(𝒯) explicit; row 3 has none. Certified margin floors at the row tops: 0.870 / 0.8875 / 0.8975 / 0.8775 / 0.875 (rows 3–7) | agents/snap7/SNAP7.md | — | — |
| proof | middle rows | **OPEN**. Conditional: row 4 ∩ [0.3170, 3/8] ⇐ (A) + a row-3 margin < 0.92 (SNAP⁺, parked) | agents/snap7/SNAP7.md §12 | — | — |
| proof | row 4 ∩ [0.317, 3/8] | ⇐ uniform row-3 cap < 23/25 on [317/1125, 1/3]: SNAP⁺ condition (A) certified (625-split tree), reviewed; row-3 cap **OPEN**; necessary star system (M) at c = 433/625 undecided, relaxations feasible (R108) | agents/n7snap/, agents/n7cap/, agents/n7M/, [R106](rounds/R106.md), [R108](rounds/R108.md) | — | a research track, a research track, n7M |
| disproof | barred | Q7/Lemma V/A_α ceilings; K₈ (Theorem B); K₇-covered graphs (Theorem U); Q7-E; Paley(53), Paley(61); SG(11,2) (Lemma T) | NOGO.md | — | — |
| disproof | searched, none found | Weyl orbits (16); two-orbit unions B7/D7 (3,247); ℤ⁷ s ≤ 7; non-obtuse {0, ±1}⁷ | NOGO.md, certs/ | — | — |
| disproof | open or parked leads | nine-critical K₈-free realisations (complementary lead, no owner); gadget compositions (parked); Q6 (parked) | NOGO.md Parked | — | — |

## n = 8 (9 parts)

**1. Q9, two multi-port components on one input.** At T² = 1 − 10⁻⁷ the 64-, 66- and 68-site unions each admit one full colouring for every pair option. Exact replays reject only the one-change, synchronized-shore and no-swap low-only rules respectively; two layer loans of colour 6 give one common no-swap repair. [Two-path shore criterion and witnesses](agents/q9swap4/REVIEW_REQUEST2.md): [review](agents/q9swap4/review/R3_2026-12-12.md) accepts §2 and the §1 test with the corrected scope. Only active far neighbours of gates are forced to the opposite wing; frozen neighbours enter through their actual colour deletions. Next: pressure two different low colours at one shared layer, or force opposite flips on one actual exterior component; rule out neutral loans before claiming incompatibility. General Q9 remains open. The [28-site parent lemma](rounds/R112.md#dimension-8) transfers incident far edges, not colour choices.
Window r ∈ [r₀ = 5/18, 4/9]; rows m = 3..9 at r ≤ 1/3, 3/8, 2/5, 5/12, 3/7, 7/16, 4/9.

| side | item | status | evidence | Lean | owner |
|---|---|---|---|---|---|
| proof | reduction to contact rows | proved | § Shared | **Lean** (borsuk8_iff_rowsB; R5 FAITHFUL) | lean58 |
| proof | low regime r < r₀(8) (central simplex cones) | proved (Theorem LR) | agents/rows58/LOW.md | **Lean** (LNCone.low_regime) | — |
| proof | K contains a unit regular simplex | proved (Theorem B) | agents/simplex8/proof.md | **Lean** (B8.reg8; native_decide bbo8) | — |
| proof | top row (all 9 contacts near Jung) | qualitatively discharged near Jung (§ Shared, R8, proved). Explicit margin open: the regular 8-simplex is exactly critical (Theorem A(8)); contact simplices 1 % from regular give contact cells of diameter 1.03–1.06 (numerical, nearjung.py); whether the lost K₉ forcing compensates is open | agents/simplex8/ | — | a research track |
| proof | middle rows | **OPEN** (no rule yet) | — | — | — |
| proof | Q9 two-sided; row 4 endpoint | K₈ two-sided extension, squared parts ≤ 1783/1792 (proved); row 4 at r = 3/8 uniform if orbit-closure squared diameter ≤ 65/64 (proved); residual straddlers and general inputs **OPEN** (R108: frozen-neighbour lists barred, 72 points; singleton swaps repair it; batch swaps open; R109: exact batch criterion, one pair repairs all prototype pools, pole bands and compatible fusions, own-or-reserve subclass barred; R110: five-edge fork excluded, locked additions keep one frozen colouring, independent additions repair; free-list lemma open; R111: 60-site witness — neutral loan repair, ≤ 20-prototype quotient, 16 certified tubes, paired K₄ excluded, ≤ 4 extras repair, same-cutoff peeling; arbitrary additions open) | agents/q9strad/, agents/n8row4/, [R106](rounds/R106.md) | — | a research track, a research track, a research track, a research track, a research track, a research track |
| disproof | barred | Q7/Lemma V/A_α ceilings; K₉ (Theorem B); K₈-covered graphs incl. G[K4] (Theorem U); Q7-E; ℂP² and its supersets/unions (R045, Lemma R); n = 8 continua (T2, Lemma S); Paley(61), Paley(73); C7[K4] and Catlin blow-ups (Theorem C); G13[K3] − 2 on spheres (P13); SG(12,2), KG(12,2) (Lemma T) | NOGO.md | — | — |
| disproof | searched, none found | Weyl orbits 26 of 29 (E8 second shell at 120°, 104.48°, 90° budget-exhausted); E8 lattice s ≤ 16; B8/D8 unions partial (R066) | NOGO.md, certs/ | — | — |
| disproof | open or parked leads | K₈-straddling case (Q9, active); near-Jung neighbourhood excluded qualitatively (R8, review pending); H3a (28 vertices, rigidity statement; parked); D7 graph-first (parked) | NOGO.md Parked | — | jung8 |

