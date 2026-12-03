# Borsuk n = 4 — dependency ledger

The single source for what a proof of n = 4 still needs (review 2026-12-02_0420, CHANGE 4). Updated by the orchestrator; last update 2026-12-03 22:09 UTC.

**Trust levels:** Lean (standard axioms) > Lean with native_decide (one compiler-trusted certificate run; certificates also checked exactly in Python) > certified (exact or interval computation, script, reviewer) > proved on paper (fresh reviewer) > numerical.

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
| m = 5, r ∈ [3/8, 0.3795), deep rest DR(r) | configuration-dependent power diagrams (ExPowDR): Lemma Δ (Σs ≤ 205/277) + dr5 certificates (Σs ≥ D″) | **certified + proved** (two exact checkers; reviewer) | agents/dr5/COVERAGE.md, CERT_SUMMARY.md | **Lean** (native_decide certificate runs): Settle4.band5 (agents/lean7/src/L7DRFinal.lean) | — |
| m = 5, r ∈ [0.3, 0.3795), dist(o, ∂Δ) < δ₀(𝒯) | homothety onto 3-/4-contact sets (Lemma SNAP) | proved, reviewed; conditional on a uniform margin 𝒯 for Open3/Open4 (δ₀ = 0.1359 / 0.0684 / 0.0412 for 𝒯 ≤ 0.90 / 0.95 / 0.97); complete reduction dead (needs 𝒯 ≤ 0.887, but certified T* ≥ 0.902793) | agents/low5/SNAP.md | — | — |
| m = 5, r_B ≈ 0.374494 ≤ r ≤ 3/8 | dr5 band-B power diagrams + Lemmas R′, P | certified + proved (open5 re-run, ref_check; reviewer NO GAPS) | agents/open5/BANDB.md | — | — |
| m = 5, r ∈ (0.301, r_B), all other cases | set-dependent rotations only (numerical) | **OPEN** (power diagrams dead to 0.3705, PowK; canonical fan selections dead, Theorem EQ; aligned fan + per-K apex refuted on [0.345, 0.3705], R092; margin ceiling 9.723 % near 1/3) | agents/open5/NOTE.md, agents/open5b/ | — (crit5 DONE: no forced reducible configuration, Theorem NR; R097) |
| m = 4, r ∈ [0.3, 0.365) | — | **OPEN** (contact-dependent power diagrams fail numerically below ≈ 0.355–0.36) | — | — | — (capture2 DONE: VF chords harmless to 0.3121; missing coupled balanced estimate; R097) |
| m = 3, r = 1/3, finite K satisfying TRI2 (or bulge-free, or shallow bulges) | Theorem R / S120 / D3E | proved, reviewed; TRI2 does not always hold (Lemma X false, exact 435-point set) | agents/crux/S120_note.md, agents/open3/LEMMA_X_FALSE.md | — | — |
| m = 3, r ∈ [0.3, 1/3] | — | **OPEN: the crux.** Needs a uniform margin T < 1 for finite sets (compactness principle); χ_f ≤ 5 at r = 1/3 | agents/open3/CRUX_AFTER_X.md | — | — (open3b DONE: PLE(1/4, 0.999) candidate, C1 certified on the row, patch tools only at r = 1/3; R097) |

**Bridges.** Each open row needs either a Lean proof or a certificate with a Lean checker. Done (t4dep, R092): `Settle4.borsuk4_iff_open_365 : Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8)`, no hypotheses; trust = standard axioms + 133 native_decide certificate evaluations (lean7's 103 + t4dep's 30). Earlier: lean7's Open4 (369/1000) (R087), lean6's Open5 (759/2000) (R079).

**Kernel-only checking** (agents/kern/KERNEL_PILOT.md, measured): feasible for 12 of the 103 native_decide evaluations (≈ 28 CPU-h, 0.33 s/leaf on AWS); DR trees need a finished bridge; DR covers need a structured checker. Paused until required.

**Compactness principle** (proved, agents/open3/CRUX_AFTER_X.md §4): each Open row ⟺ there is T < 1 such that every finite set in the row has a 5-colouring with all monochromatic pairs ≤ T apart. Exact finite colourability never suffices alone. The sufficient direction is in Lean with standard axioms: `open3_of_fin`, `open4_of_fin`, `open5_of_fin` (agents/crux3/lean/FiniteMargin.lean).

**Tools (proved unless marked):**
- **Lemma UB (central simplex fans, union bound; agents/open3b/UB.md, ROW.md)**: E_1(X) < 1 ⇒ X splits; UB(1) on a row ⇒ uniform margin ⇒ the row (FiniteMargin). Theorem E: E_1 = 0 at r = 0.3, so every row holds on [0.3, 0.3 + δ] (δ not explicit). Numerically E(0.999) ≤ 0.38 / 0.72 / 0.894 on Open3 / Open4 / Open5 bottom. Rigorous contact-free UB(1) proved only to r ≤ 0.301 (ub); local and capacity-only routes barred at 1/3 (R085, R088); parked (agents ub, cap, ub38 DONE).
- Theorem NM / NFR (agents/normal4/SINGULAR.md): splitting ⟺ positive normal margin ε(K), lower semicontinuous; infinite singular closures are no separate obligation.
- Theorem SR (any n): a constant-width body splits iff the closure of its singular set does; Theorem FS: finite singular sets ⇒ colouring of their diameter graph (agents/crux/SR_note.md, FS_note.md). These are the compact bridge for finite-only results.
- Theorem E, virtual-edge colouring: a counterexample is tight on its circumsphere (agents/cex4/thmE.md).
- cex4 barriers B1–B6: K₃-free diameter graph for r < 1/3, K₄-free for r < 3/8; fractional χ ≤ 5 for r ≤ 0.32978.
- crux3 L1–L9: the difficulty sits in the normal cones of vertices near the circumsphere.
- graph Λ, Λ′: link lemmas.
- Spherical subcase (agent sph): open only for diametral angles in (117.25°, 131.81°), strongly self-dual sets.

**Barriers:**
- Reducibility lemmas (far-degree ≤ 4, nested pairs, non-Gallai, Kempe) cannot give Open5: Theorem NR / Theorem K (agents/crit5/).
- Balanced (near-rigid) capture, used by every union bound so far, fails for r ≥ (4 − √6)/5 ≈ 0.3101 (Proposition VF: unbalanced vertex–facet chords; ≈ 30 % of bad cells on Open4 adversaries) — a two-family capture analysis is needed (agents/chords4/LAYER.md).
- Open4 margins ≤ 12 % at both ends of the row (Θ6, Θ7, DRAT; agents/crux3/). Spherical crux: tube capacity ∫_H (a₀ + a₂κ₁κ₂) ≤ 2π² (equality at the star) proved, but no capacity-only bound gives UB(1) (B-SMALL; agents/cap/SPHERICAL.md).
- Local union bounds for central fans (Lemma-M conditioning, Lemma-K coverings, Fubini/Markov) cannot prove UB(1) at r = 1/3; a global capacity inequality is needed (agents/ub/MACHINERY.md §3, §7; agent cap).
- Four-contact crux (r = 1/3, regular contacts): no fixed rule has margin ≥ 5.001 % (B95, 1,200 exact points, DRAT); colourings of fixed sign classes fail (K6, SQ/SQ′ false) (agents/crux3/).
- Any Open3 rule has margin ≥ 0.902793 at r = 1/3 (certified, 46 exact points, DRAT; agents/cex4). C15* (15 exact points): fat-contact barrier 0.2989 and quarter rules with slack < 2.26 % (agents/open3b/BARRIERS.md). Fixed normal-space families are dominated by fixed position rules (agents/normal4/FIXED_FAMILY.md).
- Counting route in ℝ⁴: sets with α ≤ 3 and ω ≤ 3 have ≤ 15 points (Corollary K4F, computer-assisted), so counting-type counterexamples contain a unit regular tetrahedron; Γ19 is not a diameter graph in ℝ⁵ (Theorem Γ).
- Paley(17) is not a diameter subgraph in ℝ⁴ (Theorem P, degree-4 Positivstellensatz certificate, agents/graph/notes/I_paley17.md).
- At the regular four-contact configuration (r = 1/3), every T_d-equivariant 5-cover fails (≥ 1.009, DRAT; agents/crux3).
- Contact cells fail below 0.3807 (Lean: not_P7Cell_3807).
- β₅(Ω₅(P″)) ≥ 0.96999 at a rational R5 configuration (DRAT).
- Outer bodies: β₅(H(u)) ≥ 0.985 and ≥ 0.990 (DRAT, R006, R040).
- No contact-cell rule works when a contact weight can vanish (r ≤ 3/8).
