# Borsuk n = 4 — dependency ledger

The single source for what a proof of n = 4 still needs (review 2026-12-02_0420, CHANGE 4). Updated by the orchestrator; last update 2026-12-02 08:24 UTC.

**Trust levels:** Lean (standard axioms) > Lean with native_decide (one compiler-trusted certificate run; certificates also checked exactly in Python) > certified (exact or interval computation, script, reviewer) > proved on paper (fresh reviewer) > numerical.

**Statement** (Lean, Settle4.Borsuk4): every bounded K ⊂ ℝ⁴ with diam K > 0 splits into 5 parts of smaller diameter.

**Reductions** (Lean, agents/lean4/Borsuk4Obligations.lean):
- scaling and closure give compact K with diam K = 1;
- K has a smallest enclosing ball B(o, √r), and r ≤ 2/5 (Jung);
- contact normal form: o is a convex combination with positive weights of m affinely independent contacts, with 2r ≤ 1 − 1/m. So m ≥ 3 for r > 1/4, m ≥ 4 for r > 1/3, and m = 5 for r > 3/8.

| regime | rule | status | evidence | Lean | owner |
|---|---|---|---|---|---|
| r < 3/10, any m | central simplex cones | proved | — | **Lean** (BorsukCone.low_regime) | — |
| K contains a unit regular simplex (r = 2/5) | nearest-vertex cells | proved | — | **Lean** (BorsukREG.reg_corollary) | — |
| m = 5, r ≥ 0.38305 | contact cells (P7Cell) | certified: two implementations, audited, no gap | agents/p7cert/LEAN_CERT.md; audit agents/simplex8/audit_p7.md | **Lean** (native_decide for the certificate run): agents/lean4/p7lean/P7Cell_38305.lean; end to end with borsuk4_iff_mid: agents/lean5/Borsuk4_P7.lean | — |
| m = 5, r ≥ 0.3795 | power cells, weights ¼ (P7Pow) | certified; method reviewed | agents/p7cert/pow_cert_0.3795.txt | **Lean** (native_decide certificate run): agents/lean4/p7lean/P7Pow_3795.lean; Borsuk4 ↔ Mid4 ∧ Mid5(0.3795): Borsuk4_Pow.lean | — |
| m = 4, r ≥ 0.369 | deep cap + 4 contact cylinders (T4) | certified and refereed | agents/crux/T4_note.md, t4vert.c | **Lean** (native_decide certificate run): agents/lean6/T4Cell_0369.lean | — |
| m = 5, r ∈ (3/8, 0.38305], λ_min ≤ 0.0915 or split apex | T4h (cap + 4 cylinders on the other contacts) | proved, exact dyadic certificate, reviewed | agents/p7cert/R5_reduction.md | — | — |
| m = 5, r ∈ (77/208, 3/8], λ_min ≤ λ*(r) | T4h′ | proved, reviewed | agents/p7cert/ | — | — |
| m = 5, r ∈ (3/8, 0.3795), outside the deep rest DR(r) | T4h / T4h′ via Lemma P (Corollary M5) | proved, reviewed, exact certificates | agents/p7cert/R5_reduction.md | — | — |
| m = 5, r ∈ (3/8, 0.3795), deep rest DR(r) | power cells (PowDR) | **OPEN** (numerically ≤ 0.9987) | — | — | p7cert |
| m = 5, r ∈ [0.3, 3/8], all other cases | — | **OPEN** | — | — | p7cert |
| m = 4, r ∈ [0.3, 0.369) | — | **OPEN** | — | — | crux3 |
| m = 3, r = 1/3, finite K satisfying TRI2 (or bulge-free) | Theorem R / S120 | proved, reviewed | agents/crux/S120_note.md | — | — |
| m = 3, r ∈ [0.3, 1/3] | — | **OPEN: the crux** (Lemma X / TRI2 numerically always true; infinite singular closures) | — | — | open3 + cex4 |

**Bridges.** Each open row needs either a Lean proof or a certificate with a Lean checker. The Lean route by contact type is done: agents/lean6/Route6.lean, borsuk4_of_types (Open3 ∧ Open4 r₄ ∧ Open5 r₅ with T4Rule, P7Rule).

**Tools (proved unless marked):**
- Theorem SR (any n): a constant-width body splits iff the closure of its singular set does; Theorem FS: finite singular sets ⇒ colouring of their diameter graph (agents/crux/SR_note.md, FS_note.md). These are the compact bridge for finite-only results.
- Theorem E, virtual-edge colouring: a counterexample is tight on its circumsphere (agents/cex4/thmE.md).
- cex4 barriers B1–B6: K₃-free diameter graph for r < 1/3, K₄-free for r < 3/8; fractional χ ≤ 5 for r ≤ 0.32978.
- crux3 L1–L9: the difficulty sits in the normal cones of vertices near the circumsphere.
- graph Λ, Λ′: link lemmas.
- Spherical subcase (agent sph): open only for diametral angles in (117.25°, 131.81°), strongly self-dual sets.

**Barriers:**
- Counting route in ℝ⁴: sets with α ≤ 3 and ω ≤ 3 have ≤ 15 points (Corollary K4F, computer-assisted), so counting-type counterexamples contain a unit regular tetrahedron; Γ19 is not a diameter graph in ℝ⁵ (Theorem Γ).
- Paley(17) is not a diameter subgraph in ℝ⁴ (Theorem P, degree-4 Positivstellensatz certificate, agents/graph/notes/I_paley17.md).
- At the regular four-contact configuration (r = 1/3), every T_d-equivariant 5-cover fails (≥ 1.009, DRAT; agents/crux3).
- Contact cells fail below 0.3807 (Lean: not_P7Cell_3807).
- β₅(Ω₅(P″)) ≥ 0.96999 at a rational R5 configuration (DRAT).
- Outer bodies: β₅(H(u)) ≥ 0.985 and ≥ 0.990 (DRAT, R006, R040).
- No contact-cell rule works when a contact weight can vanish (r ≤ 3/8).
