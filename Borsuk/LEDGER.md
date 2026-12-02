# Borsuk n = 4 — dependency ledger

The single source for what a proof of n = 4 still needs (review 2026-12-02_0420, CHANGE 4). Updated by the orchestrator; last update 2026-12-02 05:33 UTC.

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
| m = 5, r ≥ 0.3795 | power cells, weights ¼ (P7Pow) | certified; method reviewed | agents/p7cert/pow_cert_0.3795.txt | in progress | lean4 |
| m = 4, r ≥ 0.369 | deep cap + 4 contact cylinders (T4) | certified and refereed | agents/crux/T4_note.md, t4vert.c | — | — |
| m = 5, r ∈ [0.3, 0.3795) | — | **OPEN** | — | — | p7cert |
| m = 4, r ∈ [0.3, 0.369) | — | **OPEN** | — | — | crux3 |
| m = 3, r ∈ [0.3, 1/3] | — | **OPEN: the crux** | — | — | crux + cex4 |

**Bridges.** Each open row needs either a Lean proof or a certificate with a Lean checker. The Lean route theorem must be restated by contact type (today it is Mid4 ∧ Mid5, split by r).

**Tools (proved unless marked):**
- Theorem E, virtual-edge colouring: a counterexample is tight on its circumsphere (agents/cex4/thmE.md).
- cex4 barriers B1–B6: K₃-free diameter graph for r < 1/3, K₄-free for r < 3/8; fractional χ ≤ 5 for r ≤ 0.32978.
- crux3 L1–L9: the difficulty sits in the normal cones of vertices near the circumsphere.
- graph Λ, Λ′: link lemmas.
- Spherical subcase (agent sph): open only for diametral angles in (117.25°, 131.81°), strongly self-dual sets.

**Barriers:**
- Contact cells fail below 0.3807 (Lean: not_P7Cell_3807).
- β₅(Ω₅(P″)) ≥ 0.96999 at a rational R5 configuration (DRAT).
- Outer bodies: β₅(H(u)) ≥ 0.985 and ≥ 0.990 (DRAT, R006, R040).
- No contact-cell rule works when a contact weight can vanish (r ≤ 3/8).
