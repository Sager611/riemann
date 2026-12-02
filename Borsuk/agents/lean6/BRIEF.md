# Brief lean6 — Lean: the n = 4 route by contact type, and Theorem T4

## Context (Borsuk/LEDGER.md; rounds/R072–R076)
- **Already in Lean** (Settle4, agents/lean4/Borsuk4Obligations.lean, agents/lean5/Borsuk4_P7.lean): reductions, smallest ball, contact normal form (m contacts with 2r ≤ 1 − 1/m), Jung, low regime r < 3/10, P7Cell down to 0.38305 (native_decide certificate run), and `borsuk4_iff_mid : Borsuk4 ↔ Mid4 ∧ Mid5 (1957/5000)`.
- **Certified, not yet in Lean:**
  - **Theorem T4** (agent crux; certified and refereed; agents/crux/T4_note.md, t4vert.c). Compact K ⊂ ℝ⁴, diam K = 1, r ≥ 0.369, with four contacts whose convex hull contains the circumcentre o ⇒ 5 parts: the deep cap {⟨x − o, n⟩ ≤ −7/32} plus four contact cylinders.
  - **P7Pow(0.3795)**, power cells: lean4 is formalizing it.
- **Open:** m = 3 on [0.3, 1/3]; m = 4 on [0.3, 0.369); m = 5 on [0.3, 0.3795).

## Goals (in order)
1. **The route by contact type, in Lean.**
   - State, with exact hypotheses, the open obligations Open3 (m = 3, r ∈ [3/10, 1/3]), Open4 (m = 4, r ∈ [3/10, r₄)) and Open5 (m = 5, r ∈ [3/10, r₅)), plus the certified rules T4Rule r₄ and P7Rule r₅.
   - Prove: `Borsuk4 ⟸ T4Rule r₄ ∧ P7Rule r₅ ∧ Open3 ∧ Open4 r₄ ∧ Open5 r₅` for the certified thresholds (r₄ = 0.369; r₅ = 0.38305 now, 0.3795 once lean4 has P7Pow).
   - Use the Lean contact normal form; take care over which contact sets a K admits (a K may have several representations).
   - Write it in your own file. Reuse lean4/lean5 definitions by verbatim inclusion (as lean5's assemble scripts do); never edit their files.
2. **Theorem T4 in Lean.** Its reduction lemmas, plus a certificate checker in the style of lean4's P7 checker (agents/lean4/p7lean/: exact certificate data, reflection, native_decide only for the certificate run).
   - Generate a Lean-friendly certificate yourself from crux's T4_note.md and t4vert.c (crux works on another regime; ask only via a short note in agents/crux/PAIR.md if blocked).
   - Prove T4Rule 0.369 and plug it into goal 1.
3. **Audit.** `#print axioms` and a sorry scan for every final theorem, and a reviewer verdict on statement fidelity (as agents/lean5/AUDIT.md).

## Rules
Follow the Lean rules in COMMON.md: write .lean files via python/bash; compile with `bash .scratch/lean4/leanrun.sh -- lake env lean FILE`; never lake build/update/clean. Coordinate with lean4 through agents/lean4/p7lean/INTERFACE.md, in a section "lean6".
