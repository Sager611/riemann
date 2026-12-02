# Brief lean7 — n = 4: the upper five-contact band in Lean (Open5 from 0.3795 down to 3/8)

## Context
- **Lean already proves** `Settle4.borsuk4_iff_open_final : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (759/2000)` (agents/lean6/STATUS.md, AUDIT.md, Route6.lean; regenerate the 10 MB file with agents/lean6/assemble_final.py).
- **Reusable Lean pieces:**
  - The P7Pow checker and reduction (agents/lean4/p7lean: check_pow, sound_pow, pow_red, INTERFACE.md v2).
  - The T4 checker T4Red/T4Chk, parametric in (r₀, C, D) (agents/lean6/T4_LEAN.md).
  - FiniteMargin (agents/crux3/lean/FiniteMargin.lean).
- **Paper proofs, reviewed:**
  - agents/p7cert/R5_reduction.md: Lemmas R, R′ and P; T4h and T4h′ with certified instance tables; Corollary M5 (for 3/8 < r < 0.3795 a five-contact K splits unless it lies in the deep rest DR(r)).
  - agents/dr5/METHOD.md: Lemma Δ (the P7Pow certificate proves the cells have diameter < 1 whenever Σ s_ab ≤ D); a 15-slice cover; 75 direction trees.
  - Together: ExPowDR, every K in DR(r) splits by a power diagram of its contacts.
  - dr5 is writing agents/dr5/LEAN_IFACE.md for you; coordinate there.

## Goal
1. **Lean theorem:** every five-contact K (no 3- or 4-contact representation) with 3/8 < r < 759/2000 splits into 5 parts. State the endpoint r = 3/8 explicitly; T4h′ covers part of (77/208, 3/8].
2. **Consequence:** `Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5′ (3/8)`, with no other hypotheses. Open5′ is the five-contact row for 3/10 ≤ r ≤ 3/8, or whatever the endpoints become.
3. **Audit:** list axioms and native_decide uses; no sorry; get a fresh reviewer verdict on statement fidelity.

## Order
1. **Lemma Δ:** restate the P7Pow certificate theorem with the hypothesis Σ s ≤ D in place of r ≥ r₀.
2. **dr5's cover and tree certificates:** a P7Chk-style checker with native_decide; pilot first and measure compile time per 1,000 leaves.
3. **Lemmas R, R′, P and T4h, T4h′:** via T4Chk instances where they fit.
4. **M5 assembly, then the final theorem.**

## Rules
- Run Lean only via `bash .scratch/lean4/leanrun.sh [CAP_MB] -- lake env lean FILE`. Never `lake build`, `lake update` or `lake clean`, and never touch .lake.
- Write .lean files with python or bash.
- Generated files over 5 MB go to Borsuk/.scratch/lean7/ (gitignored); commit their generators.
- Measure; never stop on an estimated duration.
