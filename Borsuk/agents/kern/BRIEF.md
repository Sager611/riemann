# Brief kern — n = 4: kernel-checked certificates (remove native_decide from the Lean proof)

## Context
- **Lean proves** `Settle4.borsuk4_iff_open_38_final : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8)` (agents/lean7/src/L7DRFinal.lean, AUDIT.md; build scripts agents/lean7/lk/; earlier pieces agents/lean4/p7lean/, agents/lean6/).
- **Trust:** standard axioms + 103 native_decide certificate evaluations:
  - P7Pow (92,184 leaves);
  - T4Cell (20,526);
  - T4h′ pieces (194,032);
  - DR5Q facts;
  - 15 covers (4,472 boxes);
  - 75 trees (56,615 leaves).
- native_decide trusts the compiler (Lean.ofReduceBool). Whether that counts as "Lean-checked" for settlement is undecided (LEDGER trust levels).

## Goal
Replace native_decide by kernel-checked evaluation for as many of the 103 evaluations as is feasible, ideally all. The final theorem's axioms should then be only propext, Classical.choice and Quot.sound.

## Method (measure first)
1. **Pilot.** Take the smallest certificate (one T4h′ piece, or lean4's P7Cell_1957 with 1,542 leaves).
   - Make the checker kernel-friendly: Nat/Int arithmetic (the kernel accelerates Nat literals with GMP), no Float, structural recursion or fuel instead of well-founded recursion, data as literals.
   - Prove `checker data = true` by `decide +kernel` or `rfl`.
   - Measure kernel time and memory.
2. **Extrapolate** from measured numbers only. Then decide which certificates are feasible: in parallel modules on the AWS box (lean7 installed Lean 4.35 + the Mathlib cache at ~/l7lean; `bash Borsuk/.scratch/aws_run.sh`), or locally via `.scratch/lean4/leanrun.sh`.
3. **Convert, rebuild, and report the final axiom list.** Get a fresh reviewer verdict that the statement is unchanged.

## Rules
- Locally never run `lake build`, `lake update` or `lake clean`, and never touch .lake.
- Write .lean files with python or bash.
- Generated files over 5 MB go to Borsuk/.scratch/kern/ (gitignored).
- Never commit.
