# AUDIT — Borsuk(4) by contact type with Theorem T4 and the five-contact rule (agent lean6, 2026-12-02)

## Result
| file | r₅ | statement | compile | axioms beyond propext, Classical.choice, Quot.sound |
|---|---|---|---|---|
| Borsuk4_Types.lean (4,622 lines, 4.1 MB) | 7661/20000 (P7Cell) | `Settle4.borsuk4_iff_open_final : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (7661/20000)` | 0 errors, 3058 s, 3.26 GB | P7Chk.cert_ok._native.native_decide.ax_1_1, T4Chk.cert_ok._native.native_decide.ax_1_1 |
| Borsuk/.scratch/lean6/Borsuk4_Types_pow.lean (10.3 MB, gitignored; regenerate: `assemble_final.py pow ../../.scratch/lean6/Borsuk4_Types_pow.lean`) | 759/2000 (P7Pow, β = 1/4) | `… ∧ Open5 (759/2000)` | 0 errors, 5622 s, 3.05 GB | P7Chk.certP_ok._native.native_decide.ax_1_1, T4Chk.cert_ok._native.native_decide.ax_1_1 |

Elaborated (logs): Settle4.T4Cell_369 : Settle4.T4Cell (369 / 1000) (-7 / 32); Settle4.T4Rule_final : Settle4.T4Rule (369 / 1000); Settle4.P7Rule_final : Settle4.P7Rule (7661 / 20000), resp. Settle4.P7Rule (759 / 2000); Settle4.borsuk4_iff_open_final : Settle4.Borsuk4 ↔ Settle4.Open3 ∧ Settle4.Open4 (369 / 1000) ∧ Settle4.Open5 (759 / 2000) (pow file) and … Open5 (7661 / 20000) (cell file). Remaining hypotheses: none; the open mathematics is exactly Open3 ∧ Open4 (369/1000) ∧ Open5 r₅.

## Construction (assemble_final.py; all inputs verbatim)
Route6.lean = lean4 Borsuk4Obligations.lean + lean4 obl/pow_route.txt + lean6 route_part.txt; + lean4 p7lean/P7Cell_38305.lean (or P7Pow_3795.lean); + lean6 T4Cell_0369.lean (T4Red + T4Chk + certificate); + glue (T4Cell/P7Cell/P7Pow identified by definitional unfolding: identical text over the same E) + audit block (#check/#print/trust scan).

## Checks
- **Sorries:** 0 in code (audit6.py: comments and strings stripped); sorryAx in no axiom list.
- **Code scan** (audit_Borsuk4_Types.txt, audit_Borsuk4_Types_pow.txt): axiom declarations 0; native_decide 2 (P7Chk.cert_ok or certP_ok, T4Chk.cert_ok); ofReduceBool/trustCompiler 0; implemented_by/extern 0; unsafe/opaque/partial 0; notation/macro/syntax/elab 0; attribute 0; set_option 2 / 4 (lean4's maxRecDepth/maxHeartbeats on its key-identity lemmas); instance 1 (lean4's Decidable x.nonneg); "csimp" 2 = words inside the audit block's #eval (no attribute).
- **Text identity** (audit6.py): Settle4 vs T4Red capBody, cylBody, T4Cell, E identical; Settle4 vs P7Red contactCell, P7Cell identical (pow file: also Dp, powerCell, P7Pow).
- **native_decide trust scan** (in each compiled file, roots = constants of both axiom statements): cell 6,708 / pow 7,021 reachable constants; implemented_by 11, extern 108 (roots String, ByteArray, UInt8/32/64, USize, Nat, Int, Array, Char, System, panicCore, mixHash), csimp 40 / 44 (core tail-recursive versions such as List.filterTR, Mathlib compile_inductive recursors; their theorems use only standard axioms), unsafe 14 (core Lean.Name overrides, unsafeCast, lcProof, Array *Unsafe loops); none in T4Chk, T4Red, P7Chk, P7Red, Settle4. Extra trust = standard native_decide base (Lean compiler + runtime, GMP).
- **Checker falsification** (T4Chk_falsify.lean, falsify_t4chk.py): treeOK on the face (cap, axis 3, −1): true data → true; θ₀ × 16 in one leaf → false; +1 on one z-multiplier → false; whole face as one leaf → false.
- **Exact re-check outside Lean:** t4cert_check.py (Python, gmpy2 rationals, same semantics): 20,526 leaves OK, worst −2.11·10⁻⁶.
- **Statement fidelity:** fresh reviewer, FAITHFUL, no blocking issue (REVIEW.md R1).

## Linkage
Lean v4.35.0-rc2, Mathlib 065356127b1dc0016f66b7283ce0ce2c4055aa55. sha256[:16]: Borsuk4_Types.lean 9101185e4cb12cfe; Route6.lean e74b7687fc18fdd1; T4Cell_0369.lean c8a6d65cd6a5cf8b; T4Red.lean 7f07700a5b031d1b; lean4 Borsuk4Obligations.lean 6678924a11460443; lean4 obl/pow_route.txt 615ff865c3329afb; lean4 P7Cell_38305.lean 1e154b48d15181a5; lean4 P7Pow_3795.lean 3211e9fe9c0ef7c8; certificate t4cert_0369.txt ededfcc9140f2f21; Borsuk4_Types_pow.lean a9ba9c57bbe37b69. Axioms, #check/#print and the trust scan come from the same compile of each file.

## Open trust gap
The two native_decide axioms (certificate runs, compiler-trusted, not kernel-checked), as in lean4/lean5's AUDIT.md.

## Reproduce (repo root)
```
uv run --no-project python Borsuk/agents/lean6/build_route.py
uv run --no-project python Borsuk/agents/lean6/build_t4red.py
uv run --no-project python Borsuk/agents/lean6/build_t4chk.py Borsuk/.scratch/t4cert_0369.txt T4Cell_0369.lean   # certificate: T4_LEAN.md
uv run --no-project python Borsuk/agents/lean6/assemble_final.py cell
bash .scratch/lean4/leanrun.sh -- lake env lean Borsuk/agents/lean6/Borsuk4_Types.lean > Borsuk/agents/lean6/Borsuk4_Types.log 2>&1
uv run --no-project python Borsuk/agents/lean6/audit6.py Borsuk/agents/lean6/Borsuk4_Types.lean Borsuk/agents/lean6/Borsuk4_Types.log
```
