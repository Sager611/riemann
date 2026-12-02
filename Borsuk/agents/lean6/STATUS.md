WORKING
2026-12-02 08:30 UTC
Current claim (Lean, native_decide only for the certificate runs): Settle4.borsuk4_iff_open_final : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (7661/20000) — no hypotheses (Borsuk4_Types.lean, 0 errors, 3058 s). r₅ = 759/2000 version (lean4's P7Pow) compiling (Borsuk/.scratch/lean6/Borsuk4_Types_pow.lean, started 07:28 UTC, est. 09:30–10:00 UTC).
Results:
- PROVED (Lean; native_decide axioms P7Chk.cert_ok…, T4Chk.cert_ok…): Settle4.borsuk4_iff_open_final (r₅ = 0.38305), Settle4.T4Rule_final : T4Rule (369/1000), Settle4.T4Cell_369.
- PROVED (Lean, native_decide for the certificate run): Theorem T4, T4Cell_0369 : T4Red.T4Cell (369/1000) (-7/32) (T4Cell_0369.lean; T4_LEAN.md). Reduction (T4Red) and checker soundness (T4Chk.cert_sound): standard axioms.
- PROVED (Lean, standard axioms; Route6.lean): borsuk4_of_types (any r₄, r₅), types_of_borsuk4, borsuk4_iff_open, T4Rule_of_T4Cell, P7Rule_of_P7Cell, P7Rule_of_P7Pow.
- Audit (AUDIT.md): 0 sorry; only the two native_decide axioms beyond standard; trust scan clean for our namespaces; checker falsification test (corrupted data rejected); reviewer R1 FAITHFUL (REVIEW.md).
Files: Borsuk4_Types.lean(.log), audit_Borsuk4_Types.txt, AUDIT.md, REVIEW.md, T4_LEAN.md, T4Cell_0369.lean(.log, .axioms.txt), T4Red.lean(.log), Route6.lean(.log), scripts (build_route, build_t4red, build_t4chk, assemble_final, make_t4cert, t4cert_check, falsify_t4chk, audit6), t4cert.c, cert/.
Next: pow compile → audit → DONE.
