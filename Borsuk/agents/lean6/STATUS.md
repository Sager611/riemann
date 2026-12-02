WORKING
2026-12-02 07:30 UTC
Current claim: Theorem T4 PROVED IN LEAN (native_decide for the certificate run): T4Cell_0369 : T4Red.T4Cell (369/1000) (-7/32). Goal 1 done. Final assembly Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (7661/20000) (no hypotheses) compiling (started 07:26 UTC, est. 45 min).
Results:
- PROVED (Lean; T4Cell_0369.lean = T4Red + T4Chk + certificate, 1807 s, 2.86 GB, 0 errors, no sorry): T4Cell_0369 : T4Red.T4Cell (369/1000) (-7/32). Axioms: propext, Classical.choice, Quot.sound + T4Chk.cert_ok._native.native_decide.ax_1_1 (certificate run, compiler-trusted, as lean4's P7). Reduction T4Red.T4Cell_of_cover and checker soundness T4Chk.cert_sound: standard axioms only.
- PROVED (Lean, standard axioms; Route6.lean = lean4 Borsuk4Obligations.lean + lean4 obl/pow_route.txt verbatim + route_part.txt; 128 s): Settle4.borsuk4_of_types (any r₄, r₅): T4Rule r₄ → P7Rule r₅ → Open3 → Open4 r₄ → Open5 r₅ → Borsuk4; types_of_borsuk4; borsuk4_iff_open; T4Rule_of_T4Cell; P7Rule_of_P7Cell; P7Rule_of_P7Pow; borsuk4_iff_open_cert; borsuk4_iff_open_pow.
  Obligations: ContactRep K c R m (m affinely independent contacts of K on S(c,R), positive weights); Open3 (m = 3, 3/10 ≤ r ≤ 1/3); Open4 r₄ (m = 4, no 3-rep, 3/10 ≤ r < r₄); Open5 r₅ (m = 5, no 3- or 4-rep, 3/10 ≤ r < r₅). The route sends K to its smallest contact type.
- Reviewer R1 (statement fidelity of the route and T4Cell): FAITHFUL, no blocking issue (REVIEW.md).
- CERTIFIED (exact): T4 certificate (t4cert.c = crux t4vert.c + dyadic multipliers; 20,526 leaves); t4cert_check.py exact re-check OK.
Files: T4Cell_0369.lean(.log, .axioms.txt), T4Red.lean(.log), T4Chk_test.lean(.log), Route6.lean(.log), Borsuk4_Types.lean (compiling), REVIEW.md, T4_LEAN_PLAN.md, build/assemble scripts, t4cert.c, t4cert_check.py, audit6.py.
Next: Borsuk4_Types compile → audit (audit6.py + trust scan) → AUDIT.md; P7Pow (0.3795) variant when lean4's P7Pow_3795.lean compiles (assemble_final.py pow).
