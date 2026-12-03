# R3 — Lean proof of T4Rule (365/1000) (fresh reviewer subagent, 2026-12-03 ~05:35 UTC; recorded by t4dep)

Scope: statement faithfulness and hidden hypotheses of lean/T4PFinal.lean, lean/T4PAsm.lean (T4Rule_of_cones), lean/T4PChk.lean
(ConeGood, cone_sound); forbidden tokens in lean/*.lean. Evidence given inline: #print axioms outputs, build logs (rc=0, no sorry).

OVERALL: NO GAPS

(1) T4PFinal.lean proves Settle4.T4Rule (365/1000) and Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8) without extra
    hypotheses. Compared with L7DRFinal.lean:228, only the Open4 threshold changes; it bounds R², not R.
(2) T4PAsm.lean: T4Rule_of_cones takes only ∀ c : Fin 30, ∃ C : Cone, ConeGood (chT c) (rkT c) C and concludes
    Settle4.T4Rule (365/1000). T4PFinal.lean discharges all 30 cases via cone_sound.
(3) T4PChk: ConeGood contains one finite inverse identity and five real-valued conditions; cone_sound constructs every field
    from coneOK ch rk C = true; no geometric condition is assumed separately.
(4) No axiom/sorry/admit/unsafe/implemented_by/extern/debug option in the .lean files. T4Rule_365 trusts the 30 native_decide
    checks alongside propext, Classical.choice, Quot.sound; the route also inherits lean7's native checks.
