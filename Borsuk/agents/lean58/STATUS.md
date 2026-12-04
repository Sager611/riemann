WORKING
2026-12-04 12:50 UTC
Claim: Lean frame for n = 5..8 (dimension-generic): Borsuk(n) ⟺ explicit contact rows, low regime discharged.
RESULTS (all Lean 4 + Mathlib, no sorry, #print axioms = propext, Classical.choice, Quot.sound; files Borsuk/agents/lean58/src/):
 - LNBasic.lean: BorsukN n (bounded K, diam K > 0, n+1 parts of smaller diameter); borsukN_iff_unit (scaling+closure);
   exists_minBall; centerInHull; jung_identity/jung_bound; contact_normal_form (m ≤ n+1 aff. indep. contacts,
   2R² ≤ 1 − 1/m); jung (R² ≤ n/(2(n+1))); jung_eq (R² ≥ n/(2(n+1)) ⇒ K ⊇ unit regular simplex).
 - LNRows.lean: ContactRep, RowOn n m S (minimal contact number m, R² ∈ S), RuleOn, LowRegime, RegSplit (Theorem B as a
   Prop), Rows/RowsB; borsukN_iff_rows_of_low, borsukN_iff_rowsB_of_low; FiniteMargin bridge rowOn_of_fin/ruleOn_of_fin;
   splits_finset_iff (finite set splits ⟺ unit-distance graph (n+1)-colourable); not_borsukN_of_finset,
   not_borsukN_of_no_partition (disproof forms, match lean_cert.py output); plug-in rules rule_of_contactCell
   (ContactCellN n r₀ → RuleOn n (n+1) [r₀,∞)) and rule_of_capCyl (CapCylN n r₀ C → RuleOn n n [r₀,∞)).
 - LNCone.lean: Cone.low_regime : LowRegime n ((n+2)/(4(n+1))) for all n ≥ 1 (explicit regular-simplex frame, tight-frame
   identity, SOS-type inequality). Sharp for even n; odd n uses 7/24 (n=5) and 9/32 (n=7) instead of the sharp cone
   values 0.29289, 0.28175 (pending rows58's odd-n note).
 - LNMain.lean: borsukN_iff_rows (n ≥ 1), borsukN_iff_rowsB (given RegSplit n), and explicit
   borsuk5_iff_rows : BorsukN 5 ↔ RowOn 5 3 [7/24,1/3] ∧ RowOn 5 4 [7/24,3/8] ∧ RowOn 5 5 [7/24,2/5] ∧ RowOn 5 6 [7/24,5/12],
   borsuk6_iff_rows (r₀ = 2/7, m = 3..7), borsuk7_iff_rows (9/32, m = 3..8), borsuk8_iff_rows (5/18, m = 3..9).
Build: bash Borsuk/agents/lean58/build.sh MOD (order LNBasic, LNRows, LNCone, LNMain; ≈ 60–90 s, ≤ 2.5 GB each).
GATE (orchestrator review 2026-12-04_1212) acknowledged: formalise only proved inputs (reductions, Theorem B + certificates,
FiniteMargin for general n); r₀(n) only after rows58's LOW.md has a reviewer verdict; no speculative rows.
 Compliance: (i) no unverified paper input is used anywhere; (ii) Cone.low_regime is a self-contained Lean proof (standard axioms)
 of a weaker-or-equal threshold (n+2)/(4(n+1)); rows58's candidate r₀(n) (sharp odd values) is NOT formalised and waits for LOW.md
 + verdict; (iii) Rows/RowsB are the exact Lean decomposition (an iff), not claims about any row; ContactCellN / CapCylN are
 interface Props (targets), no instance is claimed. If the orchestrator prefers, LNMain can state the rows above any proved
 LowRegime n r₀ (borsukN_iff_rows_of_low) without fixing r₀.
Next: reviewer (statement fidelity of the frame); Theorem B (RegSplit n) for n = 5..7 (Theorem A reduction + Φ_n checker),
then n = 8.
Stop triggers: unchanged (Theorem A reduction compiled by 2026-12-05 18:00 UTC, else ship with RegSplit as named hypothesis).


