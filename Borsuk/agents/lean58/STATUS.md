WORKING
2026-12-04 15:21 UTC
Claim (all PROVED in Lean 4 + Mathlib, no sorry; trust per theorem in AXIOMS.txt): for n = 5..8,
 Borsuk(n) ⟺ explicit contact rows on [r₀(n), (m−1)/(2m)], m = 3..n (closed) and m = n+1 on [r₀(n), n/(2(n+1))) (Jung point
 removed by Theorem B), with r₀(5) = (2−√2)/2, r₀(6) = 2/7, r₀(7) = (5−√15)/4, r₀(8) = 5/18 (rows58 LOW.md values).
 Trust: standard axioms + 4 native_decide certificate runs (bb5, bb6, bb7: Lemma Φ(5,6,7); bbo8: Lemma Φ(8) outside B*).
GATE (review 2026-12-04_1212): only proved inputs (reductions, Theorem B + certificates, FiniteMargin, LOW.md after its two
 reviews). No rows formalised; ContactCellN/CapCylN are interfaces with no instance claimed.
RESULTS (Borsuk/agents/lean58/src/, 4376 lines, 16 modules):
 Standard axioms only:
 - LNBasic: BorsukN n; borsukN_iff_unit; exists_minBall; centerInHull; contact_normal_form (m ≤ n+1, 2R² ≤ 1 − 1/m); jung; jung_eq.
 - LNRows: ContactRep, RowOn, RuleOn, LowRegime, RegSplit, Rows/RowsB; borsukN_iff_rows_of_low / borsukN_iff_rowsB_of_low;
   FiniteMargin bridge rowOn_of_fin / ruleOn_of_fin (general n); splits_finset_iff; not_borsukN_of_finset /
   not_borsukN_of_no_partition; interfaces ContactCellN / CapCylN (+ rule_of_contactCell / rule_of_capCyl).
 - LNCone: Cone.low_regime : LowRegime n ((n+2)/(4(n+1))) (LOW.md §4; = r₀ for even n). LNMain: borsuk{5..8}_iff_rows.
 - LNLowOdd: copos (Theorem LR's copositivity, KKT proof: k l ≤ c²(k+1)(l+1) ∀ k+l ≤ n ⇒ G_c ≥ 0 on ℝⁿ₊×ℝⁿ₊).
 - LNLowSharp: low_regime_c (LowRegime n (1/(2(1+c)))), low5_sharp (2−√2)/2, low7_sharp (5−√15)/4 (sufficiency at LOW.md's
   optimal cone constant; optimality not formalised).
 - LNThmA (generic n): Theorem A from Lemma Φ_n; LNPhiChk: exact-rational B&B checker + soundness (phi_bound, bbo_sound);
   LNB8Phi.phi8_local (Φ₈ ≤ −3|d|∞ near p*); LNBary; LNB8G1 (dist_X, X_mem_cell); LNB8G2.local_coords.
 With native_decide (η = 1/1000): phi5/6/7 → Reg.reg5/6/7 : RegSplit n → borsuk5/6/7_iff_rowsB (+ borsuk5/7_iff_rowsB_sharp);
   phi8_nonpos/phi8_star → thmA8 (|λ−μ|² ≤ 2, equality ⇒ critical pair) → thmA8_geo → lemmaB_unif → B8.reg8 : RegSplit 8
   (run-end tie-break) → borsuk8_iff_rowsB.
REVIEWS (review/): R1 frame GAPS → fixed; R1b GAPS: ContactCellN/CapCylN false for r₀ ≤ 1/3 (flat-cluster contacts; R1b_verdict.md)
 → docstrings now say interface only, target r₀ > rowTop n (resp. rowTop (n−1)); R2 Theorem B n=5..7 FAITHFUL; R3 Theorem B n=8
 FAITHFUL; R4 sharp low regime GAPS (label "sharp" = constant, not optimality) → docstrings fixed.
Kernel-only replay of bb5 (decide +kernel) killed after 28 min unfinished (LNKTest, moved to .scratch); native_decide stays.
Build: bash Borsuk/agents/lean58/rebuild_all.sh (16 modules, ≈ 50 min, ≤ 2.6 GB each); last full rebuild ALL OK 15:20 UTC.
Next: decide on kernel-checkable certificates (pilot: per-box kernel cost) vs. RegSplitK interface (top point of row m ⇐ unit
 regular (m−1)-simplex; plug for jung8's K₈ work).
Suggested LEDGER lines (orchestrator): § Shared "Lean frame n = 5–8 (lean58): BorsukN n ⟺ RowsB with r₀(n) = LOW.md values,
 Theorem B in Lean for n = 5–8 (4 native_decide certificate runs); reviews R1–R4"; per n: "K contains a unit regular simplex |
 proved (Theorem B) | Lean (Reg.reg5/6/7, B8.reg8; native_decide bb5/bb6/bb7/bbo8)".

