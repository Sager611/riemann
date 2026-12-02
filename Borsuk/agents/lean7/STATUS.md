WORKING
2026-12-02 21:58 UTC (date -u)
Target: Lean theorem Band5 with no certificate premises (T4hAll, PowDelta5, DRObl discharged), hence
Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) [lean6's Open5 with r₅ = 3/8: 3/10 ≤ r < 3/8].
Current state (21:58):
- T4hAll: DISCHARGED in Lean. Settle4.L7F.t4hAll (L7Final.lean) from 10 T4h' certificate modules (L7T4hC_P01..P10,
  native_decide; P01–P09 checked on AWS, P10 locally). Axioms: standard + the 10 native_decide certificate axioms.
- PowDelta5: DISCHARGED. Settle4.L7F.powDelta5 from lemmaDelta (L7Delta.lean, lean4's coverP_3795 certificate).
- PROVED (Lean, compiles): Settle4.borsuk4_iff_open_final7 : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) ∧ DRObl
  (no hypotheses; axioms: standard + native_decide certificates of lean6 T4, lean4 P7Pow, T4h' P01..P10).
- DRObl: all pieces PROVED (standard axioms only), final assembly running on AWS (L7DRFinal):
  * DRC.treeFile_dirGood (L7DRSound): soundness of the DR5TREE checker (bound/phase-1 certificates, Lemma L, pieces,
    joint convexity of G, multilinear corner weights, facets + SYM, invertible T);
  * DRC.coverOK_sound (L7CovSound): soundness of the DR5COVER checker (McCormick rows, cuts, V updates, F/Q/Z, λ-tuples);
  * DRC.drObl_of (L7DRObl, with L7DRMain): DRObl from the certificate facts (real side: V1, λ ≤ 1−2r, s ≤ 23/25,
    η bounds, PSD and η cuts, Gram identity, sorted relabelling, slice choice, cells ⇒ Splits);
  * CHECKED in Lean (native_decide, AWS): all 75 dr5 DR5TREE files (L7DRT_j_i, 9–16 s each) and all 15 DR5COVER files
    (L7DRC_j, 4–33 s each) pass the checkers.
Next: L7DRFinal (DRC.drObl, Settle4.band5, Settle4.borsuk4_iff_open_38_final) on AWS; print axioms; commit; DONE.
Decisions: checkers import only Mathlib + L7Box, so certificate modules build on AWS (Lean 4.35-rc2 + Mathlib cache in
~/l7lean); .olean files are portable (AWS-built oleans load locally); data = hard links of dr5's files (lk/mods/data,
gitignored, sha256 in lk/DATA_SHA256.txt).
Files: src/*.lean, lk/ (gen_dr_mods.py, aws_build.sh, aws_all.sh, aws_final.sh), build_mod.sh, mk_mods.py.
