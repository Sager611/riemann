WORKING
2026-12-02 21:04 UTC (date -u)
Target: Lean theorem Band5 with no certificate premises (T4hAll, PowDelta5, DRObl discharged), hence
Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) [lean6's Open5 with r₅ = 3/8: 3/10 ≤ r < 3/8].
Current state (21:04):
- PROVED (Lean, compiles, standard axioms): Settle4.band5_of : T4hAll → PowDelta5 → DRObl → Band5 and
  Settle4.borsuk4_iff_open_dr (L7M5.lean); T4H.T4hCell_of_cover (L7T4hRed.lean); T4HC.T4hCell_of_cert (L7T4hChk.lean);
  P7Red.DRT.wcell0_diam_lt (L7DRRed.lean: one-Gram-matrix power-cell diameter, any weights W).
- T4hAll: certificate modules L7T4hC_P01..P10 generated; P10 checked in Lean (native_decide, 967 s); P01..P09 building
  locally (4 in parallel, background cores, slow: est. several hours) — will move to AWS if still slow.
- PowDelta5: L7Delta.lean (Lemma Δ from lean4's coverP_3795) — first build failed (unknown identifier sv), fixing.
- DRObl: (a) tree checker L7DRChk.lean (DR5TREE 2, exact ℚ) — ALL 75 dr5 tree files PASS in Lean on AWS
  (native_decide modules L7DRT_<j>_<i>, 9–16 s each; Lean 4.35 + Mathlib cache installed on the box, ~/l7lean).
  (b) soundness L7DRSound.lean (bound certificates, Lemma L, pieces, corners compile modulo last errors; leaves/trees/
  facets next). (c) cover checker (DR5COVER) + soundness: next. (d) real-side relations (V1, V5, V6, V7, McCormick,
  sorted labelling) + assembly: after (c).
Decisions: checkers import only Mathlib + L7Box (copies of lean6's box lemmas), so certificate modules build on AWS;
data files = hard links of dr5's aws/cert files in lk/mods/data (gitignored), sha256 in lk/DATA_SHA256.txt.
Files: src/*.lean, lk/ (AWS build scripts, generator gen_dr_mods.py), mk_mods.py, build_mod.sh, build_t4h_cert.py.
