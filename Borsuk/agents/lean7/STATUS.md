WORKING
2026-12-02 17:39 UTC (date -u)
Claim (target): Lean theorem Band5 (every compact K, diam 1, five contacts, 3/8 ≤ r < 759/2000 splits), hence
Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) [lean6's Open5 with r₅ = 3/8: 3/10 ≤ r < 3/8].
Results so far:
- PROVED (Lean, standard axioms only; L7M5.lean compiles): Settle4.band5_of : T4hAll → PowDelta5 → DRObl → Band5, and
  Settle4.borsuk4_iff_open_dr : T4Rule (369/1000) → P7Rule (759/2000) → T4hAll → PowDelta5 →
  (Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) ∧ DRObl). Case split A (w_min ≤ 183/2000, Lemma R(i)), B (Lemma P (d)),
  C1 (Σs ≤ 205/277, Lemma Δ), C2 (deep rest = DRObl). Endpoint r = 3/8 included in Band5.
- PROVED (Lean, standard axioms): T4H.T4hCell_of_cover (L7T4hRed.lean): T4h' reduction (height h, ρ = r − h², circumradius
  convexity, convex in h), generalising lean6's T4Red.
- CERTIFIED (interval, crux's t4vert.c via lean6's t4cert.c, gcc on AWS): T4h'(529/8192) on 10 h-pieces covering [−9/128, 9/128],
  ALL OK, 194,032 leaves (aws/t4h_P01..P10.out). Lean check: pending (checker L7T4hChk.lean written).
- Lemma Δ: L7Delta.lean written (copy of lean4's pcell0_dist_lt with Σ s ≤ D as hypothesis); compiles after L7Pow.
Open: DRObl (dr5 cover + 75 trees; Lean feasibility to be measured).
Files: src/L7T4hRed.lean, src/L7T4hChk.lean, src/L7Delta.lean, src/L7M5.lean, mk_mods.py, build_mod.sh, build_t4h_cert.py,
t4cert.c (= lean6's), t4h_run.sh, t4h_pieces.txt; modules in Borsuk/.scratch/lean7/mods/ (gitignored).
Next: compile L7T4hChk + pilot certificate P10 (measure time per 1,000 leaves); L7Delta after L7Pow; final assembly.

