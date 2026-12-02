# AUDIT — lean7: Band5 and Borsuk(4) ⟺ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) in Lean

Status: **proved in Lean** (2026-12-02 22:05 UTC), modulo native_decide certificate evaluations (listed below); no sorry.

## Final theorems (src/L7DRFinal.lean, namespace Settle4 / DRC)
    theorem DRC.drObl : Settle4.DRObl
    theorem Settle4.band5 : Settle4.Band5
    theorem Settle4.borsuk4_iff_open_38_final : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8)
Also (src/L7Final.lean): Settle4.L7F.t4hAll : T4hAll, Settle4.L7F.powDelta5 : PowDelta5,
Settle4.borsuk4_iff_open_final7 : Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (3/8) ∧ DRObl.

## Definitions used in the statements (lean6 Route6.lean = module L7Route, unchanged copy; L7M5.lean)
- Borsuk4: ∀ K ⊆ ℝ⁴ bounded, 0 < diam K → ∃ A : Fin 5 → Set E, K ⊆ ⋃ A i ∧ ∀ i, diam (A i ∩ K) < diam K.
- Splits K: ∃ A : Fin 5 → Set E, K ⊆ ⋃ A i ∧ ∀ i, diam (A i ∩ K) < 1.  IsMinBall K c R: K ⊆ closedBall c R, R minimal.
- ContactRep K c R m: affinely independent p : Fin m → E in K on the sphere S(c, R), weights w > 0, Σ w = 1, Σ w p = c.
- Open3: 3 contacts, 3/10 ≤ R² ≤ 1/3 → Splits.  Open4 r₄: 4 contacts, no 3-rep, 3/10 ≤ R² < r₄.
  Open5 r₅: 5 contacts, no 3- or 4-rep, 3/10 ≤ R² < r₅.  (All for compact K with diam K = 1 and a smallest ball.)
- Band5 (L7M5): compact K, diam 1, smallest ball (c, R), 3/8 ≤ R² < 759/2000, ContactRep K c R 5 → Splits K
  (no assumption excluding 3/4-contact representations: stronger than the Open5 row it closes).
- DRObl (L7M5): Band5's hypotheses plus all w_a > 183/2000, η-condition 1 < 256 w_m² dist(p_m, Σ μ_b p_b)² for every
  m, μ ∈ Δ with μ_m = 0, and total defect Σ_{a<b}(1 − |p_a − p_b|²) > 205/277 → Splits K.

## Axioms (#print axioms Settle4.borsuk4_iff_open_38_final; log aws/lk/L7DRFinal.log, re-checked locally)
propext, Classical.choice, Quot.sound, and 103 native_decide axioms:
| axiom | module | what is evaluated |
|---|---|---|
| T4Chk.cert_ok | L7T4 = lean6 T4Cell_0369.lean | Theorem T4 certificate (r₄ = 0.369) |
| P7Chk.certP_ok | L7Pow = lean4 P7Pow_3795.lean | P7Pow(0.3795, 1/4) certificate; also Lemma Δ (L7Delta, no new evaluation) |
| T4HC.cert_ok_P01..P10 | L7T4hC_P01..P10 | T4h′ (D = 529/8192) on 10 h-pieces of [−9/128, 9/128] (194,032 leaves) |
| DRC.qd_ok | L7DRFinal | DR5Q facts: D″ ≤ 205/277, 65 directions, slices consecutive and covering [0, 231/256], BOUNDS |
| DRC.cover_ok_0..14 | L7DRC_j | dr5's DR5COVER file of slice j passes coverOK |
| DRC.tree_ok_j_i (75) | L7DRT_j_i | dr5's DR5TREE file (slice j, cell i) passes treeFileOK |
Every other theorem (checker soundness, real side, assembly) uses only propext, Classical.choice, Quot.sound:
DRC.treeFile_dirGood (L7DRSound), DRC.coverOK_sound (L7CovSound), DRC.drObl_of (L7DRObl), T4HC.T4hCell_of_cert
(L7T4hChk), lemmaDelta (L7Delta, + P7Chk.certP_ok).

## Proof map
- T4hAll (L7Final): T4H.T4hCell_of_cover (L7T4hRed: T4h′ reduction, height h, ρ = r − h²) + T4HC.cert_soundH (L7T4hChk)
  + 10 certificate modules; h-pieces split at −1/16, −7/128, −3/64, −41/1024, −5/256, 0, 5/256, 5/128, 1/16.
- PowDelta5 (L7Delta): lean4's pcell0_dist_lt with Σs ≤ D as hypothesis; certificate coverP_3795 (D = 205/277, β = 1/4).
- Band5 (L7M5 band5_of): case A (w_m ≤ 183/2000: T4h′ on the other four), case B (η witness: T4h′, Lemma S4 with
  ρ₀ = 25105/67652), case C1 (Σs ≤ 205/277: Lemma Δ), case C2 (DRObl).
- DRObl (L7DRObl drObl_of): sort the weights (Tuple.sort); s_01 ≤ 231/256 picks a slice j (qd_ok); the cover vector
  v = (s, r, λ, z = λ_b s_ab) satisfies dr5's relations (L7DRMain Conf.covReal: V1 Jung, λ ≤ 1 − 2r, s ≤ 23/25, η bounds V5,
  PSD rows V6 via ‖Σ ν_a (p_a − c)‖² ≥ 0, η cuts V7, McCormick through z) ⇒ coverOK_sound gives the 65 facets of Q_j and
  r ≤ ρ_j ⇒ the tree files' rows and BOUNDS hold ⇒ treeFile_dirGood gives every direction good for E(y) = Gram matrix of
  the cell frame (gram_cell) ⇒ P7Red.DRT.wcell0_diam_lt (one-matrix power-cell lemma, L7DRRed) ⇒ every power cell of the
  rule W_j(y) has diam < 1 ⇒ Splits.
- Checkers: DR5TREE (L7DRChk, ref_check semantics, LEAN_IFACE v3 §3; exact ℚ; T invertibility by an exact inverse) and
  DR5COVER (L7CovChk, §4; splits S are rejected — dr5's files contain none; header constants fixed by the checker).

## Data
dr5's certificate files (aws/cert, 75 DR5TREE + 15 DR5COVER, 180 MB) and DR5Q.txt; sha256 in lk/DATA_SHA256.txt.
Generated modules: lk/gen_dr_mods.py; T4h′ modules: build_t4h_cert.py (certificates aws/*.cert.gz from t4h_run.sh).

## Builds
- Base modules (L7Route, L7Pow, L7T4, L7M5, L7Delta, L7DRRed, L7T4hRed, L7T4hChk, L7T4hC_P10): local (build_mod.sh).
- Everything else: AWS box (Lean 4.35.0-rc2 + Mathlib cache, ~/l7lean; lk/aws_build.sh, aws_all.sh, aws_final.sh);
  .olean files are portable: the AWS-built L7DRFinal loads locally and prints the same axioms (2026-12-02 22:04 UTC).
- **Clean from-source rebuild** of all 118 modules on AWS (fresh directory, no shipped .olean files): lk/gen_clean.py +
  lk/aws_clean.sh (make -j 11): make rc=0, 694 s wall (2026-12-02 22:22 UTC); L7Pow 361 s, L7T4 225 s, T4h′ pieces
  120–446 s, trees 9–16 s, covers 4–33 s; aws/clean/L7DRFinal.log prints the same axioms (standard 3 + 103 native_decide),
  no sorryAx; aws/clean/errors.txt empty.

## Reproduce
1. uv run --no-project python Borsuk/agents/lean7/mk_mods.py (base modules L7Route, L7Pow, L7T4 from lean6/lean4 files);
   t4h_run.sh on AWS + build_t4h_cert.py (T4h′ modules); dr5's export_tree.py/export_cover.py (data) + lk/gen_dr_mods.py.
2. uv run --no-project python Borsuk/agents/lean7/lk/gen_clean.py; bash Borsuk/.scratch/aws_run.sh lean7 TAG
   'bash Borsuk/agents/lean7/lk/aws_clean.sh' (needs lk/aws_lean_setup.sh once: elan, Lean 4.35.0-rc2, Mathlib cache).
