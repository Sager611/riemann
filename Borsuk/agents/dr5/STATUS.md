DONE
2026-12-02 20:24 UTC (date -u)
Summary (agent dr5).  Orchestrator review 2013: the upper band is closed; band B stopped; support-only for lean7 — lean7 has no open
question for dr5 (checked 20:24), so DONE.

## Claims
1. **Upper Open5 interval — PROVED given certified inputs** (COVERAGE.md; fresh reviewer 17:07 UTC: case split, endpoints, arithmetic,
   case (a) via T4h′, witness μ in (b), slice-boundary fix OK; one format gap (r1 > 0) fixed).  Every five-contact K with
   3/8 ≤ r < 759/2000 splits into five parts of diameter < 1; r = 3/8 included (five contacts given), r ≥ 759/2000 is P7Pow's.
   Cases: λ_min ≤ 183/2000 or some η_m ≤ H₀(r) → T4h′(529/8192, [−9/128, 3/32]) (Lemma R (i) / Lemma P (d), p7cert + crux);
   Σs ≤ 205/277 → Lemma Δ (lean4's P7Pow_3795 certificate); otherwise (DR(r), η > 1/16) → item 2.
2. **ExPowDR on DR(r) with Σs ≥ D″ = 813717991675/2^40 (≤ 205/277) — CERTIFIED (exact)** (METHOD.md, CERT_SUMMARY.md):
   15 slices of s_01; cover: 15 × 1,911 sorted λ-boxes, ALL SLICES VERIFIED twice (cover_check2/3.py: aws/ccD + aws/ccD3; and
   export_cover.py + ref_check.py: aws/cert/DR5COVER_<j>.txt, 99 MB), 4,472 boxes inside Q″_j, the rest empty; trees: 75 LP-method
   direction trees covering the whole direction sphere (no sampling), 56,615 leaves, all DR5TREE OK (export_tree.py exact with multipliers
   rounded to 2^-40, re-verified by the independent ref_check.py; aws/cert/DR5TREE_<j>_c<i>.txt, 86 MB), worst exact piece bound −1.33e-7;
   cross-check with the original tree_check.py: 46/75 trees CERTIFICATE OK, 0 failures (stopped as redundant).  ref_check.py falsified
   (a lowered facet bound, a changed rule, a lowered ρ, a negative multiplier, a too small y-box are all rejected).
   Compact bridge: closed (statement for compact K; strict exact bounds on closed parameter sets).
3. **Lean interface — FROZEN v3** (LEAN_IFACE.md): Lean targets (open5_upper, P7Rule (3/8)), statements (delta_pow, expow_dr, EtaOK,
   powerCellW), exact semantics of DR5Q / DR5TREE 2 / DR5COVER, executable specification ref_check.py, samples cert_sample/.
   lean7 has proved band5_of / borsuk4_iff_open_dr modulo T4hAll, PowDelta5, DRObl and is writing the DR5TREE checker (L7DRChk.lean).
4. Superseded: variant D (p7cert's constant; ~1e-17 gaps at non-dyadic slice ends between cover and trees; fixed in D″).
5. Parked (orchestrator, review 2013: shaves a radius without removing an obligation): band B (r_B = 0.374494 ≤ r ≤ 3/8;
   COVERAGE_B.md; partial: 12 trees, 0 failures, 14 cover chunks); bands C, D not started (band D numerically fails the rule family).

## lean7 support (replies)
- 20:24: no open questions.  Checked L7DRChk.lean against LEAN_IFACE v3: DR5TREE 2 with K pieces per corner, 0 < r0 ≤ r1,
  child order (bit q of a = plus side of free axis q) and corner signs (lean6 cs0/cs1/cs2 = bits 0/1/2) — consistent with the files.
- Certificate files are on this machine: Borsuk/agents/dr5/aws/cert/ (gitignored; regenerate: mk_qE.py → AWS queue, then cert_final.py).

## For the orchestrator
- git: commit be839a38 tracked band-B files > 5 MB (aws/treesB2/*.pkl up to 7.5 MB, aws/certB/*.txt up to 7.4 MB).  They are
  regenerable and now gitignored; please `git rm --cached -r Borsuk/agents/dr5/aws/certB Borsuk/agents/dr5/aws/treesB2`.
- Suggested TREE line: "n = 4, Open5 upper part 3/8 ≤ r < 0.3795: CLOSED on paper + exact certificates (p7cert M5 + dr5 ExPowDR on
  DR(r): Lemma Δ, 15-slice exact cover, 75 exact LP-method trees, D″ certificates in Lean text format; Lean: lean7, DRObl pending)."
- Suggested NOGO lines: "Fixed power rule powd:¼ on λ-box slice polytopes: V up to +0.19 (numerical) — superseded by per-slice affine
  rules (heavy BH·D_a, light BL·(D_0+D_1)/2 + GL·D_a + KAP·s_01 + K0)."  "Vertex method on stretched simplices for DR: +0.005…+0.039
  (numerical)."  "Band 77/208 < r < 0.3727 with this rule family: pairavg 1.006 at s_01 = 0.79 (numerical) — parked; reopen with a
  richer rule family."

## Files
COVERAGE.md, COVERAGE_B.md, LEAN_IFACE.md (+ LEAN_IFACE_v1.md), METHOD.md, CERT_SUMMARY.md, CERT_SUMMARY_A.md (variant D), DR5Q.txt,
DR5Q_B.txt, cert_sample/, export_dr5q.py, export_tree.py, export_cover.py, prune_cover.py, ref_check.py, cert_final.py, mk_qE.py,
run_queue.sh, tree_rebase.py, merge_facets.py, qbuild.py, slicetree.py, slice_run.py, tree_check.py, cover_check2/3.py, coverbb2.py,
cov_agg.py, cc_agg.py, tchk_agg.py, rules_v1.json, Q_bandA.json; data aws/{trees,ccD,ccD3,cert,tchkD2}/.
