# Band B — five contacts with r_B ≤ r ≤ 3/8 (agent a research track, re-running agent a research track's pipeline)

r_B = 50351/135868 + 1/256 = 3256431/8695552 ≈ 0.3744939.

**Status: CERTIFIED + PROVED** (all certificates verified, CERT_SUMMARY_B.md: ALL VERIFIED; case split reviewed NO GAPS; certificate-run audit by a
fresh reviewer ≈05:06 UTC: CERTIFIED RUN OK — 75 tree and 15 cover markers, DR5TREE_14_c0 and DR5COVER_14 re-checked independently, headers and
DNUM match, cert_final_B.py marks .ok only on exit 0 + OK text).

## Statement (proof: dr5's COVERAGE_B.md; certified inputs below)
Every compact K ⊂ ℝ⁴ with diam K ≤ 1, smallest ball B̄(o, √r), r_B ≤ r ≤ 3/8 (both ends included), and five affinely independent contacts
with positive weights splits into five parts of diameter < 1 (closed power cells of the contacts / T4h′ cells; strict, compact parts — no
finite-to-compact bridge needed). With band A (dr5 COVERAGE.md, 3/8 ≤ r < 759/2000) and P7Pow (r ≥ 759/2000): every five-contact K with
r ≥ r_B splits. So the residual R5 shrinks from (0.301, 3/8) to (0.301, r_B).

## Inputs and status
| input | status |
|---|---|
| case split (Lemma R′ for λ_min ≤ 2/27; Lemma P (b) for some η_m ≤ 1/16; Lemma Δ for Σs ≤ 205/277; Cover B + Trees B otherwise) | proved (dr5); **fresh reviewer 2026-12-03 ≈02:45 UTC: NO GAPS** (exact checks: r_B·621/625 − 77/208 = 134577463/70651360000 > 0; r_B − 1/256 = 50351/135868; λ_a ≤ 1 − 2r_B = LMAX; s_01 ≤ 231/256; endpoints; composition with band A) |
| T4h′ instances (a) 1311/16384 and (b) 1199/16384 | certified (p7cert R5_reduction.md, aws/t4hprime, aws/t4hR: ALL OK) |
| Lemma Δ | proved (dr5 METHOD.md §1; Lean coverP_3795) |
| Cover B (15 slices of s_01, 2088 sorted λ-boxes each, headers LMIN 2/27, LMAX 1 − 2r_B, RLO r_B, RHI 3/8, H2 1/256, SMAX 23/25) | **certified**: 15/15 DR5COVER OK (dr5's ref_check.py after prune_cover.py; cert_final_B.py --check-covers, 2026-12-03 03:00–04:58 UTC) |
| Trees B (75 LP-method direction trees, rules rules_B.json, slice polytopes DR5Q_B.txt) | **certified**: 75/75 DR5TREE OK (ref_check.py in the queue), 72,099 leaves, worst exact piece bound −9.28·10⁻⁸ |

## Reproduction
Queue: bandB/mk_qB5.py (writes qB5.txt: 60 facet runs for cell 0, 75 tree lines, 105 cover lines; dr5 code and inputs read-only, outputs
Borsuk/agents/open5/aws/bandB/), runner [local file] (3 passes, 12 workers, reuses a research track's 12 finished trees and 14 cover chunks),
summary bandB/cert_final_B.py → CERT_SUMMARY_B.md. Certificate files are gitignored (≈ ); regenerate with the queue.

## Lean integration (not done; what it needs)
lean7's Band5 (src/L7DRFinal.lean) is band-A specific in its real-side lemma (L7DRMain: r < 759/2000, λ_min ≥ 183/2000, s ≤ 23/25) and its
case split (L7M5: Lemma R (i) + Lemma P (d) with T4h′(529/8192)). A band-B theorem needs: (1) L7DRMain with LMIN 2/27, LMAX 1 − 2r_B,
r ∈ [r_B, 3/8] (s ≤ 23/25 and η ≥ 1/16 unchanged); (2) the case split with Lemma R′ (T4h′(1311/16384, [−41/1024, 1/16]), 5 pieces) and
Lemma P (b) (T4h′(1199/16384, [−1/16, 17/256]), 11 pieces) through lean7's parametric T4h′ checker (L7T4hRed / L7T4hChk); (3) data modules
for DR5Q_B.txt, the 15 covers and 75 trees (lk/gen_dr_mods.py) checked by the existing DR5TREE / DR5COVER checkers. Result:
Borsuk4 ↔ Open3 ∧ Open4 (369/1000) ∧ Open5 (r_B).
