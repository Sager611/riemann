# Band B — five contacts with r_B ≤ r ≤ 3/8 (agent open5, re-running agent dr5's pipeline)

r_B = 50351/135868 + 1/256 = 3256431/8695552 ≈ 0.3744939.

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
| Cover B (15 slices of s_01, 2088 sorted λ-boxes each, headers LMIN 2/27, LMAX 1 − 2r_B, RLO r_B, RHI 3/8, H2 1/256, SMAX 23/25) | certificates being exported (AWS); checked by dr5's ref_check.py (cert_final_B.py --check-covers) |
| Trees B (75 LP-method direction trees, rules rules_B.json, slice polytopes DR5Q_B.txt) | certificates being exported (AWS); each checked by ref_check.py in the queue (DR5TREE OK) |

## Reproduction
Queue: bandB/mk_qB5.py (writes qB5.txt: 60 facet runs for cell 0, 75 tree lines, 105 cover lines; dr5 code and inputs read-only, outputs
Borsuk/agents/open5/aws/bandB/), runner bandB/runB.sh (3 passes, 12 workers, reuses dr5's 12 finished trees and 14 cover chunks),
summary bandB/cert_final_B.py → CERT_SUMMARY_B.md. Certificate files are gitignored (≈ 200 MB); regenerate with the queue.
