WORKING
2026-12-02 03:21 UTC (date -u)
PROVED (certified + refereed; T4_note.md): Theorem T4 — every compact K ⊂ ℝ⁴ of diameter 1 with circumradius² r ≥ 0.369 that has
four contacts with the circumcentre o in their convex hull splits into 5 parts of diameter < 1: deep cap {⟨x − o, n⟩ ≤ −7/32} plus
the four contact cylinders above it (n = unit normal of the contact 3-space, signed so that K ⊂ {⟨x − o, n⟩ ≤ ½}). Certificate:
t4vert.c (vertex reduction over the defect simplex conv{0, D e_k}, D = 1653/16384 ≥ d₄(0.369) = 12/119; interval dual bounds,
fail-closed), 23,440 direction patches, 2 min 43 s. Referees: reviewer 1 (≈03:10 UTC) two gaps (NaN fail-open, inexact decimal C)
→ fixed; fresh reviewer 2 (≈03:19 UTC) NO GAPS (review/T4_review_1.md, _2.md). Sharp to ≈0.0015 (rule fails at r ≈ 0.3685).
PAIR with cex4 on R5 = five contacts, r ∈ (3/8, 0.384] (PAIR.md, AGREED). Prediction/trigger unchanged (rules (A) power, (B) frame
cap); trigger not reached: (A) any power weights fail on the split apex F2 at r ≤ 0.3753, (B) merged-pair cap handles F2 (0.983).
Numerical results: R5 ≥ 0.3795 by power cells with weights 0.25·(defect degree) (handed to p7cert, HANDOFF_p7cert.md); type-3 crux
outer body β₅(sample) ∈ [0.99, 1.0] (obstruction on the circumsphere; option (ii) 'β₅ > 1' not supported); type 4 cap rule
numerically down to 0.3685 (now proved from 0.369).
Files: T4_note.md, t4vert.c (+bin/), cert/ (t4_0.369.in/.out, test run), review/, t4_vertex_check.py, t4_random_check.py, crux_adv*.py,
crux_powopt.py, crux_beta2/3.py, notes.md, PAIR.md, HANDOFF_p7cert.md.
Suggested TREE line: P17 (new) — four-contact case: deep-cap + contact-cylinder rule, PROVED for r ≥ 0.369 (certificate t4vert.c,
vertex reduction over the defect simplex; refereed); numerically sharp (fails below ≈0.3685).
Next: extend the vertex method to rule parameters affine in the defects (per-vertex cap level / Voronoi shifts) to push type 4
below 0.369; R5 near 3/8 needs frame rules (nonlinear in the defects).
