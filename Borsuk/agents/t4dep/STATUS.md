WORKING
2026-12-03 02:10 UTC (date -u)
Node: Open4 top, contact-dependent T4 family. Claim: Theorem B(r₁) (BAND.md): every compact diameter-1 K with four contacts and
r ≥ r₁ splits into five parts by a contact-frame power-diagram rule chosen per cone-simplex of configuration space.

RESULTS
1. CERTIFIED (interval arithmetic, t4pd.c; independent exact re-check running; reviewer pending): **B(0.365)** — all 30 canonical
   cone-simplices certified with constant 5-site rules at depth 0 (aws/band0365/, c00..c29 .in/.out; numerical worst 0.9952;
   ~16–18k patches and ~3–4 min per cone). This lowers the T4 threshold 0.369 → 0.365 (Open4(0.369) ⟸ Open4(0.365)).
2. Engine t4pd.c (ENGINE.md): reproduces Theorem T4 at 0.369 (ALL OK, 20,912 patches, 2 min). exact_check.py: rational re-check of a
   t4pd certificate (vertex data, cone check, pieces, patch-tree completeness, all leaf × vertex × corner bounds); point test
   (short-edge r = 0.365): EXACT CHECK OK, 17,317 leaves.
3. Numerical map (pdopt/cpd/cpdsearch; AWS cs1, cs2; local): best power-diagram rule value per configuration (max cell diameter on
   Ω₄ = B(0,√r) ∩ ⋂B(q_i,1) ∩ {z ≤ ½}):
   short-edge vertex: 0.365 → 0.9896; 0.3625 → 0.9946; 0.36 → 0.9994 (K = 12 sites, 5 colours: 0.9982); 0.355 → 0.99915 (K = 8); 0.35 → ≥ 1.
   regular: 0.355 → 1.0014 (K ≤ 12); 0.35 → 1.0084; 0.34 → 1.0081; 1/3 → 1.0071 (C-only T4: 1.012–1.037, crux3).
   Anatomy (regular 0.355): the optimum stays T4-like and T_d-symmetric (cap: six antipodal lens vertices at z = −0.223; cylinders:
   top points z = ½ ↔ far lens vertices) — exactly crux3's bottleneck; random fan/pole-fan/T4 starts do not find the C₃ face covers.
   READING: polyhedral contact rules die at r ≈ 0.357 (regular) / 0.359 (short-edge); unrestricted fixed covers have sampled β₅ ≈
   0.97–0.99 there (crux3): rule extraction, not existence. Contact-dependent PD rules cannot reach the decision threshold 1/3 (nor
   0.354 = reach of a UB proof at r = 1/3 with margin T = 0.97, ub38 Lemma T).

RUNNING + PREDICTIONS
- AWS band03625 (r₁ = 0.3625, per-vertex (β, b) affine in s, bisection up to depth 4, warm starts from band0365).
  PREDICTION: certifies with ≤ 3 splits per cone near the short-edge direction (cone 0 depth-0 value 0.99794 numerically). DECISION:
  success ⇒ try 0.36 with coloured power diagrams (K = 8–12) in the short-edge cones; failure at depth 4 ⇒ B(0.365) is the result.
- local exact re-check of the 30 B(0.365) certificates (exact_band.sh, 2 streams).

Files: BAND.md (statement + proof), ENGINE.md, t4pd.c, exact_check.py, exact_band.sh, band.py, band2.py, cones.py, pdcf.py, ruleopt*.py,
aws_band*.sh, t4d_lib.c, t4dlib.py, pdopt.py, cpd.py, cpdsearch.py, anat.py, twist.py, aws/ (band0365, band03625, cs1, cs2), tests/, out/.
