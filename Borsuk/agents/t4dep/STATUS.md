WORKING
2026-12-03 00:45 UTC (date -u)
Node: Open4 top, contact-dependent T4 family (brief: cover four-contact configurations with r ∈ [r₁, 0.369), r₁ ≤ 1/3 target).
Current claim: none yet (pilot).

Pilot P1 (running): best 5-cell power diagram (affine max rule, 20 free parameters, the T4 cap rule is a limit case) on the outer body
Ω₄ = B(0,√r) ∩ ⋂B(q_i,1) ∩ {z ≤ ½}, per configuration, by sequential LP with envelope gradients (pdopt.py; numerical).
Configurations: short-edge vertex r = 0.36 (C-only T4 = 1.030, crux3) and regular r = 0.33 (C-only 1.0366).
PREDICTION: short-edge 0.36 best PD5 ∈ [0.99, 1.01]; regular 0.33 ≥ 1.0 (crux3: symmetric rules die; C₃ face rules 1.03–1.04).
DECISION: PD5 < 0.99 at short-edge 0.36 ⇒ PD5 is the certification family for the top band (next: band of configurations near the
short-edge vertex, certificate engine); PD5 > 1.0 there ⇒ 5 convex polyhedral cells are not enough at 0.36: switch to richer cells
(unions of convex pieces / curved boundaries) or map the failure region (no certificate work on PD5).
STOP trigger: 12 SLP starts per configuration (measured ≈ 10 s each).

Files: t4d_lib.c (support points by barrier + active-set KKT Newton, double normals), t4dlib.py, pdopt.py, pdscan.py, out/.
Validation: reproduces crux3 capscan values exactly (regular r = 0.33, C = −0.24: cap 1.03656, cylinders 1.03424; r = 0.32: 1.0245/1.02602).
Next: read pilot, decide family.
