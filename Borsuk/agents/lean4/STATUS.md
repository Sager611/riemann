WORKING
2026-12-02 04:17 UTC
TASK: Lean-check O5 = P7Cell r0 (r0 = 1957/5000 first, then lower). Split with lean5 (reduction, DONE). Interface FROZEN v1: p7lean/INTERFACE.md.
MILESTONE (Lean, no sorry): lean4's half for r0 = 1957/5000 — P7Chk.cover_1957 : ∀ u on ∂[−1,1]⁴, DirGood (vertR (215/871)) (Tmat u); P7Chk.Tmat_surj. File p7lean/P7Check_1957.lean (compiles, 187 s, 2.8 GB). Axioms of cover_1957: propext, Classical.choice, Quot.sound + P7Chk.cert_ok._native.native_decide.ax_1_1 (the certificate run, 31 s); Tmat_surj standard.
Method: own Lean-friendly certificate (gen_cert.py; exact Python check): 1,542 leaves on 8 facet trees (binary box splits), fixed multipliers per leaf, masked coordinates follow d, abs-sum box bound ≤ −2^-24 at all 11 vertex Gram matrices. Checker = generic V3/V4/M4 structures (evaluated over ℚ, reasoned over ℝ); soundness: cast bridge (leafCore_cast), key identity Gb⁺ + Gb⁻ − minorant = A + Σδ_i(c_i·g) + Σδ_iδ_i'(c_i·Qc_i') (ring), abs bounds, multiplier validity, sqrtUp, tree induction, facet cover.
Now: compiling the assembled P7Cell (1957/5000) (lean5's assemble_p7.py → p7lean/P7Cell_1957.lean).
Next: reviewer on statement fidelity; then lower r0 (certificates for 0.386 … 0.38305 with gen_cert.py).
PREDICTION (lower r0, before running): the masked-Q certificate (gen_cert.py) at r0 = 193/500 = 0.386 (D = 35/79) needs ≤ 10^4 leaves and ≤ 30 min generation; STOPPING TRIGGER: > 10^5 leaves, any FAIL at max depth, or > 1 h ⇒ stop descending with this rule and switch to p7cert's B/Q/V data (corner checks + lean5's DirGoodB).
