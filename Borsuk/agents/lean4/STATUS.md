WORKING
2026-12-02 01:00 UTC
Current claim: Goal 1 DONE — Lean-checked (no sorry, standard axioms only): BorsukREG.reg_corollary, the exact Mathlib statement of the brief (E = EuclideanSpace ℝ (Fin 4); bounded K, diam K = 1, K ⊇ unit regular simplex ⟹ 5 parts A i with diam (A i ∩ K) < 1; parts = closed nearest-vertex cells, diam ≤ 91/100). Also BorsukREG.cell_sq (Lemma REG: |x-y|² ≤ 41/50).
Method: coordinate-free; e_k = v_k - v_0 has Gram 1/(1/2) ⟹ linearly independent ⟹ spans ℝ⁴ (finrank 4); x - v_0 = Σ c_k e_k; per-point certificate (1+σ)(41/100 - Φ) = P(σ)/5 + 2σB + 4Σ a_j(a_max - a_j) (4 argmin cases), two-point SOS |x-y|² ≤ Φ(c)+Φ(d). Exact sympy check of both identities: reg_cert.py; numeric falsification: reg_falsify.py (max |x-y|² = 0.76393 = 3-√5, max Φ = 0.3979 < 0.41).
Files: BorsukREG.lean, BorsukREG.axioms.txt, reg_cert.py, reg_falsify.py.
Next: Goal 2 (Borsuk(4) obligations file + DEPMAP.md): reading TREE/NOGO/R068-R070 and the contact lemma.
