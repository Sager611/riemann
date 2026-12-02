WORKING
2026-12-02 03:57 UTC
Current claim: lean5's half of INTERFACE v1 is DONE in Lean (no sorry, standard axioms): (∀ u ∈ ∂[−1,1]⁴, DirGood (vertR D) (T u)) ∧ T surjective ⇒ P7Cell r₀, for any 3/8 < r₀, 0 < D < 1, 2 − 5r₀ ≤ D(3r₀ − 1).
Best results (all Lean, P7Red.lean, compiled 45 s, axioms propext/Classical.choice/Quot.sound):
- P7Red.P7Cell_of_dirGood, P7Red.dirGood_of_cover: exact INTERFACE §2 signatures; shared header verbatim (script-checked).
- P7Red.P7Cell_1957_of_cover: P7Cell (1957/5000) from lean4's (Tmat, Tmat_surj, cover_1957) as hypotheses (assembly test; side conditions by norm_num).
- Extra (not in INTERFACE v1): DirGoodB/ValidFor admit p7cert's rule B (ω = 0, Θ ≥ 0): P7Cell_of_dirGoodB, dirGoodB_of_cover.
- Proof content: S1 Jung identity; S2 total defect (Lemma E/S polynomial certificate, py/poly_defect.py); S3 barycentric β; S4 Gram = Σβ_v E_v and (1−D)/2·|x|² ≤ xᵀE_v x; S5 a-coordinates; S6 Lemma D coordinate-free; S7 shared-multiplier affinity; S8 via Cauchy–Schwarz + variance (no √); S10 cube boundary + homogeneity; S11 + compactness ⇒ diam < 1; WLOG cell 0 by relabelling.
Files: Borsuk/agents/lean5/P7Red.lean, P7Red.axioms.txt, P7Red.log, py/poly_defect.py.
Next: INTERFACE 'lean5 proposal' note; reviewer verdict on statement fidelity; assembly script ready for lean4's cover_1957.
