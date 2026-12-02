WORKING
2026-12-02 04:21 UTC
New task (orchestrator, review 2026-12-02_0420): help lean4 integrate P7Cell end to end — P7Cell (1957/5000) with no hypotheses, plugged into Settle4.borsuk4_route; audit axioms and sorries of the combined files.
Previous result (DONE, integrated R075):
Claim (proved, Lean 4 + Mathlib, no sorry, axioms propext/Classical.choice/Quot.sound): lean5's half of INTERFACE v1 (Borsuk/agents/lean4/p7lean/INTERFACE.md) — for any 3/8 < r₀, 0 < D < 1 with 2 − 5r₀ ≤ D(3r₀ − 1), a shared-multiplier direction cover implies P7Cell r₀:
- P7Red.P7Cell_of_dirGood : (∀ d ≠ 0, DirGood (vertR D) d) → P7Cell r₀ (exact §2 signature).
- P7Red.dirGood_of_cover : T surjective → (∀ u ∈ ∂[−1,1]⁴, DirGood (vertR D) (T u)) → ∀ d ≠ 0, DirGood (vertR D) d (exact §2 signature).
- P7Red.P7Cell_1957_of_cover: P7Cell (1957/5000) from lean4's (Tmat, Tmat_surj, cover_1957) as hypotheses — the §2 assembly term typechecks; P7Red.Tmat_example_surj: I − J/7 is surjective.
- Extra: DirGoodB/ValidFor admit p7cert's rule B (ω = 0, Θ ≥ 0): P7Cell_of_dirGoodB, dirGoodB_of_cover (for p7cert's B/Q/V certificates, e.g. r₀ = 0.38305, D = 1695/2983).
- P7Cell, contactCell = Settle4's text; shared header verbatim (script check). Reviewer (fresh): FAITHFUL, no blocking issue (REVIEW.md).
Lean ↔ certificate steps (LEAN_CERT.md S1–S11, P7_note): S1 jung_sum/jung_pairs; S2 = Lemma E/S: poly_defect (identity (5+3T)·gap = (1−T)/2(A²+B²) + T/2(A+B)² + ΣC²/2 + (T+1)(3T+5)(Σx−1), py/poly_defect.py), poly_pair, total_defect; S3 bary, bary_sum, bary_nonneg; S4 q_decomp, gramOf_lin, Gm_decomp, vert_pd ((1−D)/2·|x|² ≤ xᵀE_v x for 0 ≤ D ≤ 1); S5 aco_eq, mem_cell0, dist_identity, norm_comb_sq; S6 lemmaD (Lemma D, coordinate free; rule-B case); S7 Gb_sum (shared multipliers ⇒ affine in E); S8 replaced by cs_lite (c_vᵀE_v d)² ≤ dᵀE_v d and sq_sum_le (variance), no √; S10 cover_of_scale (cube boundary + homogeneity Gb_smul); S11 cell0_dist_lt, cell_isCompact, diam_lt_one_of; relabelling P7Cell_of_cell0. Lemma R (box exclusion) and Lemma L (Lipschitz) are not needed by the vertex method or by either certificate format (B/Q/V corner checks; lean4's masked-Q leaves), so they are not formalized.
Files: Borsuk/agents/lean5/P7Red.lean (+ P7Red.axioms.txt, P7Red.log), assemble_p7.py (assembly: header + lean5 body + lean4 body + P7Cell_final; tested on a mock), REVIEW.md, py/poly_defect.py.
Remaining for O5 in Lean: only lean4's P7Chk.cover_1957 (checker soundness + native_decide run); then `uv run --no-project python Borsuk/agents/lean5/assemble_p7.py <lean4 file> <out>` and compile.
Suggested lines:
- TREE P7: "Lean: reduction half proved (lean5, P7Red.lean: DirGood cover ⇒ P7Cell r₀ for every r₀ > 3/8, D ∈ [d_max, 1); reviewer FAITHFUL); open: lean4's checker soundness cover_1957."
- DEPMAP O5: "Lean (reduction): P7Red.P7Cell_of_dirGood + dirGood_of_cover; certified data → Lean: P7Chk.cover_1957 (lean4, in progress)."
- NOGO: none.
