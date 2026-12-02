# Reviewer verdict on statement fidelity (fresh reviewer subagent, 2026-12-02 04:00 UTC)

Brief: Borsuk/agents/lean5 review brief (inline statements: shared header, ValidFor/DirGoodB, P7Cell_of_dirGood(B), dirGood_of_cover, P7Cell_1957_of_cover, axioms; questions (a) identity with Settle4.P7Cell, (b) hypotheses no stronger than the certificate provides, (c) vacuity/junk values, (d) vertex encoding).

**Verdict: FAITHFUL** — as a conditional mathematical reduction. No blocking statement-fidelity issue; cover_1957 still requires separate certification.
- (a) P7Red.P7Cell and Settle4.P7Cell: identical quantifiers, hypotheses, conclusion; contactCell identical; plugs into borsuk4_route.
- (b) Multipliers quantified before ∀ v (shared across the 11 vertices, may depend on the direction/patch); −d side with its own multipliers, sign correct; only c_v varies with v; c_v = d₀/n_v with n_v ≥ √(d₀ᵀE_v d₀) gives the unit constraint (the checker must verify strictness against the conservative denominator — lean4's checker does: leafVal uses N/n). Rule B: DirGoodB covers it directly; DirGood (Θ > 0) also suffices mathematically (perturb θ_j by ε, ν_j by 2ε).
- (c) ValidFor's Θ = 0 case forces θ = 0, d ≤ 0, bound 0: legitimate; Valid excludes division by zero. Cells are closed, inside a unit ball, contain the contact point: nonempty compact, no Metric.diam loophole. Cube-boundary conditions = sup-norm unit sphere; surjectivity + positive rescaling cover every d ≠ 0; mulVec convention as intended.
- (d) pa/pb enumerate the ten unordered pairs once; gramOf is the polarization formula; diagonal qv a a = 1 never used; vertR encodes exactly the 11 vertex Gram matrices.

Note (2026-12-02 04:05 UTC): after the review, lean5's auxiliary lemmas were moved into namespace P7Red.L5 (assembly hygiene); the shared header, ValidFor/DirGoodB and all deliverable statements are unchanged (header and §2 signatures re-checked by script; file recompiled, same axioms).

## Integration audit (AUDIT.md), fresh reviewers, 2026-12-02 05:05 UTC
Round 1: NOT ADEQUATE — needed elaborated signatures, inline foundational definitions, scan linkage (exact environment, whole evaluated expression incl. Decidable instances, implemented_by targets), revisions + hashes. Round 2: NOT ADEQUATE — @[csimp] substitutions not followed. Round 3: NOT ADEQUATE — P7Cell, contactCell definitions not inline. All fixed (audit block in Borsuk4_P7.lean: #check/#print + trust scan incl. csimp and unsafe; AUDIT.md). Round 4: **ADEQUATE — COMPLETE for the stated audit scope, no blocking issues**; Borsuk4 stays conditional on Mid4/Mid5; compiler/runtime trust disclosed, not presented as kernel verification.
