# High-radius contact bodies: fresh review requested

**Claim.** For compact diameter-one X in ℝⁿ with squared circumradius r, every minimal support determines a partition of the whole outer body into n+1 parts of squared diameter ≤1−5·10⁻¹³ for

- n=6: .422649730811 ≤ r ≤ 3/7;
- n=7: .435110417734 ≤ r ≤ 7/16;
- n=8: 4/9−5.27·10⁻¹⁰ ≤ r ≤ 4/9, or nine contacts with total edge defect ≤4.27·10⁻⁸.

[Full proof](PROOF.md). Rerun both checks in §5 and audit:

1. Cone cosine with a vanishing lift coordinate: entrywise Gram comparison only at negative numerator, common-support projection, movement error after nonlinear eligibility.
2. Scalar signs and optimality **only** of the envelope. Uniform closed-set bounds; no reliance on a favourable tie.
3. Regular n=8: exact two-block tie, Steiner quadruple system and matching, coverage for tail ≤.2, three separation cases, including zero θ and mixed seams. Confirm no prior near-maximum estimate is required in the mixed case.
4. Defect-to-frame conversion including the linear error and the quadratic dilation discriminant. Check squared versus unsquared distances.

[First check](check.py): exact polynomial coefficients, inequalities and parameter limits. [Second check](verify.py): independent rational subdivision, full incidence graph, polytope vertices, alternative maximum residual and frame arithmetic. Negative controls only refute altered certificates. The scripts do not verify the geometry itself.