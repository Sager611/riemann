# Review of LAYER.md (Theorem L) — fresh reviewer subagent, 2026-12-03 ≈17:14 UTC (run d589d2b2)

**Overall: PASS WITH FIXES.** Theorem L and Corollary L1 hold. The supplied certificate output supports E₁ ≤ 0.9555 < 1 at δ = 0.0042.
The fixes concern the description of the level set, the choice of ρ₀, and the reporting of numerical bounds; none changes the conclusion.

**A. Completion — PASS.** K1 is the Euclidean constant-width completion theorem; the completion need not lie in the original ball. Width
one implies diameter one, so the equality argument in K2–K3 identifies both endpoints uniquely. In K5, ∇h(u) = x(u) is the ambient
gradient of the homogeneous support function. Since x(u) = m(u) + u/2, restriction to a great circle gives f′ = ⟨m(γ), γ′⟩. This is
Lipschitz; differentiating a.e. and using γ″ = −γ yields f″ + f = ⟨(m∘γ)′, γ′⟩, bounded in absolute value by 1/2.

**B. Lemma D — PASS.** D1 follows from the two opposite support inequalities; D2 from Gσ = 5σ/4. For D3, expanding
8φ_u = 5p·q − (Σp)(Σq) gives exactly the four coefficients 3/4, 5/8, −1/4, −5/4 after division by eight. The slack and coordinate bounds
then give the stated inequality. Lemma C applies in the rotated cell frame: the positive certified margin forces a balanced sign vector,
and reversing the chord permits either representative of its unordered pairing. Optimizing over the relaxed simplex is conservative
because all quantities refer to the same chord. D4 follows by Lipschitz continuity. In D5, squaring the lower bound requires
|m| − Ω/2 ≥ 0; the certified mlow > eps supplies this.

**C. Probability — PASS.** Fix the completion before sampling Q. Conditional on d*, m*/s₀ is uniform on the unit two-sphere in d*^⊥;
projection fixes m* and contracts distance. The cap estimate applies since ρ₁ < s₀. Both W and the cap condition are unchanged on
reversing d*, since m(−d) = m(d). Thus the union bound costs 5×3, not 5×6.

**D. Layer and tube — PASS WITH FIXES.** L_s need not itself be a surface: the gradient cutoff may leave an irregular closed subset. It
is a measurable subset of the regular level surface, locally C^{1,1} by the implicit function theorem. Apply the area formula in
countably many such charts restricted to L_s; the normal is Lipschitz there since |∇φ| ≥ g₁ > 0. The tangent balls exclude the entire
level set, so they bound both principal curvatures at a.e. twice-differentiability point of the regular surface, including a.e. point
of the subset. Coarea is valid. Lemma B's cosine criterion and comparison signs are correct: 0 < ℓ < 2ρ < π ensures the sine kernel is
nonnegative. Tube injectivity follows from strict ball exclusion and uniqueness of the short minimizing geodesic in the equality case.
The Jacobian product, cancellation of the odd term, and derivative F′ > 0 are correct.

**E. Assembly — PASS WITH FIXES.** The factors give 30εg/(g₁F). Nested feasible sets give the claimed weak monotonicities, provided one
chooses ρ₀ = arctan(g₁/(1/2 + ε)) or another monotone admissible choice. The displayed tangent inequality alone does not force
arbitrary choices to be monotone. L1 needs no such choice: use the endpoint ball for all smaller radii.

**F. Certificate — PASS WITH FIXES.** Assuming the stipulated interval class, the slack, pm2, musum, margin, Ω, τ, spp, ε, ρ₁, and mlow
match the proof. Splits cover their parent; only strictly infeasible boxes are discarded. The heap returns the extremal remaining
enclosure endpoint, not a sampled optimum. The interval gradient, verified tangent test, F, and cap calculations use the correct bound
directions. The final float(...) conversions and .6g formatting are not directed rounding. In particular, the table's ρ₁ = 0.14514 is
below the reported 0.145144; use 0.14515 as the displayed upper bound. The printed E_upper = 0.955462 has ample rounding margin to
0.9555. For a directly machine-checked claim, compare E.b with the lower endpoint of an interval enclosing 9555/10000 before converting
to float.

Fixes applied (chords4, 17:20 UTC): LAYER.md §5 (L_s as a subset; charts; curvature a.e.), §6 (monotone ρ₀ choice), layer_bound.py
(directed display ↑/↓ and the boolean E.b < 1 test), §1 table regenerated from cert_rows.out with directed rounding.
