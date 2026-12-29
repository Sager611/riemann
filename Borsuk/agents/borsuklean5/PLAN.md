# Lemmas, dependencies and risk

## Balanced diameters first

1. **High**: a support p in direction e of a diameter-maximal set K has p−D e in K. Avoid a closed normal cone: if some z ∈ K violates the candidate ball inequality, u=p−z has 2D⟨u,e⟩ < ‖u‖². Choose a>0 just below ‖u‖²/(2D) but above ⟨u,e⟩. Shift p toward z by t and add ta e. The squared norm of the convex combination against any member is ≤ D²−t(1−t)‖u‖². For small t the cost of the shift is ≤ 2taD+t²a². The new point strictly beats p and can be adjoined, impossible.
2. **Medium**: adjoin closedBall c (D−R), extend by Zorn on all sets with pair distances ≤ D. Maximality gives compactness and containment in the original ball (antipodal small-ball test).
3. **Medium**: continuous Lipschitz support function of K−c. Width D via 1. Its value minus D/2 is odd on the unit sphere; connectedness on every plane selects a balanced diameter. Derive midpoint orthogonality and norm bound.
4. **Medium**: specialise to one plane with an orthonormal frame. Parameterise midpoint by three coordinates in dimension four; give the opposite projected pair bounds for three contacts. Report strict result.

## Large radius

Target: [Settle4](../lean6/Route6.lean) with anchor cutoff K=0.36384 and light-contact cutoff L=0.3659, uniform diameter 0.99999; not a solution of the residual interval.

1. **High**: verified exact polytope checker. Establish clipped-vertex completeness by perturbation of a convex combination within active constraints, or a redundant certificate giving explicit convex combinations for discarded crossings. Bound both same-label distance forms by convexity. Check counts/coverage against [cells](../borsukfive4/cells.json).
2. **High**: verify noncommutative moment bounds via prefix recursion on seven-symbol count vectors. Lift the finite table by a polynomial expectation identity, coefficient signs and integer square-root enclosures. No trust in external generators.
3. **High**: operator estimates. Diagonalise the real symmetric projected deficit operator, prove quadratic norm bounds and finite remainders for square root, inverse square root and inverse. Derive the frame/variance identities and residual bounds; combine with 2.
4. **High**: geometry. Four anchors reduce to a positive tetrahedral contact set; five contacts reduce by the lightest contact, variance exclusion, lifted inverse diagonal estimate and height bound. Verify all branches, including degeneracies.
5. **Medium**: fifth-ball cap, row inequalities, horizontal sorting/rearrangement and actual labels. Compose with 1–4, transfer closed convex hull and produce uniform T.
6. **Medium**: reduce the old Settle4 equivalence to new cutoffs with the exact source declarations. Strict replay, printed axiom audit, checksum and review request.

## Analytic bridge

Use W = EuclideanSpace ℝ (Fin 4), w₀ constant 1/4, P = I−4w₀w₀ᵀ. Use squared/pair sums to avoid norm type changes. B takes barycentric coordinates to centred anchor vectors. Show Gram identity (√2 BP)ᵀ(√2 BP) = P+PΔP by polarisation. Extend by 2w₀ ↦ a chosen unit normal in ambient ℝ⁴, orient that normal for the fifth contact or anchor sign. On all W this gives TᵀT = I+M. Write M=PΔP in an orthonormal eigenbasis. The scalar square-root/inverse estimates use exact factorizations at 1/(√(1+x)+1), not Taylor summability. The normalised columns of T give an ambient orthonormal basis; use it for the isometric rotation. No eigenvector ordering required.

## Five-contact simplifications

For ρ=g/μ−1, dᵢ the row sums in the first block and uᵢ the missing fifth entry, dᵢ+uᵢ ≤ ρ. Avoid a 5×5 inverse: 2‖p₅−Σwᵢpᵢ‖²+g(1−Σwᵢ)² = 1+Σwᵢ²+wᵀΔw−2uᵀw ≥ 1−ρ² for all real w, since wᵀΔw ≥ −Σdᵢwᵢ² and uᵢ≤ρ(1−dᵢ) for ρ<1. First four horizontal points affinely span the plane; choose w to kill horizontal residual and optimise the sum. This proves Xiang's μ inequality directly.
Use the same span for signed centre weights. Coarse budget from actual five weights, then sharpen by the signed weights. S ≥ K implies every row <1/2, so the signed weights are strictly positive by the maximum absolute entry bound in (I+Δ)m=(1−2S)1, hence the four-anchor rule applies.

## Parameter coverage

Take seven bands in squared radius [0.3659,0.3884]. For each, the checker clips the ordered h intervals covered by its rows; a prefix is safe by the anchor rule and a suffix by 16h²≤R. Every lookup is by the same cells used by the integer checks. For the upper rows use Xiang's published separators and (L,U,a,b), converted from t to τ by the midpoint and adjusted once by 10⁻⁴. Rebuild all inequalities using the local moment/geometry framework, no direct appeal to Xiang's theorem or archive verification. Above 0.3884, S≥15R/16.
