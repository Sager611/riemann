# Class 3 — deformations of ℂP² ⊂ ℝ⁸ (agent a research track, 2026-12-01)

ι(z) = zz* − I/3 ∈ Herm₃⁰ ≅ ℝ⁸, |ιz − ιw|² = 2 − 2|⟨z, w⟩|², diametral pairs = orthogonal pairs O; b(ℂP²) = 9 (≤ 9 R045; ≥ 9 by the spectral map σ: S⁸ → M(ℂP²) and Lemma T(a)).
For b ≥ 10 a deformation must change the closed relation, not just the metric: b of a compact set depends only on (X, diametral relation).

| mechanism | status | reason |
|---|---|---|
| supersets / unions of copies of ℂP² with the same diameter | dead, proved (Lemma R) | ball hull W_R, cover extends |
| any set whose diametral pairs have orthogonal top (or bottom) eigenspaces, in particular every U(3)-invariant convex body and its subsets of equal diameter | dead, proved (Lemma S, spectral.md, review R5′) | label z by the ℂP²-colours of E_top(z) |
| small deformations: any continuous φ with ‖φ − ι‖∞ < 8.17·10⁻⁷ | dead, proved (review R6′; margin μ₀ = 0.00215 rad from a double-precision evaluation of the certified radii) | below |
| smooth deformations keeping the whole relation O diametral | none except similarities and reparametrisations, to first order (numerical, polynomial degree ≤ 4) | below |
| "thickening" the relation (partners of dimension 4) | impossible (proved; review R6′) | normal-cone dimension bound |
| folding ℂP² into ℝ⁷ (the n = 7 analogue) | impossible, quantitatively (proved, T2, review R1′) | spectral sphere S⁸ |

## Small deformations (C⁰ robustness)
The certified 9-cover has same-part pairs with d_FS ≤ π/2 − μ₀, μ₀ = 0.00215 rad (rounded down from check.py's float max angle sum 1.568645, `cp2_margin.py`; the exact integer check certifies only a positive margin — a rigorous μ₀ needs the angle sums in interval arithmetic), so |⟨z, w⟩|² ≥ sin²μ₀ = 4.6·10⁻⁶ inside a part. For ‖φ − ι‖∞ ≤ ε: |K_φ − K_ι| ≤ 2√2·2ε + 4ε² =: δ (K = squared distance), so a diametral pair of φ(ℂP²) has K_ι ≥ 2 − 2δ, i.e. |⟨z, w⟩|² ≤ δ. If δ < sin²μ₀, i.e. ε < ε* = (√(2 + sin²μ₀) − √2)/2 = 8.17·10⁻⁷ for μ₀ = 0.00215 (review R6), no part φ(C_j) contains a diametral pair, so b(φ(ℂP²)) ≤ 9. The radius is tiny because the certified margin is; the certified cover gives μ_opt ≥ 0.00215 for the best possible margin; R045's net thresholds are feasible values found by tabu and do not certify an upper bound on μ_opt (reviews R6, R6′).

## First-order rigidity (numerical, `rigidity.py`, `rigidity2.py`)
Deformation φ = ι + εη. K_φ = K_ι + 2εL + O(ε²), L(z, w) = ⟨ιz − ιw, ηz − ηw⟩. K_ι has a Morse–Bott maximum along O (K_ι = 2 − 2|ζ|², ζ = ⟨z, w⟩ ∈ ℂ a normal coordinate), so for small ε the diametral set of φ concentrates near argmax(L|_O) unless L|_O is constant. Tangential η (η(z) ∈ T_z) give L = 0 on O (first-order maximality), i.e. reparametrisations; so only the normal part of η matters.
Computation: η = polynomial of degree ≤ DEG in the coordinates of ι(z) (all of ⊕_{j≤DEG} V_(j,j) ⊗ ℝ⁸), condition L = const on 3000–6000 random orthogonal pairs, solution space projected to normal fields at 150 sample points, compared with the normal parts of the trivial solutions (so(8)·ι + ℝι + constants):
| set | DEG | solutions | normal rank of solutions | normal rank of trivial ones | nontrivial |
|---|---|---|---|---|---|
| ℂP² ⊂ ℝ⁸ | 2, 3, 4 | 91–92, 252, 604 | 29, 29, 29 | 29 | 0 |
| ℝP² ⊂ ℝ⁵ | 2, 3, 4, 5 | 28, 48, 76, 112 | 13 | 13 | 0 |
| ℝP³ ⊂ ℝ⁹ (external) | 2, 3 | 85, 179 | 40, 40 | 40 | 0 |
(singular-value gaps ≥ 10¹⁴.) So the projector sets are infinitesimally rigid: a smooth deformation that keeps the whole orthogonality relation diametral is, to first order, a similarity plus a reparametrisation; every other deformation loses most of the relation at first order, which can only help a 9-cover.

## Thickening is impossible
At a point x of an r-dimensional set X ⊂ ℝ⁸ with p-dimensional partner set, the completion's normal cone at x has dimension ≥ p + 1; boundary points of a convex body in ℝ⁸ with normal cones of dimension ≥ k form a set of Hausdorff dimension ≤ 8 − k (Anderson–Klee/Zajíček). So r + p ≤ 7: a 4-dimensional deformation of ℂP² has partner sets of dimension ≤ 3 (ℂP² itself: 2), never a neighbourhood of O.

## Verdict
No deformation mechanism for ℂP² survives: supersets (Lemma R), spectral modifications (Lemma S), small perturbations (robustness), smooth relation-preserving flexes (rigidity, numerical). Open only: large non-spectral deformations creating new 3-dimensional partner sets — no candidate known, and by Lemma T they would still need an equality-case obstruction at 9 labels.
