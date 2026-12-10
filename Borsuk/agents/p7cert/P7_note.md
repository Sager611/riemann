# P7 certified: nearest-contact cells split K into 5 parts when r ≥ 0.38302 (n = 4), sharp at r* = 0.3830014; power cells extend this to r ≥ 0.3795

Agent a research track, December 2026. Labels: **proved** (Lemmas C, E, R, D, L, the patch bounds; reviewer review 2026-12-01: reduction NO GAPS, box certificate two minor gaps fixed below), **certified** (Theorem, by exact rational and outward-rounded interval computation; scripts below), **numerical** (marked).

## Theorem P7(r₀)
Let K ⊂ ℝ⁴ be compact, diam K = 1, with smallest enclosing ball B(o, √r), r ≥ r₀ = 0.38305 (first version: r₀ = 1957/5000 = 0.3914). Let p_1, …, p_5 be the contacts of Lemma C and C_i = {x : |x − p_i| ≤ |x − p_j| ∀ j}. Then diam(K ∩ C_i) < 1 for every i, so K splits into 5 parts of smaller diameter (ties to the smallest index).

It suffices to show diam K'_i < 1 for K'_i = {x : |x − p_i| ≤ |x − p_j| ≤ 1 ∀ j ≠ i} ⊇ K ∩ C_i (as p_j ∈ K). The ball B(o, √r) is not used.

## 1. Reduction to a box of configurations
**Lemma C (contacts; ABPR Lemma 2).** If r > 3/8, some 5 contacts p_a ∈ K, |p_a − o|² = r, are affinely independent with o = Σ λ_a p_a, λ_a > 0, Σ λ_a = 1.
*Proof.* o ∈ conv(K ∩ ∂B) (standard for the smallest enclosing ball); by Carathéodory o is a convex combination of ≤ 5 contacts. If o ∈ conv of ≤ 4 contacts, these lie in a ≤ 3-dimensional affine space through o, have diameter ≤ 1 and smallest enclosing ball B(o, √r) inside that space, so r ≤ 3/8 by Jung in ℝ³. Hence every representation uses 5 contacts with positive weights, and they are affinely independent. ∎

Write q_ab = |p_a − p_b|² ≤ 1 and s_ab = 1 − q_ab ∈ [0, 1] (10 numbers). Fix i = 1 (relabel); the remaining S₄ acts on labels 2..5.

**Lemma E (edges).** r ≤ (2 + d)/(5 + 3d) with d = s_ab, for every pair ab. Hence s_ab ≤ d_max(r₀) = (2 − 5r₀)/(3r₀ − 1) = 215/871 = 0.246843 for r ≥ r₀ = 1957/5000.
*Proof.* Jung identity r = Σ_{a<b} λ_aλ_b q_ab (expand |Σλ_a(p_a − o)|² = 0). With q ≤ 1 and q_ab = 1 − d: r ≤ g(λ) = (1 − Σλ²)/2 − dλ_aλ_b. g is strictly concave (Hessian −I − d(e_ae_bᵀ + e_be_aᵀ), d < 1) and symmetric in (a, b) and in the other three labels, so its maximum on the simplex is at λ_a = λ_b = 1/(5 + 3d), others (1 − 2λ_a)/3, value (2 + d)/(5 + 3d). ∎ (Attained by the extremal family: 9 unit edges, one short edge.)

**Lemma R (radius).** For q as above, r = max_{μ ∈ Δ} Σ_{a<b} μ_aμ_b q_ab =: R(q); R is nondecreasing in every q_ab. If Q = (q'_ab) (zero diagonal), V = [e_1 − e_5, …, e_4 − e_5], A = VᵀQV ≺ 0, b = VᵀQe_5, then R(q') ≤ −½ bᵀA⁻¹b.
*Proof.* Σ_a μ_a|p_a − o|² = Σ_{a<b} μ_aμ_b q_ab + |o − Σμ_ap_a|², so r ≥ Σμμq with equality at μ = λ. Monotone: max of functions nondecreasing in q (μ ≥ 0). On the affine hull μ = e_5 + Vy the function is ½(2bᵀy + yᵀAy), concave when A ≺ 0, with maximum −½bᵀA⁻¹b ≥ R(q'). ∎
So a box [s_lo, s_hi] contains no admissible configuration with r ≥ r₀ if −½bᵀA⁻¹b < r₀ at q' = 1 − s_lo (checked in exact rationals).

**Symmetry.** Every configuration can be relabelled (fixing label 1) so that s_23 = max over pairs in {2..5}, s_12 ≥ s_13, s_14 ≥ s_15 (choose the pair, then the two transpositions fixing it).

## 2. Cell geometry (any 5 affinely independent points, origin-free)
Let e_j = p_j − p_1 (j = 2..5), E = Gram(e_j) (E_jj = q_1j, E_jk = (q_1j + q_1k − q_jk)/2: **affine in s**), ε = diag E. For x = p_1 + Σγ_je_j put t = Eγ and a = ε/2 − t. Then
- |x − p_j|² − |x − p_1|² = ε_j − 2t_j = 2a_j, so K'_1 = {a ≥ 0, γᵀEγ − 2t_j + ε_j ≤ 1 ∀ j};
- |x − y|² = (γ_x − γ_y)ᵀE(γ_x − γ_y) = (a_x − a_y)ᵀE⁻¹(a_x − a_y);
- with o the circumcentre, a_j = ⟨x − o, p_1 − p_j⟩ and (a)ᵀE⁻¹(a) = |x − o|².

**Lemma D (dual bound).** For d ∈ ℝ⁴, h(d) := max_{K'_1}⟨d, a⟩. For any ν, θ ≥ 0 with Θ = Σθ_j > 0 and w = d + ν − 2θ:
h(d) ≤ G := wᵀEw/(4Θ) + ⟨w, ε⟩/2 + Θ.
*Proof.* On K'_1, ⟨d, a⟩ ≤ ⟨d, a⟩ + Σν_ja_j − Σθ_j(γᵀEγ − 2t_j + ε_j − 1) = −⟨Ew, γ⟩ − ΘγᵀEγ + ⟨w, ε⟩/2 + Θ (using a = ε/2 − Eγ), and max_γ of this is wᵀEw/(4Θ) + ⟨w, ε⟩/2 + Θ (E ≻ 0). ∎
G is affine in s for fixed (d, ν, θ): bounds over a box of configurations are first-order exact.

**Diameter.** diam K'_1 = max_{d≠0} [h(d) + h(−d)]/‖d‖_E (‖d‖_E² = dᵀEd is the dual norm of ‖·‖_{E⁻¹}). So diam K'_1 < 1 iff Φ(d) := h(d) + h(−d) − ‖d‖_E < 0 for all d ≠ 0 (compactness).

**Lemma L (Lipschitz).** For admissible configurations with r ≥ r₀: |h(d) − h(d')| ≤ √(1 − r₀)‖d − d'‖_E.
*Proof.* |⟨d − d', a⟩| ≤ ‖d − d'‖_E ‖a‖_{E⁻¹} = ‖d − d'‖_E |x − o|, and Σ_a λ_a|x − p_a|² = |x − o|² + r ≤ 1 on K'_1 (all |x − p_a| ≤ 1, λ ≥ 0). ∎

## 3. Box certificate (p7cert.c)
Box s ∈ s_c + [−h, h] (dyadic). Directions d = Tv, T ≈ E(s_c)^{−1/2} (= L^{−T}, Cholesky; invertibility checked: ‖LᵀT − I‖_F < 1/2), v on the surface of [−1, 1]⁴ (Φ is 1-homogeneous). Patches: facet (axis, sign), v = v₀ + δ, δ ∈ [−σ, σ]³ on the free coordinates; 64 initial patches, split into 8 until certified (or failure at σ = 1/512 → the box is split). For each patch, numerical support points/multipliers at (s_c, ±Tv₀) (log-barrier Newton) give three bounds per side:
- **Q**: θ fixed, ν_j(d) = ν_j⁰ − (d − d₀)_j on Z = {j : a_j ≈ 0, ν_j⁰ ≥ max_patch|(Tδ)_j|} (so ν ≥ 0). Then w = w₀ ± P T δ (P = projector off Z) and G = A(s) + b(s)ᵀδ + δᵀC(s)δ exactly, A, b, C affine in s.
- **L**: G(±d₀; s) + √(1 − r₀)‖Tδ‖_{E(s)} (Lemma L).
- **V** (vertex): support point a* = τ1_S at (s_c) with spheres S, bisectors Z (|S| + |Z| = 4); multipliers μ(d) = L₄d, L₄ = G_A⁻¹ (KKT matrix), checked ≥ 0 on the patch. With g ≈ γ*, ℓ = Σ_{j∈S} (row j of L₄), Θ(d) = ℓᵀd, R = W + 2gℓᵀ (W = I + Π_Z L₄ − 2Π_S L₄): G = Θ(d)κ(s) + ⟨Rd, ε/2 − Eg⟩ + |Rd|²_E/(4Θ(d)), κ(s) = 1 + gᵀE(s)g − ⟨g, ε(s)⟩ (exact identity; R ≈ 0). The bilinear term (ℓᵀTδ)(κ(s) − κ(s_c)) and the R-terms are bounded by intervals; Θ(d) ≥ Θ_min > 0 checked. If S = ∅ (the vertex a = 0) the multipliers must be ν = −(±d) ≥ 0 exactly (L₄ = −I); then h(±d) ≤ 0 directly, since ⟨±d, a⟩ ≤ 0 for a ≥ 0.
**Combination** (all pairs, best kept): with n(s) = ‖Tv₀‖²_{E(s)} (affine), convexity of δ ↦ ‖T(v₀ + δ)‖_{E(s)} (tangent plane at δ = 0, gradient g(s)) and the Taylor bound −√(n_c + τ) ≤ −√n_c − τ/(2√n_c) + τ²/(8n_min^{3/2}), where n_min = n_c − Σ_k|n_k|h_k > 0 bounds n(s) from below on the whole box (centre included), so the Taylor segment stays above n_min:
Φ ≤ [A_c − √n_c] + Σ_k|A_k − n_k/(2√n_c)|h_k + (Σ|n_k|h_k)²/(8n_min^{3/2}) + Σ_i max_s|b_i(s) − g_i(s)|σ + Σ|C_im(s)|σ² + lip·σ·(Σ|T_dᵀE(s)T_d|)^{1/2} + extras.
Every quantity is evaluated in interval arithmetic with outward rounding (nextafter after each operation); √(1 − r₀) uses the double below r₀. A patch is accepted if the upper end is < −10⁻¹².

## 3′. Convexity reduction: 11 configurations suffice (main certificate)
**Lemma S (total defect).** If s ≥ 0 and R(1 − s) ≥ r₀, then Σ_k s_k ≤ d_max(r₀). Hence every admissible configuration with r ≥ r₀ lies in the simplex Δ = conv{0, d_max e₁, …, d_max e₁₀} (vertices: the regular simplex and the ten extremal-family configurations at r = r₀).
*Proof.* g(s) = R(1 − s) = max_μ Σ_{a<b} μ_aμ_b(1 − s_ab) is convex in s. On F_T = {s ≥ 0, Σ s = T} its maximum is at a vertex T e_k, where g = max_μ[(1 − Σμ²)/2 − Tμ_aμ_b] = (2 + T)/(5 + 3T) for T ≤ 1 (Lemma E) — strictly decreasing, = r₀ at T = d_max — and ≤ 3/8 < r₀ for T ≥ 1. So g < r₀ on F_T when T > d_max; Lemma R gives r = g(s) for admissible configurations. ∎

**Lemma V (vertex reduction).** Fix a direction d and multipliers (or multiplier rules depending only on d) ν±, θ± ≥ 0, Θ± > 0. Then Ψ(s) = G(d; ν⁺, θ⁺; s) + G(−d; ν⁻, θ⁻; s) − ‖d‖_{E(s)} is convex on Δ: G is affine in s (Lemma D), and dᵀE(s)d is affine and positive on Δ (E(s_v) ≻ 0 at the 11 vertices, certified by interval Cholesky, hence on their convex hull), so −√(dᵀE(s)d) is convex. Therefore max_Δ Ψ = max_v Ψ(s_v), and Ψ(s_v) < 0 for all 11 vertices implies h_s(d) + h_s(−d) < ‖d‖_{E(s)} for every admissible s with r ≥ r₀. (For the Lipschitz candidate, R_x‖Tδ‖_{E(s)} is replaced by R_x max_v ‖Tδ‖_{E(s_v)}, valid because ‖Tδ‖²_{E(s)} is affine in s.)
The configuration space thus disappears: the extremal family's endpoints and the regular simplex control everything, provided each direction admits **shared** multipliers. By Sion's theorem, min over shared multipliers of max_v Ψ(s_v) = max over mixtures w of [H(Σ w_v s_v) − Σ w_v ‖d‖_{E(s_v)}] (H(s) = h_s(d) + h_s(−d), concave), so near-optimal shared multipliers are the optimal multipliers of a mixture of vertices; p7vert finds the mixture by fictitious play.

**Certificate (p7vert.c, p7vert_run.py).** One direction branch and bound (T from the barycentre of Δ, invertibility checked), each patch with one multiplier rule (Q, L or V per side, from a mixture reference) whose patch bound (§3, with h = 0) is < 0 at all 11 vertices; interval arithmetic throughout; d_max rounded up to a dyadic and checked exactly.

| r₀ | patches | time | result |
|---|---|---|---|
| 0.3914 | 3,888 | 17 s | certified |
| 0.386 | 6,336 | 28 s | certified |
| 0.384 | 16,000 | 74 s | certified |
| 0.3835 | 18,208 | 139 s | certified |
| 0.3832 | 23,344 | 180 s | certified |
| 0.3831 | 27,232 | 375 s | certified |
| 0.38305 | 30,048 | 411 s | certified |
| 0.3830, 0.38295 (< r* = 0.3830014) | — | — | fails (soundness check) |

So nearest-contact cells give 5 parts for every r ≥ 0.38305, and they fail just below r* = 0.3830014: the threshold is sharp to 5·10⁻⁵. The box-based run (§4) is an independent confirmation down to r₀ = 0.385.

## 4. Computation (certified, first method: configuration boxes)
Driver p7drive.py: branch and bound over s ∈ [0, DMAX]¹⁰ (DMAX = dyadic ≥ d_max); leaves: outside the fundamental domain, r-pruned (Lemma R, exact rationals), or certified by p7cert. A float proxy (vertex-pair diameters with gradients) only decides when to call p7cert.
**r₀ = 1957/5000:** 627 nodes, 314 leaves = 17 fundamental + 236 r-pruned + 61 certified (1,035,264 direction patches), 190 s on . Independent check verify_p7.py: DMAX ≥ d_max exactly; the leaves partition the root box (recursive midpoint reconstruction, exact dyadics); every fundamental and r leaf re-proved exactly; every certified leaf re-run (ok). Output verify_0.3914.out: ALL CHECKS PASSED.

## 5. Sharpness (numerical)
The worst configuration is the family (9 unit edges, short edge s between two contacts other than p_1), r = (2 + d)/(5 + 3d); the cell of a high-weight contact has diameter 0.874 (s = 1, = √(3 − √5)), 0.914 (r₀), 1 at s* = 0.655433, r* = 0.3830014. Below r*, x and y at opposite vertices (a = τ(1,0,1,0), τ(0,1,0,1)) of one cell are at distance > 1: contact cells fail. Lower r₀ runs (0.388 … 0.384) on AWS.

## 6. Settlement obligations and Lean plan (main lemma)
Target (Mathlib, E = EuclideanSpace ℝ (Fin 4)): for p : Fin 5 → E admissible (pairwise dist ≤ 1, circumcentre in the interior of the hull) with circumradius² ≥ r₀, every set {x | ∀ j, dist x (p 1) ≤ dist x (p j) ∧ dist x (p j) ≤ 1} has diameter < 1.
| step | statement | status | Lean obligation |
|---|---|---|---|
| C | contacts: r > 3/8 ⇒ 5 affinely independent contacts, circumcentre interior | proved on paper (ABPR Lemma 2) | smallest enclosing ball (existence, o ∈ conv(contacts)), Jung in ℝ³ — not in Mathlib |
| cells | K ∩ C_i ⊆ K'_i; parts cover K | proved | easy |
| E, R, S | edge bound, r = max_μ Σμμq, total defect Σ s ≤ d_max | proved (reviewed) | quadratic optimisation on a simplex; convexity |
| coord | a-coordinates, |x − y|² = (a − b)ᵀE⁻¹(a − b) | proved | linear algebra in a basis |
| D, L | dual bound affine in s; Lipschitz √(1 − r₀) | proved (reviewed) | completing the square; Cauchy–Schwarz |
| V | convexity reduction to the 11 vertices | proved (reviewed) | convexity of −√(affine) |
| patch | patch bound (tangent plane of a norm, Taylor, candidates Q/L/V) | proved (reviewed) | real inequalities |
| comp | 3,888 patches × 11 vertices (r₀ = 0.3914) or 30,048 (r₀ = 0.38305) | certified (interval arithmetic, p7vert.c) | reflective checker over exact dyadic intervals with a soundness proof, run by native_decide (≈ 10⁸ small-integer operations at r₀ = 0.3914) |
Finite-to-bounded: none needed (the theorem is for arbitrary compact K; bounded K → closure). Strict margin: each part has diameter < 1 (strict), as Borsuk requires; no uniform margin is claimed.
Cost estimate: algebraic steps 1–2 weeks of Lean; checker soundness about 1 week; the computation itself minutes.

## 7. Power cells below r* (P7Pow(0.3795, ¼); certified, method reviewed)
Rule (crux, powd:β): weights w_a = β D_a, D_a = Σ_{b≠a}(1 − |p_a − p_b|²), cell a = {x : |x − p_a|² − w_a ≤ |x − p_b|² − w_b, |x − p_b| ≤ 1 ∀ b}. The weights are affine in the squared-edge defects s, so the cell constraint a_j ≥ c_j(s) = β(D_{j+1} − D_0)/2 is affine in s and Lemma V (11 vertices) still holds; the extra constraint |x − p_0| ≤ 1 gets its own multiplier θ₀₀; the circumball is not used. **Theorem P7Pow(759/2000, ¼)**: for r ≥ 0.3795 the 5 power cells split K into parts of diameter < 1 — certified by an exact rational check (pow_cert_0.3795.txt, 5,436 direction leaves, rules B/Q/M), proof chain LEAN_CERT.md (reviewers NO GAPS 03:45 and 03:51 UTC 2026-12-02). Limits (numerical): the single-simplex vertex method fails below ≈ 0.3792 (β ∈ [0.23, 0.27]); crux's adversary puts the limit of powd:¼ itself at ≈ 0.3785; any power diagram of the contacts fails on F2 at r ≤ 0.3753 (crux).
Contact cells in the same format: P7Cell(19151/50000 = 0.38302), cell_cert_0.38302.txt (5,849 leaves), and P7Cell(1957/5000), cell_cert_0.3914.txt (249 leaves); both exactly checked.

## Files (Borsuk/agents/p7cert/)
LEAN_CERT.md (Lean-ready statements and certificate format), powlean.py (certificate generator), powlean_check.py (exact checker), cell_cert_0.3914.txt, cell_cert_0.38302.txt, pow_cert_0.3795.txt, powvert.py (vertex-method feasibility), powcheck.py (primal cross-check), aws_powcert2.sh, 
p7vert.c + p7vert_run.py (main certificate, convexity reduction), p7cert.c (box certifier), p7drive.py (box driver), verify_p7.py (box checker), drv_0.3914.jsonl, verify_0.3914.out, aws/ (box runs 0.388–0.384 and verifications), c_sound.py, c_sound2.py, c_test3.py (soundness tests), falsifier.py, falsifier_points.json, compromise.py, compromise2.py (shared-multiplier experiments), p7c.py (float prototype), regular_cell.md (Lemma REG).
