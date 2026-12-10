# Lemma S — spectral transfer: sets in the trace-one slice V ≅ ℝ⁸ of Herm₃(ℂ) ≅ ℝ⁹ whose diametral pairs have orthogonal top eigenspaces split into 9 parts (agent a research track, 2026-12-01)

Status: **proved** — Lemma S sound (review R5); S1 revised after R5 (compactness, ζ-normalisation, codimension claim withdrawn, scalar endpoints); fresh review R5′: no gaps (I/3 is interior since the S₃-orbit of a non-central point spans a triangle around the centre; parts can be disjointified).

## Setting
V = {z ∈ Herm₃(ℂ) : tr z = 1} ≅ ℝ⁸, Frobenius metric. For z ∈ V let E_top(z) be the eigenspace of its largest eigenvalue (dimension 1 or 2 unless z = I/3) and E_bot(z) that of its smallest. P = {uu*} ≅ ℂP² (R045): there are closed sets F₁, …, F₉ covering ℂP² with no orthogonal pair inside any F_j (certificate certs/cp2_9part).

## Lemma S
Let X ⊂ V be compact with diam X = D > 0 such that for every diametral pair (z, z′) (|z − z′| = D)
  (H_top)  E_top(z) ⊥ E_top(z′)   [or (H_bot): E_bot(z) ⊥ E_bot(z′)].
Then X splits into 9 parts of diameter < D.

Proof (H_top; H_bot is the same with E_bot). L(z) = {j : F_j contains a line of E_top(z)} ≠ ∅, C_j = {z ∈ X : j ∈ L(z)}; the C_j cover X.
- C_j is closed: if z_n → z, u_n ∈ E_top(z_n) unit with [u_n] ∈ F_j, pass to u_n → u; then [u] ∈ F_j and z u = lim z_n u_n = lim λ_max(z_n) u_n = λ_max(z) u, so u ∈ E_top(z).
- C_j has no diametral pair: if z, z′ ∈ C_j are diametral, lines ℓ ⊆ E_top(z), ℓ′ ⊆ E_top(z′) lie in F_j and ℓ ⊥ ℓ′ by (H_top), contradicting the choice of F_j.
C_j is compact without diametral pairs, so diam C_j < D. ∎

## Corollary S1 — unitarily invariant convex bodies
Let K ⊂ Π = {λ ∈ ℝ³ : Σλᵢ = 1} be a compact convex S₃-invariant set with diam K = w > 0, and W_K = {z ∈ V : spec(z) ∈ K} (these are exactly the U(3)-conjugation-invariant convex bodies of V; W_K has constant width iff K has, Lemma R(a)). Then every X ⊆ W_K with diam X = w (in particular W_K) splits into 9 parts. (Apply Lemma S to the compact W_K and intersect its 9 parts with X: a part of W_K without diametral pair has diameter < w, so does its trace on X.)
Proof. (i) Diametral pairs of W_K (as in Lemma R): tr(zz′) ≥ ⟨λ↓(z), λ↑(z′)⟩ (von Neumann) gives |z − z′|² ≤ |λ↓(z) − λ↑(z′)|² ≤ w², with equality iff z = U diag(λ↓)U*, z′ = U diag(μ↑)U* for one unitary U = (u₁, u₂, u₃) and λ↓, μ↑ ∈ ∂K at distance w. A diametral pair of X is one of W_K.
(ii) Then E_top(z) = span{uᵢ : λᵢ = λ₁} ∋ u₁ (index set {1} or {1,2}) and E_top(z′) = span{uᵢ : μᵢ = μ₃} (index set {3} or {2,3}); they are orthogonal unless both are 2-dimensional, i.e. λ↓ = p₆₀ := the point of ∂K on the wall λ₁ = λ₂ with λ₃ smaller, and μ↑ = (μ₁, μ₂, μ₂) whose decreasing arrangement is the corresponding wall point; in the complex coordinate ζ(λ) = λ₁ + ωλ₂ + ω²λ₃ (ω = e^{2πi/3}; S₃ acts as the dihedral group D₃, cyclic shifts = rotations by 120°, λ₂ ↔ λ₃ = conjugation) these are the boundary points p₆₀, p₁₈₀ of K on the rays of argument 60° and 180°. So (H_top) fails only if |p₆₀ − p₁₈₀| = w. Likewise (H_bot) fails only if |p₀ − p₂₄₀| = w.
(iii) Both cannot fail. ζ scales distances by √(3/2) (|ζ(λ) − ζ(μ)|² = (3/2)|λ − μ|²). By D₃-symmetry ζ(p_θ) = r₀e^{iθ} for θ ∈ {0, 120, 240} and r₁e^{iθ} for θ ∈ {60, 180, 300}, so |p₀ − p₂₄₀| = √3 r₀/√(3/2) = √2 r₀ and |p₆₀ − p₁₈₀| = √2 r₁. Both failing means r₀ = r₁ = w/√2, but then |p₀ − p₁₈₀| = (r₀ + r₁)/√(3/2) = 2w/√3 > w = diam K. So (H_top) or (H_bot) holds globally on W_K, Lemma S applies to W_K, and the parts are intersected with X as above. ∎

## What this kills (n = 8 lane)
- **Lemma R(c) again, in one line**: K = Reuleaux triangle on e₁, e₂, e₃ (W_K = ball hull of ℂP²), (H_top) holds.
- **Singular constant-width bodies.** For K a D₃-symmetric Reuleaux 9-gon (vertices at arguments 40°k), W_K is an index-tight (constant width) body whose wall-vertex orbit {a·xx* + b(I − xx*)} ≅ ℂP² has 3-dimensional partner sets in W_K (a 1-parameter arc of spectra × a ℂP¹ of aligned frames; partners lie in other strata, so inside the orbit itself the relation is ℂP¹, codimension 2 — review R5), i.e. normal cones of dimension 4, the maximum allowed in ℝ⁸ for a 4-dimensional stratum (the orbit alone has diameter √3·w/(2 sin 80°) < w, review R5′). These are the singular bodies where an equality-case obstruction would have to live, and they split into 9 parts.
- Every U(3)-invariant convex body of ℝ⁸ ≅ V (smooth K: e.g. the Euclidean ball; all D₃-symmetric Reuleaux polygons; non-constant-width K), and every subset of the same diameter.
- More generally any compact X ⊂ V whose diametral pairs consist of non-scalar matrices, simultaneously diagonalisable with opposite orderings (the "spectral" mechanism of external #156), and avoid the double–double case (scalar endpoints such as I/3 must be excluded: E_top(I/3) = ℂ³).

## Same principle for every Euclidean Jordan algebra (remark, same proof)
For a Euclidean Jordan algebra J with trace-one space J₁ and projector (primitive idempotent) set P_J, let E_top(z) be the spectral projection of the largest eigenvalue. If X ⊂ J₁ is compact and every diametral pair has orthogonal top projections, then b(X) ≤ b(P_J) (label z by the colours of the primitive idempotents below E_top(z); upper semicontinuity of E_top gives closed parts). For trace-one dimension d ≤ 8 every J is a direct sum of spin factors (P_J = S^{d−1} ⊂ ℝ^d, b = d + 1), Sym₃(ℝ) (ℝP² ⊂ ℝ⁵, b = 6), Herm₃(ℂ) (ℂP² ⊂ ℝ⁸, b = 9) and their complete joins, all with b(P_J) = d + 1 (NOGO "Jordan-algebra projector sets"). So in every dimension d ≤ 8, Jordan-spectral sets with (H_top) or (H_bot) satisfy Borsuk.

## Same principle elsewhere (remarks)
- Spin factor: X ⊂ ℝ⁸ = trace-one part of ℝ ⊕ ℝ⁸, top idempotent ↦ direction n(z) ∈ S⁷; if diametral pairs have opposite directions, pull back the 9-cover of S⁷.
- Sym₃(ℝ) (ℝ⁵): sets with (H_top) split into 6 (ℝP²). Sym₄(ℝ) (ℝ⁹): (H_top) only gives b(ℝP³) (≥ 11), no bound.
