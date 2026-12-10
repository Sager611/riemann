# Class 2 — orbits of compact groups in 8-dimensional representations (agent a research track, 2026-12-01)

Setting: G compact, acting orthogonally on ℝ⁸, X = G·v (v ≠ 0), D = diam X, partner set P(x) = {y ∈ X : |x − y| = D}.

**O1 (unique partners).** If D > 0 and some (hence, by homogeneity, every) point of X has exactly one diametral partner, the partner map ι is a continuous fixed-point-free involution of X, and b(X) ≤ dim X + 2 ≤ 9, with 9 only for X = S⁷.
Proof. ι(x) = the unique y with |x − y| = D; continuity by compactness and uniqueness; ι² = id; no fixed points (D > 0). A compact smooth r-manifold with a free involution has ind_ℤ₂ ≤ r, so there is a ℤ₂-map g: X → S^r. The r + 2 closed sets A_i = {y ∈ S^r : ⟨y, v_i⟩ = max_j ⟨y, v_j⟩} (v_0, …, v_{r+1} a regular simplex) contain no antipodal pair (else all ⟨y, v_j⟩ would be equal, forcing y = 0). The sets g⁻¹(A_i) cover X and contain no pair (x, ιx). If dim X = 7 the orbit is open and closed in the sphere S(0, |v|), so X = S⁷.

**O2 (central symmetry).** If −v ∈ X (e.g. −1 ∈ ρ(G)), then X = −X lies on S(0, |v|), D = 2|v| is attained exactly at antipodal pairs (|x − y| ≤ |x| + |y| with equality iff y = −x), so O1 applies: b(X) ≤ dim X + 2.

**Consequences for the brief's examples.**
| group, representation | orbits | b |
|---|---|---|
| Spin(7), SU(4), Sp(2), Sp(2)·Sp(1), SO(8) on ℝ⁸ | S⁷ (transitive) | 9 (tight) |
| SU(2) on Sym³ℂ² ≅ ℂ⁴ (spin 3/2) | −1 acts as −1: O2, dim ≤ 3 | ≤ 5 |
| U(2), SU(2)×U(1) on ℂ⁴ with a nontrivial central character (e.g. Sym³ℂ² ⊗ scalars, ℂ² ⊕ ℂ²), so −I is in the image | O2, dim ≤ 4 | ≤ 6 |
| SO(4)×SO(2) on ℝ⁴⊗ℝ² | (−1, 1) acts as −1: O2; generic orbits (distinct singular values) have dimension 7 − 1 = 6 | ≤ 8 |
| SU(3) adjoint, spectrum (2,−1,−1)/√6 | ℂP² | 9 (≤ 9 R045; ≥ 9: the spectral map σ: S⁸ → M(ℂP²) of T2 and Lemma T(a)) |
| SU(3) adjoint, other spectra λ₁ > λ₂ > λ₃ | flags; unique partner U·diag(λ₃,λ₂,λ₁)·U* (the reversing permutation is the unique minimiser of Σλᵢλⱼ|Wᵢⱼ|² over the Birkhoff polytope): O1, dim 6 | ≤ 8 |
| T² ⊂ U(4) on ℂ⁴, Clifford weights | projective Clifford torus | 7 (sections.md C1.3) |
| SO(3) on ℝ³ ⊕ Sym₀(ℝ³), v = (c e₁, μ(e₁e₁ᵀ − I/3)) | 2-sphere x_n = (c n, μ(nnᵀ − I/3)), |x_n − x_m|² = 2c²(1 − t) + 2μ²(1 − t²), t = n·m; maximal at t* = −c²/(2μ²): if 0 < c² < 2μ² the partners form the circle n·m = t* (codimension 1), if c² ≥ 2μ² antipodal (O1); c = 0 gives the Veronese ℝP² | ≤ 8 (c ≠ 0: closed octants, angular diameter 90° < arccos t*), ≤ 4 (antipodal), 6 (c = 0) |

So no orbit of the brief's list (SU(3) adjoint, Spin(7), SU(2) spin-3/2, SO(4)×SO(2)) is a counterexample; status: **proved** (review R6 gaps fixed: D > 0, SO(4)×SO(2) dimension 6, central character, c = 0 case, ℂP² lower bound; fresh review R6′: O1, O2 and all table bounds check out, one remark corrected as prescribed).

Remaining (not classified; remark, not a theorem): orbits with non-unique partners and −v ∉ G·v. By the normal-cone bound (boundary points of a convex body in ℝ⁸ with normal cones of dimension ≥ k form a set of Hausdorff dimension ≤ 8 − k), an r-dimensional orbit with p-dimensional partner sets has r + p ≤ 7, so codimension 1 forces r ≤ 4. For SO(3) (irreducible representations of real type), a nonconstant matrix coefficient that is a class function needs some irreducible of dimension d with multiplicity ≥ d, hence ≥ 9 real dimensions, the minimum being three copies of spin 1 — M₃(ℝ) ⊃ SO(3), the cited source's ℝP³ (review R6′); for quaternionic-type representations this count fails (SU(2) on ℍ: Re(g), multiplicity 1), but those contain −1 and fall under O2.
