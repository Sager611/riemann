# Non-obtuse sets: orthogonality colourings (own lemmas, 2026-11-29)

Setting. S ⊂ ℝⁿ finite, unit vectors, ⟨x, y⟩ ≥ 0 for all x, y ∈ S ("non-obtuse"); G(S) its orthogonality graph. Put the points on a sphere of radius D/√2: pairwise distances are ≤ D and equal D exactly on orthogonal pairs, so G(S) is the diameter graph and S is a Borsuk counterexample in ℝⁿ iff χ(G(S)) ≥ n + 2. Let c(n) = max χ(G(S)). Orthonormal bases give c(n) ≥ n; two non-obtuse sets in orthogonal subspaces form a non-obtuse set whose graph is the join, so c(a + b) ≥ c(a) + c(b).

**Lemma K (a big clique).** If G(S) contains n − 1 pairwise orthogonal vectors a₁, …, a_{n−1}, then χ(G(S)) ≤ n.
Proof. Let d be a unit vector orthogonal to all aᵢ; x = Σ αᵢ aᵢ + δ d with αᵢ = ⟨x, aᵢ⟩ ≥ 0. Colour x by n if δ > 0, or if x = −d; otherwise by the smallest i with αᵢ > 0. If x ⟂ y then Σ αᵢˣαᵢʸ + δₓδ_y = 0 with nonnegative first terms. Two vertices of colour n: both δ > 0 gives a positive sum; −d excludes δ > 0 vertices (⟨x, −d⟩ = −δₓ ≥ 0). Two vertices of a colour i < n have δ ≤ 0, so every term vanishes and their supports are disjoint, contradicting the common smallest index. ∎

**Lemma N′ (n = 4).** c(4) = 4: every finite non-obtuse set in ℝ⁴ has a 4-colourable orthogonality graph. (Improves Lemma N, Borsuk/notes/p19_orthogonality.md, from 5 to 4.)
Proof. A triangle gives Lemma K. Let G be triangle-free. If every edge has an endpoint of degree 1, G is a star forest (2 colours). Otherwise take an edge a ⟂ b with deg a, deg b ≥ 2, let P = {a, b}^⟂ (a plane) and write x = αa + βb + p with α, β ≥ 0, p ∈ P.
- If x ⟂ y then ⟨pₓ, p_y⟩ = −(αₓα_y + βₓβ_y) ≤ 0, so two vertices whose p lie in one half-open quarter of P (angle < π/2) are not adjacent.
- p = 0 only for a, b and for x = αa + βb with α, β > 0; the latter are isolated (a neighbour would be orthogonal to a and b: a triangle).
- x ∈ N(a) \ {b} has α = 0 and p ≠ 0; y ∈ N(b) \ {a} has β = 0 and p ≠ 0; non-obtuseness gives ⟨pₓ, p_y⟩ = ⟨x, y⟩ ≥ 0. So the direction sets D_a, D_b (both nonempty) are within π/2 of each other: fixing x₀ ∈ N(a) \ {b}, D_b lies in the closed half-circle around pₓ₀; let e be its first direction there, so D_b ⊂ [e, e + π] and D_a ⊂ [e − π/2, e + π/2].
- Quarters Q_k = [e + kπ/2, e + (k+1)π/2): D_a misses Q₂, D_b misses Q₃. Colour p ≠ 0 vertices by their quarter, a by 2, b by 3, isolated vertices arbitrarily. Every edge is bichromatic. ∎

**Corollary.** Every finite X ⊂ ℝ⁴ on a sphere of radius diam(X)/√2 splits into 4 parts of smaller diameter (with Kupavskii arXiv:1306.3910 Thm 2: also for radius > diam/√2). So every spherical counterexample in ℝ⁴ has diametral angle > 90°.

**Consequence for n = 8.** The join of two 90°-sets in orthogonal ℝ⁴'s (radius D/√2 each, all cross pairs at distance D) has χ = χ₁ + χ₂ ≤ 8 < 10: no counterexample in ℝ⁸ of this type.

**Lemma L (lift).** If X ⊂ ℝⁿ is finite, lies on a sphere of radius r ≤ diam(X)/√2 = D/√2 and has diameter D, then x ↦ (x, h), h = √(D²/2 − r²), preserves all distances and puts X on the sphere of radius D/√2 in ℝⁿ⁺¹: its directions form a non-obtuse set whose orthogonality graph is the diameter graph of X, inside the hyperplane x_{n+1} = h. So χ(G(X)) ≤ c(n + 1).
Consequence: c(5) = 5 would prove Borsuk's conjecture for every finite subset of a sphere in ℝ⁴ (radius ≤ D/√2 by the lift, radius > D/√2 by Kupavskii), and would close the D1 search (orbit subsets are spherical) and the 90° class in ℝ⁵ at once.

**Proposition S (spherical sets in ℝ⁴).** A finite X on a sphere in ℝ⁴ with diametral angle θ ∉ (90°, arccos(−2/3) = 131.81°) splits into 5 parts of smaller diameter. θ < 90°: Kupavskii (arXiv:1306.3910, Thm 2, 4 parts). θ = 90°: Lemma N′ (4 parts). θ ≥ 131.81°: the 5 Voronoi cells of an inscribed regular simplex are spherical tetrahedra with vertex angles 104.48° and diameter arccos(−2/3), attained only by the midpoints of opposite edges (⟨m₁₂, m₃₄⟩ = −2/3); a generic rotation keeps X off those points, so no cell contains a pair at angle θ. Open window: θ ∈ (90°, 131.81°), where every single-orbit and orbit-union case tested is 5-colourable (R048, R050).

**Corollary K′ (lift + Lemma K).** A finite spherical X ⊂ ℝⁿ with diametral angle θ ≥ 90° whose diameter graph contains K_n (n points pairwise at angle θ; needs cos θ ≥ −1/(n − 1)) splits into n + 1 parts: Lemma L lifts X to a non-obtuse set in ℝⁿ⁺¹ with the diameter graph as orthogonality graph, and Lemma K applies with the (n)-clique. For n = 4 this settles every spherical set whose diameter graph contains K₄ (θ ≤ 109.47°); the open part of the window consists of K₄-free diameter graphs, triangle-free when θ > 120°.

**Open (target).** c(5): Lemma K covers K₄ ⊂ G; with a triangle and no K₄ (residual plane) the quarter argument fails because ⟨x, y⟩ = α₃ˣα₃ʸ + ⟨pₓ, p_y⟩ for x ⟂ a₁, y ⟂ a₂ no longer forces directions within π/2. A non-obtuse set in ℝ⁵ with χ = 7 would be a finite, exact (SAT-certifiable, Lean-checkable) Borsuk counterexample; in ℝ⁶, ℝ⁷, ℝ⁸ the targets are χ = 8, 9, 10. Search: Borsuk/code/nonobtuse_cegar.py (2-level CEGAR over vector pools; FREE = n − 1 removes K_{n−1} by Lemma K).
