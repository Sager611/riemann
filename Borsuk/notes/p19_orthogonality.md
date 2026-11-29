# Orthogonality graphs of non-obtuse sets in ℝ⁴ (own lemma, 2026-11-29)

**Lemma N.** Let S ⊂ ℝ⁴ be a finite set of unit vectors with ⟨x, y⟩ ≥ 0 for all x, y ∈ S, and G its orthogonality graph (x ~ y iff ⟨x, y⟩ = 0). Then χ(G) ≤ 5.

Proof. *Case 1: G has a triangle* a, b, c. Let d be a unit vector orthogonal to a, b, c and write x = αa + βb + γc + δd; non-obtuseness gives α, β, γ ≥ 0. If x ⟂ y then δ_x δ_y = −(α_xα_y + β_xβ_y + γ_xγ_y) ≤ 0, so {δ > 0} and {δ < 0} are independent. On {δ = 0} the vectors lie in the closed positive orthant of a, b, c, where x ⟂ y iff their supports are disjoint; colouring by the smallest index of the support is proper (3 colours). Total 5 colours.
*Case 2: G is triangle-free and has an edge* a ⟂ b. Write x = αa + βb + p with α, β ≥ 0 and p ⟂ a, b (a 2-plane P). Let B = N(b) (contains a). Triangle-freeness gives N(a) ∩ N(b) = ∅ and B independent. Colour B with colour 5. Every x ∉ B ∪ {b} with p_x = 0 is a positive combination of a, b, hence orthogonal to nothing: colour 2. Every other x ∉ B ∪ {b} has p_x ≠ 0: colour it k ∈ {1, 2, 3, 4} by the half-open quarter arc [kπ/2, (k+1)π/2) containing the angle of p_x in P; two such vectors in one arc have ⟨p_x, p_y⟩ > 0, so ⟨x, y⟩ > 0. Colour b with 1: its neighbours are exactly B. Every edge is bichromatic.
*Case 3: no edges.* One colour. ∎

**Corollary.** Every finite X ⊂ ℝ⁴ lying on a sphere of radius diam(X)/√2 splits into 5 parts of smaller diameter (diametral pairs are exactly the orthogonal pairs of the non-obtuse set of directions from the centre). With Kupavskii (arXiv:1306.3910, Thm 2: radius > diam/√2 gives 4 parts), a counterexample on a sphere needs radius < diam(X)/√2, i.e. diametral angle > 90°.

**Contrast (computation, R041).** The orthogonality graph of the 1,236 vectors of the H4 orbit H4:01 (2,400 points) in the closed hemisphere around one point (72 of them on the boundary sphere) is not 5-colourable: kissat UNSAT in 14 s, drat-trim VERIFIED (50 s); Borsuk/code/d1_local_sat.py. So the orthogonality graph of ℝ⁴ has chromatic number ≥ 6 (Kochen–Specker gives ≥ 5); Lemma N shows the obstruction needs obtuse pairs.
