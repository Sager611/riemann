# Lemma T — the topological ceiling d + 1 for diameter graphs (agent a research track, 2026-12-01)

Status: proof written; reviewers R1 (Lemma T, D) and R2 (T2) found only normalisation/edge-case gaps, fixed below; fresh re-review pending ([local file]) (sanity check `lemmaT_check.py`). Graph-level corollaries (T1) overlap with agent `graph` (Borsuk/agents/graph/notes); this note's own lane is the continuum version and T2.

## Setting
X ⊂ ℝ^d compact (finite allowed), D = diam X > 0, R = {(x, y) ∈ X² : |x − y| = D} (irreflexive, closed).

**Measure box space.** M(X) = {(μ⁺, μ⁻) : finite Borel measures ≥ 0 on X, |μ⁺| + |μ⁻| = 1, supp μ⁺ × supp μ⁻ ⊆ R}, weak* topology (compact), free involution (μ⁺, μ⁻) ↦ (μ⁻, μ⁺).
Two-sided version M′(X) = {(μ⁺, μ⁻) ∈ M(X) : |μ⁺| = |μ⁻| = ½} (= pairs of probability measures P± = 2μ± with supp P⁺ × supp P⁻ ⊆ R; reviewer R1: normalisation fixed this way).
For finite X, M(X) is the geometric realisation of the box complex B₀(G) of the diameter graph G = G_D(X), and M′(X) that of Hom(K₂, G) ≃ B(G) (Matoušek–Ziegler hierarchy).

## Key identity
If x, x′ ∈ supp μ⁺ and y, y′ ∈ supp μ⁻ then (x, y′), (x′, y) ∈ R, so by polarisation
  ⟨x − y, x′ − y′⟩ = ½(|x − y′|² + |x′ − y|² − |x − x′|² − |y − y′|²) = D² − ½|x − x′|² − ½|y − y′|² ≥ 0.
Integrating against P⁺ ⊗ P⁻ ⊗ P⁺ ⊗ P⁻ (P± = μ±/|μ±|, barycentres c±):
  |c⁺ − c⁻|² = D² − Var P⁺ − Var P⁻ ≥ D² − 2R_J² ≥ D²/(d + 1),
where Var P ≤ R_J² (circumradius of X) and Jung gives R_J² ≤ D² d / (2(d + 1)).

## Lemma T
(a) Colouring. If X is covered by m sets of diameter < D, there is a ℤ₂-map Φ: M(X) → S^{m−1} (ℓ¹-sphere), and Φ(M′(X)) ⊆ {Σ yᵢ = 0, ‖y‖₁ = 1} ≅ S^{m−2}. Hence b(X) ≥ ind M(X) + 1 and b(X) ≥ ind M′(X) + 2.
(b) Geometry. Γ(μ⁺, μ⁻) = (∫x dμ⁺ − ∫x dμ⁻, |μ⁺| − |μ⁻|) ∈ ℝ^{d+1} is an odd continuous map with no zero, and (μ⁺, μ⁻) ↦ (c⁺ − c⁻)/|c⁺ − c⁻| (c± = barycentre of 2μ±) is a ℤ₂-map M′(X) → S^{d−1}. Hence **ind M(X) ≤ d and ind M′(X) ≤ d − 1: every bound in (a) is at most d + 1.**

Proof. (a) As in the cited source #156 Lemma 2.4: thicken the parts to open sets Uᵢ of diameter < D covering X, take a continuous partition of unity f = (f₁, …, f_m) subordinate to (Uᵢ), and put Φ(μ⁺, μ⁻) = ∫f dμ⁺ − ∫f dμ⁻. If label i were positive in both terms, Uᵢ would meet supp μ⁺ at x and supp μ⁻ at y with |x − y| = D, contradicting diam Uᵢ < D. So there is no cancellation, ‖Φ‖₁ = |μ⁺| + |μ⁻| = 1; Φ is odd and weak*-continuous; on M′ the coordinate sum is 1 − 1 = 0.
(b) Γ is odd and continuous. If Γ = 0 then |μ⁺| = |μ⁻| = ½ and c⁺ = c⁻, impossible by the key identity (|c⁺ − c⁻|² ≥ D²/(d+1)). ∎

## Lemma D (dimension criterion for non-tightness)
Let Dir(X) = {(c⁺ − c⁻)/|c⁺ − c⁻| : (P⁺, P⁻) ∈ M′(X)} ⊂ S^{d−1} (symmetric). If Dir(X) misses some n, then ind M′(X) ≤ d − 2 and ind M(X) ≤ d − 1: index bounds give at most d parts.
Proof. Radial retraction S^{d−1} ∖ {±n} → S^{d−2} (equator ⊥ n) is equivariant, so M′(X) → S^{d−2}. The map M(X) → ΣM′(X) (suspension), (μ⁺, μ⁻) ↦ (t = |μ⁺|, (μ⁺/(2t), μ⁻/(2(1−t)))), sending t ∈ {0, 1} to the poles, is a continuous ℤ₂-map (near t = 1 every point is near the pole), and Σ of a ℤ₂-map M′ → S^{d−2} gives ΣM′ → S^{d−1}. ∎
Since c⁺ − c⁻ ∈ conv(supp P⁺) − conv(supp P⁻), Dir(X) lies in the radial projection of V(X) = ⋃_{S×T⊆R} (conv S − conv T), which avoids a neighbourhood of 0 (|c⁺ − c⁻| ≥ D/√(d+1)), so radial projection is Lipschitz on it; hence Hausdorff dimension dim_H V(X) ≤ d − 2 suffices (review R1′: topological dimension would not do).

## Corollaries
**T1 (graphs).** If a graph H has a homomorphism into a diameter graph of a set in ℝ^d, then ind B₀(H) ≤ d, ind Hom(K₂, H) = ind B(H) ≤ d − 1 and conn N(H) ≤ d − 2 (a homomorphism h maps a cell (S, T, λ, μ) to (Σλ_s δ_{h(s)}, Σμ_t δ_{h(t)}) ∈ M(X)). So the Lovász / box-complex / Hom-complex lower bounds never certify more than χ ≥ d + 1 for subgraphs of diameter graphs in ℝ^d.
In particular KG(n, k) and SG(n, k) (ind B₀ = n − 2k + 1 = χ − 1), generalised Mycielski graphs of topologically tight graphs, and every other topologically tight graph with χ ≥ d + 2 admit **no homomorphism into any diameter graph in ℝ^d**. This proves the R069 observation "SG(m, k) is a diameter subgraph only in dimension ≥ χ − 1" (R069 found realisations in dimension χ − 1 numerically, so the threshold is exact). Graph-first search for counterexamples must use graphs with χ ≥ (topological bound) + 1, i.e. topologically loose graphs (Frankl–Wilson type), never Kneser/Schrijver/Borsuk-type graphs.

**T2 (no folding of projector sets).** Let k ≥ 2 and J = Sym_k(ℝ), Herm_k(ℂ), Herm_k(ℍ) (dimension N = k + k(k−1)δ/2, δ = 1, 2, 4) or a spin factor ℝ ⊕ ℝ^{s+1} (N = s + 2, P_J = S^s; spectral measures (λ₁ − λ₂)δ_{e(v)} + 2λ₂·uniform on the definite part), P_J its rank-one projectors (pure states) with the trace metric, orthogonal pairs at distance D = √2. Then for every continuous φ: P_J → ℝ^d with d ≤ N − 2:
  min_{p ⊥ q} |φ(p) − φ(q)|² ≤ (d/(d+1)) · diam(φ(P_J))².
In particular **no continuous map with diam φ(P_J) > 0 sends P_J into ℝ^{N−2} with all orthogonal pairs at the diameter**: ℝP² ↛ ℝ⁴, ℝP³ ↛ ℝ⁸, ℂP² ↛ ℝ⁷, ℍP² ↛ ℝ¹³, S^{s} ↛ ℝ^{s} (the last is Borsuk–Ulam). The projector embeddings (centred: [u] ↦ uu* − I/k in the trace-zero part of J, dimension N − 1) are dimension-minimal, and the bound d ≤ N − 2 is sharp (at d = N − 1 the inequality would read 2 ≤ 2(N−1)/N). Reviewer R2 (2026-12-01): sound after adding k ≥ 2 and diam > 0.
Proof. the cited source's spectral map σ: S^{N−1} = {A ∈ J : tr|A| = 1} → M(P_J), σ(A) = (spectral measures of A⁺ and A⁻) (their (3.1), with |Q^{1/2}u|² dμ(u) pushed to the projective space), is odd and continuous, and ran A⁺ ⊥ ran A⁻. Compose with φ_* and Γ (no positivity needed): Γ∘φ_*∘σ: S^{N−1} → ℝ^{d+1} is odd, so for d + 1 ≤ N − 1 it has a zero (Borsuk–Ulam): probability measures P⁺, P⁻ on P(U⁺), P(U⁻) with U⁺ ⊥ U⁻ and equal φ-barycentres. Then E_{P⁺⊗P⁻}|φp − φq|² = Var φ_*P⁺ + Var φ_*P⁻ ≤ 2R_J² ≤ (d/(d+1)) diam², and every such pair (p, q) is orthogonal. ∎
Numbers: ℝP³ → ℝ⁸ loses ≥ 1 − √(8/9) = 5.7 % of the diameter on some orthogonal pair; ℂP² → ℝ⁷ ≥ 6.5 %; ℝP² → ℝ⁴ ≥ 10.6 %.

**T3 (what an ℝ⁸ counterexample needs).** If X ⊂ ℝ^d has b(X) ≥ d + 2, no ℤ₂-index argument on M(X), B₀, B, Hom(K₂, ·) or the neighbourhood complex proves it. A proof must add non-index input: an equality-case analysis at m = d + 1 (the cited source: ℝP³ ⊂ ℝ⁹ has ind M = 9 = d, the index gives 10 and the equality analysis at 10 labels gives 11), or counting (Kahn–Kalai, Frankl–Wilson).
For n = 8: an external-type continuum gives at most 9 parts from topology; 10 parts need ind M(X) = 8 exactly **and** an equality-case obstruction at 9 labels. The only known index-tight spectral sets in ℝ⁸ are S⁷ and ℂP² (and joins), and both have 9-partitions (R045, Lemma R).


## Class 4 — the topological inputs of external #156 and whether an 8-dimensional object can carry them
| # | input (#156) | what it needs | in ℝ⁸ |
|---|---|---|---|
| I1 | strict-gap reduction (Lemma 2.4): cover → partition of unity, diametral pairs with disjoint supports | any compact X | always available |
| I2 | odd extension F: Σ(V) ≅ S^{N−1} → S^{m−1} via A = A⁺ − A⁻ (Lemmas 3.1–3.2) ⇒ m ≥ N | every element splits into two parts whose supports are pairwise diametral (Jordan spectral structure) | Lemma T: never more than d + 1 = 9; with a Jordan structure J₁ ≅ ℝ⁸: J = Herm₃(ℂ) (ℂP²), JSpin₈ (S⁷), direct sums (joins) |
| I3 | equality case m = N (Prop. 4.1, Lemma 4.2, Thm 4.3): odd degree, facets of size k, facet cycle, sphere bundle over the level set L, w^{a−1} = 0 when a > h | smooth manifold X, hereditary structure P(x^⊥) = projector set of rank k − 1, N_k − N_{k−1} = k | ℂP²: facets of size 5, complements carry the 4-label ℂP¹ = S² structure; realised by Kühnel's ℂP²₉ (R044) |
| I4 | six-label triangle systems (Lemma 5.2, 5.3) | ℝP² equality case; any two lines of ℝ³ have a common perpendicular | ℝP² ⊂ ℝ⁵ only; its complex analogue is the tetrahedron boundary on ℂP¹ (no rigidity) |
| I5 | complement of a facet carries a triangle system, no complementary triples (Lemma 6.1) | three lines of ℝ⁴ have a common perpendicular | needs ℝP³, impossible in ℝ⁸ (T2) |
| I6 | 10-label combinatorics (Lemmas 6.2–6.4, Thm 6.5) | I3–I5 | — |
Conclusion: I2 caps every ℝ⁸ argument at 9 (Lemma T); the extra part comes from I3–I6, which need ℝP³ (rank 4, real), and no continuous image of ℝP³ in ℝ⁸ keeps its diametral pairs (T2). The Jordan structures that fit ℝ⁸ have realisable equality cases, and every set whose diametral pairs are spectrally aligned inherits their 9-covers (Lemma S, spectral.md).

## Relation to the brief
- Candidate class 4 (topological inputs of #156): Borsuk–Ulam on the spectral sphere S^{N−1} gives m ≥ N = d + 1 (index-tight); the +1 comes from Theorem 4.3 (purity, facet cycle) + Lemma 5.2/6.1 (triangle systems) + the 10-label combinatorics. By T2 none of this can be transported to a continuous image of ℝP³ in ℝ⁸.
- "Projections of ℝP³ to ℝ⁸ are numerically easy" (R046): proved for all continuous maps, quantitatively (T2).
