# cex4 — theory notes (n = 4, falsification side)

Setting: X ⊂ ℝ⁴ finite, diam X = 1, G = G(X) its diameter graph, r = squared radius of the smallest enclosing ball
(circumball), centre c. A counterexample is X with χ(G) ≥ 6. Labels: **proved** (proof here; becomes "proved" in
STATUS only after a reviewer verdict), **lit** (literature, review-sourced, to verify), **num** (numerical).

## 1. Clique–radius lemma (proved)
**Lemma C.** If G contains K_k then r ≥ (k − 1)/(2k): K₃ ⇒ r ≥ 1/3, K₄ ⇒ r ≥ 3/8, K₅ ⇒ r ≥ 2/5 (= 2/5 by Jung).
*Proof.* A K_k is a regular unit (k − 1)-simplex S ⊂ X. Its smallest enclosing ball is its circumball (the
circumcentre is the centroid, inside S), radius² (k − 1)/(2k). Every ball containing X contains S. ∎

**Consequence (band).** With r < 0.3 ⇒ 5 parts (proved, simplex cones) and r ≥ 0.384, K₅ ⊂ G ⇒ 5 parts (num, agents
p7cert, simplex8), a counterexample has r ∈ [0.3, 0.384] and
- r < 1/3 ⇒ G triangle-free ⇒ a 6-chromatic subgraph has ≥ 32 vertices (lit: Goedgebeur, arXiv:1707.07581, JGT 2020:
  triangle-free 6-chromatic graphs have 32–40 vertices);
- r < 3/8 ⇒ G K₄-free ⇒ ≥ 16 vertices (lit: F_v(2,2,2,2,2;4) = 16, Lathrop–Radziszowski 2011; the extremal graphs are
  (4,4)-Ramsey graphs on 16 vertices).

## 2. Neighbourhood caps (proved)
For x ∈ X with |x − c| = s, every y ∈ N(x) satisfies |y − c| ≤ √r, so (y − x) lies in the cap of S(x, 1) around
−(x − c)/s with angular radius α(s), cos α(s) = (1 + s² − r)/(2s). α is increasing in s; α(√r) = arccos(1/(2√r)):
24.1° (r = 0.3), 30° (r = 1/3), 36.2° (r = 0.384). Edges join points with |x − c|, |y − c| ≥ 1 − √r and central angle
≥ arccos(1 − 1/(2r)) (131.8°, 120°, 107.6°).

## 3. Trivial realisation (proved) — correction to the reading of R069
If χ(H) = k, any proper k-colouring maps H homomorphically onto K_k = G(regular unit (k − 1)-simplex). So every
k-chromatic graph is a "diameter subgraph" (coincident points allowed) in ℝ^{k−1}, and penalty minimisation
(gf_realize.py) finds exactly this (coincident colour classes). Hence "realisable in dimension χ − 1, not χ − 2" is
automatic for every graph that is not a counterexample; R069's "Schrijver graphs are Borsuk-tight diameter
subgraphs" carries no information beyond "no counterexample found". Also: every 5-colourable graph is realisable in
ℝ⁴, so a non-realisable graph is 6-chromatic and penalty minimisation in ℝ^{χ−2} is a direct counterexample search.
Numerical data (gf2.py, min penalty over starts; 0 = realisable):

| H | χ | d = χ − 2 | d = χ − 1 |
|---|---|---|---|
| Paley P17 (K₄-free, α = 3) | 6 | 1.428 (40 starts, q10 1.428) | 6·10⁻¹⁹ (K₆ image, r = 5/12) |
| Paley P29 (α = 4) | 8 | 0.882 (20) | 10⁻¹⁸ |
| Paley P37 (α = 4) | 10 | 0.839 (12) | 4·10⁻¹⁸ |

## 4. Thin-direction barrier (proved, given lit d₅(3) ≤ 0.9425, Kupavskii–Raigorodskii, Math. Notes 87 (2010))
**Lemma W.** If some unit v has |⟨x − y, v⟩| < w₀ := √(1 − 0.9425²) = 0.3342 for every diametral pair (x, y), then
χ(G) ≤ 5 (with d₄(3) ≤ 0.98: w₀ = 0.199 gives χ ≤ 4).
*Proof.* π = orthogonal projection to v^⊥ ≅ ℝ³; diam π(X) ≤ 1; partition π(X) into 5 parts of diameter ≤ 0.9425.
A diametral pair has |π(x) − π(y)|² = 1 − ⟨x − y, v⟩² > 0.9425², so its ends lie in different parts. ∎
So the diametral directions of a counterexample meet every slab of half-angle 19.5° about a hyperplane — weak.

## 5. Lorentzian form (proved identity)
For any x ∈ ℝ⁴ put V(x) = (√2 x, 1, 1 − 2|x|²) ∈ ℝ^{4+1,1} with ⟨(a, p, q), (a′, p′, q′)⟩_L = ⟨a, a′⟩ + (pq′ + qp′)/2
(light-cone coordinates). Then ⟨V(x), V(x)⟩_L = 1 and |x − y|² = 1 − ⟨V(x), V(y)⟩_L. So: diam X ≤ 1 ⟺ V(X) is
pairwise Lorentz-non-obtuse, and G(X) = Lorentz-orthogonality graph. Borsuk for finite sets in ℝ⁴ ⟺ every such set on
the horosphere {p = 1} has a 5-colourable Lorentz-orthogonality graph. Spherical X (|x − c| = R) lie in a spacelike
hyperplane section, where the form is Euclidean: this is Lemma L (p20) and c(5).
Tetrahedron frame: if X ⊇ Q = unit regular tetrahedron q₁..q₄ with centroid 0 and unit normal d, put
β_i(x) = 1 − |x − q_i|² ≥ 0, t = ⟨x, d⟩, σ = 3/4 − 2|x|² (= (Σβ_i − 1)/2). Then
**|x − y|² = 1 + σ(x)σ(y) − ⟨β(x), β(y)⟩ − 2 t(x)t(y)**. With σ ≡ 0 (spherical, radius² 3/8) this is Lemma K's
identity; the term σσ′ is what breaks Lemma K for non-spherical sets (example: Q plus two points near opposite
Reuleaux edges, both with t > 0, at distance 1).

## 6. CEGAR (Route 1): dimension count
A kill point for a 5-colouring c needs 5 neighbours of 5 colours, i.e. a degenerate vertex of the ball polytope
⋂ B(x, 1) (on ≥ 5 spheres; generic vertices lie on 4). Colourings with an unused colour cannot be killed. Each kill
adds 4 coordinates and ≥ 5 unit-distance equations, so the realisation variety of the designated edges has expected
dimension 4N − 10 − E, decreasing by ≥ 1 per kill; graphs grown this way have average degree → 10 > 8 = generic
rigidity in ℝ⁴. Growth past the initial slack needs non-generic (symmetric or stressed) configurations.
