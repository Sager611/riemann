# Lemma Λ (link lemma) — exact local screening of candidate graphs (agent graph)

Status: **proved** (modulo the cited theorems of Kupavskii and Hopf–Pannwitz/Erdős) — reviewer (fresh, 2026-12-02 ~00:40 UTC): COMPLETE; its clarifications are applied below.

## Statement
Let X ⊂ ℝ^n be finite with all distances ≤ 1, G its graph of unit pairs (the diameter graph if diam X = 1), n ≥ 2.
For a j-clique Q of G (1 ≤ j ≤ n), let L = N_G(Q) = {x ∈ X ∖ Q : |x − q| = 1 ∀ q ∈ Q}. Then L lies on a sphere S^{n−j} of
radius ρ_j = √((j+1)/(2j)) > 1/√2 inside an (n − j + 1)-dimensional affine flat. Consequently (G[L] = unit pairs inside L):
- (A) j = n: |L| ≤ 1.
- (B) j = n − 1: G[L] has at most one edge.
- (C) j = n − 2: any two edges of G[L] meet (share an endpoint or cross as arcs), so every component of G[L] has at most
  as many edges as vertices (pseudoforest).
- (D) j = n − 3 (n ≥ 4): every Y ⊆ L with |Y| ≥ 2 spans ≤ 2|Y| − 2 edges, χ(G[L]) ≤ 4, and any two odd cycles of G[L]
  share a vertex.
- (E) any 1 ≤ j ≤ n: every Y ⊆ L with α(G[Y]) ≤ 2 has χ(G[Y]) ≤ n − j + 1 (for H ⊆ G and Y ⊆ N_H(Q) with α(H[Y]) ≤ 2:
  α(G[Y]) ≤ α(H[Y]) ≤ 2, so χ(H[Y]) ≤ χ(G[Y]) ≤ n − j + 1).
All five conditions are inherited by subgraphs H ⊆ G (cliques of H are cliques of G, N_H(Q) ⊆ N_G(Q), H[Y] ⊆ G[Y]), so a
violation in a graph H certifies that H is not a diameter subgraph in ℝ^n.

## Proof
Sphere. Q is a unit regular (j−1)-simplex with circumcentre c and circumradius² (j−1)/(2j). A point x at distance 1 from
all of Q projects onto aff(Q) at c, so x − c ⊥ aff(Q) − c and |x − c|² = 1 − (j−1)/(2j) = (j+1)/(2j) = ρ_j². The set of
such x is the sphere of radius ρ_j centred at c in the (n − j + 1)-flat c + (aff(Q) − c)^⊥: a sphere S^{n−j}.
ρ_j² − 1/2 = 1/(2j) > 0.
(A) S⁰ = two points at distance 2ρ_n > √2 > 1; both cannot lie in X.
(B) On the circle S¹ of radius ρ > 1/√2, a chord of length ≤ 1 subtends θ ≤ θ₀ = 2 arcsin(1/(2ρ)) < 90°. Let δ ≤ θ₀ be the
maximal angular separation in L, attained at angles 0 and δ. Every other point has an angle φ ∈ [−δ, δ]; if φ < 0 its
separation from δ is δ − φ ∈ (δ, 2δ] ⊂ (0, π), contradicting maximality. So L ⊂ [0, δ], and a unit pair (separation θ₀ ≥ δ)
must be {0, δ} with δ = θ₀ (distinct points). So at most one unit pair.
(C) S² of radius ρ_{n−2}, ρ² = (n−1)/(2(n−2)) > 3/8. Kupavskii (arXiv:1306.3910, Lemma 1 and Lemma 3): a set of diameter 1
on S²_r with r > √(3/8) lies in an open hemisphere and any two of its diameter arcs (shorter great arcs) intersect. Central
projection onto the tangent plane at the pole of that hemisphere maps it to the plane and shorter great arcs to segments,
preserving intersections. Discard isolated vertices: a direction strictly inside the shorter arc between two others has inner
product > t = 1 − 1/(2ρ²) with every configuration direction, hence no unit neighbour; so the non-isolated projected vertices
have no three collinear. The projected unit pairs form a straight-line geometric graph in which every two edges meet, which
has at most as many edges as vertices (Hopf–Pannwitz 1934; Erdős 1946). Applied to every component (every vertex subset),
this is the pseudoforest condition.
(If L has diameter < 1 then G[L] is empty.)
(D) S³ of radius ρ_{n−3}, ρ² = (n−2)/(2(n−3)) > 1/2. Kupavskii (arXiv:1306.3910, Theorem 2): a set of diameter 1 on S³_r,
r > 1/√2, has a diameter graph with ≤ 2m − 2 edges (m points), χ ≤ 4, and any two odd cycles share a vertex. Apply it to every
subset Y ⊆ L (if diam Y < 1, G[Y] is empty).
(E) For points on a sphere of radius ρ > 1/√2 about c in an m-flat (m = n − j + 1): x_i = c + ρu_i, |u_i| = 1, so
M = J − D = 2ρ²U − (2ρ² − 1)J with U = Gram(u) ⪰ 0 of rank ≤ m; subtracting the PSD matrix (2ρ² − 1)J cannot increase the
number of positive eigenvalues, so pos(M) ≤ m. Theorem A′ (notes/A_alpha2.md: α ≤ 2 ⇒ χ ≤ pos(J − D)) gives χ(G[Y]) ≤ m. ∎

## Use (code/link_screen.py; exact, each violation printed as a certificate (clique Q, offending subset))
| input | n | excluded exactly by Λ | earlier evidence |
|---|---|---|---|
| sanity: K₇, K₇ − e | 4, 5 | all (A) | — |
| SG(10,2) (χ = 8) | 5 | yes (D: dense edge link) | Lemma T |
| SG(9,2) (χ = 7) | 4 | yes (C) | Lemma T |
| KG(8,2) (χ = 6) | 4 | yes (D: vertex link on S³ too dense) | Lemma T |
| SG(9,2), SG(11,3), KG(8,2) | 5 | no | Lemma T (SG) |
| 12 random edge-critical subgraphs of SG(8,2) | 4 | **all 12** | penalty 0.67–0.76 (numerical only) |
| 6 random edge-critical subgraphs of KG(8,2) | 4 | **all 6** | penalty 0.75–0.86 (numerical only) |
| edge-critical subgraph of SG(10,3) (50 vertices) | 4 | no | penalty 0.79 |
| 6 edge-critical subgraphs of SG(9,2) | 5 | none | penalty 0.73–0.74 |
| circulant counting candidates, α ≤ 3: d = 5 (44), d = 6 (325) | 5, 6 | **none** | penalty ≥ 0.73 (d = 5) |
| R069 list: M(K₅), Hajós(K₆,K₆) | 4 | yes (A) | M(K₅) proven earlier (R006) |
| R069 list: SG(8,2) / SG(10,3), SG(12,4) | 4 | yes (D) / no, no | Lemma T |
| H4:01 63-vector 6-chromatic orthogonality core (R043, χ ≥ 6 by DRAT) | 4 | **yes (D): N(v₁) contains the disjoint triangles {30,32,33}, {5,16,37}** (exact in ℤ[φ], code/core63_link_cert.py); equivalently two K₄ sharing one vertex, excluded by Kupavskii–Polyanskii | R043: only local rigidity of one embedding; penalty 3.0 |

Verdict on prediction P1 (STATUS): refuted for the counting candidates (0 %), so the local-condition line stops as a screen for
them (stopping trigger). Λ is strong in ℝ⁴ (vertex links live on S³, where Kupavskii's theorem applies) and weak for sparse
graphs in ℝ⁵–ℝ⁷ (vertex links live on S⁴–S⁶, where no Vázsonyi/Borsuk-type spherical theorem is known except α ≤ 2).
What would strengthen it: a spherical Vázsonyi bound on S⁴_r (r > 1/√2), e.g. "≤ c·m edges", would make (D) available for
j = n − 4 and edge links in ℝ⁶, vertex links in ℝ⁵.

Why no stronger local condition at vertex level for n ≥ 5 (proved): S⁴_r ⊂ ℝ⁵ contains Lenz configurations for every r > 1/√2:
in the hyperplane x₅ = h put two orthogonal circles of radius 1/√2 about (0,0,0,0,h) (r² = 1/2 + h²) and keep 90° arcs; all
cross pairs are at distance 1, all others ≤ 1. So vertex links in ℝ⁵ can carry K_{m,m}: no Vázsonyi-type edge bound exists on
S⁴, and local conditions in ℝ^n, n ≥ 5, are confined to links of cliques of size ≥ n − 3 (and to α ≤ 2 subsets via (E)).
