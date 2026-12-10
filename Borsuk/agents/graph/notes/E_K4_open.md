# Target lemma K4 (open): α(G) ≤ 3 ⇒ χ(G) ≤ d + 1 (agent graph)

## Statement and why it matters
For a finite X ⊂ ℝ^d of diameter 1 (repetitions allowed) whose diameter graph G has α(G) ≤ 3 (any 4 points contain a unit
pair; the near graph H is K₄-free): χ(G) ≤ pos(J − D) ≤ d + 1. Consequences: Yi's conjecture f₄(E^d) = 3d + 3 (Zenodo
23645265); no counting counterexample with α = 3 in any dimension; together with Theorem A (α ≤ 2), the smallest independence
number of a Borsuk counterexample would be 4 or 5 (Bondarenko/Jenrich–Brouwer have α = 5 in dimension 64/65).

## Known
- k = 3 (α ≤ 2): Theorem A (notes/A_alpha2.md); counting version Yi (arXiv:2610.40367).
- Spherical case with radius ≤ 1/√2 containing d points pairwise at distance 1: f_k = (k − 1)(d + 1) (Yi, Zenodo 23645265).
- Spherical, radius ≤ 1/√2, rank ≤ 4 (non-obtuse sets in ℝ⁴): χ ≤ 4 for every α (Lemma N′, notes/p20_nonobtuse.md).
- f₄(E^d) ≤ min(15 d^{3/2}, (d + 1)(9d + 24)/8) (Yi).
- The spherical (PSD, non-negative inner product) case is the non-negative version of Erdős's nearly-orthogonal-vectors problem
  for k = 3 (any 4 vectors contain an orthogonal pair), open in general (best O(m^{4/3}), Balla–Letzter–Sudakov).

## Observations (this node)
- PSD case, Bessel: colour classes of H are orthonormal sets, so the frame operator F = Σ u_i u_iᵀ satisfies F ⪯ χ(H)·I;
  and λ_max(F) ≤ ϑ(G) (with a the top eigenvector of the Gram M, diag(a) M diag(a) is feasible for the ϑ(G) SDP with value
  λ_max); hence N = tr F ≤ rank · min(χ(H), ϑ(G)) (reviewer-checked). Neither factor is ≤ 3 in general.
- λ_max(M) ≤ k − 1 fails already for k = 3: M = I + A(Higman–Sims)/8 is a valid non-negative Gram matrix with triangle-free
  support (eigenvalues 15/4, 5/4, 0 with multiplicities 1, 77, 22), λ_max = 3.75, rank 78, N = 100 (≤ 2·78 as Theorem A
  requires). So no proof can rest on a cap λ_max ≤ k − 1; the k = 3 proof uses the identity tr W³ = 0, which has no analogue
  for K₄-free supports.
- Cardinality induction on a vertex v (N = 1 + |N_H(v)| + |N_G(v)|, N_G(v) ⊂ v^⊥ of rank s ≤ r − 1, so N ≤ 1 + |N_H(v)| + 3s
  by induction) closes when |N_H(v)| ≤ 2 + 3(r − 1 − s). The step can fail at every vertex: the Petersen Gram
  M = I + A(Petersen)/2 (eigenvalues 5/2, 3/2, 0; rank r = 6, N = 10, triangle-free support) has |N_H(v)| = 3 and
  N_G(v) = 6 vertices inducing a hexagon with rank M[N_G(v)] = rank(I + A(C₆)/2) = 5 = r − 1, so 3 > 2 + 0 at every v,
  although N = 10 ≤ 3r. (The octahedron Gram I + A(K_{2,2,2})/2 only shows that the minimum near-degree can be 4; it
  satisfies the rank-sensitive step.) Any induction must therefore remove several vertices at once or use weights; and a
  cardinality induction would not give the colouring statement anyway.
- Λ (notes/D_link_lemma.md) gives no global bound here.

Reviewer (2026-12-02 ~00:50 UTC): reductions and spectral calculations correct; the induction remark was overstated and is
replaced above by the Petersen example.


## Numerical test on the explicit target Γ₁₉ (2026-12-02 ~04:05 UTC; prediction P8 written first)
Γ₁₉ = Cay(ℤ₁₉, ±{1,2,3,5,7}) (α = 3, χ = 7; the only d = 5 circulant counting candidate surviving Λ′, notes/F_comatching_links.md).
code/k4_test.py minimises edge/non-edge penalties plus Σ_{i>6} max(λ_i(J − D), 0)² over configurations in ℝ^k: best objective
0.478 (k = 18, 40 starts) and 0.491 (k = 6), with spectrum ≈ (3.6, 3, 3, 3, 2.9, 2.9, 0.39, …): six collapsed independent
triples plus one vertex that cannot be placed. Controls: C₅ with P = 2 fails (0.46, Theorem A′), C₆ and K₃,₃ with P = 2 reach
1e−13. So K4 holds numerically on Γ₁₉ in every dimension; a proof of K4 (even of the cardinality form N ≤ 3·pos(J − D)) would
exclude Γ₁₉ from ℝ⁵. Numerical only.

## Numerical falsification
- Yi's sufficient inequality Σ_{i≠j}(1 − |x_i − x_j|²)² ≤ 2N (his Conj. 1.7) held on all 71 4-diametral configurations found by
  code/yi_ineq_test.py (d = 2, 3, 4; N = 8–13; max ratio 2.0, attained by the 3-fold simplex). Numerical, weak (most found
  configurations have coincident points).
k-diametral searches (notes/C_counting_route.md): (k, d) = (4, 4), (4, 5) locally, remote batch kd1 for d = 4–7, k = 4, 5.

## Decision (stopping trigger P3, [local file])
No proof route found in about 0.5 h of focused work (2026-12-02 00:20–00:47 UTC; the 3-h box was cut short because the obstacles above are those of an open problem); K4 is recorded as an open target with the
reductions above. Reopen trigger: a trace/inertia identity for K₄-free supports, or a counterexample from the searches.
