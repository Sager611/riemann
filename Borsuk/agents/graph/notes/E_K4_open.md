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
- PSD case, Bessel: colour classes of H are orthonormal sets, so the frame operator F = Σ u_i u_iᵀ satisfies λ_max(F) ≤ χ(H)
  and λ_max(F) ≤ ϑ(G) (Lovász's characterisation of ϑ); hence N = tr F ≤ rank · min(χ(H), ϑ(G)). Neither is ≤ 3 in general.
- λ_max(M) ≤ k − 1 fails already for k = 3: M = I + A(Higman–Sims)/8 is a valid non-negative Gram matrix with triangle-free
  support, λ_max = 3.75, rank 78, N = 100 (≤ 2·78 as Theorem A requires). So any proof must use the whole spectrum, as the
  k = 3 proof does through tr W³ = 0; K₄-free supports have no such trace identity.
- Induction on a vertex v (N = 1 + |N_H(v)| + |N_G(v)|, N_H(v) has α ≤ 2, N_G(v) ⊂ v^⊥) closes only when
  |N_H(v)| ≤ 2 + 3·(r − 1 − rank M[N_G(v)]); the octahedron configuration (Gram I + A(K_{2,2,2})/2, rank 4, N = 6) shows the
  minimum near-degree can be 4, so a weighted choice of v would be needed.
- Λ (notes/D_link_lemma.md) gives no global bound here.

## Numerical falsification
k-diametral searches (notes/C_counting_route.md): (k, d) = (4, 4), (4, 5) locally, AWS batch kd1 for d = 4–7, k = 4, 5.

## Decision (stopping trigger P3, STATUS.md)
No proof route found in about 0.5 h of focused work (2026-12-02 00:20–00:47 UTC; the 3-h box was cut short because the obstacles above are those of an open problem); K4 is recorded as an open target with the
reductions above. Reopen trigger: a trace/inertia identity for K₄-free supports, or a counterexample from the searches.
