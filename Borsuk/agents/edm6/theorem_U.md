# Theorem U — the union of all d-cliques of a diameter graph in ℝ^d is (d+1)-colourable (4 ≤ d ≤ 8)

Agent a research track, 2026-12-04. Status: PROVED — reviewer 1 (fresh, 2026-12-04 ~12:55 UTC): Theorem U proved, no gaps; GAPS only
in the scope of Corollary U′ (finiteness of H; witness wording; isolated base vertices; n ≥ 6), fixed below; reviewer 2
(fresh, ~13:20 UTC): COMPLETE, no mathematical gap (two wording fixes, applied). Novelty review (arXiv + math.MG listings
2026-11/12): NOT FOUND (novelty_U.md). Labels: proved = proof below.

## Statement
**Theorem U.** Let 4 ≤ d ≤ 8, X ⊂ ℝ^d finite with diam X = 1, G = G(X) its diameter graph (pairs at distance 1),
𝒦 the set of d-cliques of G (d points pairwise at distance 1 = vertex sets of unit regular (d−1)-simplices) and
U = ∪𝒦. Then χ(G[U]) ≤ d + 1.

**Corollary U′ (family barrier).** Let 4 ≤ d ≤ 8 and H a finite graph in which every vertex lies in a K_d. If
χ(H) ≥ d + 2, there is no map x: V(H) → ℝ^d with |x_u − x_v| = 1 on edges and |x_u − x_v| ≤ 1 for all pairs
(coincidences allowed). So no K_d-covered graph can be the (d+2)-chromatic witness of a finite Borsuk counterexample
in ℝ^d. Examples: for d = 6, the K3-blow-ups G[K3] (G finite; K3 components coming from isolated base vertices can be
deleted without lowering χ ≥ 8) and the cycle powers C_n^r with n ≥ 6, r ≥ 5; for d = 8 the K4-blow-ups G[K4] of all G
(Theorem C was G = C7); for d = 4 the K2-blow-ups G[K2] (for every blow-up: isolated blocks need not be K_d-covered,
but deleting them keeps χ ≥ d + 2). (Infinite H reduce to finite ones by colouring compactness:
a finite subgraph with χ ≥ d + 2, enlarged by one covering K_d per vertex, stays K_d-covered.)
*Proof.* X := x(V(H)) has diameter 1 (H has an edge). Each K_d of H maps to d distinct points pairwise at distance 1,
i.e. to a member of 𝒦(X); so x(V(H)) ⊆ U and x is a homomorphism H → G(X)[U]: χ(H) ≤ d + 1 by Theorem U. ∎

## Inputs
- (KP) Kupavskii–Polyanskii, arXiv:1402.3694 (Combinatorica 2017), confirming Morić–Pach: two unit regular simplices
  on d vertices in ℝ^d either share ≥ d − 2 vertices or have vertices v₁ ∈ Δ₁, v₂ ∈ Δ₂ with |v₁ − v₂| > 1. Hence any two
  members of 𝒦 share ≥ d − 2 points.
- (Kup) Kupavskii, arXiv:1306.3910, Theorem 2(2): a finite set of diameter 1 on a 3-sphere S³_r ⊂ ℝ⁴ with r > 1/√2 has
  a 4-colourable diameter graph.
- (B) Theorem B (agents/simplex8/proof.md, reviewed; 3 ≤ d ≤ 8): a bounded set of diameter 1 in ℝ^d containing the
  vertices of a unit regular d-simplex splits into d + 1 parts of smaller diameter. For finite X: if G(X) ⊇ K_{d+1} then
  χ(G(X)) ≤ d + 1.
- (S) Elementary: for a set S of k points pairwise at distance 1, 1 ≤ k ≤ d (affinely independent, circumradius² (k−1)/(2k)),
  Σ(S) := {p ∈ ℝ^d : |p − s| = 1 ∀ s ∈ S} is a round sphere of dimension d − k, radius² (k+1)/(2k), in the
  (d − k + 1)-dimensional affine space through the circumcentre of S orthogonal to aff S. (Differences of the equations
  |p − s|² = 1 are k − 1 independent linear equations; then |p − c_S|² = 1 − (k−1)/(2k).)
- (Tet) Four points pairwise at distance 1 lying on a round 2-sphere Σ force radius(Σ)² = 3/8: they are affinely
  independent and lie in the 3-dimensional affine hull E of Σ, where their circumsphere is unique.

## Proof
If G ⊇ K_{d+1}, (B) gives χ(G) ≤ d + 1. Assume from now on that G is K_{d+1}-free. If |𝒦| ≤ 1 then |U| ≤ d. Write
Σ(·) as in (S); N.B. a point of U lies in Σ(S) iff it is at distance 1 from every point of S.

**Lemma 0 (common core).** If some set T with |T| = d − 3 is contained in every member of 𝒦, then χ(G[U]) ≤ d + 1.
*Proof.* T is a clique. Every p ∈ U \ T lies in a member containing T, so p ∈ Σ(T): a round 3-sphere of radius²
(d − 2)/(2(d − 3)) > 1/2 (d = 4: the unit sphere about the single point of T) inside a 4-dimensional affine space. Either
diam(U \ T) < 1 (G[U \ T] has no edge) or (Kup) applies: χ(G[U \ T]) ≤ 4. All pairs between T and U \ T are edges, so
χ(G[U]) ≤ |T| + 4 = d + 1. ∎

**Case 1: any two members share ≥ d − 1 points.** Standard: then all members contain a common (d−1)-set or all lie in one
(d+1)-set. (Take A ≠ B, F = A ∩ B, A = F + a, B = F + b. A member C ⊉ F misses some f ∈ F and must contain (F − f) + a and
(F − f) + b, so C = (F − f) + a + b ⊆ A ∪ B; and such a C meets a member D = F + c, c ∉ {a, b}, in d − 2 points only.)
A common (d−1)-set contains a (d−3)-set: Lemma 0. Otherwise |U| ≤ d + 1, and χ(G[U]) ≤ d + 1 trivially.

**Case 2: two members A, B share exactly d − 2 points.** Put I = A ∩ B, A = I ⊔ {a₁, a₂}, B = I ⊔ {b₁, b₂}
(a's and b's distinct, all in Σ(I), a 2-sphere of radius² (d − 1)/(2(d − 2)) ≠ 3/8).
- (F1) Every C ∈ 𝒦 satisfies |C ∩ I| ≥ d − 3. Indeed |C ∩ A| + |C ∩ B| = |C ∩ (A ∪ B)| + |C ∩ I| ≤ d + |C ∩ I| and the left
  side is ≥ 2(d − 2) by (KP), so |C ∩ I| ≥ d − 4; equality forces C ⊆ A ∪ B, C ⊇ {a₁, a₂, b₁, b₂}: four points pairwise at
  distance 1 on Σ(I), impossible by (Tet).
- (F2) A member C ⊉ I is C = (I − x) ⊔ R with x ∈ I, |R| = 3, R ∩ I = ∅, and R meets {a₁, a₂} and {b₁, b₂}
  (from |C ∩ A|, |C ∩ B| ≥ d − 2). Say C misses x.
- (F3) If C = (I − x) ⊔ R and C′ = (I − y) ⊔ R′ with x ≠ y, then |C ∩ C′| = (d − 4) + |R ∩ R′|, so |R ∩ R′| ≥ 2; and
  R ∩ R′ ⊆ Σ(I) (its points are at distance 1 from (I − x) ∪ (I − y) = I).
- (F4) For C = (I − x) ⊔ R: R ⊄ Σ(I), since otherwise I ∪ R = C ∪ {x} is a K_{d+1}. So |R ∩ Σ(I)| ≤ 2.

*Sub-case 2a: no member misses a point of I.* Then I is a common core; Lemma 0 with any (d−3)-subset of I.
*Sub-case 2b: at least one member misses a point of I, and all members not containing I miss the same x.* Then I − x is a common core of size d − 3: Lemma 0.
*Sub-case 2c: members C_x = (I − x) ⊔ R_x and C_y = (I − y) ⊔ R_y with x ≠ y exist.* By (F3), (F4):
R_x ∩ Σ(I) = R_x ∩ R_y = R_y ∩ Σ(I) =: E, |E| = 2, and E is an edge (R_x is a clique). By (F2) R_x meets {a₁, a₂} and
{b₁, b₂}; these points lie in Σ(I), hence in E; as |E| = 2, E = {a_i, b_j} — relabel E = {a₁, b₁}.
- (F5) Every member C ⊉ I has the form (I − z) ⊔ {a₁, b₁, w} with w ∉ Σ(I). (If z ≠ x compare C with C_x by (F3): R ∩ R_x has
  ≥ 2 points, all in R_x ∩ Σ(I) = E, so R ⊇ E; if z = x compare with C_y. Then (F4).) Write W_z for the set of such w.
- (F6) Every member C ⊇ I is I ⊔ {p, q} with p, q ∈ Σ(I), |p − q| = 1 and {p, q} ∩ {a₁, b₁} ≠ ∅: |C ∩ C_x| =
  (d − 3) + |{p, q} ∩ {a₁, b₁, w}| ≥ d − 2 and w ∉ Σ(I) ∋ p, q.
Hence U = I ⊔ P ⊔ W with P := U ∩ Σ(I) = {a₁, b₁} ∪ N_a ∪ N_b, where N_a := {p ≠ b₁ : I ∪ {a₁, p} ∈ 𝒦},
N_b := {p ≠ a₁ : I ∪ {b₁, p} ∈ 𝒦}, and W := ∪_z W_z (W ∩ (I ∪ Σ(I)) = ∅ by (F2), (F5)).
- (F7) K_{d+1}-freeness gives: (i) N_a ∩ N_b = ∅, no point of N_a is adjacent to b₁ and no point of N_b to a₁ (else
  I ∪ {a₁, b₁, p} is a K_{d+1}; note a₁b₁ is an edge); (ii) N_a and N_b are independent (p ~ p′ in N_a gives the K_{d+1}
  I ∪ {a₁, p, p′}); (iii) each W_z is independent ((I − z) ∪ {a₁, b₁, w, w′} would be a K_{d+1}) and no w ∈ W_z is adjacent
  to z (else w ∈ Σ(I)); W_z ∩ W_{z′} = ∅ for z ≠ z′ (a common w would lie in Σ(I)).
Colouring: the d − 2 points of I get colours 1, …, d − 2; c(a₁) = d − 1, c(b₁) = d, c(N_a) = d + 1, c(N_b) = d − 1;
c(w) = c(z) for w ∈ W_z. Check every pair at distance 1 inside U: I–I distinct colours; I–P and P–W: colours ≤ d − 2 against
≥ d − 1; I–W: w ∈ W_z is not adjacent to z (F7 iii) and the other points of I have other colours; W–W: different z give
different colours, equal z are non-adjacent (F7 iii); P–P: a₁b₁ (d − 1, d), a₁–N_a (d − 1, d + 1), b₁–N_b (d, d − 1),
N_a–N_b (d + 1, d − 1); the remaining pairs with equal colours, a₁–N_b and inside N_a, inside N_b, are non-adjacent by
(F7 i, ii). So χ(G[U]) ≤ d + 1. ∎ (Reviewer remark: by F7, P is bipartite with sides {a₁} ∪ N_b and {b₁} ∪ N_a,
so sub-case 2c needs only d colours.)

## Remarks and scope
- Every step is elementary except the three inputs; (B) is used only to dismiss K_{d+1} (for d ≥ 9 Theorem B is not
  available; the rest of the proof works for every d ≥ 4).
- Compact bridge: not needed — Theorem U and Corollary U′ are statements about finite configurations / graph
  realisations (non-existence of counterexample graphs), not splitting statements for bounded sets.
- What it excludes: every candidate in which each vertex lies in a K_d (blow-ups G[K_{d/2}], cycle powers, Catlin-type
  graphs with blocks of size d/2). What it does not touch: candidates with a vertex outside every K_d (e.g. ω ≤ d − 1, such
  as Paley(29) and the circulants C22_2, C22_4, C23b for d = 6).
