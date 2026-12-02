# Lemma Λ′ (co-matching link lemma) — exact non-topological exclusions (agent graph)

Status: **proved** — reviewer 1 (34c797a1, ~03:53 UTC): GAPS (Lemma S used the wrong barycentre weights after F = 0;
K = ∅, Y = ∅, L = ∅ / m = 0 edge cases), all fixed below; fresh reviewer 2 (1de02050, ~03:56 UTC): COMPLETE. Certificates **certified** (exact, two
independent programs). Extends Lemma Λ (notes/D_link_lemma.md) from cliques to co-matching sets; adds Lemma S.

## Statement
X ⊂ ℝ^n finite (distinct points), all distances ≤ 1, G = graph of unit pairs, H ⊆ G any subgraph. Call K ⊆ X
**co-matching** (in H) if the pairs of K that are not H-edges are pairwise disjoint (every point of K is non-adjacent to at
most one other point of K). Cliques and arbitrary pairs are co-matching.

**Lemma J (join circumradius).** Let A, B ⊂ ℝ^n be finite, each affinely independent and cospherical in its affine hull
(centre c_A, radius r_A; c_B, r_B), with r_A², r_B² < 1/2 and |a − b| = 1 for all a ∈ A, b ∈ B. Then A ∪ B is affinely
independent and cospherical with R² = r_A² + (1 − 2r_A²)²/(4(1 − r_A² − r_B²)) < 1/2.

**Lemma Λ′.** If K is co-matching, 1 ≤ |K| = j ≤ n, then L = N_H(K) = {x ∈ X ∖ K : xk ∈ E(H) ∀ k ∈ K} lies on a sphere
S^(n−j) of radius ρ, ρ² = 1 − R_K² > 1/2, inside an (n − j + 1)-flat. Hence, with s = n − j, all conclusions of Lemma Λ
hold for G[L] ⊇ H[L]: (A) s = 0: |L| ≤ 1; (B) s = 1: ≤ 1 edge; (C) s = 2: pseudoforest; (D) s = 3: every nonempty Y ⊆ L spans
≤ 2|Y| − 2 edges, χ ≤ 4, any two odd cycles share a vertex; (E) α(H[Y]) ≤ 2 ⇒ χ(H[Y]) ≤ s + 1; and
(S) ind Hom(K₂, H[L]) ≤ s − 1 (so the Stiefel–Whitney power w^s must vanish on Hom(K₂, H[L])).

**Lemma S (spherical Lemma T).** If L lies on a sphere S^m_ρ (m ≥ 0, centre 0, in ℝ^(m+1)), ρ² > 1/2, diam L ≤ 1, and H[L]
has only unit edges, then there is a Z₂-map Hom(K₂, H[L]) → S^(m−1) (conventions S^(−1) = ∅, ind ∅ = −1).

## Proofs
Lemma J. For b ∈ B all a ∈ A are at distance 1 from b, so the projection of b to aff A is the unique point of aff A
equidistant from A: c_A. Hence b − c_A ⊥ U_A (direction space of aff A), and, c_B being an affine combination of B,
c_B − c_A ⊥ U_A; symmetrically ⊥ U_B. From |a−b| = |a′−b| = |a−b′| = |a′−b′| = 1: (a − a′)·(b − b′) = 0, so U_A ⊥ U_B. Thus
a − c_A, c_A − c_B, c_B − b are pairwise orthogonal and 1 = |a − b|² = r_A² + D² + r_B², D² = |c_A − c_B|² = 1 − r_A² − r_B² > 0.
Affine independence: dim aff(A ∪ B) = dim U_A + dim U_B + 1 = |A| + |B| − 1. The point c = c_A + t(c_B − c_A) is at squared
distance r_A² + t²D² from every a and r_B² + (1−t)²D² from every b; equality at t = (1 − 2r_A²)/(2D²) gives the formula.
R² < 1/2 ⇔ (1 − 2r_A²)²/(4D²) < (1 − 2r_A²)/2 ⇔ 1 − 2r_A² < 2D² = 2 − 2r_A² − 2r_B² ⇔ r_B² < 1/2. ∎
Lemma Λ′. Split K into its non-adjacent pairs and singletons ("parts"); all pairs of points in different parts are
H-edges, so at distance 1. A singleton has r = 0; a pair {u, w} (distinct, |u − w| = δ ≤ 1) has r² = δ²/4 ≤ 1/4. Joining the
parts one by one (Lemma J each time) shows K affinely independent, cospherical, R_K² < 1/2. A point x at distance 1 from all
of K projects to aff K at the circumcentre c_K, so x ∈ c_K + U_K^⊥ and |x − c_K|² = 1 − R_K² =: ρ² > 1/2: a sphere S^(n−j)
in an (n − j + 1)-flat. The proofs of (A)–(E) in notes/D_link_lemma.md use only this (sphere of radius > 1/√2 — for (C)
only > √(3/8) — in a flat of that dimension, all distances ≤ 1; Kupavskii arXiv:1306.3910 Thm 2 and Lemmas 1, 3 hold for
every radius r > 1/√2 resp. √(3/8)), so they apply verbatim. (S) is Lemma S with m = n − j. ∎
Lemma S. If H[L] has no edge, Hom(K₂, H[L]) = ∅ and there is nothing to prove; this covers L = ∅ and m = 0 (S⁰_ρ is two
points at distance 2ρ > 1, so |L| ≤ 1). Otherwise L ≠ ∅. For x, y ∈ L: ⟨x, y⟩ = ρ² − |x − y|²/2 ≥ γ := ρ² − 1/2 > 0, with
equality iff |x − y| = 1, and ⟨x, x⟩ = ρ² > γ. Let ĉ = Σ_L z / |Σ_L z| (Σ_L z ≠ 0 since ⟨x, Σ_L z⟩ > 0); then ⟨x, ĉ⟩ > 0 for all x ∈ L. Gnomonic map g(x) = x/⟨x, ĉ⟩ into the m-dimensional affine
hyperplane Π = {⟨·, ĉ⟩ = 1}. A cell of Hom(K₂, H[L]) is (A, B), A, B ≠ ∅, A × B ⊆ E(H); its points are pairs of probability
vectors (λ, μ). Put F(λ, μ) = Σ λ_a g(a) − Σ μ_b g(b) ∈ U(Π) ≅ ℝ^m; F is continuous, compatible with faces and
F(μ, λ) = −F(λ, μ). If F = 0, put h_z = ⟨z, ĉ⟩ > 0: p := Σ (λ_a/h_a) a = Σ (μ_b/h_b) b. With the probability vectors
λ′_a = (λ_a/h_a)/Σ(λ_a′/h_a′) and μ′_b = (μ_b/h_b)/Σ(μ_b′/h_b′), the barycentres x := Σ λ′_a a and y := Σ μ′_b b are positive
multiples of p, so x = t·y with t > 0. Now ⟨x, y⟩ = Σ λ′_a μ′_b ⟨a, b⟩ = γ, α_A := ⟨x, x⟩ ≥ γ(1 − Σλ′_a²) + ρ²Σλ′_a² > γ, likewise α_B := ⟨y, y⟩ > γ. From x = ty:
γ = tα_B and α_A = t²α_B, so α_A α_B = γ², contradicting α_A, α_B > γ > 0. So F/|F| is a Z₂-map to S^(m−1). ∎

## Sharpness and sanity
- Co-matching cannot simply be dropped: three points with one unit pair can form an obtuse triangle with R² ≥ 1/2 (or
  > 1, then L = ∅), and for r² = 1/2 parts the Lenz configuration (two orthogonal 90° arcs of radius 1/√2) gives K_{m,m} on
  S³_{1/√2} (Kupavskii's sharpness example); Lemma J needs r_A², r_B² < 1/2.
- Distinctness is needed: numerically (code in /tmp, recorded here) 2K₁ ∨ 2K₃ and 2K₁ ∨ (K₃ ⊔ C₅) — two non-adjacent points
  joined to two disjoint odd cycles, excluded in ℝ⁵ by Λ′(D) — have penalty 2.2e−7 resp. 4.9e−10 in ℝ⁵ at minimum point
  separation 0.05, rising to 1.2e−4 resp. 1.6e−5 at separation 0.3 (infimum reached only as points merge), and 1e−18 in ℝ⁶;
  2K₁ ∨ bowtie: penalty 6.3e−6 in ℝ⁴ (Λ′(C)) and 8e−19 in ℝ⁵.
- Code: code/comatch_screen.py (DFS over co-matching sets, pruned at |L| < 2; enumeration checked against brute force on
  30 random graphs, 0 mismatches; no violation on 164 exact rational configurations p_S = Σ_{i∈S} e_i/|S|);
  code/cert_verify.py (independent brute force, pairs first, explicit certificates re-checked from the edge list).

Remark (D+, not needed below). Kupavskii's proof of Thm 2 draws the Kronecker double cover G × K₂ of a diameter graph on
S³_r (r > 1/√2) crossing-free and centrally symmetric on a 2-sphere, so H[L] × K₂ must be planar for s = 3 (code/dplus_screen.py).
On the survivors below it adds nothing (Γ₁₉: 19 pair links with ≥ 9 edges, all planar; d = 6 survivors: no link with ≥ 9 edges).

## Results (exact; Λ alone excludes none of the new ones)
| input | n | excluded by Λ′ | other evidence |
|---|---|---|---|
| 6 random edge-critical subgraphs H₀…H₅ of SG(9,2) (χ = 7, 27 vertices, 160–184 edges) | 5 | **6/6**, all via non-adjacent pairs | H₀, H₁, H₂, H₃, H₅ have w⁵ = 0 on Hom(K₂, H) (cohomologically loose; code/sw_index.py); penalty ≥ 0.67 |
| circulant counting candidates d = 5 (α ≤ 3, N = 19–24; 44 graphs) | 5 | **35/44**; survivors = one class Γ₁₉ = Cay(ℤ₁₉, ±{1,2,3,5,7}) | Γ₁₉: w⁵ = 0, no cyclic-orbit realisation (exact LP), penalty ≥ 0.73 |
| SG(9,2), KG(8,2) | 5 | yes / yes | SG(9,2) also by Lemma T |
| SG(11,3) | 5 | no | Lemma T |
| SG(10,3), SG(12,4), edge-critical subgraph H₁₀₃ of SG(10,3) (50 vertices, 278 edges, χ = 6, ω = 3) | 4 | no / no / no | Lemma T (SG); H₁₀₃: w⁴ = 0 (cohomologically loose), D+ passes, penalty 0.79 ⇒ explicit open target in ℝ⁴ |
| circulant counting candidates d = 6 (325 graphs, 50 classes) | 6 | **257/325** (41/50 classes; independent check 257/257); survivors 9 classes, N = 22 (5), 23 (3), 25 (1) | survivors: w⁶ = 0 |

Certificate for H₀ (vertices = stable 2-subsets of ℤ₉, edges = disjoint pairs kept in H₀; out/cert_critsub_SG92_R5.jsonl):
K = {03, 04} (not adjacent: they meet in 0); in N(03) ∩ N(04) lie the triangle 68–15–27 and the 5-cycle
17–28–16–58–26–17, vertex-disjoint. In ℝ⁵ the 8 points lie on S³_ρ, ρ² = 1 − |p₀₃ − p₀₄|²/4 ≥ 3/4, so Kupavskii's Theorem 2(3)
is violated. All six certificates: out/cert_critsub_SG92_R5.jsonl; circulants: out/cert_circ_d5_R5.jsonl.

## Novelty (scout 6881b7a5, 2026-12-02 ~04:00 UTC)
Not found: the pair/co-matching reduction, Lemma S, or the forbidden graphs 2K₁ ∨ (odd ⊔ odd). Kupavskii (arXiv:1306.3910 §2)
proves the S³ theorem and applies it to vertex links in ℝ⁴; Kupavskii–Polyanskii (arXiv:1402.3694, Lemma 18, Thm 17) use spheres
around unit cliques only. arXiv math.MG/math.CO 2026-12 listings: nothing related (2026-11 checked earlier).

## Consequence for the graph node
The SW-loose graphs H₀, H₅ were the explicit "non-topological, simplex-free critical" candidates (STATUS P4); Λ′ excludes
them exactly by a 2-point link and a spherical Vázsonyi/Dol'nikov theorem, not by topology or spectra. Surviving explicit targets (all cohomologically loose, Λ′-passing): Γ₁₉ in ℝ⁵ (Target lemma Γ), H₁₀₃ in ℝ⁴, 9 circulant
classes in ℝ⁶. Γ₁₉ has vertex links with χ = 4 (Lemma S silent) and largest α ≤ 2 subsets of size 10.
