# Theorem W (window for 4-diametral sets) and the two explicit counting targets (agent graph)

Status: **proved** — reviewer 1 (609d1212, ~04:20 UTC): GAPS (small N, d = 4 triangle-free wording, floor in Yi's numbers,
sharpness not verifiable inline), all repaired below; fresh reviewer 2 (db406d79, ~04:27 UTC): COMPLETE. Computations certified (exact). Records go to the
orchestrator.

## Statement
Let X ⊂ ℝ^d be a finite set of distinct points of diameter 1 whose diameter graph G has α(G) ≤ 3 (a 4-diametral set).
Then |X| ≤ N_d with N₄ = 24, N₅ = 29, N₆ = 55, N₇ = 85, where N_d is the largest N with
(N − 2d − 3)(N − 2d − 4) ≤ c_d (N − 1), c₄ = 7, c₅ = 9, c_d = N_{d−1} (d ≥ 6).
For comparison (configurations with repetitions, f₄ ≥ g₄): Yi proves f₄(E^d) ≤ ⌊(d+1)(9d+24)/8⌋ = 37, 51, 68, 87 for d = 4…7.
A set with > 3(d + 1) points would be a Borsuk counterexample (χ ≥ |X|/3 > d + 1); so such sets have 16…24 (d = 4),
19…29 (d = 5) points.

## Proof
(1) Degrees. For v ∈ X let U_v = X ∖ (N(v) ∪ {v}). Three points of U_v without a unit pair would form, with v, an
independent 4-set; so the unit graph of U_v (all distances ≤ 1) has α ≤ 2, and Theorem A (notes/A_alpha2.md: a
configuration of diameter 1 with α ≤ 2 has ≤ 2d + 2 points; if diam U_v < 1 then α = |U_v| ≤ 2) gives |U_v| ≤ 2d + 2,
i.e. deg v ≥ N − 2d − 3.
(2) Pair links. For distinct u, w the set L = N(u) ∩ N(w) lies on a sphere S^(d−2) of radius > 1/√2 in a (d−1)-flat
(Lemma Λ′, notes/F_comatching_links.md, K = {u, w} is co-matching), and its unit graph G[L] has α ≤ 3.
 d = 5 (Λ′(D)): any two odd cycles of G[L] share a vertex. If G[L] has a triangle T, then G[L] − T has no odd cycle, so it
 is bipartite and |L| − 3 ≤ 2α ≤ 6. If G[L] is triangle-free, |L| ≤ R(3,4) − 1 = 8. So |L| ≤ 9 = c₅.
 d = 4 (Λ′(C)): G[L] is a pseudoforest, any two of its edges meet (common endpoint or crossing after central projection
 to a plane), and no three non-isolated projected points are collinear. If G[L] has a triangle T, an edge disjoint from T
 would cross all three sides of the projected triangle, impossible (a line meets the boundary of a triangle in ≤ 2 points
 unless it contains a side); so every other edge joins T to an outside vertex, which (pseudoforest: T is the only cycle of
 its component) is a leaf on one T-vertex; leaves and isolated vertices are independent, so |L| ≤ 3 + 3 = 6. If G[L] is
 triangle-free, each component of the pseudoforest has at most one cycle, and a component containing an odd cycle (length
 ≥ 5) has independence ≥ 2; so at most one odd cycle exists (two would give α ≥ 4). Deleting one vertex of it (if any)
 leaves a bipartite graph, so α ≥ ⌈(|L| − 1)/2⌉ and |L| ≤ 7 = c₄.
 d ≥ 6: L is a set of diameter ≤ 1 in a (d−1)-flat with α ≤ 3, so |L| ≤ N_{d−1} (or ≤ 3 if diam L < 1).
(3) Counting. If N ≤ 2d + 3 the claim is immediate (2d + 3 < N_d). Otherwise Σ_v deg v (deg v − 1) counts ordered pairs (u, w), u ≠ w, with a common neighbour v, so it equals
Σ_{u≠w} |N(u) ∩ N(w)| ≤ c_d N(N − 1). With deg v ≥ N − 2d − 3 ≥ 1: (N − 2d − 3)(N − 2d − 4) ≤ c_d (N − 1).
d = 4: N = 24: 13·12 = 156 ≤ 161, N = 25: 182 > 168. d = 5: N = 29: 240 ≤ 252, N = 30: 272 > 261.
d = 6: N = 55: 1560 ≤ 1566, N = 56: 1640 > 1595. d = 7: N = 85: 4556 ≤ 4620, N = 86: 4692 > 4675.
(The left side grows faster than the right beyond these N, so the inequality fails for all larger N.) ∎
Sharpness of the link step (certified by code, not part of the theorem): code/maxlink.py finds the 9-vertex graph with edges
01 04 06 12 15 18 23 25 26 34 36 38 45 57 67 78 (16 = 2·9 − 2 edges), which has α ≤ 3, is (2,2)-sparse, has no two
vertex-disjoint odd cycles, χ ≤ 4 and a planar Kronecker double cover; so c₅ = 9 cannot be lowered by these conditions alone.

## Circulant counting candidates inside the windows (exact)
code/circ_screen.py (fixed 2026-12-02: earlier versions also skipped connected circulants without a unit generator; the
rerun reproduces exactly the same 44 graphs for d = 5) lists all Cay(ℤ_N, ±S) with α ≤ 3, ω ≤ d − 1 (vertex-transitive
diameter graphs are K_d-free here) and N > 3(d + 1):
- d = 4, 16 ≤ N ≤ 24: only the Paley graph P₁₇ (and its isomorphic complement). P₁₇ passes Λ′ (all co-matching links,
  D+ planar double covers), Theorem A on every α ≤ 2 subset (max χ 4), Lemma V+ (ϑ(P̄₁₇) = √17 ≈ 4.12 ≤ 5), and Lemma T
  in its computable form (w³ ≠ 0, w⁴ = 0 on Hom(K₂, P₁₇)); no cyclic realisation; penalty ≥ 1.43 (60 starts).
- d = 5, 19 ≤ N ≤ 29: 44 graphs (N = 19…24; none for N = 25…29); Λ′ excludes 35, leaving one class Γ₁₉ =
  Cay(ℤ₁₉, ±{1,2,3,5,7}). Γ₁₉ passes Λ′, D+, Theorem A on every α ≤ 2 subset (max size 10, max χ 5), Lemma V+
  (ϑ(Γ̄₁₉) = 5.028 ≤ 6), Lemma T computably (w⁵ = 0), Lemma S on vertex links (χ(N(v)) = 4); penalty ≥ 0.73; target K4
  holds numerically on it in every dimension (notes/E_K4_open.md).
So within the windows, a circulant Borsuk counterexample of counting type is P₁₇ in ℝ⁴ or Γ₁₉ in ℝ⁵, nothing else.

## Barrier (exact)
P₁₇ and Γ₁₉ satisfy every local condition used above (and Λ′, D+, Lemma S, Theorem A on subsets) with 17 > 15 resp.
19 > 18 vertices. Hence no argument that uses only these local link conditions, Theorem A on α ≤ 2 subsets, the
Lovász-ϑ cap and Stiefel–Whitney heights can prove g₄(E⁴) ≤ 15 or g₄(E⁵) ≤ 18; closing the counting route needs a global
(non-local, non-spectral, non-SW) argument, e.g. target K4 or an exact non-realisability proof of P₁₇ and Γ₁₉.

## Target lemmas (explicit, open)
- P: P₁₇ is not a diameter subgraph in ℝ⁴. - Γ: Γ₁₉ is not a diameter subgraph in ℝ⁵.
