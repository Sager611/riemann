# Three explicitly non-topological critical graphs: exact screen (orchestrator review 2026-12-02 0420)

Status: certified (exact computations, scripts below; criticality and colourings by SAT with re-checks); the geometric
lemmas used are proved (Λ, Λ′, Theorem A/A′, Lemma V+, Lemma S, Lemma T: reviewers COMPLETE). Prediction P11 (STATUS) was
written before the computations; outcome: confirmed.

Necessary conditions for an injective realisation of H as a diameter subgraph in ℝⁿ (n = χ(H) − 2 = 5 throughout):
Λ / Λ′ (links of cliques / co-matching sets lie on spheres of radius > 1/√2), Theorem A (α ≤ 2 subsets have χ ≤ n + 1),
Lemma V+ (ϑ(H̄) ≤ n + 1), rank: M = J − D has pos(M) ≤ n + 1 while principal blocks force pos(M) ≥ ι(H), where
ι(H) = max over Y with α(H[Y]) ≤ 2 of χ(H[Y]) + #(co-components of H[Y] that are non-adjacent pairs) (blocks over
co-components are orthogonal, a non-adjacent pair block [[1, m], [m, 1]], m < 1, is positive definite, and pos ≥ χ on
α ≤ 2 blocks by Theorem A′; code/iota.py); Lemma T (no Z₂-map Hom(K₂, H) → S^(n−1)). "Non-topological" = not topologically
χ-chromatic, i.e. coind B₀(H) ≤ χ − 2 (certified by a zig-zag-free colouring, Simonyi–Tardos, or by w^(χ−2) = 0 on
Hom(K₂, H): coind B₀ ≤ coind B + 1 ≤ h + 1).

| | G13 | H₀ | Γ₁₉ (and Γ₁₉*) |
|---|---|---|---|
| definition | Cay(ℤ₁₃, ±{2,3,4,6}) = complement of the Ramsey(3,5) graph Cay(ℤ₁₃, ±{1,5}) | edge-critical spanning subgraph of SG(9,2): 27 stable 2-subsets of ℤ₉, 164 of the 216 disjointness edges (out/critsub_SG92.jsonl, trial 0) | Cay(ℤ₁₉, ±{1,2,3,5,7}); Γ₁₉* = Γ₁₉ minus the 9 edges of the path 18–0–1–…–8 (86 edges) |
| χ, criticality | 7; vertex- and edge-critical | 7; vertex- and edge-critical | 7; Γ₁₉ vertex-critical (each ±1 edge is redundant), Γ₁₉* edge-critical |
| α, ω (simplex-free) | 2, 4 | 3+, 4 | 3, 4 |
| why non-topological | w⁴ = 0 (h ≤ 3 ⇒ coind B₀ ≤ 4: not even topologically 5-chromatic) | zig-zag-free proper 7-colouring (3921 K₄,₃ checked, out/zigzag_H0.json) and w⁵ = 0 | w⁵ = 0 (also for Γ₁₉* ⊆ Γ₁₉) |
| Λ (cliques) | pass | pass | pass |
| Λ′ (co-matching sets) | pass (0 violations) | **EXCLUDES**: points 03, 04 (non-adjacent) have the disjoint odd cycles 68–15–27 and 17–28–16–58–26 in their common neighbourhood, which lies on S³ of radius ≥ √3/2 (Kupavskii Thm 2(3)) | pass (also D+, Lemma S on vertex links: χ(N(v)) = 4) |
| Theorem A (α ≤ 2) | **EXCLUDES** (α = 2, χ = 7 > 6) | pass (α ≤ 2 subsets: χ ≤ 6) | pass (α ≤ 2 subsets: ≤ 10 vertices, χ ≤ 5) |
| Lemma V/V+ | pass (ϑ(Ḡ13) = 5.18 ≤ 6) | pass (ϑ(H̄₀) ≤ ϑ(KG(9,2)‾) = 9/2) | pass (ϑ(Γ̄₁₉) = 5.03) |
| rank ι vs n + 1 = 6 | ι = 7 > 6: **EXCLUDES** (pos(J − D) ≥ 7) | ι = 6 (pass) | ι = 6 (pass, tight: co-matching 6-sets force pos(J − D) = 6 exactly) |
| Lemma T (computable) | pass (w⁵ = 0) | pass (w⁵ = 0) | pass (w⁵ = 0) |
| verdict | exact exclusion by the rank constraint alone (local geometry, ϑ and topology all pass) | exact exclusion by local geometry alone (rank, ϑ and topology all pass) | **candidate**: passes every exact condition; numerically not realisable (penalty ≥ 0.73, 300+ starts; no cyclic realisation, exact LP) |

So the three mechanisms are independent: G13 is invisible to topology, ϑ and links but killed by the inertia of J − D;
H₀ is invisible to topology, ϑ and inertia but killed by a two-point link; Γ₁₉ is invisible to all of them.

## Lemma R (rank screen) — **proved**: reviewer 1 (f229e4f7, ~04:40 UTC) GAPS only in the range of the max (fixed); fresh reviewer 2 (3eef6eec, ~04:50 UTC) COMPLETE
Lemma R (rank screen). Let X ⊂ R^n be a finite set of distinct points with all distances ≤ 1, H a graph on X whose edges are pairs at distance exactly 1, D_ij = |x_i − x_j|^2, M = J − D. Then pos(M) ≤ n + 1, and for every Y ⊆ X with α(H[Y]) ≤ 2:
  pos(M) ≥ χ(H[Y]) + p(Y),
where p(Y) is the number of co-components of H[Y] (connected components of the complement graph of H[Y]) that consist of exactly two vertices. Hence ι(H) := max over Y ⊆ X with α(H[Y]) ≤ 2 of [χ(H[Y]) + p(Y)] satisfies ι(H) ≤ n + 1; ι(H) ≥ n + 2 is impossible.

Proof. (i) pos(M) ≤ n + 1 is the ingredient of the reviewed Theorem A′: with P = I − J/N, PMP = −PDP = 2·Gram(x_i − x̄) has rank ≤ n; the compression of the quadratic form of M to the hyperplane 1^⊥ equals that of PMP, so by codimension-one interlacing pos(M) ≤ pos(PMP|_{1^⊥}) + 1 ≤ n + 1.
(ii) Cauchy interlacing: pos(M) ≥ pos(M[Y]).
(iii) Let C_1, …, C_r be the co-components of H[Y]. Two vertices in different co-components are adjacent in H, hence at distance 1, hence M has entry 0 there. So M[Y] is, after permuting, the block-diagonal matrix ⊕ M[C_i], and pos(M[Y]) = Σ_i pos(M[C_i]).
(iv) If C = {u, w} is a two-vertex co-component, u and w are non-adjacent in H and distinct, M[C] = [[1, m], [m, 1]] with m = 1 − |u − w|^2 ∈ [0, 1); its eigenvalues 1 ± m are positive, so pos(M[C]) = 2 = χ(H[C]) + 1.
(v) For any co-component C, let G_C be the graph of all unit pairs inside C (G_C ⊇ H[C]). Then α(G_C) ≤ α(H[C]) ≤ α(H[Y]) ≤ 2 and χ(G_C) ≥ χ(H[C]). If diam C = 1, the reviewed Theorem A′ (a configuration of diameter 1 whose unit graph G has α(G) ≤ 2 satisfies χ(G) ≤ pos(J − D)) gives pos(M[C]) ≥ χ(G_C) ≥ χ(H[C]). If diam C < 1, G_C is edgeless, so |C| = α(G_C) ≤ 2 and M[C] is a positive definite matrix of size |C| ≥ χ(H[C]) (case (iv) or a single vertex).
(vi) Since different co-components are completely joined in H, χ(H[Y]) = Σ_i χ(H[C_i]). Summing (iv)–(v): pos(M[Y]) ≥ Σ_i χ(H[C_i]) + p(Y) = χ(H[Y]) + p(Y). ∎

## The rank-feasibility question left by Γ₁₉ (explicit)
Is there a 19 × 19 Euclidean distance matrix D of embedding dimension ≤ 5 with D_ij = 1 whenever j − i ≡ ±1, ±2, ±3, ±5, ±7
(mod 19) and 0 < D_ij < 1 otherwise? (Equivalently M = J − D with PMP ⪰ 0, rank PMP ≤ 5.) Known: any solution has
pos(M) = 6 exactly (≤ 6 by rank, ≥ 6 by a positive definite co-matching 6×6 block). "Yes" would be a Borsuk
counterexample in ℝ⁵ (α ≤ 3 and 19 > 18 points force χ ≥ 7; Γ₁₉ is the only circulant of counting type left, notes/G_window.md).
"No" follows from target K4 (α ≤ 3 ⇒ χ ≤ pos(J − D)), which holds numerically on Γ₁₉ in every dimension (best objective
0.48 for pos ≤ 6, notes/E_K4_open.md). Dropping the rank bound: a configuration in ℝ^k with pos(J − D) ≤ 6 would already
be a counterexample to K4.

## Sharpening the Γ₁₉ question to 10 points (numerical, 2026-12-02 ~05:00 UTC; predictions P12, P13 in STATUS)
- Windows W_w = Γ₁₉[{0,…,w−1}] are injectively realisable in ℝ⁵ for w ≤ 14 (penalty ≤ 3e−15, separation 0.1), not for
  w = 15: penalty 3.8e−4 / 2.5e−5 / 6.4e−7 / 3.1e−9 at separation 0.1 / 0.05 / 0.02 / 0.005 (∝ sep⁴): every near-realisation
  merges independent sets (e.g. {2, 8, 12}, {0, 4}, {6, 14}). Count: a 3-parameter family (D₀₄, D₁₅, position of x₆ on a
  circle; then x_i = reflection of x_{i−4} in aff{x_{i−7}, x_{i−5}, x_{i−3}, x_{i−2}, x_{i−1}}, since i − 4 and i are the two
  common neighbours of that 5-set) against 1, 2, 4 extra equations for w = 13, 14, 15.
- Greedy vertex deletion (code/g19_core.py) leaves C₁₀ = Γ₁₉[{0, 5, 7, 8, 9, 10, 11, 12, 13, 14}] (30 edges, 15 non-edges):
  not injectively realisable in ℝ⁵ (penalty 6e−5 / 9.6e−7 / 6.7e−9 at separation 0.1 / 0.05 / 0.01; near-realisations merge
  8 and 12, sometimes only that pair), injectively realisable in ℝ⁶ (1e−18), and deleting any vertex makes it realisable in ℝ⁵.
  Mechanism: x₈ and x₁₂ are the two common neighbours of K₅ = {7, 9, 10, 11, 13}, so |x₈ − x₁₂|² = 4(1 − R(K₅)²); with
  |x₈ − x₁₂| ≤ 1 this forces R(K₅)² ≥ 3/4, i.e. the base {7, 9, 11, 13} of the cone K₅ (apex 10) has circumradius² ≥ 2/3.
- Target Γ′ (explicit, open; implies Target Γ): C₁₀ has no injective realisation as a diameter subgraph in ℝ⁵. C₁₀ passes Λ′.
  A proof needs a semialgebraic argument on a 6-parameter family (K = {7,…,12} simplex: D₇,₁₁, D₈,₁₂; x₅, x₁₃, x₁₄, x₀ on
  circles; one equation |x₁₃ − x₁₄| = 1; 15 inequalities) that also controls the merging limits.

## Finer topology does not decide Γ₁₉ (certified)
Integral (twisted) Smith classes z_K of Hom(K₂, H) (code/int_index.py, dense mod 2^M; code/int_bock.py, the same test mod 4
via GF(2) elimination plus Bockstein images of ker δ₂; the two agree on G13): z_K is the primary obstruction to a Z₂-map
Hom(K₂, H) → S^(K−1). Γ₁₉, K = 5: z₅ ≠ 0 as a cochain (105 cells) but a coboundary mod 4 (w⁵ = 0 and no mod-4 obstruction);
P₁₇, K = 4: z₄ vanishes identically. So even the integral primary obstruction leaves Lemma T silent on both targets.

## Scripts
code/iota.py (rank screen ι), code/comatch_screen.py and code/cert_verify.py (Λ′), code/link_screen.py (Λ, Theorem A on
the whole graph), code/sw_index.py (w^k), code/zigzag.py (zig-zag-free colourings), /tmp/theta_circ.py → circulant ϑ LP
(to be copied to code/theta_circ.py), criticality: SAT 6-colourability of H − v and H − e for all v, e (code/crit_check.py).
