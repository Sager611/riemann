# Theorem G — the index ceiling survives short edges (agent gadget, 2026-12-02)

Status: **proved.** Fresh reviewers (2026-12-02): round 1 GAPS (scope/wording: x_u ≠ x_v, tight examples, splits,
Moser diameter proviso, which bounds) — fixed; round 2 GAPS only in G-3 (example wording; Theorem G does bound splits)
— fixed (G-3 rewritten with δ ≥ 1 − √(d/(d+1))); round 3: only a rounding slip in the d = 8 value — fixed.
Numerical sanity (thmG_check.py): (1) holds on 1,400 random placements to 3e-16; the square is sharp; K_{d+2} Radon
checks d = 2..8 all ≥ 1.

## Setting and notation
F a finite simple graph. A *placement* of F in ℝ^d is a map x: V(F) → ℝ^d (not necessarily injective) with
  (P) |x_a − x_b| ≤ 1 for all a, b ∈ V(F)  (all pairs, edges or not).
The *deficiency* of an edge ab is w_ab := 1 − |x_a − x_b|² ∈ [0, 1] (0 iff the edge has length 1).
For disjoint nonempty A, B ⊆ V(F) with A × B ⊆ E(F) ("complete bipartite piece") let W_AB = (w_ab)_{a∈A, b∈B}.

Box complexes (Matoušek–Ziegler): B₀(F) has simplices A ⊎ B (A, B ⊆ V disjoint, A × B ⊆ E(F); A or B may be
empty), free involution A ⊎ B ↦ B ⊎ A. Its points are pairs (λ, μ) of nonnegative weights on A, B with
|λ| + |μ| = 1. The slice |λ| = |μ| = ½ is the cell complex Hom(K₂, F) (cells Δ^A × Δ^B, A, B ≠ ∅), ℤ₂-homotopy
equivalent to B(F). Lovász-type bounds: χ(F) ≥ ind B₀(F) + 1 and χ(F) ≥ ind Hom(K₂, F) + 2 (agents/n8/lemma_T.md, (a)).

## Deficiency lemma
Let x be a placement and A × B ⊆ E(F) a complete bipartite piece, p, q probability vectors on A, B, and
c_p = Σ p_a x_a, c_q = Σ q_b x_b. Then
  |c_p − c_q|² ≥ ½(Σ_a p_a² + Σ_b q_b²) − Σ_{a,b} p_a q_b w_ab.                                       (1)
Hence c_p ≠ c_q whenever ‖W_AB‖₂ < 1, in particular whenever every row sum and every column sum of W_AB is < 1
(Schur test ‖W‖₂ ≤ (max row sum · max column sum)^{1/2}).

Proof. Variance identity: E_{p⊗q}|x_a − x_b|² = |c_p − c_q|² + Var_p + Var_q, where
Var_p = ½ Σ_{a,a′} p_a p_a′ |x_a − x_a′|² ≤ ½ Σ_{a≠a′} p_a p_a′ = ½(1 − Σ p_a²) by (P), and likewise Var_q.
All pairs in A × B are edges, so E_{p⊗q}|x_a − x_b|² = Σ p_a q_b (1 − w_ab) = 1 − Σ p_a q_b w_ab. Rearranging gives (1).
If ‖W‖₂ < 1: Σ p_a q_b w_ab = pᵀWq ≤ ‖W‖₂ |p| |q| ≤ ‖W‖₂ · ½(|p|² + |q|²) < ½(|p|² + |q|²) (|p| > 0), so (1) > 0. ∎

Variant (Jung). With r := the squared circumradius of x(V) (r ≤ d/(2(d+1)) by Jung, as (P) gives diameter ≤ 1),
Var_p, Var_q ≤ r, so |c_p − c_q|² ≥ 1 − 2r − Σ p_a q_b w_ab ≥ 1/(d+1) − max_{ab∈E(F)} w_ab.                    (1′)

## Theorem G (robust index ceiling)
Let x be a placement of F in ℝ^d such that for every complete bipartite piece A × B of F
  (G1) ‖W_AB‖₂ < 1 (e.g. every vertex a has total deficiency W(a) := Σ_{b∈N_F(a)} w_ab < 1), or
  (G2) max_{a∈A,b∈B} w_ab < 1 − 2r (e.g. every edge of F has length² > d/(d+1)).
Then Γ(λ, μ) := (Σ λ_a x_a − Σ μ_b x_b, |λ| − |μ|) is an odd continuous map B₀(F) → ℝ^{d+1} ∖ {0}, and on the slice
Hom(K₂, F) the map (λ, μ) ↦ (c_{2λ} − c_{2μ})/|c_{2λ} − c_{2μ}| is a ℤ₂-map to S^{d−1}. Hence
  ind B₀(F) ≤ d,  ind Hom(K₂, F) ≤ d − 1,
so the lower bounds χ(F) ≥ ind B₀(F) + 1 and χ(F) ≥ ind Hom(K₂, F) + 2 (and their standard weaker consequences:
coindex, neighbourhood-complex connectivity) never certify χ(F) ≥ d + 2.

Proof. Γ is linear on each simplex and odd under the swap. A zero needs |λ| = |μ| = ½ and c_{2λ} = c_{2μ} with
2λ, 2μ probability vectors on some complete bipartite piece A × B; the deficiency lemma (case (G1)) or (1′) (case
(G2)) excludes it. On the slice, the same argument shows c_{2λ} − c_{2μ} ≠ 0. ∎

Remarks.
- With w ≡ 0 this is Lemma T (agent a research track) for finite sets, without Jung (case (G1)).
- (G1) is sharp: the square of diagonal 1 in ℝ² places K₄ with every vertex of total deficiency exactly 1 towards
  the opposite diagonal; there c_p = c_q (centre). ind B₀(K₄) = 3 > 2.
- K_{d+2}: ind B₀(K_{d+2}) = d + 1, so Theorem G says: among any d + 2 points of diameter ≤ 1 in ℝ^d there is a Radon
  partition A ⊎ B and a point a ∈ A with Σ_{b∈B}(1 − |ab|²) ≥ 1 (or the same with A, B swapped), and some pair has
  length² ≤ d/(d+1)... (the second statement from (G2): some w_ab ≥ 1 − 2r ≥ 1/(d+1)).

## Corollaries for colour-forcing gadgets (D11)
Throughout, d + 1 colours; a *diameter subgraph* is a graph all of whose edges are placed at length 1 (P holds).

**G-1 (equality gadgets have loose completions).** Let H be a diameter subgraph in ℝ^d (placement x, diameter ≤ 1)
with nonadjacent u, v and x_u ≠ x_v, and suppose every (d+1)-colouring of H has c(u) = c(v) (an equality gadget;
equivalently F := H + uv is not (d+1)-colourable). Then x places F with at most one deficient edge
(w_uv = 1 − |x_u − x_v|² < 1 because x_u ≠ x_v; all other w = 0), so (G1) holds and ind B₀(F) ≤ d:
χ(F) ≥ d + 2 ≥ ind B₀(F) + 2, i.e. F is topologically loose.
The same holds for F := H + M, M a matching of non-edges with x_u ≠ x_v for every uv ∈ M, whenever F is not
(d+1)-colourable (no individual forcing needed).
Consequence: if ind B₀(F) ≥ d + 1 — e.g. F = K_{d+2} (B₀(K_n) ≃ S^{n−1}), Kneser KG(m,k) or Schrijver SG(m,k) with
m − 2k = d (ind B₀ = m − 2k + 1: Lovász 1978, Schrijver 1978, Matoušek–Ziegler 2004) — then F − M is not a diameter
subgraph in ℝ^d under any placement with x_u ≠ x_v for uv ∈ M (M a matching of F; one edge in particular).
Equivalently: a topologically tight completion of an equality gadget needs Gram rank > d, provided the forced pair
sits at distinct points. (Without x_u ≠ x_v the statement fails trivially: K_{d+2} − uv fits on a unit simplex with
u, v identified.) K_{d+2} − e is the rhombus case of agents/graph/notes/B_graph_caps.md.

**G-2 (virtual edges cannot emulate a tight graph sparsely).** A *virtual edge* is a nonadjacent pair (a, b),
|ab| < 1, with c(a) ≠ c(b) forced in every (d+1)-colouring of the ambient diameter graph. Suppose a composite design
derives a contradiction from a skeleton graph K on points of the set, each edge real (length 1) or virtual, and K is
topologically tight with ind B₀(K) ≥ d + 1. Then (G1) and (G2) fail for some complete bipartite piece A × B of K:
‖W_AB‖₂ ≥ 1 (so some vertex has total virtual deficiency ≥ 1 towards the other side) and some virtual edge has
length² ≤ d/(d+1) (more precisely w_ab ≥ 1 − 2r). In particular a "virtual K_{d+2}" (d + 2 points pairwise real or
virtual) needs a vertex a and a set B of its virtual partners with Σ_{b∈B}(1 − |ab|²) ≥ 1.

**G-3 (vertex splits: only a weak bound).** A vertex-split construction (a graph F with one vertex w placed at two
points w₁, w₂, N_F(w) ⊆ N(w₁) ∪ N(w₂), all else as in a diameter subgraph) can have a topologically tight identified
graph F (e.g. F = K_{d+2} over a unit simplex). Theorem G still bounds δ := |w₁w₂|: place w at w₁ (this keeps (P));
edges of F at w towards N(w₂) ∖ N(w₁) get length ≥ 1 − δ (triangle inequality), all other edges length 1. If
ind B₀(F) ≥ d + 1, (G2) must fail, so some edge has length² ≤ 2r ≤ d/(d+1), whence
  δ ≥ 1 − √(d/(d+1))   (d = 8: δ ≥ 1 − √(8/9) > 0.05719).
For F = K_{d+2} the sharp answer is δ ≥ 1 (tsc.md, TSC-Δ): the simplex example is a split, not a short virtual edge. Moser closures (rotated copies glued at a forced pair), provided all cross-copy distances are ≤ 1, are
ordinary diameter graphs: Lemma T applies to the final set and Theorem G adds nothing.

## Sanity checks (thmG_check.py, numerical)
See the script header; it checks (1) on random placements, the sharpness example, and searches for d + 2 points in ℝ^d
(d = 2..8) minimising the maximal per-vertex deficiency towards a Radon partition (Theorem G predicts ≥ 1).
