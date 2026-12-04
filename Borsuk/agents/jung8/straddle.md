# K₈-straddling case in ℝ⁸ — jung8 notes (2026-12-04)

Setting. V = {v_1..v_8} regular 7-simplex, edge 1, hyperplane H, centroid g, unit normal e. x ↔ (μ, s): μ ∈ ℝ⁸
barycentric w.r.t. V (Σμ = 1), s = height. |x − y|² = |μ − μ'|²/2 + (s − s')².  |x − v_j|² = (|μ|² − 2μ_j + 1)/2 + s².
Apexes a± = (𝟙/8, ±3/4) (complete V to unit regular 8-simplices Δ±). X ⊃ V, diam X = 1 ⇒ X ⊂ W := ⋂ B̄(v_j, 1)
= {|μ|² + 2s² ≤ 1 + 2 min μ}.  |x − a±|² = (|μ|² + 2s² ∓ 3s + 1)/2.  Lists: v_j ↦ colour j, free colour 0,
L(x) = {0} ∪ L′(x), L′(x) = {j : |x − v_j| < 1}.  Δ+-barycentric: λ_j = μ_j − s/6, λ_+ = 4s/3.

## Proved facts (elementary; proofs inline)
S1. W ⊂ B̄(a+,1) ∪ B̄(a−,1). "Deep" points (W ∖ B̄(a+,1)) satisfy s < (2/3)·min μ and s < 0.
   Proof: deep ⇒ 1 + 3s < |μ|² + 2s² ≤ 1 + 2min μ. If min μ ≥ 0 then |μ|² ≤ 1, so 2s² − 3s > 0, s < 0. A point outside
   both balls would need |s| < (2/3)min μ (so μ > 0, |μ|² < 1) and |μ|² + 2s² > 1 + 3|s|: impossible. ∎
   Hard case = X ⊄ B̄(a+,1) and X ⊄ B̄(a−,1) (else X ∪ {a±} has diameter 1, contains Δ± ⇒ Theorem B).
S2. Every X ⊂ W with diam X ≤ 1 lies in B̄(a_t, 1) for some a_t = g + t e.
   Proof: |x − a_t| ≤ 1 ⟺ t ∈ [s_x − w_x, s_x + w_x], w_x = √(1 − |π(x) − g|²) ≥ √(1 − R₇²) = 3/4 (π(x) ∈ Ω₇ ⊂ B(g, R₇)
   in H, proof.md §1). |s_x − s_y| ≤ |x − y| ≤ 1 ≤ w_x + w_y: pairwise intersecting intervals; Helly (ℝ¹). ∎
S3. (thin lemma; uses certified Theorem A(7) margin, R8.md side remark) Prism cells P_j := π⁻¹(Voronoi cell of v_j in H)
   satisfy: x, y ∈ W ∩ P_j ⇒ |π(x) − π(y)|² ≤ 1 − 1/32 (π(x) ∈ Ω₇ ∩ cell). Hence a unit pair inside P_j has
   |s_x − s_y| ≥ 1/√32 ≈ 0.177, and every X ⊃ V of diameter 1 lying in a slab {s₀ ≤ s ≤ s₀ + 1/√32} (open at one end)
   splits into the 8 closed parts X ∩ P_j (P_j ∩ W ∖ {a±} ⊂ B°(v_j,1), so v_j's colour is legal; a± ∉ such X).
S4. K₉-freeness ⟺ clique-Hall for L′: for a clique C ⊂ X ∖ V, C ∪ ⋂_{c∈C} N_V(c) is a clique, so Theorem B forces
   |⋂ N_V(c)| ≤ 8 − |C| ⟺ |⋃ L′(c)| ≥ |C|. In particular two points adjacent to the same 7 vertices of V (same arc A_k)
   are never adjacent, and points with |L′| = 2 (2-spheres Σ_kl, radius √(7/12)) induce triangle-free graphs.
S5. Corollary D (simplex8) + wedge family: X splits if for some k all (h₆ μ_k(x), s(x)) lie in one closed wedge of angle
   arccos(1/8) (h₆ = √(4/7)); [projection of x to the plane P_k of the arc A_k is (h₆μ_k, s) w.r.t. g_k].
   The axis set V ∪ {g ± σe} violates all eight wedges for σ > 0.0834 and lies in neither B̄(a±,1) for σ > 1/4; for
   1/4 < σ ≤ 1/2 it has diameter 1: Corollaries C/D alone cannot settle the family (it is trivially 9-colourable).

## Exact barriers for fixed partitions (exact in ℚ(√6); `sat/excess.py`)
- Two-cap rule (colour 0 = Δ+-apex cell ∪ Δ−-apex cell = {|s| ≥ (2/3)max μ}; colour j = rest of P_j) fails:
  x = Δ+ two-level point, level set {0,1,2,3,4,+} (k = 6), y = Δ− two-level point, level set {4,5,6,7,−} (k = 5),
  both in P_4 (bands), |x − y|² = 5/6 + √6/12 ≈ 1.03746 > 1. (= the fold rule: Theorem B on fold(X).)
- Deep region W ∖ B(a+,1) has diameter² ≥ 58/25 − (12/25)√6 ≈ 1.14424 (Δ+ points, level sets {0..3}, {4..7}, apex low).
- Single-apex family (Voronoi of V ∪ {a_t} on W ∩ B(a_t,1)), numerical (`num/apext.py`): max cell diameter 1 at
  t = 3/4 (Theorem A(8)), 1.019 / 1.009 (apex / v₁ cell) at t = 0.7, 1.05 / 1.02 at 0.6, 1.07 / 1.09 at 0.5. So S2 does not
  give a proof by one apex.
- k8hard.py (simplex8): a unit pair inside one prism cell with heights 0.349 / −0.401 (diameter constraints included).

## Exact SAT on a rigid two-sided pool (`sat/pool.py`, `prune.py`, `cegar9.py`, `fullcol.py`)
Pool P2L: V + all two-level boundary points of Δ+ and Δ− with k ∈ {2,4,5,6,8} high coordinates (k = 3, 7 need √21):
770 points, both sides, exact coordinates in ℚ(√6); 4,714 unit pairs, 14,394 far pairs (> 1), exact sign tests.
- Critical-core pruning (degree ≥ 9 with a compatible 9-set): 140 non-V points survive.
- The WHOLE pool's unit graph (ignoring diameter compatibility) is 9-colourable with V precoloured (CaDiCaL; colouring
  checked edge by edge; `pool_col.json`). Hence every subset of P2L is 9-colourable: P2L contains no counterexample
  (certified; trivial certificate = one colouring). CEGAR on the alive part: UNSAT after 2 iterations (same conclusion).
Prediction P5 held. Label: certified (exact pool, exact distances, explicit colouring).

## Larger exact pools (certified negatives)
- P2LF (`sat/poolF.py`): V + ALL two-level points of Δ± (k = 2..8), 1,010 points in ℚ(√6, √21) (exact zero test +
  rigorous rational enclosure for signs, `sat/qk.py`), 5,738 unit pairs: whole unit graph 9-colourable (V precoloured).
- P3 (`sat/pool3.py`): V + two-level points (k = 1..8) of Δ± and of the 8 symmetric rotated simplices
  D_k = (V∖{v_k}) ∪ {(μ = 𝟙/28 + (5/7)e_k, s = ±1/2)} (rational vertices, on the arc A_k at cos φ = 3/4), kept iff in W:
  4,052 points, 20,544 exact unit pairs: whole unit graph 9-colourable (`pool3_col.json`). So no subset of P3 (two-sided
  rigid structures of 10 different unit regular 8-simplices through 7 or 8 vertices of V) is a counterexample.
- In-cell structure (numerical, `num/incell.py`): inside one prism cell no unit triangle among compatible points
  (max-min distance 0.9688), no 4-clique even without compatibility (0.925).

## Proved structure (H.md)
Theorem H/H′: a K₈-containing counterexample has, for each apex a±, a point farther than 1 from it at depth > σ₀ = 87/800
beyond aff V. Corollary H*: one-vertex-slack version of Corollary C for arbitrary X.

## Assessment (2026-12-04 12:55 UTC)
- Every exact rigid structure tried has large colouring slack: the free colour 0 + clique-Hall (S4).
- Fixed partitions fail (exact pairs above); any proof needs X-dependent rules beyond tie-breaks at isolated points.
