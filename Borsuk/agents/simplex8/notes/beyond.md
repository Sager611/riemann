# simplex8 — beyond the full simplex (goal 4), 2026-12-02.  Proved items are in proof.md §4-5 (reviewed); rest numerical.

## Proved (proof.md, reviewer: no gaps)
- Corollary C: X (diam 1) ⊂ ⋂_j B(v_j,1) for some unit regular n-simplex  =>  n+1 parts (n <= 8).
- Corollary D: X ⊇ regular simplex V (m vertices): fine if X ⊂ ⋂ B(a,1) over the added vertices a of some completion Δ ⊃ V;
  sufficient: barycentric coordinates (w.r.t. Δ) of X at the added vertices >= 0.
  m = n: X on one closed side of aff V => fine.  m = n-1: projection of X to the normal 2-plane in a wedge of angle
  arccos(1/n) (n = 4: 75.5°, n = 8: 82.8°) => fine.
- Jung is not needed: ⋂_j B(v_j,1) ⊂ B(c, R_n).

## Numerical frontier
- K_n straddling aff V (n = 8): with points on both sides, two points of X in the same Voronoi cell of V can be at
  distance exactly 1 (k8hard.py: heights +0.307 / -0.294); the ninth colour must be used X-dependently.
- Split rule (top half: Voronoi cells of V ∪ {a+} as in Theorem B; bottom slab -σ <= s <= 0: Voronoi cells of V, same labels):
  bottom cells have diameter 0.853 (n = 4), 0.974 (n = 8), but cross pairs (top cell j, bottom cell j) reach 1.093 (n = 4)
  and 1.118 (n = 8) for σ = 0.5, still with a witness point of height >= depth (kn_split.py); fine for n = 4, σ <= 0.3 (0.952).
- Reuleaux inscribability (inscribe.py): X = V ∪ {(c, -1/2), (c, +1/2)} (n = 4, V a unit tetrahedron, axis points) is in no
  ⋂_{d∈Δ} B(d,1) (min over unit regular 4-simplices Δ of max(|x-d|^2 - 1) = 0.066); with ±0.3 it is inscribable.
- Enlarged outer body ⋂ B(v_j, 1+η) (eta.py, n = 4): cell diameter 0.874, 0.979, 1.082 for η = 0, 0.05, 0.10, i.e. a robust
  version of Corollary C holds numerically for η <= ~0.06 (n = 4); for n = 8 there is no slack (η_8 = 0).
- Near-Jung contact simplices without unit edges, n = 8 (nearjung.py): 1% vertex perturbations on a sphere, max edge 1
  (circumradius 0.97-0.985 R_8, min edge 0.95-0.97): Voronoi cells inside B(c,r) ∩ ⋂ B(p_j,1) have diameter 1.03-1.06.
  The exact criticality of Theorem A(8) becomes an excess as soon as the K_9 forcing is lost; open whether the freed colour
  compensates (in R^8 the Hall slack of the critical structure is large: 315 conflicts on 126 points with lists of size 5).

## Suggested new node (n = 4, relevant to the primary target)
D17: diameter-1 sets in R^4 whose diameter graph contains K_4 (a regular tetrahedron of edge D).  One-sided case proved
(Corollary D); straddling case open; obstacles: cross pairs of the split rule (1.093), non-inscribable axis example (0.066).
A proof would give: counterexamples in R^4 have K_4-free diameter graphs.

Inscribability worst case (inscribe_search.py, heuristic local search, n = 4): random pairs of extra points give g <= 0.012;
starting from the axis pair (g = 0.0665) and adding 2 more points did not increase g.  So the axis example is the worst
found; it would be covered by the robust Corollary C with η >= 0.033 (numerical η_4 ≈ 0.06).  Route for D17: certify the
η-version of Theorem A(4) (needs the non-main cases inside the reduction; Step 0 degrades to 2(1+η)^2) and prove that every
K_4-set in R^4 is η-inscribable.
