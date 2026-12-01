# Brief simplex8 — n = 8: the regular simplex is exactly critical

## Finding (orchestrator, 2026-12-01; code/simplex_cells.py; numerical, multistart SLSQP)
Regular unit n-simplex with vertices v_0..v_n and circumradius² R² = n/(2(n+1)) (Jung's maximum). Outer body Ω = B(0, R) ∩ ⋂_j B(v_j, 1). The cell of v_0 is the set of points nearest to v_0.

Max diameter of (cell of v_0) ∩ Ω:

| n | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|
| max | 0.801 | 0.874 | 0.911 | 0.950 | 0.974 | **1.000** |

- **Every diameter-1 set containing a unit regular n-simplex** has that simplex's circumball as its circumball and lies in Ω. For n ≤ 7 it therefore splits into n + 1 parts (numerical; to be certified). So K_{n+1} in a diameter graph is harmless for n ≤ 7.
- **For n = 8 the cells are exactly critical.** Barycentric coordinates λ, Σλ = 1, unit edge: |x − y|² = |λ − μ|²/2.
  - Maximiser: x_S with λ = 1/3 on a 5-set S and −1/6 on the other 4. Then |x_S − v_i| = 1/√2 (i ∈ S), = 1 (i ∉ S), and |x_S − x_T|² = (5 − |S ∩ T|)/4, which is 1 when |S ∩ T| = 1.
  - So {v_i} ∪ {x_S} (135 points) has diameter 1.
  - Its colouring problem: x_S needs a colour in S, and two sets with S ∩ T = {j} must not both get j. Equivalently, the 4-sets S' form a 5-regular "partner graph", and Hall's theorem gives a valid choice. So it is 9-colourable.
- **Integer pools.** m ∈ ℤ⁹ with Σm = d, compatible with the whole simplex (|m − d e_i|² ≤ 2d²). For d = 6: 41 S₉-orbit types, 138,198 points (code/an_pool.py; the dense-matrix version runs out of memory, use orbits and sparse methods).

## Goal (n = 8; ℝ⁹ as validation)
1. **Characterise** all pairs (x, y) in one closed cell of Ω (n = 8) with |x − y| = 1. Are they only the x_S pairs, or is there a continuum?
   - If only x_S: prove every diameter-1 set in ℝ⁸ containing a regular unit simplex splits into 9 parts (Hall tie-breaking). That is a barrier.
   - If more: build a counterexample candidate from the extra maximisers.
2. **List-colouring formulation.** For K ⊇ simplex, every point z has the list L(z) = {i : |z − v_i| < 1}, and diametral pairs among non-simplex points need different colours. Search for configurations where this list colouring is infeasible.
   - Exact barycentric arithmetic; use S₉ symmetry (orbit types, stabilisers), SAT with symmetry breaking, and branch and bound over compatible subsets (bnb_colour.py with the simplex as forced vertices; its BNB_SYM supports only signed permutations, so add S_n symmetry if needed).
   - Small lists (|L| ≤ 3) with many diametral pairs are the leverage points: e.g. z_{ij} = (2/3, 2/3, −1/21 × 7) has |L| = 2.
3. **Validation in ℝ⁹** (cell diameter > 1 expected). Does the same mechanism give a finite counterexample in ℝ⁹? That would be the first finite one in dimension 9 and would show the method works; check novelty with a scout.
4. **Beyond K₉ in ℝ⁸.** Near-extremal sets without the full simplex: the extra freedom versus the lost colour forcing.

## Deliverables
A certified barrier (proof, or exact computation with a script) or an exact candidate. Borsuk/code/lean_cert.py handles integer coordinates: scale m by an integer; distances are exact.
