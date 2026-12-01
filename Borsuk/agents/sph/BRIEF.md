# Brief sph — finite spherical sets in ℝ⁴ (node D13) and c(5)

## Setting
- X ⊂ ℝ⁴ is finite, lies on a sphere of radius R, has diameter 1 and diametral angle θ.

## Proven (notes/p19_orthogonality.md, notes/p20_nonobtuse.md, NOGO "Proved")
- **4 parts:** θ < 90° (Kupavskii arXiv:1306.3910, Thm 2); θ = 90° (Lemma N′, c(4) = 4).
- **5 parts:**
  - θ ≥ 131.81° = arccos(−2/3) (Proposition S, simplex Voronoi cells);
  - the diameter graph contains K₄ (Corollary K′; needs θ ≤ 109.47°).
- **Lift (Lemma L):** if R ≤ 1/√2, X lifts to a non-obtuse set in ℝ⁵ with the same diameter graph (orthogonality graph). So c(5) = 5 would close every finite spherical set in ℝ⁴. Lemmas T1, T2 restrict the triangle case of c(5).

## Numerical
- 4-degeneracy fails: minimum degree 5 occurs (R067).
- Strongly self-dual sets have χ ≤ 5.
- H4:3 angle graphs at 120° and 108° are 5-colourable; 109.47°, 111.88°, 99.59°, 93.65° and 92.25° hit TIME.
- Self-dual cone completions in ℝ⁵ are 5-colourable (R068).

## New tool (P7, rounds/R068.md, R069.md; numerical)
- If 0 ∈ conv X (possible only when θ ≥ 104.48°), the circumradius is r = 1/(4 sin²(θ/2)).
- Five contact cells work when r ≥ 0.384, i.e. θ ≤ 107.9°.
- For spherical sets every point is a contact, so you may choose the five contacts to make λ_min large. That could avoid the degeneracy that kills contact cells for general sets below 3/8.

## Goal
Prove "every finite spherical set in ℝ⁴ splits into 5 parts" for a strictly larger θ-window than now (target: all of (90°, 131.81°)), or c(5) = 5. Proofs must be rigorous; computer steps exact or interval.

## Ideas, ranked
1. Spherical contact cells with a well-chosen contact 5-subset (balanced weights); falsify first with an adversary on spherical configurations.
2. The hemisphere case (0 ∉ conv X) reduces to smaller circumradius; check which known results apply.
3. Triangle-free structure above 120° and K₄-freeness above 109.47°.
4. Lemmas T1/T2 toward c(5) (dense triangle regime, and the triangle-free case with residual ℝ³).

Write the statements so they can be stated in Lean later.
