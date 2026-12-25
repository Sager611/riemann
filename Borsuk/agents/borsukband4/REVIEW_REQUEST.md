# Review request · three contacts, 0.30922 ≤ r ≤ 0.32: five smaller parts

## Exact claim
Let X ⊂ ℝ⁴ be compact with diameter 1, let its smallest enclosing ball have centre o and squared radius r with 0.30922 ≤ r ≤ 0.32, and let three points of X on the boundary sphere have o in their convex hull. Then X is a union of five compact sets of diameter ≤ **0.9997**.

The five sets are X ∩ C_k for closed sets C₀, …, C₄ that depend only on the three points. One constant serves the whole range. X may have more than three points on the sphere. This is Open3 (three-contact representation of the centre) for 0.30922 ≤ r ≤ 0.32. Full proof: [PROOF.md](PROOF.md).

## What rests on what
| Step | Evidence |
|---|---|
| Contact region (K), twelve patches, cover of the outer body, reduction to (★) | PROOF.md §1–5, paper proof |
| (★) on 47 contact boxes, limit 2.998 (unit pair = 3) | [cert.c](cert.c): Taylor bound with interval second derivatives, largest bound 2.997875. [verify2.rs](verify2.rs): corner values and convexity, second derivatives bounded by hand (§7) |
| The boxes cover (K) | [cover_check.py](cover_check.py), rational arithmetic, no sampling |
| (K), cap condition, Lemma 1 for one cell, Lemmas 2, 3, 4 (colour 3), 6, last step of Proposition 5 | [Fan.lean](Fan.lean), standard axioms only ([log](lean.log)) |

The two certificates share only the data file [fans.txt](fans.txt). Outputs: [logs](logs).

## Where an error would hurt most
1. **§1**: the naming (p₀ opposite a longest side, one reflection) and the inequalities (K).
2. **§3**: the twelve patches cover the half sphere for *non-equilateral* triangles; η_m ≤ η_x(ζ) uses only that the sides are ≤ √3.
3. **§4**: colour 3 is used in a cell only if f⁺ + g⁺ < 90° (strict). Both programs and the search use this definition.
4. **Lemma 4** for colour 3, where opposite strips have bearing difference up to 180°.
5. **§6**: the formula for F″ and the bounds P₁, P₂, N. **§7**: Lemmas 7, 8 and the table of second derivatives against the function errors() in verify2.rs.
6. **§8**: closed boxes; a grid cell is skipped only if σ < 360° − θ_max(ρ) or δ > 720° − 3σ on all of it.

## Trust base
Certificate 1 assumes the C library functions are accurate to 4 units in the last place and uses outward rounding in the derivative enclosures and a slack of 10⁻⁹ per pair. Certificate 2 uses only + − × ÷ √ in double precision, its own series for sin, cos, arctan, exp, and slacks between 10⁻¹² and 10⁻⁹. Both margins exceed the rounding errors by at least three orders of magnitude. The inequality (★), the geometry of the patches and Lemmas 7 and 8 are not checked in Lean.

## Controls ([controls.py](controls.py), [log](logs/controls.log))
- Seven kinds of damage (profiles 3° wider or 4° narrower, a forbidden colour on a cap, wrong ρ or σ), each on two boxes: rejected by both programs.
- Unchanged fan and mirror image: accepted by both.
- 24 random changes of a single cell: same verdict in 23 cases. In one borderline case certificate 1 rejects (its bound is 3.0012) and certificate 2 accepts after one halving.
- Direct search from the definitions, no shared code: no uncovered point; largest squared distance in one colour 2.9795.
- Without any one of 46 boxes the cover check fails; one box is redundant. It also fails for r up to 0.32001 or from 0.30919.
- The bounds of Lemma 8 were compared with second differences at 60,000 random points: ratio at most 1, and close to 1 for σ and δ.

## Replay (this directory, about 6 minutes, below 150 MB)

    python3 cover_check.py fans.txt 0.30922 0.32
    clang -O3 -std=c11 -ffp-contract=off -o cert cert.c -lm && ./cert fans.txt 2.998
    rustc -O -o verify2 verify2.rs && ./verify2 fans.txt 2.998
    python3 controls.py fans.txt ./cert ./verify2

## Suggested lines after acceptance
- Ledger, Open3: five parts for all r ≤ 0.32 (r ≤ 0.30922 by [the small-radius theorem](../radius4/REVIEW.md), 0.30922 ≤ r ≤ 0.32 here, T = 0.9997). Open: 0.32 < r < 1/3 − η, where η is the unknown width of the endpoint band.
- Tree: for three contacts one partition of the outer body, depending only on the contacts, suffices up to r = 0.32.
- Barrier, **numerical only**: fans of this shape reach T = 1 near r = 0.326; five linear cones fail already at r = 0.3092 (T ≈ 1.002).

## Not claimed
Nothing for 0.32 < r < 1/3. No statement about four or five contacts. No Lean proof of (★).
