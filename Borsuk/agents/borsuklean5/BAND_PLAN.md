# Three contacts, 0.30922–0.32: plan only

**Recommendation.** Prove the 47-box fan certificate, not the floating-point implementations. Start with one box containing an actual subdivision. Test a hierarchical pair checker before committing to the full proof. The decisive cost is 18.29 billion candidate pair tests, not the 47 contact boxes.

## Statement and boundary

Target: compact X in ℝ⁴, diam X=1, minimum ball (c,R), 30922/100000 ≤ r=R² ≤ 32/100 and ContactRep X c R 3 imply Settle4.Splits X. Paper target: five compact pieces of diameter ≤0.9997 depending only on the contact triangle. Prove ≤√(2.998/3) < 0.9997, using an inequality rather than identifying this square root with the rounded 0.99967. Scaling by √3 gives ρ=3r, limit **2.998 on squared scaled distance**, not an unscaled radius. If successful, change only Middle3 to 0.32 < r ≤ 1/3; Middle4 and Middle5 retain the strict lower endpoint 0.30922.

Sources: [proof](../borsukband4/PROOF.md), [second review](../borsukband4/review/R2_2026-12-27.md), [input](../borsukband4/fans.txt), [exact box check](../borsukband4/cover_check.py), [Lean lemmas](../borsukband4/Fan.lean), [independent checker](../borsukband4/verify2.rs), [log](../borsukband4/logs/verify2.log).

## Cost model

Observed totals from the 47 successful log rows: 1,437,696 cells, 18,285,502,693 unordered common-colour comparisons including self-pairs, 116,359,714–462,914,868 per box. Only 58 pairs needed the first contact split, 464 child tests. The log does **not** give the total number of first-level corner checks; the C checker's refinement counter is not that number. The six-minute external replay is not a Lean timing.

| Cost | Estimate, serial | Basis |
|---|---:|---|
| Input and centres | 2.9 MB fan data; 1.44M cells | Read-only fans, 1 box at a time |
| Cached corner images | 46.0M vectors | 32 per cell (8 contact × 4 direction), 3 coordinates; ~1.10 GB even for packed 64-bit triples over all boxes |
| Plain exhaustive compiled checker | ~1–25 h for the cheap pass alone | Sensitivity 0.2–5 μs/pair, **unmeasured**; arbitrary-precision divisions can be slower |
| Additional corner work | ~2.34M–234M evaluations for 0.0001%–0.01% survivors | 128 corners per surviving pair; unknown survival fraction |
| Hierarchical checker | Aim <2 h, <2 GB peak | Needs measurement; 20–100× fewer cheap tests would leave ~0.18–0.91B nodes |
| Formalisation | ~5–10k handwritten Lean lines; ~40–100 focused hours | Includes the analytic and geometric bridge, not just code evaluation; excludes review, queue time and failed pilot redesigns |

The 40–100 h range assumes reuse of the diameter, trigonometric and interval infrastructure. Do not promise a full replay time or skip subdivision based on these scenarios.

## Dependency order

1. **Falsify the checker design.** Recalculate using an untrusted exact prototype at the smallest-margin cell pair and at all 58 refinement pairs. Compare integer angle indices, one-sided signs, cells with f or g absent, colour 3 at f⁺+g⁺=90°, same-cell and cap/sphere boundary. Test a deleted interval and a corrupted bound. A rejected enclosure is not a geometric counterexample.
2. **Choose the faster sound pruning path.** For each colour, recursively partition the index square into disjoint rectangles, or triangles for equal blocks. For each block compute a proved enclosing ball of the image, nonnegative third-coordinate range and outer bearing angle from extremal f,g. A lower cosine plus the two radii gives an upper distance by ContactFan.sqrt_D_error. If too large, split the larger node; at leaves test the exact shared angle then the 128 corners. A missed merge only costs time. No untrusted pair list can omit a pair.
3. **Pilot decision.** Measure node count, ball survivors, corners, seconds, peak memory for three boxes: b040 (462,914,868 comparisons), b012 (12 refinements), b029 (2.997990 largest reported corner bound). Log the pair indices; the existing totals do not identify them. Compare with a straight triangular loop compiled from the same pure Lean arithmetic. Keep whichever is cheaper after including interval tables and kernel checking. If neither meets budget, log measured counts, queue-independent projection and smallest overrun before scaling.
4. **Verified elementary arithmetic.** Use integer floor/ceiling operations with proved bounds, initial scale 10¹⁴–10¹⁸. Extend Angles with quadrant reduction, verified exp via a small Taylor remainder and squaring, acos/atan via monotone bracketing verified by sin/cos. Check square-root candidates by squaring. No appeal to libm, Rust f64 error assumptions, or C derivative estimates. Parse closed fan words with dimension/range checks.
5. **Interpolation.** Follow proof §7: bound each patch's pure second derivatives or use validated interval differentiation in one coordinate at a time. Prove the one-dimensional chord error sup‖X″‖·width²/8, telescope along the five inputs per endpoint. Retain the **same three contact variables** in both images: the pair interpolates over seven variables and 128 joint corners, not independent contact corners. Use convexity of √D and sum the two errors. Recurse on all eight contact children when necessary.
6. **Geometry, independent of the pilot.** Audit and replay Fan.lean, import only the proved inequalities. From positive contact weights orient the longest side and prove region (K) with tie cases. Cover (K) by an exact rational strip test, including the zero-width edges. Prove the twelve patch parametrisations cover the half-sphere and the cap bound controls every admissible radius. Prove the five colour predicates cover every bearing, including zero transverse component and the origin. Deduce the bearing comparison, radial-endpoint reduction and uniform bound. Take closures inside X to preserve that uniform bound and recover compact pieces. To retain triangle-only dependence, close the five ambient colour classes within the admissible region before intersecting X.
7. **Assembly and cleanup.** One verified input per box; only closed integer decisions use native_decide. Rebuild in fresh directories, record timings and axiom lists, audit coverage across box seams and request independent replay. Preserve existing reduction names and add the sharper one separately.

No work on this checker has started.
