# Review: five parts in ℝ⁴ for squared circumradius r ≤ 0.30922 or r ≥ 0.36635

**Verdict: accepted, both halves.** Source: [Xiang, version 1.0.0](https://zenodo.org/records/25246007), Theorem 1 (r ≤ 15461/50000 or r ≥ 7327/20000) and Theorem 2 (four anchors with own squared circumradius S ≥ 0.3641). Diameter is normalized to 1. Nothing here is Lean-checked.

## Large radius: steps checked by hand

| Step | Check |
|---|---|
| Contact weights | G = I + Δ₅ with Gλ = g·1; row sums ≤ g/μ − 1; h² ≤ r/16 |
| Lightest contact | Schur complement distance 2g(T+h)²/(g+2h²), T + h = h/μ; the spectral bound gives μ ≤ g/2 + h²/(g+2h²) |
| Projected face | Variance identity re-derived; s₀ ≥ 1 needs 2/75, but the right side is ≤ 0.0202; the four projected contacts then have squared minimum radius exactly S = r − h² |
| Polar frame | √2·Bw = A·Pw + A⁻¹v, using AP = PA and A·1 = 1 |
| Averaged constraints | Sign and rounding of every coefficient; height term (a+b)t − (b−a)\|t\| |
| Series bound | Independent draws give (PΔ)ⁱ in expectation; conditioning on counts gives a convex combination; both tails are nonnegative scalar series at −n |
| Omitted ball | Both bounds on X₃·Y; the case t + γz₃ > 0 uses 2u + u√(4u/3)/√2 < 1, asserted per row |
| Same-label distance | Rearrangement is valid across different sorting permutations; the maximum sits at vertices by convexity |
| Vertex lists | The completeness test recomputes incidence from the half-spaces, so the clipper need not be trusted |
| Coverage | 330 closed cells: 91 by four anchors, 9 impossible, 230 inside table rows with a > 0 |

## Small radius: steps checked by hand

A random rotation of the five regular simplex cones puts some diameter pair inside one cone with probability below 1.

| Step | Check |
|---|---|
| Endpoint shape | Negative cosine ≥ M = 1/(2r) − 1 with M² > 3/8. One, three or four active generators are impossible; the identities were re-expanded. The two-generator formula for ν² and the range s ≤ 1/10 follow |
| Fifteen labels | Each endpoint is within arccos 0.92 of its pair's bisector. Overlapping pairs would give an angle ≤ 126.56°, but at least 126.86° is needed. So the two pairs are disjoint |
| Circle subgroup | Coordinates (C, Z, P₁, P₂), the exchange map and the angle formula re-derived. Distance increases with phase on [0, 0.175] |
| Clusters | Phases of one label cannot differ by 0.175 to 1.5. Within a cluster, a middle phase in [β, h − δ] contradicts the three-phase exclusion, so each cluster has measure ≤ h₀ = 0.13962 |
| Union bound | At most four clusters. Three give 45h₀ = 6.2829 < 2π; four give at most 2π − 6 < 2π/15. Haar averaging over fifteen labels leaves a good rotation |

The source of the self-contained C checker was read against these statements: root boxes, monotone enclosures, both exclusions, the 17 × 17 semidefinite test with its rotation error, and the quadratic bounds in the radial variable. Every split keeps both closed children.

## Replay and controls

- The large-radius checker passes: diameter ≤ 0.999983828 for r ≥ 0.36635 and ≤ 0.999912490 for four anchors.
- Two C checkers and the arbitrary-precision Python checker accept the small-radius tree (178,617 nodes, 29,925,981 leaves).
- [attack.py](attack.py) shares no code with the certificate. On 40 random five-contact systems with r ≤ 0.368 the largest same-label distance found was 0.976. Shifting the central threshold by −0.25 or +0.25 gives 1.078 and 1.007, so the attack detects broken rules. This is numerical evidence only.

## Consequence

On paper, [the open range in ℝ⁴](../../LEDGER.md) is now 0.30922 < r < 0.36635. Open3 starts at 0.30922 instead of 0.3042, Open4 ends at 0.3641 instead of 0.365, and Open5 ends at 0.36635 instead of 0.375. The Lean equivalence still carries the old ends. The large-radius rule cannot simply be continued: the source gives a contact lens at r = 0.3655 where it fails.
