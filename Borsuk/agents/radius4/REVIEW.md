# Review: five parts in ℝ⁴ for squared circumradius r ≥ 0.36635

**Verdict: accepted, large-radius half only.** Source: [Xiang, version 1.0.0](https://zenodo.org/records/25246007), Theorem 1 (r ≥ \(\rho\) = 7327/20000) and Theorem 2 (four anchors with own squared circumradius S ≥ 0.3641). Diameter is normalized to 1. The small-radius half (r ≤ 0.30922) was replayed but its argument was not audited. Nothing here is Lean-checked.

## Steps checked by hand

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

## Replay and controls

- The large-radius checker passes: diameter ≤ 0.999983828 for r ≥ 0.36635 and ≤ 0.999912490 for four anchors.
- Two C checkers accept the small-radius tree (178,617 nodes, 29,925,981 leaves). The slower Python checker was not run.
- [attack.py](attack.py) shares no code with the certificate. On 40 random five-contact systems with r ≤ 0.368 the largest same-label distance found was 0.976. Shifting the central threshold by −0.25 or +0.25 gives 1.078 and 1.007, so the attack detects broken rules. This is numerical evidence only.

## Consequence

[Open4 and Open5](../../LEDGER.md) lose their upper ends on paper: four contacts from 0.365 to 0.3641, five contacts from 0.375 to 0.36635. The Lean equivalence still carries the old ends. The rule cannot simply be continued: the source gives a contact lens at r = 0.3655 where it fails.
