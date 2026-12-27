# Three regular contacts · dimensions 6–8

Same [numerical pilot](MAP.md), n+1 parts; run `./map 678`. Entries are finite optimum estimate / best fixed-frame estimate. The finite sample is the farthest-first 62 binary endpoints, starting with the first bit. Rounded ranges replace unresolved finite bisections at the node cap (endpoints rounded out). They are not continuum certificates.

| r | n=6 | n=7 | n=8 |
|---|---|---|---|
| .28 | .808/.9899 | .748/.9969 | .710/1.0040 |
| .2933 | [.790,.830]/1.0132 | .766/1.0203 | .727/1.0276 |
| .31 | [.790,.867]/1.0416 | .787/1.0489 | .747/1.0564 |
| .32 | [.829,.867]/1.0583 | .800/1.0657 | .759/1.0733 |
| 1/3 | .882/1.0801 | .796/1.0877 | .775/1.0954 |

**Why the right-hand numbers saturate (paper argument).** Frame zero wins or ties in all rows. It puts the contact plane on the sum-zero space of the first three coordinates in ℝⁿ⁺¹. This works as an identification for *any* contact triangle. In the cone with coordinate n+1 maximal, split the other n indices into balanced blocks S,T with S containing all of 1,2,3. The rays −P1_S and −P1_T are orthogonal to the contact plane. At radius √r both survive all contact balls since 2r≤1. Their angle is the maximal cone angle, with cosine −cₙ, c₆=3/4, c₇=√(3/5), c₈=4/5 ([angle theorem](../rows58/LOW.md)). Thus the exact aligned diameter is √(2r(1+cₙ)). Ties do not help: shrink endpoints toward the origin for strict ball inequalities, then perturb into the open cone. The same argument applies in dimension five with a 3+2 split. This is a barrier only to **this alignment**, not to general contact-only rules or even all rotations.

**Priority (heuristic): dimension six.** It has the smallest aligned overshoot at 1/3 (+.0801), the largest low threshold 2/7 and the smallest transverse sphere S³. At the endpoint each finite-sample estimate is far below its frame estimate. None of the three gets a new covered interval here; a tilted or nonconical partition must be tested separately.
