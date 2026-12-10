# Literature review: critical graphs and k-diametral numbers

## 1. K_{k-1}-free k-chromatic graphs

- Exact minima: NOT FOUND in the permitted arXiv search. The search for “smallest K4-free 5-chromatic graph / Jensen–Royle / minimum-order k-chromatic K_{k-1}-free” returned no relevant arXiv paper; results were unrelated unit-distance/tournament papers.
- K7-free, 8-chromatic: exact minimum NOT FOUND. Certified elementary upper bound: 27 vertices via twice-iterated Mycielski M^2(K6): orders 6 -> 13 -> 27, chromatic numbers 6 -> 7 -> 8, clique number remains 6, hence K7-free.
- K6-free, 8-chromatic: exact minimum NOT FOUND. Certified elementary upper bound: 47 vertices via M^3(K5): 5 -> 11 -> 23 -> 47, chromatic numbers 5 -> 6 -> 7 -> 8, clique number remains 5, hence K6-free.
- The suggested “Jensen–Royle 11-vertex 5-chromatic K4-free graph” was NOT VERIFIED from the permitted arXiv search. Do not treat it as sourced here. Hajos constructions likewise: NOT FOUND/verified here.
- Repository context records a lower-bound result for a different case (6-critical diameter graphs in R4), not unrestricted graph minima: Borsuk/rounds/R001.md, “Own lemmas” L4; and records M(K5) as an 11-vertex 6-critical Mycielski graph: Borsuk/rounds/R006.md, “Other nodes”.

## 2. Hyunjun Yi, k-diametral numbers

Sources: [Zenodo 23567485](https://zenodo.org/records/23567485) (published 2026-10-22); [Zenodo 23645265](https://zenodo.org/records/23645265) (published 2026-10-25). Supplied [arXiv 2610.40367](https://arxiv.org/abs/2610.40367) is NOT this paper: it is “Johnson optimality and uniqueness for distance ratio 1:sqrt(2)” (submitted 2026-10-29).

Verbatim Zenodo 23645265 abstract/description:
> “A configuration of n points in R^d, repetitions allowed, is k-diametral if any k of its points contain two at distance equal to the diameter of the configuration, and f_k(E^d) denotes the largest possible n.”
>
> “Bezdek and Langi proved (k-1)(d+1) <= f_k(E^d) <= (k-1) b(E^d), with equality on the left for d <= 3…”
>
> “We prove f_k(E^d) <= (d+1) f_{k-1}(E^d) for k >= 4, hence f_k(E^d) <= 2(d+1)^{k-2}, and the subquadratic bound f_4(E^d) <= 15 d^{3/2}…”
>
> “For k = 4 no counterexample is known, and we show that f_4(E^d) = 3d+3 would follow from the inequality sum_{i != j} (1 - |x_i - x_j|^2)^2 <= 2n for 4-diametral configurations of diameter 1, which we conjecture.”

Consequences:
- f_4(E2)=9 and f_4(E3)=12 follow from the quoted equality on the left for d <= 3.
- f_4(E4): lower bound 15; conjectured exact value 15; no counterexample known. General quoted upper bound gives f_4(E4) <= 120.
- d=5: 15 <= f_4(E5) <= 15*5^(3/2) (integer upper bound 167); exact value NOT FOUND.
- d=6: 21 <= f_4(E6) <= 15*6^(3/2) (integer upper bound 220); exact value NOT FOUND.
- No result specifically asserting exact f_4(E5) or f_4(E6) was found in fetched records: NOT FOUND.
- Same abstract states a separate k=6 failure: f_6(E64) >= 352 > 5*65 and f_6(E65) >= 416 > 5*66. This does not give an f_4 counterexample in dimensions 5 or 6.
- Zenodo 23567485 summary states verbatim: “The 3-diametral number of Euclidean d-space is 2d+2” and says this holds in every dimension, with doubled regular-simplex vertices as the only extremal configuration. This concerns f_3, not f_4.

