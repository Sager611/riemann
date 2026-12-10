# Counting route for n = 4–7: k-diametral configurations (agent graph)

## Reduction (proved, elementary)
A configuration X = (x_1..x_N) in ℝ^d (repetitions allowed) of diameter 1 is *k-diametral* if among any k of its points two
are at distance 1, i.e. α(G) ≤ k − 1 for the diameter graph G (counted with multiplicity). Then χ(G) ≥ N/(k − 1).
Coincident copies of a point can share a colour, so χ(G) is also the chromatic number of the diameter graph of the
underlying set. Hence:

  f_k(E^d) > (k − 1)(d + 1)  ⟹  Borsuk fails in ℝ^d (finite counterexample).

(Bezdek–Lángi 2022 introduced f_k; Yi, Zenodo 23645265, Thm 1.4: f_k(E^d)/(k−1) → β_f(E^d), the fractional Borsuk number,
so every counting (fractional) counterexample shows up as some k-diametral configuration.)
Known: f_2 = d + 1, f_3 = 2d + 2 (Yi, arXiv:2610.40367); Theorem A (notes/A_alpha2.md) gives the colouring version for k = 3.
f_4(E^d) ≤ 15 d^{3/2} and ≤ (d+1)(9d+24)/8 (Yi); f_6(E^64) ≥ 352 > 5·65 (Bondarenko, Jenrich–Brouwer via Yi).
Open (Yi's conjecture): f_4(E^d) = 3d + 3. For d = 4..7 a 4-diametral configuration with 3d + 4 points, or a 5-diametral one
with 4d + 5 points, would be a counterexample for n = d (N = 16, 19, 22, 25 resp. 21, 25, 29, 33).

Any configuration with α ≤ k − 1 and more than (k−1)(d+1) points contains one with exactly (k−1)(d+1) + 1 points (a subset
keeps a unit pair, so its diameter graph is the induced subgraph), so it suffices to search N = (k − 1)(d + 1) + 1.

## Search (numerical)
code/kdiam_search2.py: minimise Σ_{k-subsets} softmin_{pairs}(1 − |x_i − x_j|²)² + 10 Σ max(0, |x_i − x_j|² − 1)² (+ optional
repulsion KD_SEP for distinct points) with an annealed softmin (β = 5 → 1200), L-BFGS, random or (k−1)-fold-simplex
starts; success = exact check after rescaling to diameter 1 (tolerance 1e-6) over all k-subsets.

Sanity (all as theory predicts): finds the (k−1)-fold simplex at N = (k−1)(d+1) for (d,k) = (2,3), (2,4), (3,3), (3,4),
(4,4) within seconds; fails at N = (k−1)(d+1)+1 for (2,3), (2,4), (3,3), (3,4) (Borsuk holds for d ≤ 3) and for k = 3 at
2d + 3 (Yi / Theorem A); distinct points (KD_SEP = 0.2): regular pentagon (g_3(E²) = 5), 8 points in ℝ⁴ (Yi: g_3(E⁴) ≥ 8),
fails for 6 points in ℝ² (g_3(E²) = 5).

## Results
| d | k | N = (k−1)(d+1)+1 | mode | starts | best penalty | found |
|---|---|---|---|---|---|---|
| 4 | 4 | 16 | mixed (multiset) | 5,905 (local, 1,470 s) | 0.99989 | no |
| 5 | 4 | 19 | mixed (multiset) | 2,938 (local, 1,470 s) | 1.0 | no |
| 4 | 4 | 16 | multiset (remote) | 405,771 | 0.99989 | no |
| 4 | 4 | 16 | distinct, sep 0.1 (remote) | 154,997 | 1.279 | no |
| 5 | 4 | 19 | multiset (remote) | 199,122 | 0.99994 | no |
| 5 | 4 | 19 | distinct (remote) | 98,436 | 1.466 | no |
| 6 | 4 | 22 | multiset (remote) | 61,689 | 0.99998 | no |
| 6 | 4 | 22 | distinct (remote) | 34,987 | 1.717 | no |
| 7 | 4 | 25 | multiset (remote) | 28,638 | 1.0 | no |
| 7 | 4 | 25 | distinct (remote) | 19,015 | 1.715 | no |
| 4 | 5 | 21 | multiset (remote) | 9,420 | 1.0 | no |
| 4 | 5 | 21 | distinct (remote) | 6,453 | 3.009 | no |
| 5 | 5 | 25 | multiset (remote) | 3,500 | 1.0 | no |
| 5 | 5 | 25 | distinct (remote) | 2,341 | 4.153 | no |

Prediction P2 (STATUS) confirmed: no counting configuration with α ≤ 3 (d = 4–7) or α ≤ 4 (d = 4, 5) within 3 h per case (numerical,
budget-limited; evidence for f₄(E^d) = 3d + 3 and f₅(E^d) = 4d + 4 in these dimensions). No further expansion.

Penalty ≈ 1 is the trivial basin: (k−1)-fold simplex plus one extra copy of a vertex (one k-subset of coincident points).
