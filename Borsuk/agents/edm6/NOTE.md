# a research track — n = 6 disproof side: 8-critical graphs as diameter graphs in ℝ⁶ (agent a research track, 2026-12-04)

Labels: proved = proof + fresh review; certified = exact computation, script; numerical = solver/optimiser output.

## 1. Decision (brief: realise an 8-critical graph in ℝ⁶ or exclude the natural families exactly)
No realisation. One new exact family barrier (Theorem U, all dimensions 4–8); every other natural family is excluded by
an earlier exact barrier or parked at a graph-blind numerical floor. The counting class (α ≤ 3, 4) cannot be closed by
Lemma RV (certified relaxation barrier) nor by level-2 SOS (feasible on all open circulant targets).

## 2. Necessary conditions for a finite counterexample's diameter graph G in ℝ⁶ (χ ≥ 8)
| condition | source | status |
|---|---|---|
| ω ≤ 6 | Theorem B (simplex8) | proved |
| α ≥ 3 | Theorem A_α (graph) | proved |
| ϑ(Ḡ) < 7, vector χ < 7, rank-6 vector colouring (RV) | Lemma V+, RV (graph, crit8) | proved |
| no index-type bound ≥ 8 | Lemma T (n8) | proved |
| **not K6-covered**; every two K6 share ≥ 4 vertices; the K6-union is 7-colourable with the structure of Theorem U | **Theorem U (this node)** + Kupavskii–Polyanskii | proved |
| vertex-transitive ⇒ ω ≤ 5 | Theorem U (also Schur via KP) | proved |
| Λ′ link conditions (injective realisations) | graph agent | proved |

## 3. Families (source → status)
| family (source) | status | evidence |
|---|---|---|
| K6-covered graphs: K3-blow-ups G[K3] (all G), cycle powers C_n^r (r ≥ 5), vertex-transitive with ω = 6 | **excluded (proved)** | theorem_U.md (two reviews COMPLETE) |
| Catlin blow-ups C_{2k+1}[K3]; C5[K3] | excluded (Theorem U; Theorem A/C) | — |
| α ≤ 2 (complements of triangle-free) | excluded (Theorem A) | graph |
| Kneser, Schrijver, Mycielski of complete graphs (topological) | excluded (Lemma T) | n8 |
| Paley(37), Paley(41); 6 of 9 α ≤ 3 circulants | excluded (level-2 SOS) | graph (Theorem Q) |
| SG(10,2), SG(12,3) | excluded (Lemma T) | R069 |
| Hajós sums / equality gadgets | dead or reduce to spherical problems (Theorem G) | gadget |
| Paley(29) (α = 4, χ = 8) | open: level-2 geometric and VC feasible; realisation 0.882 (unordered-sum penalty) | graph, crit8, E3 |
| α ≤ 3 circulants C22_2, C22_4, C23b | open: level-2 geometric feasible; **level-2 VC feasible (E4)**; realisation c3 = 0.7257 | graph, E4 |
| **circulants with α = 4** (ω ≤ 5): complete list | 4,005 multiplier classes, N = 29..56 (none for 54, 57..87; R(5,6) ≤ R(4,6) + R(5,5) ≤ 88); Lemma V keeps 3,228; Λ′ (injective) keeps 881 (N = 29..42); realisation ≥ 0.82 for all 881 (graph-blind α = 4 floor at N = 29, growing with N); RV_6 feasible for some | certified enumeration (E2) + numerical (E3) |
| α ≤ 3 counting class, all graphs (22 points) | numerical: class-wide 4-diametral search (graph, 96k starts) and every candidate end at c3; **RV cannot exclude it (certified: 22 vectors, margin 1/1000)** | E1, out/rv22_cert.json |
| α ≤ 4 counting class (29 points) | numerical: class-wide 5-diametral search 600+ starts at the trivial basin 1.0; RV_6 feasible with margin 0.01 | E1 |
| spherical subclass (radius ≤ 1/√2) of the α ≤ 3 class | numerical: nonnegative unit vectors in ℝ^r with K4-free non-orthogonality graph have n ≤ 3r for r = 2..7 (penalty 0.977 at 3r + 1); the row-wise frame bound Σ_j⟨z_0,z_j⟩² ≤ 2 is false (√5 at a pentagonal umbrella), so Yi's inequality needs a global argument | code/sph_yi.py, code/frame_test.py |

## 4. Experiments (prediction → outcome)
- E1 RV crossover: predicted RV_6 infeasible at α ≤ 3, n = 22 → FALSIFIED (feasible, margin 1/1000 certified; numerically up to
  0.002, not 0.005/0.01); α ≤ 4 (n = 29) and α ≤ 5 (n = 36) feasible at margin 0.01; α ≤ 4 at margin 0.04: 0.148 (300 starts).
- E1′ class-wide 5-diametral 29 points (kdiam_search2, 2 × 300+ starts): 1.0 (trivial basin).
- E2 circulant enumeration (code/circ_enum.c, validated on Paley(17) and Cay(ℤ13, ±{1,5})): as in the table.
- E3 numerics on 881 circulants: predicted all ≥ 0.05 → CONFIRMED (min 0.41 in the ½-normalised functional = 0.82).
- E4 level-2 SOS for RV on C22_2, C22_4, C23b: κ = −0.0061, −0.0064, −0.0101 (SA −0.0093): feasible, no degree-4 certificate.
- F22 nominee (far graph of the certified RV configuration; 22 v, α 3, ω 6, 2 K6): realisation c3 (random and RV-seeded).

## 5. Transfer to n = 4 (counting route), E5–E6
The graph agent's CEGAR (k4_sat3: 16 points in ℝ⁴, α ≤ 3, K5-free, a K4, Λ′ encoded) had been stopped with 465 Λ′-passing
models; 464 of them violate Kupavskii–Polyanskii (two K4 share ≥ 2 vertices). With KP clauses + Schur (#K4 ≤ 16) the CEGAR
ends UNSAT after exactly 283 models, all Λ′-passing: 7 isomorphism classes (out/kp16_classes.jsonl; 57–61 edges;
ϑ(Ḡ) = 4.13–4.28 > 4; realisation penalty c3 each). Level-2 SOS (graph agent's reviewed pipeline) running on the 7 classes:
if all are certified, every finite X ⊂ ℝ⁴ of diameter 1 with α(G(X)) ≤ 3 has ≤ 15 points or contains a unit regular 4-simplex
(then it splits): the counting route in ℝ⁴ is closed. Open obligations for that claim: soundness review of the SAT encoding
(Λ′ items, lex symmetry breaking, KP, Schur), a DRAT proof of the final UNSAT, and the 7 certificates.

## 6. Reopen triggers
- A graph with realisation penalty below the α = 3 / α = 4 floors (0.7257 / 0.82) in ℝ⁶.
- A non-counting (χ_f ≤ 7 < χ), non-topological, K6-uncovered 8-critical graph with ϑ(Ḡ) < 7 and RV_6-feasible.
- A degree-6 certificate method that scales to 22–29 vertices with symmetry (P29, C22_2, C22_4, C23b).
- Yi's inequality Σ_{i≠j}(1 − |x_i − x_j|²)² ≤ 2n for 4-diametral configurations (would close the α ≤ 3 class in every ℝ^d).
