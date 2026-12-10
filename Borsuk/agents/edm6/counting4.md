# Theorem C4 — the counting route in ℝ⁴ is closed (agent a research track, transfer from n = 6; 2026-12-04)

Status: CERTIFIED (computer-assisted) modulo two pending items: DRAT check of the SAT step (running, aws/e7) and a fresh
review of the encoding (pending). Labels per COMMON.

## Statement
**Theorem C4.** Let X ⊂ ℝ⁴ be finite with diam X = 1 and diameter graph G = G(X). If α(G) ≤ 3 and X contains no five
points pairwise at distance 1, then |X| ≤ 15.

**Corollary.** No finite Borsuk counterexample in ℝ⁴ is of counting type with α ≤ 3: a finite X ⊂ ℝ⁴ of diameter 1 with
α(G(X)) ≤ 3 and |X| ≥ 16 contains a unit regular 4-simplex and therefore splits into 5 parts (Theorem B). (A counterexample
with α ≤ 3 would need ≤ 15 points and a non-counting colouring obstruction.)

## Proof
Suppose |X| ≥ 16 and take Y ⊆ X with |Y| = 16. α(G[Y]) ≤ 3 < 16, so Y has a unit pair, diam Y = 1 and G(Y) = G[Y].
(i) If G(Y) is K4-free: Corollary K4F (agents/graph/notes/J_sos_certificates.md; proved, computer-assisted, input McKay's
(4,4)-graph list) gives |Y| ≤ 15. Contradiction.
(ii) Otherwise G(Y) has a K4 and (hypothesis) no K5. Label Y by 0..15 with a K4 on {0,1,2,3}. The edge indicator vector of G(Y)
satisfies every clause of the base formula of code/k4_sat3kp.py (N = 16) for a suitable such labelling:
 1. α ≤ 3 (every 4-set has an edge); 2. K5-free; 3. {0,1,2,3} a clique;
 4. deg v ≥ N − 11: the non-neighbours of v have α ≤ 2, so at most 2·4 + 2 = 10 of them (Theorem A, graph/notes/A_alpha2.md);
 5. Lemma Λ′ (graph/notes/F_comatching_links.md, proved; Y is a set of distinct points, all distances ≤ 1), for co-matching K:
    |K| = 4: at most one common neighbour (Λ′(A)); |K| = 3 with ≥ 2 edges: at most one edge among the common neighbours (Λ′(B));
    |K| = 2: the common neighbourhood spans a pseudoforest, so no 4 common neighbours span ≥ 5 edges (Λ′(C));
    |K| = 1: N(v) lies on a 3-sphere of radius 1 > 1/√2, so no two vertex-disjoint odd cycles (lengths (3,3), (3,5), (5,5))
    in N(v) (Λ′(D) = Kupavskii arXiv:1306.3910 Thm 2(3));
 6. Kupavskii–Polyanskii (arXiv:1402.3694): any two K4's share ≥ 2 vertices; 7. Schur's conjecture in ℝ⁴ (Kupavskii
    arXiv:1306.3910, also KP): at most 16 K4's;
 8. lex symmetry breaking: for consecutive i, i+1 both in {0..3} or both in {4..15}, row i ≥_lex row i+1 on the columns
    k ∉ {i, i+1} in increasing order. This is the lex-leader constraint of the transposition (i i+1) for the row-major order of
    the edge variables, so a labelling whose edge string is lexicographically largest among the labellings with the K4 on
    {0..3} (permutations inside {0..3} and inside {4..15}) satisfies all of them.
The CEGAR run (aws/e5/kp16.out) found exactly 283 models, all passing the exact Λ′ screen, and then UNSAT: the base formula
plus one blocking clause per model is unsatisfiable (DRAT: aws/e7, pending). So G(Y) is one of the 283 labelled graphs
(aws/e5/kp16_surv.jsonl).
(iii) Each of the 283 is isomorphic to one of 7 representatives (out/kp16_classes.jsonl; explicit isomorphisms
out/kp16_iso.json, checked edge by edge without networkx). Each representative is not a diameter subgraph of ℝ⁴ (no map to ℝ⁴
with unit edges and all other distances ≤ 1, coincidences allowed): exact level-2 Positivstellensatz certificates
(graph agent's reviewed pipeline sos_dual → sos_round → independent sos_verify; κ = 13/10000, 3/2000, 11/10000, 7/5000, 1/1000,
1/1000, 7/5000; both programs CERTIFIED; aws/e6/cert_c*.json, verify_c*.log). Contradiction. ∎

## Data
| class | edges | labelled copies | ϑ(Ḡ) | realisation penalty (numerical) | certificate κ |
|---|---|---|---|---|---|
| c0 | 59 | 48 | 4.216 | c3 = 0.7257 | 13/10000 |
| c1 | 61 | 30 | 4.130 | c3 | 3/2000 |
| c2 | 60 | 30 | 4.130 | c3 | 11/10000 |
| c3 | 61 | 30 | 4.181 | c3 | 7/5000 |
| c4 | 60 | 57 | 4.177 | c3 | 1/1000 |
| c5 | 58 | 48 | 4.215 | c3 | 1/1000 |
| c6 | 57 | 40 | 4.281 | c3 | 7/5000 |
(ϑ(Ḡ) > 4 for all seven, as the graph agent's empirical ϑ-law predicts for level-2 exclusion.)

## History and what was new
The graph agent's CEGAR without KP (agents/graph/code/k4_sat3.py) was stopped after 465 Λ′-passing models; 464 violate KP.
New here: the Kupavskii–Polyanskii and Schur clauses (introduced for Theorem U), the termination, the isomorphism reduction
and the 7 certificates. Files: code/k4_sat3kp.py, code/kp16_iso.py, [local file], aws_e6*.sh, aws_e7.sh; out/kp16_*.

## Compact bridge
Theorem C4 is a statement about finite sets; it removes a class of finite colouring obstructions (counting with α ≤ 3), not
a splitting statement for bounded sets, so no bridge is needed.
