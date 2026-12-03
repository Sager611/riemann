# crit8c notes — n = 8 graph-first nominee H3a (agent crit8c, 2026-12-03)

Labels: proved = proof; certified = exact computation with a reproducible script; numerical = solver output.

## 0. Summary
- Nominee H3a (out/H3a.jsonl): 28 vertices, 202 edges, alpha = 3, omega = 7, chi = 10, 10-critical, twin-free,
  |Aut| = 1 (no blow-up, no Cayley/circulant), degrees 13..17. Built as the far graph of an RV-extremal spherical
  configuration (section 2): passes Lemma RV_8 by construction.
- Exact screens (section 3): all pass (alpha/omega/criticality, RV_8, theta(H3a-bar) <= 15/2, Lambda, Lambda', iota = 8,
  KP vacuous, index <= 7 via RV). SW: w^4 != 0.
- Realisation in R^8 (section 4): best penalty 0.725681474733575 over 2,000 random + 200 homotopy starts; separation-
  constrained runs = the same configuration plus the repulsion cost. Stop trigger met (>= 0.3): parked.
- The value is a universal defect floor c3 = (1635 - 640 sqrt5)/281 (section 5): the same number for C7[K4]/R^8 (excluded by
  Theorem C), Gamma19/R^5, C22_2, C22_4/R^6 and for the class-wide search over ALL 28-point configurations in R^8 with
  alpha <= 3 (section 6). Realisation penalties of alpha = 3 counting candidates therefore carry no graph-specific
  information.

## 1. Nomination route and what failed first
Plan (STATUS 08:35): Cayley graphs on non-cyclic groups (no circulants; twin-free = no G[K_m]), counting chi = 10.
code/funnel.py (exact: alpha, omega <= 7, twins), code/screen1.py, screen2.py (spectral dedupe, RV_8 numerics, theta SDP).
| group | alpha | survivors (deg >= 9) | RV_8 (best penalty, 3-40 starts) |
|---|---|---|---|
| Dic7 (28) | 3 | 161 graphs | all fail (>= 0.027) |
| Z2 x Z2 x Z7 (28) | 3 | 495 | all fail (>= 0.010) |
| D14 (28), deg <= 16 | 3 | 110 spectral classes (of 44,555 graphs) | all fail (>= 1.5e-3; max edge cos -0.114) |
| F39 = Z13 x| Z3 (39), deg 16 | 4 | 1 class (156 graphs) | fails (0.178) |
| F55 = Z11 x| Z5, S invariant under conj. by b | 5, 6 | none with omega <= 7 | - |
So vertex-transitive non-blow-up counting graphs with omega <= 7 fail RV_8 here (numerical); together with C7[K4]
(fails RV_8, 0.0126) and G13[K3] (0.028) only non-transitive graphs pass (H of crit8b, H3a below).
Not chosen from the brief's examples: Hajos/Ore sums are compositions of equality gadgets G - e (D11; for K10-based sums
Theorem G and Theorem B apply); Erdos high-girth and shift graphs have no known 10-chromatic instance small enough for
realisation numerics (shift graph S_n needs n = 513, 131,328 vertices); Mycielskians M(G) of 9-chromatic G force, generically,
shadows onto their originals and the apex at distance 1 from all of G, i.e. a small-cap spherical Borsuk failure (node SB).

## 2. Construction (RV-extremal far graphs) — code/gk.py, code/mk_nominee.py
g-problem: n unit vectors in R^d such that every (k+1)-subset contains a pair with cosine <= -t (the near graph, cosine > -t,
is K_{k+1}-free). Penalty sum_Q max(min_pairs cos + t, 0)^2 (L-BFGS). The far graph F then has alpha(F) <= k and passes
RV_d at threshold t by construction; n = k(d+1) + 1 gives chi(F) >= d + 2.
Results (numerical), k = 3, n = 3(d+1)+1, t = 1/d:
| d | n | best penalty | |
|---|---|---|---|
| 2 | 10 | 0.365 | infeasible (three 120-degree arcs: n <= 3*3, proved) |
| 3 | 13 | 0.192 | 20 starts |
| 4 | 16 | 0.058 | 20 starts |
| 5 | 19 | 0.051 | 20 starts |
| 6 | 22 | 0.00398 | 40 starts |
| 7 | 25 | 0 at t = 1/7 exactly (boundary) | 16th start |
| 8 | 28 | 0 at t = 0.125, 0.1255, 0.126, 0.1265, 0.127; margin 0.003 not reached (best 8.5e-5) | 1-60 starts |
k = 2: n = 9 in R^3 and n = 19 in R^8 infeasible (0.317, 0.084); n = 8, 18 feasible (doubled simplex).
So "Lemma RV_d and alpha <= 3 imply n <= 3(d+1)" holds numerically for d <= 6 and fails for d = 8 (certified by H3a).
Strictness matters: a realisation with circumradius R satisfies RV with threshold (1 - 2R^2)/(2R^2), which exceeds 1/d unless R
is the Jung bound; Jung equality forces a unit regular d-simplex, and then Theorem B (d <= 8) gives d + 1 parts. So a
counterexample's diameter graph passes RV_d with a STRICT margin. d = 6, n = 22: infeasible even at margin 0 (100 starts,
0.0068); d = 7, n = 25: only boundary solutions (margin 0.001: 0.0024 over 60 starts); d = 8, n = 28: margin up to 0.002.
d = 8 at t = 1/8: n = 29 (0.076) and n = 30 (0.322) infeasible (60 starts each), so g_3(8) = 28 numerically: RV_8 admits
alpha = 3 graphs exactly at the minimal counting size 28 and no larger.
Nominee: configuration out/gk28_m0015.npy (t = 0.1265), F = far graph (254 edges, alpha 3, omega 7); greedy deletion of edges
with the least RV slack first, keeping alpha = 3 (an edge is deleted iff every 4-set through it keeps another edge)
gives H3a (202 edges). By construction every edge of H3a is the only edge of some 4-set.

## 3. Exact screens of H3a (all files in out/)
| screen | value | certificate / verifier |
|---|---|---|
| alpha, omega | alpha = 3 (no independent 4-set), omega = 7 | H3a_comb_cert.json: crit8b comb_cert.py (networkx) and independent comb_verify.py (own branch and bound): VERIFIED |
| chi >= 10 | 28 > 9 * 3 | counting |
| chi <= 10, 10-critical | explicit 10-colouring; 9-colourings of H3a - e for all 202 edges (vertex-criticality follows: no isolated vertices) | same certificate, re-checked edge by edge |
| symmetry | |Aut| = 1, no twins | comb_cert.py (VF2 on the twin quotient) |
| Lemma RV_8 | integer vectors in Z^8 (scale 1e5), every edge cosine <= -0.12649 < -1/8 | H3a_rv8_cert.json (code/rv_from_vecs.py), crit8b rv_verify.py: exact |
| Lemma V+ | theta(H3a-bar) <= 15/2 (numeric 7.1027) | H3a_theta_cert.json: crit8b theta_cert.py, exact LDL in Fractions |
| Lambda (A)-(E), Lambda' | no violation | crit8b link_screen.py, graph comatch_screen.py (H3a_link.jsonl, H3a_comatch.jsonl) |
| rank screen | iota = 8 <= 9, max co-matching set 8 | crit8b iota.py |
| Moric-Pach (KP) | no K8: vacuous | kp_screen.py |
| Theorem C / Lemma K | no K8, no C_{2k+1}[K4] | - |
| index (Lemma T) | ind Hom(K2, H3a) <= 7 by the RV certificate (Remark R below); SW: w^4 != 0 (w^5 not computed) | sw_index.py (K = 4, 823 s) |
Remark R (proved, elementary). If H has unit vectors a_u in R^d with <a_u, a_v> <= -1/d on every edge, then
ind Hom(K2, H) <= d - 1; so RV_d implies the conclusion of the index ceiling (Lemma T) for H.
Proof. b_u = (sqrt(d/(d+1)) a_u, 1/sqrt(d+1)) are unit vectors in R^{d+1} with <b_u, b_v> <= 0 on edges and <b_u, e> = h :=
1/sqrt(d+1) (e = last basis vector). On a cell (A, B) of Hom(K2, H) (A, B nonempty, A x B ⊆ E, so A ∩ B = ∅) put
F(lambda, mu) = sum_A lambda_a b_a - sum_B mu_b b_b (lambda, mu probability vectors): continuous, compatible with faces,
F(mu, lambda) = -F(lambda, mu), and <F, e> = h - h = 0, so F lies in e^perp = R^d. If F = 0 then x := sum lambda_a b_a =
sum mu_b b_b, so |x|^2 = sum lambda_a mu_b <b_a, b_b> <= 0, while |x| >= <x, e> = h > 0. Hence F/|F| is a Z2-map
Hom(K2, H) -> S^{d-1}. ∎

## 4. Realisation numerics of H3a in R^8 (penalty: edges (s-1)^2, other pairs max(s-1,0)^2; coincidences allowed)
| run | starts | best | note |
|---|---|---|---|
| random (crit8b num_screens.py) | 200 + 2,000 | 0.7256814747335749 | all top-5 identical |
| homotopy from R^9 (crit8b homotopy.py) | 200 | 0.7256814747335751 | 90.5 % below 0.8 |
| separation SEP = 0.1, 0.2, 0.3 (crit8 realize.py) | 100 each | 0.72748, 0.75448, 0.87148 | = c3 + 18 SEP^4: the collapsed optimum persists |
| SEP = 0.5 | 100 | 1.7519 | spread configurations are worse |
| structured: x_u = rho a_u from the RV vectors, rho^2 in [0.38, 0.445] (code/real_from.py) | 200 | 0.725681474733575 | median also c3 |
Optimum structure: 6 independent triples collapsed onto 6 vertices of a unit regular 5-simplex, joined (all distances 1) to
10 single vertices forming a regular decagon of squared diameter 1.17893 (edges at decagon steps 3, 4, 5).

## 5. The universal alpha = 3 floor c3 (proved formula; its optimality is numerical)
For the regular decagon with squared diameter x, the penalty of the defect is f(x) = 10(1 - c x)^2 + 10(c' x - 1)^2 +
5(x - 1)^2 with c = sin^2(3 pi/10) = (3 + sqrt5)/8 (step 3, the deficient unit pairs), c' = sin^2(2 pi/5) = (5 + sqrt5)/8
(step 4, too long), step 5 = x (too long). min f = 25 - B^2/A, A = 10(c^2 + c'^2) + 5 = (95 + 20 sqrt5)/8,
B = 10(c + c') + 5 = 15 + (5/2) sqrt5, at x* = (24 + 4 sqrt5)/(19 + 4 sqrt5) = 1.178927...:
   c3 = (1635 - 640 sqrt5)/281 = 0.725681474733575...
Joined to a (d - 3)-simplex with tripled vertices (d - 2 triples), it is a configuration of 3(d - 2) + 10 = 3d + 4 points
in R^d with every 4 points containing a unit pair up to these defects. Measured best penalties equal c3 (to 1e-15) for:
H3a/R^8, C7[K4]/R^8 (excluded by Theorem C), Gamma19/R^5, C22_2 and C22_4/R^6 (graph agent, 0.7257), and the class-wide
search of section 6 in d = 2, 3, 4, 5, 8. Counter-check: Paley(17)/R^4 (n = 3d + 5) gives 1.4276 (two defects).
Consequence (methodological): for alpha = 3 counting candidates with n = 3d + 4 the realisation penalty is c3 whatever the
graph; "penalty clearly positive" does not discriminate between candidates. alpha = 4 analogue: planar 13-point floor
0.83082 (k-diametral functional, d = 2); H of crit8b: 0.8199 (graph functional).

## 6. Class-wide search: 4-diametral 28-point configurations in R^8 (code/fk.py)
Same problem as the graph agent's kdiam_search (notes/C_counting_route.md, done there for d = 4..7), now d = 8: 28 points,
all squared distances <= 1, every 4 points with a unit pair (alpha <= 3, chi >= 10). Penalty sum_pairs max(s - 1, 0)^2 +
sum_Q max(min_pairs (1 - s), 0)^2. 60 random + 60 simplex starts: all best = c3 (0.725681474733575), structure as in
section 4. Controls: 27 points in R^8 and 28 points in R^9: 0 (tripled simplex); d = 2, 3, 4, 5 at n = 3d + 4: c3.
Evidence (numerical) for Yi's conjecture f4(E^8) = 27, i.e. no alpha = 3 counting counterexample in R^8.

### AWS class-wide runs (code/fk2.py, 2 h each, 12 processes; predictions P5, P6 written before launch: both CONFIRMED)
| run | starts | best | reading |
|---|---|---|---|
| 28 points, alpha <= 3, separation 0.15 (2 processes) | 41,143 | 0.7347939747 = c3 + 18 * 0.15^4 | the decagon collapse persists, repulsion paid |
| 37 points, alpha <= 4 (every 5 with a unit pair), random (5) / simplex (3) starts | 1,723 | 0.83238 | no start below 0.80; quadrupled-simplex collapses (42 coincident pairs) |
| 37 points, alpha <= 4, separation 0.15 (2) | 421 | 0.84923 | |
No counterexample; the alpha = 4 counting class in R^8 also ends in collapsed basins.

## 8. Realising H3a (orchestrator review 1113, START 3)
Request: certify alpha <= 3 exactly; anchor a K7 as a unit regular simplex; seek a rank <= 8 PSD Gram realisation with unit
edges and all distances <= 1 (no cosphericity), or an exact infeasible subsystem.
- alpha(H3a) = 3: certified twice (section 3); 28 > 9 * 3 excludes nine colours.
- K7-anchored search (code/anchored.py): K7 = {0,1,2,3,5,6,26} and K7 = {4,7,15,17,18,23,25} fixed at e_i/sqrt2 in R^8,
  500 starts each: best 0.725681474733575 (= c3) both; medians 0.785, 0.787.
- Rank-8 Gram search (code/ccp_rank.py): G >= 0 centred, D_uv = 1 on edges, <= 1 elsewhere, no sphere; convex-concave
  minimisation of the tail tau(G) = sum_{i > 8} lambda_i(G) (SDP per step, Clarabel). 3 random + 4 optimum-started runs:
  tau -> 1/2 every time; the limit is the R^9 collapse (nine triples and one singleton on a unit regular 9-simplex:
  eigenvalues 3/2 x 8, 1/2). No rank-8 point found.
- Edges only (no diameter bound, code/udg.py, udg_anal.py): H3a IS a unit-distance graph in R^8 (16 % of starts; none in
  R^7: 0.373), but every solution found has 11-18 coincident pairs, 293-336 unit pairs, edge-Jacobian rank 187-188 (isolated)
  and squared diameter 2.00-2.39: nowhere near diameter 1.
- Virtual edge (code/maxdist.py, forced.py): for e = 01, 47, 1011, every realisation of H3a - e found (100 cold starts
  each at target |x_u - x_w|^2 >= 0.01; continuation T = 0.05..1) has x_u = x_w exactly (best penalty = T^2, never below);
  rigid_probe.py: all 76 exact realisations of H3a - 01 (200 starts) are 9-point unit simplices with class sizes 3^8 4;
  with separation 0.1 none exists.
- Rigid core (code/core_rigid.py): for v = 27, 0, 13, 4, 20 every exact realisation of H3a - v (47, 91, 95, 87, 94 found)
  is a colouring collapse (tripled unit 8-simplex); deleting any second vertex (all 27 tried for v = 27) immediately admits
  non-collapse realisations. In R^9, H3a itself has many non-collapse realisations (11-13 distinct points; code/colrigid.py,
  img_r9.py); their images have alpha 2 or 3, and alpha <= 2 images are impossible in R^8 by Theorem A.
Exact statements (fresh reviewer: Q SOUND; P SOUND after restricting the parenthetical to cliques of F):
- Prop P. Every proper subgraph F of H3a is realisable in R^8 (map a 9-colouring onto a unit regular 8-simplex); if Q is a
  clique of F, Q can be put on any prescribed unit regular 6-simplex. So no infeasible subsystem exists among subgraphs:
  an exclusion of H3a must use all 202 edges (as Theorem C did for C7[K4]).
- Prop Q. If for some v every realisation of H3a - v in R^8 is a colouring collapse, H3a has no realisation in R^8
  (criticality puts all nine colours on N(v); the only point equidistant from the nine simplex vertices is the centre, at
  distance 2/3).
Open obligation (precise): rigidity R(v) "every diameter-1 realisation of H3a - v in R^8 is a colouring collapse" for one v.
It is the extremal-uniqueness case of Yi's conjecture f4(E^d) = 3d + 3 (27 = 3 * 9 points, alpha <= 3) for one graph;
numerically true for five v. Proving uniqueness of the tripled simplex for 4-diametral 3(d+1)-point configurations would
close the whole alpha = 3 counting route in R^4..R^8 (any 3d + 4 configuration restricts to it).

## 9. Compact bridge
Not applicable: all claims are non-existence or screen statements for finite configurations (no splitting claim).
