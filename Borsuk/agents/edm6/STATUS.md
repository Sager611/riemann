WORKING
UTC: 2026-12-04 13:00 (date -u)
Agent edm6 (n = 6, disproof side): Euclidean realisation of an 8-critical graph in R^6, or exact exclusion of natural families (BRIEF.md).

## Results so far
1. Theorem U (PROVED; reviewer 1 fresh ~12:55 UTC: Theorem U no gaps, corollary scope fixed; novelty scout running):
   for 4 <= d <= 8 and finite X of diameter 1 in R^d, the union of all d-cliques of the diameter graph induces a
   (d+1)-colourable subgraph. Corollary U': no finite K_d-covered graph with chi >= d+2 is a diameter subgraph of R^d
   (coincidences allowed). d = 6: all K3-blow-ups G[K3], cycle powers C_n^r (r >= 5), every vertex-transitive graph with
   omega >= 6 are excluded; d = 8: all K4-blow-ups G[K4] (generalises Theorem C); d = 4: G[K2]. Inputs: Kupavskii–Polyanskii
   (two d-cliques share >= d-2), Kupavskii S^3 theorem (chi <= 4 on S^3_r, r > 1/sqrt2), Theorem B. File: theorem_U.md.
   Consequence for screens: vertex-transitive candidates in R^6 must have omega <= 5.
2. NUMERICAL (corrects crit8c notes s.2, "RV_d and alpha <= 3 imply n <= 3(d+1) for d <= 6"): RV_6 with alpha <= 3 IS
   feasible for n = 22 at margin 0: 22 distinct unit vectors in R^6 (no clusters), every 4 contain a pair with
   ip <= -1/6 (27 pairs exactly at -1/6, 147 far pairs), found at start 209 (aws/e1/gk22_s2.npy). Strict-margin runs
   (margin 0.002/0.005/0.01) running: they decide whether Lemma RV can ever exclude the alpha = 3 counting class in R^6.

## Plan (decision per experiment)
E1b (AWS, running): strict-margin RV_6 at n = 22. Decision: feasible with margin => RV-extremal far graphs are nominees
   (seeded realisation search E3); infeasible => record exact boundary phenomenon, alpha = 3 class RV-dead (park).
E1' (AWS, running): class-wide 5-diametral 29-point configurations in R^6 (alpha <= 4 counting route; kdiam_search2).
E3: realisation numerics (penalty, coincidences allowed) for RV-feasible far graphs, seeded from the RV vectors
   (x = rho a, rho^2 < 3/7) and from random starts. Decision: penalty -> 0 => exact coordinates + DRAT; else park.
E2: circulants alpha = 4 (now omega <= 5 by Theorem U), theta(Gbar) < 7, Lambda' -> RV_6 -> realisation.

## Predictions (written before the runs)
P1: U6 holds (CONFIRMED: Theorem U, all 4 <= d <= 8).
P2: RV_6 infeasible at k = 3 (FALSIFIED at margin 0: feasible boundary solution); feasible from some k in {5,6,7}
    (k = 4 pilot: 0.0032 after 2 starts).
P3: E2: <= 10 classes survive theta + Lambda'; all fail RV_6 numerically.
P4: E3: no nominee reaches penalty < 1e-6 (stop: best >= 0.05 after 500 starts per nominee => park).
P5 (new, before E1b results): RV_6 at n = 22 is infeasible for margin 0.01 and feasible for margin 0.002.

## Files
Borsuk/agents/edm6/: theorem_U.md, review_U_1.md, scout_KP.md, scout_sphere.md, scout_lit.md, code/gk.py (crit8c copy),
code/kdiam_search2.py (graph copy), code/aws_e1*.sh, aws/e1/ (results).
