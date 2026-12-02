WORKING
UTC: 2026-12-02 21:58
Claim under test: C7[K4] = Cay(Z28, +-{1,6,7,8,13,14}) (28 vertices, alpha 3, omega 8, chi 10 by counting; Catlin-type blow-up) is the smallest natural 10-chromatic non-topological candidate. It is NOT a diameter subgraph of R^8 (numerical, three independent relaxations); exact proof in progress.

## Results so far
- P1 CONFIRMED (numerical): realisation penalty in R^8 = 0.7257 (20/20 starts, collapse basin), R^9 = 1e-16 (realisable; no strict margin even in R^9/R^10: some non-edges are forced to length 1). Controls: C7[K2] not in R^3 (1.51), in R^4; C7[K3] not in R^5 (2.21, also excluded by Theorem B), in R^6.
- P2 FALSIFIED: level-2 SOS (graph agent's Z_q pipeline, even q) is FEASIBLE for C7[K4] in R^8 (kappa = -0.0011, same as in R^9); the theta-law (theta-bar = 8.44 > 8) fails on this structured graph.
- Lorentzian relaxation (numerical): no 28 vectors in R^{9,1} (unit, orthogonal on edges, >= 0 on non-edges) = no M = J - D pattern with pos <= 9, neg <= 1 (penalty 0.63, 70 starts). Needs both distance-2 and distance-3 sign constraints (each alone: feasible). Equivalent to target K4 (chi <= pos(J - D)) on C7[K4]. Bare version (no signs) feasible at p = 9.
- NEW necessary condition (proved, elementary; file pending): radial projection from the circumcentre o turns ANY diameter subgraph in R^d into a rank-d vector colouring: unit a_u = (x_u - o)/|x_u - o| with <a_u, a_v> <= -(1 - 2R^2)/(2R^2) <= -1/d on edges (R = circumradius, Jung).
- Rank-8 vector colouring of C7[K4] with threshold -1/8: INFEASIBLE numerically (penalty 0.01261, 30/30 starts, best max edge inner product -0.105); feasible in R^9 at -1/9. Controls behave (C7[K2]/R^3, C7[K3]/R^5 infeasible; R^4, R^6 feasible).
- Exact proof routes: (a) Z_q level-2 SOS for the vector-colouring problem (code/vc_sos_sym.py; sanity: C7[K2]/R^3 kappa 0.298 > 0, C7[K2]/R^4 feasible, Cay(Z7,{1,2})/R^2 infeasible, C7/R^2 feasible); C7[K4]/R^8 running on AWS; (b) hand proof: spherical case and m = 2, 3 are proved by Kneser-type chains (notes pending).

## Predictions
- P3 (written 21:55 before the AWS result): level-2 SOS for the rank-8 vector colouring of C7[K4] at threshold 1/8 is INFEASIBLE (kappa > 0.01); at R^9, threshold 1/9 FEASIBLE. Decision: kappa > 0 => exact rounding + independent verifier (adapt circ_sos_cert/verify) => certified barrier "C7[K4] is not a diameter subgraph of R^8"; kappa <= 0 => add SA products; then hand proof.
Stop triggers: each SOS solve <= 2 h on AWS.

## Files
code/realize.py (penalty realisation), code/lorentz2.py, lorentz3.py (Lorentzian relaxation), code/veccol_rank.py (rank-d vector colouring), code/vc_sos_sym.py (SOS for vector colouring), code/c7k4_margin.py; out/, aws/.

## Next
SOS results; write notes/structure.md (join lemma, radial vector colouring, Kneser chain in the spherical case).
