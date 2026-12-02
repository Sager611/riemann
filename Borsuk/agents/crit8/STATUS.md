WORKING
UTC: 2026-12-02 22:16
Claim under test: C7[K4] = Cay(Z28, +-{1,6,7,8,13,14}) (28 vertices; Catlin-type blow-up) is the smallest natural 10-critical, non-topological, K9-free, alpha = 3 candidate for n = 8. It is NOT a diameter subgraph of R^8 (numerical, three independent relaxations); exact proof open. Notes: notes.md.

## Candidate C7[K4]: exact checks (all PASS, i.e. no known barrier excludes it)
- chi = 10 (alpha = 3 counting + explicit 10-colouring); 10-critical: G - v, G - e (both edge orbits) 9-colourable (code/c7k4_colour.py, SAT + edge-by-edge check).
- omega = 8 (K9-free: Theorem B silent), alpha = 3 (Theorem A silent), theta(G-bar) = 4(1 + sec(pi/7)) = 8.44 <= 9 (Lemma V+ passes; forces R^2 >= 0.4408).
- Lambda, Lambda' (n = 8): pass; rank screen iota = 8 <= 9: pass (graph agent's code; screens/).
- Topology: w^8 = 0 on Hom(K2, G) (Stiefel-Whitney height <= 7): Lemma T silent; chi = 10 is pure counting (chi_f = 28/3).

## Realisation in R^8
- P1 CONFIRMED (numerical): penalty 0.7257 in R^8 (collapse basin); R^9 realisable only with coincidences (injective, sep 0.1: 0.0018).
- Lorentzian relaxation (M = J - D, pos <= 9, neg <= 1, M >= 0 off edges): infeasible numerically (0.63); needs both distance-2 and distance-3 sign constraints; = target K4 on C7[K4].
- Lemma RV (PROVED, notes.md section 3): radial projection from the circumcentre gives unit vectors in R^d with <a_u,a_v> <= -1/d on edges. VC_8 for C7[K4]: infeasible numerically (0.01261, 30/30 starts).
- Exact partial results (PROVED, notes.md section 6): no spherical realisation; no realisation with an "equidistant centre"; no VC_8 solution with all edge inner products exactly -1/8 (Kneser chains in R^9).
- Certificates: level-2 SOS FEASIBLE in every formulation (geometric kappa -0.0011; VC kappa -0.0069; even the exact Kneser problem kappa -0.0061): P2, P3 FALSIFIED. Degree-4 certificates cannot prove C7[K4] not in R^8; a proof needs the rank (chain) argument.

## Side results (tool)
- VC_d (Lemma RV) excludes numerically: Paley(37), Paley(53), Paley(61) in R^8 (n = 8 counting candidates), and all open circulant targets of agents/graph (P29/R^6, P37/R^7, P41/R^7, C22_2, C22_4, C23b/R^6). VC level-2 SOS certifies P17/R^4 (kappa 0.060 vs geometric 0.0035) but not P29/R^6 or Gamma19/R^5.
- Running (AWS): geometric Gamma-reduced level-2 SOS for P37, P53, P61 in R^8 (graph agent's circ_sos_gamma.py).

## Predictions
- P4 (22:16, before the AWS result): geometric level 2 is FEASIBLE for P37/R^8, P53/R^8, P61/R^8 (theta-law: sqrt(q) < 8). Decision: infeasible => exact certificates (circ_sos_cert/verify) => n = 8 Paley mechanism closed with Theorem Q's P73.

## Files
notes.md; code/ (realize.py, lorentz*.py, veccol_*.py, vc_sos_{sym,cert,verify}.py, c7k4_colour.py, mk_c7k4.py, c7k4_margin.py; copies of the graph agent's circ_sos_*.py); screens/; out/; aws/.

## Next
Hand proof of the obtuse/non-spherical case (robust Kneser chain using the exact rank-2 defect structure Z = I - eps 1^T - 1 eps^T on cliques); Paley R^8 SOS results.
