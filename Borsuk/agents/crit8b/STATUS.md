WORKING
UTC: 2026-12-03 00:40
Agent crit8b (n = 8, graph-first conditional candidate). Brief: BRIEF.md.

## Plan (written before any computation)
Candidate class: K3-blow-ups G[K3] of triangle-free G with chi_f(G) > 3, and their 10-critical subgraphs.
Why this class: chi(G[K3]) = chi_3(G) >= ceil(3 N_G / alpha(G)) >= 10 (counting with rounding, not topological);
omega = 6 (no K7/K8: Moric-Pach/KP and Lambda(A)-(C) are vacuous); escapes Theorem C (Lemma K needs m > k(D - 2m),
false for m = 3, D = 9; crit8 noted G[K_m], m <= 3, is untouched). Smallest member: G13 = Cay(Z13, +-{1,5}) (unique
(3,5)-Ramsey graph, alpha 4): G13[K3] = Cay(Z39, S), 39 vertices, degree 14, alpha 4, chi >= 39/4 -> 10.
Nominee = a 10-critical subgraph H of G13[K3] (removing vertices breaks the Z39 symmetry: asymmetric).

Dimension budget: Gram rank <= 8. Rigidity count: |E(G13[K3])| = 273 < 8*39 - 36 = 276 (generically underbraced),
so unit edges alone do not over-determine; the 468 non-edge inequalities (<= 1) decide.

Predictions (00:40 UTC, before computing):
- P1 (exact): chi(G13[K3]) = 10; not vertex-critical; a 10-critical subgraph H on 37-39 vertices with small Aut. p = 0.8.
- P2 (exact): Stiefel-Whitney w^8 = 0 on Hom(K2, H) (non-topological, passes Lemma T). p = 0.85.
- P3 (numerical): rank-8 vector colouring RV_8 (Lemma RV) feasible for H. p = 0.5.
  Decision: infeasible (penalty > 1e-4, >= 50 starts) => H fails the RV screen: no realisation test; try an exact RV
  failure argument for the class, then the next member (Clebsch[K3] or unequal blow-ups).
- P4 (numerical): H not realisable in R^8 (penalty >= 1e-3 over >= 200 starts). p = 0.9. If realisable: exactify.
- P5 (level-2 SOS, Z39 pipeline of agents/graph): G13[K3] in R^8 relaxation feasible (theta-bar ~ 7 < 8). p = 0.7.
Stop triggers (measured): numerics <= 30 CPU-min per screen locally; SOS <= 1 CPU-h; structural barrier attempt <= 3 h;
then record candidate status (survivor of all exact screens / barrier) and finish.

## Results
(none yet)

## Files
BRIEF.md, STATUS.md; code/, out/, notes.md (to come).

## Next step
Build G13[K3], exact chi (kissat + drat-trim), criticality, SW index, Lambda/iota/KP screens; RV_8 and realisation numerics.
