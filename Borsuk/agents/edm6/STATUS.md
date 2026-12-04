WORKING
UTC: 2026-12-04 12:33 (date -u)
Agent edm6 (n = 6, disproof side): Euclidean realisation of an 8-critical graph in R^6, or exact exclusion of natural families (BRIEF.md).

## Plan (decision per experiment)
T1 (exact, main): Theorem U6 — in a diameter graph in R^6 the union of all K6's (unit 5-simplices) induces a 7-colourable graph
   (tools: Kupavskii–Polyanskii "two K_d share >= d-2", spherical colourings on S_C). Decision: if proved, every K6-covered
   graph (K3-blow-ups G[K3], cycle powers C_n^5, ...) is excluded from R^6 exactly (family barrier); if a counter-configuration
   appears, it is a structured injective configuration to feed the realisation search.
E1 (numerical): RV_6 relaxation with alpha <= k, n = 7k+1 (k = 3, 4, 5): smallest k with a feasible rank-6 vector colouring.
   Decision: infeasible for k = 3..5 => counting candidates with alpha <= 5 are dead already at the RV level (park, trigger);
   feasible => far graphs = nominees for E3.
E2 (screen): circulants with alpha = 4, 29 <= N <= 45, omega <= 6 (source: circulants alpha >= 4), exact theta(Gbar) < 7 (LP),
   Lambda', KP, U6; survivors -> RV_6 -> realisation. Decision: no survivor => alpha = 4 circulant class closed or parked.
E3 (numerical): EDM rank-6 realisation of every screened nominee (penalty, coincidences allowed); penalty -> 0 => exact coords + DRAT.

## Predictions (written before any run)
P1: U6 holds; proof = KP + case analysis (common 5-core: circle tails; common 4-core: S^2 tails; bounded union <= 8).
P2: E1: RV_6 infeasible at k = 3 (penalty >= 1e-3 over 2,000 starts); feasible from some k in {5, 6, 7}.
P3: E2: <= 10 isomorphism classes survive theta + Lambda'; all fail RV_6 numerically (penalty >= 1e-3).
P4: E3: no nominee reaches penalty < 1e-6 (stop trigger: best >= 0.05 after 500 starts per nominee => park).

## Results
(none yet)

## Files
Borsuk/agents/edm6/ (BRIEF.md, STATUS.md; notes and code to follow)

