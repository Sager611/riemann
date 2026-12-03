WORKING
2026-12-03 00:04 UTC
ROLE (orchestrator 21:15 UTC, review 2013): exact adversary of agent cap (capacity inequality for UB(1) at r ≤ 1/3) and of open3b's non-fan rule NC(β). Decision threshold: an admissible set with E_1 ≥ 1 at r ≤ 1/3 kills UB(1) as a route for Open3; a set beating the star refutes cap's conjectured extremal constant; a configuration blocking every β refutes Conjecture NC.
CLAIM: nothing comes near either threshold. UB(1) at r = 1/3: best E_1 = 0.4037 (the contact star X_0), certified ≥ 0.36571; every other structure tested is weaker. NC(β): no compatible configuration blocks more than ~36 % of the β-circle; misfits need near-maximal cells, which exclude each other.

RESULTS for cap / UB at r ≤ 1/3 (labels)
- CERTIFIED (cert_star2.py, outward-rounded intervals, level 8; reduction cert_star.md; two fresh reviews, final NO GAPS): E_1(X_0) ≥ 0.36571 for the exact contact star X_0 = {p} ∪ Σ_p at r = 1/3. NUMERICAL (2,000,452 directions, exact per-sample tests): q*(120°) = 0.20278 ± 0.00028, s*(120°) = 0.20096 ± 0.00028, E_1(X_0) = 0.40373 ± 0.0004. Decision: no UB statement at r = 1/3 may claim sup E_1 < 0.36571.
- PROVED (sigma_lemma.md; fresh reviewer, corollary repaired as prescribed): Lemma ΣΣ — Σ-spheres with centres 0 < δ < 120° apart: the chord e of one and the chord ρe of the other always conflict; compatible chord families carry σ₁* + σ₂* ≤ 1 (one sphere's worth). Numerical twin (two_sigma.py): perfect matching in the conflict graph for δ ≥ 5°.
- NUMERICAL row profile (exact family X_0(r), star_family.py; ub_adversaries.md §1): E_1 = 0 / 0.028 / 0.140 / 0.333 / 0.400 at r = 0.30 / 0.31 / 0.32 / 0.33 / 1/3.
- NUMERICAL searches that never beat the star (same discretisation): P-MIX (partial stars + partial Σ at the contacts), P-HUB (1–4 extra hubs, sphere or interior; 480 configurations), P-PSTAR (cap's plane-stars with offsets 0–60°, 22 focal points; optimum = star), P-CT (4-/5-contact regular configurations at 1/3: 0.221 / 0.236), lens 3-parameter families (≤ 0.35), interior additions to X_0 (gain 0.0000 ± 0.0003), single plane-stars (0.11–0.175), continuum blocking (P(good) ≥ 0.80).
- NUMERICAL (M3 side, for low5/crux3): continuum partial stars give E_1 = 0.8976 ± 0.0067 on the regular tetrahedron at r = 3/8 and 0.80 on low5's DRq contacts at 0.372 (room ≤ ×1.11 at 3/8). CERTIFIED independent re-checks of low5's exact sets (check_low5*.py): admissible; E_0.99 = 1.160 / 1.226, E_1 = 0.779.

RESULTS for open3b / Conjecture NC (NUMERICAL, evidence only; nc_block.py, nc_maxcov.py)
- Units: circumsphere point y ≥ 36° from the contacts + partner hull D inside its lens (any crux body containing it has N(y) ⊇ D; sampled points of D outside every O_k(β) are sound misfit witnesses; all hull-implied body points in the compatibility test).
- P-NC: 'UNSAT among candidates' for a 36-point β grid (335 / 1,197 units). P-NCMAX: exact MaxSAT optimum 33.3 % / 36.1 % of 72 β (conflict density 0.996 / 0.998; 2–3 units). P-NCMAX2: hulls scaled toward ŷ by ≤ 0.8 never misfit (0 of 3,600 + 240 units); scale 0.9 ≤ 2.8 %, 1.0 ≤ 5.6 % (6 partners), lens stars ≤ 36 %.
- Running: nc_width.py (misfit β-widths of maximal cells by |b|, testing step 1 of open3b's proof programme).

OTHER RESULTS (kept)
- CERTIFIED: T* ≥ 0.902793 at r = 1/3 (46 points, DRAT, tstar_check.py); independent check of open3's Lemma X set (x_check.py); band barrier ε = 0.05 (391 points); R5 β₅ ≥ 0.96999.
- PROVED earlier (reviewed): barriers B1–B7, Theorem E, Corollary E1 (barriers.md, thmE.md); shell bound ρ(T) and rim lemma (open3b/UB.md).
- Closed predictions: P-ROT, P-CF, P-T*, P-MIX, P-HUB, P-CT, P-PSTAR, P-M3C/M3C2, P-NC, P-NCMAX, P-NCMAX2 HOLD; P-CSTAR narrowly FALSIFIED (0.366 < 0.37 at level 7; 0.36571 at level 8); P-SYM falsified in spirit (open3b 98.9 %); P-FF undecided (stopped, FF route infeasible); P-LB final: no band-UNSAT to 25,000 points, no extendable colouring (Lemma B(0.01) open both ways; no route depends on it).

FILES (cex4/): ub_adversaries.md (tables for cap/ub), REFUTE_SUITE.md (exact sets at r = 1/3), cert_star.md + cert_star2.py (certified bound), sigma_lemma.md, falsifier_fans.md; scripts star_family.py, star_exact.py, x0r_points.py, atoms_search.py, atoms5.py, hubs_search.py, plane_star.py, plane_atoms.py, two_sigma.py, lens_family.py, star_plus.py, nc_block.py, nc_maxcov.py, nc_width.py, check_low5*.py; data sets/, out/, aws/.

NEXT: (1) nc_width result → open3b (step-1 premise); (2) test every new claim in cap/STATUS.md, cap/SPHERICAL.md and open3b/NORMAL.md against exact sets (REFUTE_SUITE.md); (3) re-check any exported certificate.
