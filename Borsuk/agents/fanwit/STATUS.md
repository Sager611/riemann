DONE
2026-12-03 04:35 UTC (date -u)
Agent fanwit (n = 4, P12: finite witnesses for fans whose rotation Q and apex are chosen per K). Write-up: NW.md.

## Answer (one decision)
Fully set-dependent fans have NO finite-witness theorem: item 1 of the brief is false for every N, even N = N(T); item 2 cannot be run
as posed. Fans themselves are NOT refuted (every example below is split by a fan with margin >= 8.7 %).

## Claims and status
1. Theorem NW (PROVED): the 3-sphere S_R blocks every fan (closed cells) at T_R = R sqrt(10/3) (KKM monotonicity: some cell contains a
   central cell holding two opposite-edge midpoints), but no finite subset of the ball B_R blocks at T_R (generic rotation, central apex).
   R = 1/2: T = sqrt(5/6) ~ 0.912871. Quantitative: every <= 30-point set in B_{1/2} has beta < sqrt(5/6 - 1e-3); <= 1264 points:
   beta < sqrt(5/6 - 1e-4); N >~ c g^{-3/2}.
2. Explicit family (PROVED): grid nets K_n (64n^3 + 16n points) block every fan, every tie-breaking, at R(sqrt(10/3) - 8.3/n); their
   blocking subsets grow without bound (>= c n^{3/2}, c ~ 7e-5).
3. Corollary NWC (PROVED; instances CERTIFIED): contacts U 3-sphere of radius ~ 1 - sqrt r is admissible (diam 1, same ball and contacts),
   fan threshold rho sqrt(10/3) in [0.68, 0.83], not attained by any finite subset. Covered: three contacts r = 1/3 and four regular
   contacts r = 1/3 (exact, sympy); regular five contacts, every r in [0.3, 3/8] (proved); 10 of open5's 13 exact five-contact
   configurations (interval arithmetic; incl. adv036 r = 0.36, drq_0.371 off-centre). Not found (inconclusive): drq03705, drq03705b, fr037.
4. Theorem RW (PROVED): blocking with gamma-enlarged cells is witnessed by <= 10|F_delta| points with cells enlarged by
   gamma + sqrt(5/2) R delta (F_delta a delta-net of O(4)); one may take N = 20(64n^3 + 16n)^2, n = ceil(sqrt3/delta)
   (~1.27e14 at delta' = 0.05). Lower bound c (R/delta')^{3/2} for such reductions (proof SKETCH).
5. Contact star X_0 (open3b's UB-extremal set, E_1 ~ 0.40): a fan splits it at sqrt((3+sqrt3)/6) ~ 0.888074 (PROVED, edge argument);
   beta(X_0) >= sqrt3/2 (literature input: spherical isodiametric inequality); if beta(X_0) is attained, no finite subset attains it (PROVED).
6. Scope (orchestrator 0413): NW bars the exact all-level witness implication (in general and inside Open3/Open4/Open5 at the NWC
   configurations) and item 2 as posed. It does NOT bar: the fan rule; witness theorems restricted to levels above 0.83 (contact star:
   its beta in [0.8660, 0.8881] if attained); direct finite-blocker searches; RW-type or other reductions; UB(1)/capacity routes.
7. Side: a scout's literature claim (tetrahedral partition of S^2 has diameter arccos(-1/3)) is FALSE (side midpoints at 125.26 deg).

## Review record
- 04:23 UTC fresh reviewer (gpt-6.2, statement + proofs + script outputs inline): counterexample and admissible construction OK; gaps in
  constants, an endpoint (eps > 0), covering radius, certification wording, contact-star label, scope overclaim -> all fixed.
- 04:32 UTC re-review: all FIXED except cutoff 0.417459, outward rounding 0.888074, net-size wording -> fixed.
- 04:34 UTC third pass: those FIXED; two rounding statements (T = sqrt(5/6) ~ 0.912871; arccos(1/4) = 75.52 < 76 deg) -> fixed 04:35,
  re-checked by own computation. No conclusion changed.

## Predictions
P-NW (03:40): HELD. P-X0 (03:40): HELD numerically; upper bound now proved.

## Suggested NOGO line
"Finite witnesses for fully set-dependent fans (rotation and apex per K; P12): no bound N, not even N(T): the 3-sphere of radius R blocks
every fan at R sqrt(10/3) and no finite subset does; the same inside Open3/Open4/Open5 (contacts U 3-sphere of radius ~ 1 - sqrt r:
three contacts and four regular contacts at r = 1/3, regular five contacts, 10 of 13 PowK configurations; levels 0.68-0.83) -
PROVED/CERTIFIED (fanwit NW.md). Robust version: <= 10 |delta-net of O(4)| points (proved). Level-restricted witness theorems above 0.83
not refuted."
## Suggested TREE line (P12)
"Finite-witness route closed for all-level witness theorems (NW, R0xx); P12 open: needs a uniform-margin argument (e.g. UB(1)) or a
level-restricted strictness lemma (reopen trigger)."

## Files (Borsuk/agents/fanwit/)
NW.md (statements, proofs, certified table, scope, review record); sph_check.py (numerical sanity checks of NW (a)-(d));
crux_check.py (exact sympy: 3-, 4-, regular 5-contact); fivec_check.py (9 PowK configurations, interval); fivec_check2.py (drq_0.371
off-centre, interval); fivec_check3.py (search only); tri_check.py (triangle diameter, numerical); xstar.py + xstar_2.log (contact-star
fan search, numerical). No AWS jobs, no running processes.
