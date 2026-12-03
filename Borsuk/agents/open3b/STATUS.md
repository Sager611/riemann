DONE
2026-12-03 21:37 UTC (date -u)
FINAL STATUS (DONE at the window end on the orchestrator's order; goal NOT achieved — RESULT.md, reviewer fixes applied).  One page: Borsuk/agents/open3b/PLE.md.  Details: PATCH.md §10–§11.
CF (review 2026-12-02_1218 action 1, re-delivered 21:37 UTC): already executed 2026-12-02 — CERT.md + ROW.md.  Lemmas FF/FF*
  (PROVED, reviewer 2026-12-02 15:14 UTC): certifying CF0 for every compact admissible crux set at r = 1/3 (rigid equilateral contacts, closed
  cells; limits handled by Blaschke compactness) is EXACTLY equivalent to a finite fan family with an infeasible blocking
  system — this is the "compactness + finite cover" route.  Row and contact degenerations: ROW.md (PROVED, reviewed) gives UB(1) on [0.3, 1/3] ⇒ one T_0;
  UB(1) itself is proved only near r = 0.3 (Theorem E; ub/M1.md r <= 0.302), open up to 1/3.  Outcome: every tested family (random M <= 20, designed M <= 19) was blocked; exact search no outcome at M = 6; box
  abstractions out of memory at m >= 16–24.  Bounded-witness certificates are impossible (fanwit/NW.md: a 3-sphere blocks every fan,
  no finite subset does).  Status: CF0 PARKED (unrefuted, uncertified), reopen triggers in CERT.md §3.  Not resumed: window ends 22:00.
SHORT ANSWER: PLE(1/4, 0.999) — the frozen-exterior patch list extension at the type-3 crux — is a CANDIDATE: not proved, not refuted;
no admissible counterexample found.  Open3 itself (gaps 1 and 2 of the goal) is open.
RADII (review 1913): PLE + C1 ⇒ a proper 5-colouring of G_0.999(X); C1 is CERTIFIED for every r ∈ [0.301, 1/3] and every admissible contact
  triangle, so PLE proved at every r ∈ [0.301, 1/3] would give compact Open3 on the whole row 0.3042 < r <= 1/3 with one T = 0.999.  But the
  patch-side tools (L3 = U2's 90° rule, Lemma BSEP, the residual-configuration search, the exact C15*/435 tests) exist only at r = 1/3; on the
  row U2 fails numerically (isosceles r = 0.32: U2(0.35) gives 1.00544 > T²).  A PLE lemma along this route covers r = 1/3 ONLY.
FROZEN EXTERIOR (review 1913): every PLE failure and every PLE-lemma failure FOUND keeps the exterior frozen — the exact failures (C15*,
  C15*(T), only for t* < β < R, t* ≈ 0.28694), rules G/G′, KS-any, R3/R4, and the outer-body relaxations (frozen-exterior model with
  worst-case lists).  Not frozen: V2 at T = 0.91 (every point may take vor, 3, 4), Rule U″ (repairs recolour exterior points); the quarter
  barrier X96′ holds for every colouring of the other points.  Table: PLE.md "Classification".
PROVED / CERTIFIED (review 1613):
- (1) EXACT lists: C15* at β = 1/4 — no forbidden colour, extends; 435 blocker — patch empty (max |b| 0.0627), frozen exterior proper.
- (2) Geometric reasons, r = 1/3: Lemma VC (PROVED: χ_v <= 3.0121 in B(0, 1/√3)) — 705 of the 888 edge-critical uncolourable residual
  configurations found are excluded by EXACT rational SDP certificates (+ Π7); Lemma BSEP (CERTIFIED: 0.999-far patch points have b-angle
  > 119.5° in one closed cell, > 91° across cells) — CP-SAT returned GRID INFEASIBLE for the circular embedding of 142 of the other 183;
  ZONE (CERTIFIED, reviewer SOUND: BSEP refined by three, then five radial bins) — GRID INFEASIBLE for 24 more.  871 of 888 excluded; 17 lack a
  proved exclusion (5 rejected only by NUMERICAL 4×4 zones; 12 — all G1-generated, 35–44 points — by nothing: solver time limits);
  all 183 SDP-feasible ones unrealised (no realisation found, best slack −0.0457).  No full lemma: the missing step is a rounding lemma using the 2 + 2 dimensions.
- (3) DONE: classification (admissible set / outer-body relaxation / solver limit) with a frozen-exterior column, PLE.md.
Prediction P-SDP (none of the SDP-feasible candidates realisable, slack <= −0.02): HELD.  Reviewer verdicts: Π7 / spectral SOUND; VC SOUND
after fixes; BSEP and circular-embedding reductions sound (fixes applied); final PLE.md fixes applied.
Running: nothing (all AWS jobs finished or killed).  Goal review (2026-12-03 20:29 UTC): INCOMPLETE — gap 1: PLE unproved (17 residual configurations
  without proved exclusion after ZONE); gap 2: no finite admissible set with best 5-colouring margin >= 1 (a frozen-exterior failure is not one).
Suggested NOGO line (new): "Frozen-exterior patch extension at the crux, residual model: dimension-free convex relaxations (metric SDP, also
  with U2, W-diameters, linearised G1, exterior witnesses) leave 183 of 888 uncolourable residual configurations feasible — a proof must use
  the 2 + 2 dimensions (circular embedding of b-angles) — open3b/PATCH.md §11".
Suggested LEDGER line (replaces the 1113 one): "open3b: PLE(1/4, 0.999) at the crux (frozen exterior) — CANDIDATE; reduction certified on
  [0.301, 1/3]; patch tools r = 1/3 only; 871 of 888 residual configurations excluded (705 exact SDP + 142 BSEP/circular + 24 certified zones, CP-SAT); 17 open,
  no realisation found; trust: interval certificates + rational duals + reviewer; reopening trigger: a 2 + 2 rounding lemma or a realised residual
  configuration".
NEXT (for the orchestrator): (a) park PLE with the lines above; (b) one agent on the 17 open residual configurations (finer certified zones
  — angular splits; the certified 5-bin radial table closed only 2 of the 7 numerically rejected ones; or true-geometry realisation with exterior witnesses — a success refutes PLE at r = 1/3); (c) a row version of the
  patch tools (U2 fails on the row: a different separation lemma is needed before any row claim).
OLDER STATE (review 1113):
TASK NOW (review 2026-12-03_1113 START 1): patch EXTENSION at T = 0.999 — freeze the exterior colouring, delete from each patch list
every colour of an exterior neighbour at distance > T, prove list-colourability or give an exact admissible obstruction; C15* and the
435 set first; directed-endpoint audit before row claims; label what fails.
STATE (2026-12-03 13:04 UTC):
- Statement PLE(β, 0.999): exterior = contacts + {|b| <= β}, frozen W-Voronoi colouring; patch {|b| > β}; lists {0..4} minus colours of
  exterior neighbours at distance >= T.  PLE(1/4) for all finite admissible X ⇒ Open3 on the row with uniform T = 0.999.
- DONE as asked: C15* and the 435 set first (EXACT, Q(√3)): both extend at β = 1/4.  Directed-endpoint audit: SOUND (twice: U1P(0.25)
  and its 1/20-thick-cell version), so the row claims below are certified.  Failures labelled (PLE.md "What fails").
- CERTIFIED on the whole row r ∈ [0.301, 1/3]: the frozen exterior colouring is proper; every patch list contains 3, 4 and the colour of
  every cell whose 1/20-thickening contains the point.  At r = 1/3 only: patch edges span > 90° of b-angle (neighbourhoods bipartite).
- EXACT obstruction FAMILY: PLE(β) fails for every β ∈ (t*, R), t* = (√3/2)(T² − 2/3) ≈ 0.28694 (C15*, C15*(T); PROVED + exact at
  β = 0.2875, 0.288).  So the patch cannot be thinner than |b| > t*; β = 1/4 is below that.
- PLE(1/4): CANDIDATE — no obstruction observed (≈ 50 float sets, 6 pool-CEGAR runs, all stall at SAT; 1,600 random saturated
  sets at 8 row configurations).  Constructive Kempe-greedy
  (decreasing |b|, own > 3 > 4, one Kempe swap when stuck) never failed (≈ 45 sets, 89 witness sets, 22 adversary runs up to n 1,098);
  every one-pass greedy tried has a realisable bounded failure witness (RULES G, G′ refuted, float); the static Kempe lemma (any
  proper partial colouring) is refuted too (float, 12 points) — a proof must use the greedy dynamics or a global argument.
- Not delivered: a proof (missing: a separating-Kempe-pair lemma KS, or a global covering/capacity inequality) or an exact obstruction
  to PLE(1/4).  Same frontier as t4dep's Lemma SEP for Open5 (S4 there: no finite-witness route).
Suggested NOGO lines: "Frozen W-Voronoi exterior + patch {|b| > β} at the crux: the list extension fails for every β > t* =
(√3/2)(T² − 2/3) (exact: C15*, C15*(T)) — open3b/PLE.md"; "One-pass greedy patch extensions (own > 3 > 4 or 3 > own > 4, by
decreasing |b|): realisable bounded failure witnesses (float) — open3b/PATCH.md §10b".
Suggested LEDGER line: "open3b: list extension PLE(1/4, 0.999) at the crux — lists ⊇ {thick-cell Voronoi colours, 3, 4} CERTIFIED on the
whole row (directed endpoints, reviewer SOUND); exact tests C15*/435; candidate, no obstruction observed; Kempe-greedy never failed;
trust: interval certificates + reviewer; reopening trigger: a separating-Kempe-pair lemma or a global capacity inequality".
Running: nothing.
NEXT (options for the orchestrator): (a) park the list extension with the lines above; (b) Kempe route: prove KS — blocking paths seen
so far are 5-cycles through the stuck point (BFS depth 3); try a lemma excluding simultaneous blocking of (own,3), (own,4), (3,4);
(c) hand the rotation-portfolio form (Rule U″/W with lists) to the capacity-inequality owner (cap2).

HISTORY (older tasks):
TASK (orchestrator, review 2013 START 1; review 0012 START 1): an X-dependent colouring that need not be a central fan, from the
singular-set reduction (SR/FS, normal4 NM/NFR, FPN*/FF*); decision of review 0012: can compatible normal cones forbid every β of NC(β)?
  ANSWER (one page: NC_BARRIER.md): YES (PROVED, CAP60; and CERTIFIED by a transversal forbidden-arc certificate covering every anchored frame, every cap
  radius and every β — c15_arcs.py, NORMAL.md N10).  Candidate rule NC(β) (normal4 Prop. NC, colour normal cones by contact-anchored simplex sets) is DEAD at
  r = 1/3: C15* blocks every β and every anchored frame.  My N2–N7 'fits every hard set' figures were sampling artefacts (withdrawn).
  Kept facts (NORMAL.md): F-shell, F-depth, F-full, F-inv, Lemma LI (to review).  SIDE THEOREM INV (INV.md, 2026-12-03 03:27 UTC): every Π-rotation-
  invariant crux body at r = 1/3 fits NC(β) for every β, hence splits — CERTIFIED (floating-point B&B, all γ, 0 failed boxes; reviewer:
  sound in exact arithmetic, floating-point caveats recorded).  Lemma CZ (ADAPT.md, reviewed): anchored fans never capture far pairs
  touching the 25° cones of the contacts.
  GOAL REVIEW (2026-12-03 02:06 UTC, reviewer): INCOMPLETE — gap 1 = a rule with one T* < 1 for all finite admissible X at r = 1/3 (proof);
  gap 2 = an exact admissible X at r = 1/3 with non-5-colourable diameter graph.  Gap 2: OBSTRUCTION.md (reviewer SOUND): ω(G(X)) <= 3,
  triangles are great triangles at 1/3, triangle-free below; the CAP60 pigeonhole does not transfer to position colourings; no new
  mechanism, so no sweep.  Gap 1: no proved step in reach with the known methods (central/normal frames = per-body existence problem;
  NC dead; FPN* fixed colouring undecided).  Both gaps are the open problem itself.
  NEXT (proposal for the orchestrator, 2026-12-03 07:20 UTC, after the review-0413 refocus): the integral patch lemma was tested as asked (C15*,
  the 435 set, certified T* sets: pass; dense stars: canonical patch colourings fail; generalisation: CERTIFIED barrier X48′ for the
  quarter / Theorem-R family, BARRIER block below).  Options: (a) record the NOGO/LEDGER lines and stop open3b's rule search;
  (b) a non-quarter canonical colouring of the far region {|b| >= β} with a provable margin (none known: 5 sectors leave no colour
  for the contacts; contact-dependent sectors need robust D3, which X48′ also refutes since every shadow meets every quarter);
  (c) FPN*/Lemma B* (normal4's fixed colouring) — untested by me;  (d) resume F23, the strongest surviving non-fan candidate: it
  fits X96′/X48′ (slack >= 14.9°) and dense contact stars (each star stresses only its own circle, never blocks it; F23.md) —
  falsify with an exact CEGAR adversary on witnessed cells, then try a forbidden-arc proof on the three circles.
OUTCOME P-ADAPT (2026-12-03 01:08 UTC): HOLDS — adversary re-optimised against contact-adapted frames: fresh E_0.999 <= 0.178 (6 runs: 0.090–0.178);
  contact star 0.377 → 0.091; room ×5.6 vs ×2.6 (NUMERICAL).  NOT a reopening trigger: under adaptation the remaining E is
  dominated by pairs with an INTERIOR point (0.14–0.17 of 0.17) — the off-sphere stratum where no capacity is known — so it supplies
  neither trigger clause (arc-family union bound, off-sphere capacity); ADAPT.md.  (For the LEDGER owner line: done, negative.)
PREDICTION P-ADAPT (written 2026-12-03 00:36 UTC, before the AWS runs; decision: is there a reopening trigger for the parked UB(1) route at r = 1/3?):
  restricting central fans to CONTACT-ADAPTED frames (the three contact directions in three distinct cells, each cell staying < 118° from
  its contact, 36.9 % of Haar) never captures a pair involving a contact (PROVED: such pairs make >= 120° at the centre) and cuts the
  known sets' E_0.999 from 0.31–0.39 to 0.06–0.18 (ub_adapt.py, 3,000 frames: star0 0.361 → 0.075, adv1281 0.334 → 0.182).  Prediction:
  the cell-targeting adversary RE-OPTIMISED against adapted frames (ubinc_ad.py, ADAPT=2, 60,000 steps, 4 seeds, 2 from scratch, from
  star0, from adv740) reaches fresh adapted E_0.999 <= 0.25.  Stop trigger: >= 0.35 on any seed (adaptation then gains < ×1.15 over
  Haar's 0.40: no trigger; report and stop).
Node: type-3 crux Open3 (m = 3 contacts), row 0.3 <= r <= 1/3, crux point r = 1/3 (equilateral).  Goal (BRIEF): X-dependent 5-colouring
rule with a uniform margin T* < 1 for all finite admissible sets, or an exact obstruction.

NEW CANDIDATE (2026-12-03 08:45 UTC; review 0813 'keep going'; PATCH.md §8): Rule U″ = W-Voronoi colouring (3 contact colours) off a forced pole
patch {|b| >= 0.4}, the patch coloured by b-quarters with two free and two borrowed contact colours plus deterministic repairs; T = 0.999.
It properly colours EVERY set we have (C15*, the 435 set, all certified T* sets, X96′ — the exact barrier for quarter rules —, dense
contact stars, adversarial sets, row sets r = 0.30–0.33), with 30–100 % of choices valid.  The Voronoi part has margin up to |b| = 0.4
(U1, NUMERICAL) and absorbs the whole Lemma X mechanism.  Next: adversary against U″ (falsify first), then proofs of U1/U2 and the
choice-existence step U3, row thresholds.
UPDATE (2026-12-03 09:45 UTC): U1 and U2 CERTIFIED at r = 1/3 (cert_u12.py: Voronoi classes with |b| <= 0.35 have diameter < 0.949; patch
quarters with |b| >= 0.35 < 0.995).  CEGAR adversaries (R1/R2 gadgets) stall at 47–77 % valid choices.  Row: margins hold with a
configuration-dependent β_P (windows ≈ 0.03 wide, NUMERICAL).  Open: U3 (a valid choice always exists) — evidence only.
BARRIER (2026-12-03 07:20 UTC; PATCH.md §6; CERTIFIED exact ℚ(√3); reviewer: lemma SOUND, certificate algorithm SOUND, scope wording fixed):
**Theorem R with a margin cannot give the integral patch lemma.**  The Lemma X mechanism survives among FAR points: open3's levels
construction with small θ-levels (levels.py), rescaled from ρ ≈ 10 to ρ ≈ 1.0 with re-optimised offsets (lv_opt.py), is admissible
and every non-contact has |b| >= 0.3005 (exact).  X96′ (1731 points, aws/lvfar_exact_n96_m300.txt): for every rotation, every
far-only Theorem-R choice is blocked by a unit edge.  PROVED (4 lines): hence for every T <= 1 and β <= 0.3005 no 5-colouring of
G_T(X96′) colours the points with |b| >= β by half-open b-quarters plus one extra colour, whatever the near-W patch does (G_T(X)
itself is 5-colourable).  Robust Lemma Q (NUMERICAL) needs β >= β_Q(T) ≈ (1 − T²)^{1/4}: the minimal patch is blocked for every
T >= 0.995; earlier certificates: X48′ (|b| >= 0.2635), X48 (|b| >= 0.176), X48/X96 at T = 0.999 for β <= 0.22.  Thicker patches (β > 0.3)
escape only by containing the near part of the Lemma X mechanism, the dense-star caps and the C15* crowns — no simplification.
X96′ is easy for central fans (E_0.999 <= 0.03) and F23 (all φ, slack >= 14.9°): the barrier hits quarter rules only (PATCH.md §7).
GOAL REVIEW (07:32 UTC): INCOMPLETE, same two gaps (a proved uniform-margin rule; a certified non-5-colourable exact set).
Suggested NOGO line: "Theorem R with a margin — half-open b-quarters for |b| >= β, any near-W patch, one extra colour — fails for
every T <= 1 when β <= 0.3005: the Lemma X levels construction rescaled to ρ ≈ 1 (open3b/PATCH.md §6, exact)".
Suggested LEDGER line: "open3b: integral patch lemma via Theorem R with margin — refuted for thin patches (certified X96′, |b| >= 0.3005); trust:
exact certificate + reviewer; reopening trigger: a non-quarter canonical colouring of {|b| >= β} with provable margin".
PATCH RESULT SO FAR (2026-12-03 06:18 UTC; PATCH.md §§3–5; T = 0.999 explicit): forced patch = near-W slab N_β = {|b| < β} ∪ contacts, β >= 0.212
(robust Lemma Q, NUMERICAL and tight: far points in one closed b-quarter are within √(1 − c0²), c0 = (1 − √(1 − 4β²))/2).  Extension
claim QR (far points keep their quarter colour or take colour 5, the patch is coloured freely) holds for EVERY rotation on C15*, the
435 set, all certified T* sets, dense contact stars (6061/8003 points) and adversarial sets.  Every canonical patch colouring fails
somewhere (Voronoi: dense stars; Z2-only: 435 set; contact balls: dense stars) — no proof route yet.  Far-only robust Lemma X: CEGAR
adversary stalls at 70–79 % blocked (P-LX holds); robust D3 is false for far points (21-point example).
TASK NOW (orchestrator, review 2026-12-03_0413 START 1 + STOP 2, received 2026-12-03 04:22 UTC): contact-adapted union-bound test DROPPED (it changes
no barrier hypothesis of R085–R089).  Refocus: an INTEGRAL colouring lemma at r = 1/3 — a geometrically forced patch whose deletion lets
a 5-colouring of the near-diameter graph G_T (pairs at distance >= T, T < 1 explicit) extend to the whole set; test the extension claim
on C15*, the 435-point Lemma X set, then cex4's certified T* sets, before generalising.  Work file: PATCH.md.
PARKED (pending cex4's attack, no further work): 2026-12-03 04:12 UTC; F23.md): the '2+3' normal cover F23(k0, φ) — NC with W and Π swapped: two simplex vertices in W next to two
contacts (caps 77.68°), three vertices (p̂_k0/√6, √(5/6) e(φ + 120°j)) tilted toward the free contact k0 (caps 41.81°); per body choose
k0 ∈ {1,2,3} and φ.  It survives every exact blocker of NC: C15* blocks 9.2 % of each circle (slack 22°), its dual 2.5 %, pole families
0 %, contact stars <= 1.7 %, single maximal lens units <= 37.5 % of one circle (12.5 % of all three); posted to cex4 for attack.  It is
a 1-parameter (× 3) rule, so a proof would be a forbidden-arc covering argument on three circles.
HEADLINE (2026-12-03 00:25 UTC): no proof, no counterexample of Open3.  DECISION (review 0012): compatible normal cones forbid EVERY β of
normal4's contact-anchored cover NC(β) at the crux — PROVED exactly (Lemma CAP60 on C15*, NORMAL.md N9; reviewer: sound after wording
fixes); NC is closed as a route to Open3 (the crux point belongs to the row).  Row: no triangle-pigeonhole below 1/3 (PROVED); pole
blockers cover 83–93 % of β at r = 0.32–0.33 (NUMERICAL).  My earlier 'NC fits every hard set' was a sampling artefact (withdrawn).
The union bound below is agent ub's.  Earlier headline:  Open3 is reduced (PROVED) to ONE statement UB(1) — for every compact admissible X at every
(r, triangle) of the row, a Haar-random central simplex fan has on average < 1 closed cell containing a diametral pair of X — and UB(1)
is PROVED at r = 0.3 (Theorem E, giving the uniform split on 0.3 <= r <= 0.3 + δ, δ not explicit).  NUMERICALLY UB(1) holds with
room ×2.5: the strongest set is the continuum contact star (E_1 ≈ 0.40, E_0.999 ≈ 0.46); E rises monotonically with r and peaks at the
equilateral point.
Answer to review 1617 (b) 'can compatible far pairs block every rotation?': NUMERICALLY NO (blocked measure <= E <= 0.46 of O(4) at
T 0.999 and ≈ 0.40 at T = 1, attained by the continuum contact star; 6 adversary families never exceed it); RIGOROUSLY OPEN — the
rigorous general UB lemma is now agent ub's (orchestrator 18:4x); open3b supplies crux adversaries (exact/, HANDOVER_UB.md).  Finite-family certificates (Lemma FF) are infeasible at the needed resolution,
and low-dimensional fan families are cheap to block.

PROVED (reviewed unless marked):
- ROW.md: F1 same-cell angle <= arccos(−2/3); F2 same-cell |x−y|^2 <= (10/3)r; F3 B_T(X) closed, decreasing, E_T upper semicontinuous;
  F4 diametral pairs = 1-Lipschitz image of a subset of S^3.  Theorem E (r = 0.3: E_1(X) = 0 for every compact X; uniform split on
  [0.3, 0.3 + δ]).  Row reduction: UB(1) on the whole compact parameter space (r, triangle, X) => one uniform margin T_0 < 1 for Open3.
- CERT.md Lemma FF (finite family without blocking configuration => split with margin T) and FF* (for central fans this is exact).
- UB.md: UB(T) => compact crux; E = 5·P(one cone bad); UB(1) => UB(T_0) (Dini); contact star X_0 admissible; cell angle bound;
  shell bound rho(T) (cex4).  Symmetric fans (alpha = 0) never capture contact pairs (one line, UB.md; unreviewed, elementary).
- BARRIERS.md (exact, Q(sqrt3)): beta5(C15*) = sqrt(2/3); fat contact cells fail; quarter rules on crowns force >= 0.9774.
NUMERICAL (outcomes of tested runs; estimates, not bounds):
- CONTINUUM contact star (exact antipodes, star_E1.py / starET.py): E_1(X_0) ≈ 0.40 (0.2025 + ≈ 0.20), E_0.9999 ≈ 0.38, E_0.999 ≈ 0.46,
  E_0.995 ≈ 0.60 — the largest values known at r = 1/3; two partial stars do worse (twostar.py).
- E[#bad cells] (fresh Haar samples) at T 0.999: contact star 0.378 (0.2025 = q*(120°) from (p_0, ·) pairs + Σ_0 antipodal pairs);
  cell-targeting adversary 0.28-0.33 from scratch, 0.384 when started from the star (1,912 points), 0.281 after 120,000 steps at
  T 0.99999.  Row (T 0.999): r 0.30: 0.000; 0.31: 0.006; 0.32: 0.07/0.08 (eq/iso); 0.325: 0.14 eq, 0.15/0.11 iso; 0.33: 0.25 eq,
  0.17/0.19 iso; 1/3: 0.31.  Adversarial captures are spread (Σ p(angle) over far pairs = 3-8 vs E 0.3; <= 1 % of bad cells per hub).
- Best central fan = t(X) on every certified T* set (max 0.9036, cex4 cb_r333_f; >= 0.902793 DRAT on tstar_r333); fans beat the exact
  optimum beta5 by 0.007-0.046 on large adversarial sets (fan_vs_beta.py).
- Blockable families (blocking configurations float-verified): random families of 3-20 (mine) / 8-16 (cex4) fans at T 0.999; Π-rotation
  families of the symmetric fan, 3-48 equally spaced members (T 0.999, first starts); 60/72 members: not blocked after 1-2 starts
  (best 0.966-0.997); continuum Π-rotation family: adversary sets cover 75-78 % of the circle.
- Box-CEGAR certificates: spherical m = 20 obstruction after 36 fans (v1), v2 still escaping after 100 fans; m = 24 out of memory;
  full crux m = 12 obstruction.  Box size needed for T = 0.999 is far below reach (CERT.md §3).
OUTCOMES 2026-12-02 18:57 UTC: P-FREE HOLDS (contact-free adversary: r 1/3: 0.21/0.28, r 0.32: 0.07, r 0.31: 0.003 — no stronger than with
  contacts); P-PIROT: continuum Π-rotation family covered 98.9 % by a gap-filling adversary — effectively blockable, Lemma SYM dropped;
  P-CAPSYM: 36, 48 members blocked, 60/72 undecided (stopped).  All AWS runs stopped (spherical box-CEGAR v2: 108 fans, no UNSAT, stopped).
PREDICTIONS (written before runs): P-M half-wrong; P-CAP void; P-UB holds; P-SYM holds except alpha = 0 at T 0.99999 (E 1.09);
  P-SYMBLK failed (stop trigger fired); P-STAR holds; P-SAT holds; P-ROWISO: iso values lower than equilateral (0.07-0.085 at
  r = 0.33, outside the predicted ±0.05, trigger not fired); P-CAPSYM: M = 36, 48 blocked as predicted, M = 60, 72 pending.
OPEN (2026-12-03 01:19 UTC; what would finish Open3): an X-dependent rule with a PROOF of a uniform margin at r = 1/3 — none known.  Status of the
  candidates: central fans with a body-dependent frame (UB(1)): numerically room ×2.6 (×5.6 on contact-adapted frames, ADAPT.md),
  rigorous route parked (method losses ×10–25); normal-space contact-anchored covers NC: dead (CAP60 + N10); normal-space general frames
  (normal4's U-rule): parked, numerically no better than fans on the contact star (P_good 0.60 vs 0.62–0.80); fixed contact-dependent
  fans: fail just above r = 0.3 (ADAPT.md side check).  Any successful rule must, on C15*-bodies, give some pole a contact's colour and
  separate that contact from the pole's crown (BARRIERS (B), CAP60).
Suggested NOGO lines: (1) 'Contact-anchored normal covers (normal4 Prop. NC with a body-dependent rotation; every anchored frame
  frame(α, β), every cap radius, every ε <= ε*) fail at r = 1/3: C15* — PROVED (CAP60, caps > 60°) and CERTIFIED (c15_arcs.py, all
  caps) — open3b NORMAL.md N9/N10'; (2) 'Finite central-fan families: blockable up to 48 members (Π-rotations) / 20 (random) at
  T 0.999; FF certificates need box sizes ~1e-3 (CERT.md)'; (3) 'Rows of Open3 are not related by monotone transport (ROW.md §3)'.
  Suggested LEDGER/TREE line for P6/Open3: 'non-fan normal-space rule NC refuted at the crux (C15*, proof + certificate); Open3 still
  needs a set-dependent rule with a proved uniform margin at r = 1/3'.
Files: HANDOVER_UB.md (one-page summary for agent ub), exact/README.md (exact adversaries), ROW.md, UB.md, CERT.md, BARRIERS.md, NOTES.md; code: c3b.py, crown_exact.py, eval_central.py, rot_measure.py, ubinc.py,
  ubinc_r.py, ubinc_sym.py, sym_fan.py, sym_diam.py, orbit_block.py, beta_cover.py, blockopt(_fam).py, ub_split.py, hub_struct.py,
  fan_vs_beta.py, cegar_sph(2,3,_final).py, cegar4d(2).py, star*.py, qstar.py (+ older); data in out/, aws/.
ORCHESTRATOR (2026-12-02 18:42 UTC): agent ub owns the general, contact-free, rigorous UB machinery (explicit δ, r0 = 1/3, 3/8); open3b keeps the
  crux-row work and posts its large-E sets for ub: exact/README.md (11 exact rational sets, integer-verified diameter <= 1 in the ball;
  max E_est(0.999) 0.397, E_est(0.99999) 0.344 — contact star + adversary); no duplication of the general measure lemma —
  my contact-free FF test (blockopt_ball.py) is handed over, not continued: random 5/10-fan families are blocked at once in the
  contact-free ball r1 = 0.31 (T 0.999), while WITH the equilateral contacts at r = 0.31 10/20-fan families were not blocked in 5 starts
  (best 0.993/0.988) — the contacts matter for finite-family certificates near 0.3 (not for E: P-FREE).
  exact/ now 17 sets (23 by 2026-12-03; 3 contact-free; 3 EXACT rational contact stars with exact diametral pairs: E_1 ≈ 0.378 on the 8,003-point grid star).
PREDICTION P-FREE (2026-12-02 18:42 UTC, before runs): the CONTACT-FREE cell-targeting adversary (ubinc_free.py, 40,000 steps, from one point) at
  r = 1/3 reaches fresh E(0.999) <= 0.5; at r = 0.31 <= 0.1, at r = 0.32 <= 0.25.  STOP TRIGGER: E >= 0.8 at r = 1/3 => tell ub at once
  (threat to its contact-free M2), and isolate the structure.
PREDICTION P-DSTAR (2026-12-02 19:12 UTC, before runs): the cell-targeting adversary started from a DENSE antipode-closed contact star (6,003
  points, E_0.999 ≈ 0.45) ends at fresh E_0.999 <= 0.55 (contacts kept; T 0.999; 20,000 steps).  STOP TRIGGER: >= 0.75 => tell ub at once.
PREDICTION P-FREE38 (2026-12-02 19:32 UTC, before runs; support for ub's contact-free M3): the contact-free cell-targeting adversary reaches fresh
  E_0.999 ≈ 0.6 / 0.8 / 1.1 at r = 0.35 / 0.36 / 0.375 and E_0.99999 crosses 1 near r ≈ 0.37.  STOP TRIGGER: E_0.99999 >= 1 at some
  r <= 3/8 => exact set + note for ub at once (contact-free UB(1) would fail below 3/8; M3 would need the contacts).
OUTCOME P-FREE38 (2026-12-02 19:56 UTC): FAILED as stated (no crossing): contact-free E_0.999 = 0.53 / 0.62 / 0.79 and E_0.99999 <= 0.76 at
  r = 0.35 / 0.36 / 0.375 (exact files posted); truncated stars lower (0.32-0.50).  Support data for ub's M3: room ×1.3 at r = 3/8.
PREDICTION P-FREE38L (2026-12-02 19:56 UTC, before runs): 120,000-step contact-free adversary runs at r = 3/8, T 0.99999 (one from the 684-point
  set, two from scratch) end at fresh E_0.99999 <= 0.9.  STOP TRIGGER: >= 1 => exact set + note for ub at once.
OUTCOME P-DSTAR (2026-12-02 20:12 UTC): HOLDS — from the dense antipode-closed star the adversary adds ~60 points and ends at fresh E_0.999 0.43
  (both seeds); exact file open3_densestar_r0333.json: E_est 0.729 / 0.436 / 0.380 at T 0.99 / 0.999 / 0.99999 (largest finite values).
Running: AWS cu2a (U2(0.25) cert) (2026-12-03 10:36 UTC)
