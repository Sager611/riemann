WORKING
2026-12-03 12:44 UTC (date -u)
ONE-PAGE SUMMARY: Borsuk/agents/open3b/PLE.md.
TASK NOW (review 2026-12-03_1113 START 1): patch EXTENSION at T = 0.999 — freeze the exterior colouring, delete from each patch list
every colour of an exterior neighbour at distance > T, prove list-colourability or give an exact admissible obstruction; C15* and the
435 set first; directed-endpoint audit before row claims; label what fails.  State (2026-12-03 11:33 UTC; PATCH.md §10):
- PLE(β, 0.999): exterior = contacts + {|b| <= β} frozen with the W-Voronoi colouring; patch {|b| > β}; lists = {0..4} minus colours
  of exterior neighbours at distance >= T (covers "> T").
- Exact (ple_exact.py, Q(√3)): C15* at β = 1/4 extends (lists all {0..4}); **C15* at β >= 1/√12 does NOT extend** (three poles, lists
  {3, 4}, triangle) and C15*(T) extends this to β > t* = 0.28694 — FAMILY members PLE(β > t*) fail (exact obstruction).  435 set: max
  |b| 0.0627, patch empty for β >= 0.0628, exterior Voronoi colouring proper (exact); with patch = all non-contacts also list-colourable.
- Certified list facts at β = 1/4: (L1) {3, 4} ⊆ L(x); (L2) own Voronoi colour ∈ L(x) — U1P(0.25) for EVERY r in [0.301, 1/3] and every
  admissible contact triangle (cert_u1p_row.py; **directed-endpoint audit: reviewer SOUND**); (L3) at r = 1/3 patch edges have
  b-angle > 90° (U2(0.25)), so every patch neighbourhood is bipartite.  Not certified on the row: (L3).
- PLE(1/4, 0.999): CANDIDATE, unproved.  List-colourable on all 49 float sets + pe_adv; pool CEGAR (cex4 dcegar adapted) stalls
  (C15*: 20 pts, blk48: 102, peadv_s6: 228; one run hit its 400-point cap still SAT — continued as pd6).  Margins on hard sets ≈ 0.90.
  Proof gap: (L1)–(L3) alone do not imply PLE (dense b-circles with all three parts are not colourable from {vor, 3, 4});
  admissibility must enter through a covering/capacity lemma — same type as the parked UB route.
- Labels: Rule W, Rule S3, Rule U″ = RULES (not refuted; W pushed to 9 % valid rotations); V2 = CANDIDATE (sub-lists of PLE);
  PLE(β > t*) = FAMILY members, exactly refuted; quarter/Theorem-R with margin = FAMILY, refuted (X96′); NC(β) = FAMILY, refuted.
- Adversaries (PATCH §10): candidate V2 is refuted at T = 0.91 (float sets pv5–pv7: points 1e-6 inside the wrong Voronoi cell;
  free margins unchanged 0.9028/0.9036 — no record); V2 survives at 0.95/0.97/0.999.  (L2′) CERTIFIED at 1/3: lists also keep the colour
  of a 1/20-thickened neighbouring cell, so that boundary mechanism cannot act on PLE.  PLE(1/4, 0.999) pool CEGAR: stalls (20–228
  pts) or keeps finding kill points with PLE still SAT (pd6 n 1180, pd8 n 1130, cap 1500).
- PLE pool CEGAR (dedup-fixed, pe1–pe6, row and 1/3 starts): all STALL with PLE SAT (P-PLE holds; no obstruction observed).
- Goal review 12:07: INCOMPLETE (gap 1: proof of the extension; gap 2: exact obstruction).  Candidate admissibility lemmas R3, R4 for
  a proof: both REFUTED (float configurations).  Abstract angle-only obstructions exist (15 points) but are unrealisable by a wide
  margin (best slack −0.072): the angle facts are far too weak; real geometry has large room.
- Constructive extension (PATCH §10b): plain greedy by decreasing |b| (RULE G) succeeds on all 17 test sets with no repair, but its
  10-point failure witness is realisable and RULE G fails on 48 of 80 witness sets (refuted, float); Kempe-greedy (one Kempe swap
  per stuck point) succeeds on all 80 and on 8 adversary runs (P-KG predicted a failure — it did not happen).
- (L2′) thick-cell lists CERTIFIED on the whole row (U1P(0.25) with δ = 1/20 for the patch point; reviewer SOUND).
- Kempe-greedy also succeeds on all big sets (densestar 5 swaps, stars3 up to 6, others 0–2): constructive CANDIDATE, never failed.
- One-pass greedy variants all have realisable bounded failure witnesses (G, G′ refuted, float) — no local-witness proof along this
  line.  Candidate KS (a stuck point always has a working swap among (own,3), (own,4), (3,4)): adversary reached ONE working swap
  ((own,3), chain 8) and could not block it; targeted linking moves infeasible on that set.  No failure observed.
Suggested NOGO lines (2026-12-03 12:31 UTC): "Frozen W-Voronoi exterior + patch {|b| > β} at r = 1/3: the list extension fails for every β > t* =
(√3/2)(T² − 2/3) (exact: C15*, C15*(T)) — open3b/PATCH.md §10"; "One-pass greedy patch extension (decreasing |b|, own > 3 > 4):
its failure witness is realisable (10 points; fails on 48 of 80 witness sets, float) — open3b/PATCH.md §10b".
Suggested LEDGER line: "open3b: list extension PLE(1/4, 0.999) at the crux — lists ⊇ {own Voronoi colour (1/20-thick cells), 3, 4}
CERTIFIED on the whole row (directed endpoints, reviewer SOUND); exact tests C15*/435; candidate, no obstruction observed; Kempe-greedy
never failed; trust: interval certificates + reviewer; reopening trigger: a separating-Kempe-pair lemma or a global capacity
inequality (cap2)".
Running: nothing.
NEXT: (1) adversary outcomes; (2) a covering lemma for the rotation choice is the missing proof step — no candidate lemma yet.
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
  exact/ now 17 sets (3 contact-free; 3 EXACT rational contact stars with exact diametral pairs: E_1 ≈ 0.378 on the 8,003-point grid star).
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
