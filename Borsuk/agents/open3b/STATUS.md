WORKING
2026-12-03 00:36 UTC (date -u)
TASK (orchestrator, review 2013 START 1; review 0012 START 1): an X-dependent colouring that need not be a central fan, from the
singular-set reduction (SR/FS, normal4 NM/NFR, FPN*/FF*); decision of review 0012: can compatible normal cones forbid every β of NC(β)?
  ANSWER: YES (PROVED, CAP60).  Candidate rule NC(β) (normal4 Prop. NC, colour normal cones by contact-anchored simplex sets) is DEAD at
  r = 1/3: C15* blocks every β and every anchored frame.  My N2–N7 'fits every hard set' figures were sampling artefacts (withdrawn).
  Kept facts (NORMAL.md): F-shell, F-depth, F-full, F-inv, Lemma LI (to review); Theorem INV (Π-invariant bodies fit NC; certificate
  cert_inv4.py on AWS, γ in [40°, 180°] certified, [0°, 40°] at 99.9 % of the volume) — now a side fact.
PREDICTION P-ADAPT (written 2026-12-03 00:36 UTC, before the AWS runs; decision: is there a reopening trigger for the parked UB(1) route at r = 1/3?):
  restricting central fans to CONTACT-ADAPTED frames (the three contact directions in three distinct cells, each cell staying < 118° from
  its contact, 36.9 % of Haar) never captures a pair involving a contact (PROVED: such pairs make >= 120° at the centre) and cuts the
  known sets' E_0.999 from 0.31–0.39 to 0.06–0.18 (ub_adapt.py, 3,000 frames: star0 0.361 → 0.075, adv1281 0.334 → 0.182).  Prediction:
  the cell-targeting adversary RE-OPTIMISED against adapted frames (ubinc_ad.py, ADAPT=2, 60,000 steps, 4 seeds, 2 from scratch, from
  star0, from adv740) reaches fresh adapted E_0.999 <= 0.25.  Stop trigger: >= 0.35 on any seed (adaptation then gains < ×1.15 over
  Haar's 0.40: no trigger; report and stop).
Node: type-3 crux Open3 (m = 3 contacts), row 0.3 <= r <= 1/3, crux point r = 1/3 (equilateral).  Goal (BRIEF): X-dependent 5-colouring
rule with a uniform margin T* < 1 for all finite admissible sets, or an exact obstruction.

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
OPEN (what would finish Open3): a proof of UB(1) (or of the weaker 'some central fan has no closed cell holding a diametral pair')
  for all compact admissible X along the row.  Extremal structures to beat: the contact star (0.2025 + internal pairs) and spread
  3-parameter families of near-diametral shell pairs.  Explicit δ in Theorem E is also open.
Suggested NOGO lines: (1) 'Finite central-fan families: blockable up to 48 members (Π-rotations) / 20 (random) at T 0.999; FF
  certificates need box sizes ~1e-3 (CERT.md)'; (2) 'Rows of Open3 are not related by monotone transport; UB(1) must hold at every
  (r, triangle) (ROW.md §3)'.  Suggested TREE line for P6/Open3: 'Open3 ⟸ UB(1) on the row (PROVED); UB(1) proved at r = 0.3,
  numerically E <= 0.39 at r = 1/3 (open3b)'.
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
Running (AWS): free38L_* (P-FREE38L).
